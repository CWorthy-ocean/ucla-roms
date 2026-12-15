module tracer_adv_mod

  ! Tracer advection schemes and the positivity limiter, chosen at runtime in
  ! the TRACER_ADVECTION_SETTINGS namelist group (see namelist.nml) for two
  ! blocks of tracers: the active tracers, temperature and salinity
  ! (active_*), which change the density, and the passive tracers, every
  ! other tracer (passive_*): the dye tracers passive_tracer<n> (nt_passive),
  ! the CDR_LITE tracers and the MARBL tracers. The MARBL tracers exchange
  ! mass with each other, so they always share one treatment.
  !
  ! This module is the single owner of the per-tracer decision. Consumers
  ! (step3d_t, advection, t3dmix) read the arrays scheme, vscheme, split_flux
  ! and posdef_limit and do not re-derive it:
  !   scheme(itrc)       SCHEME_DEFAULT: third-order upstream horizontally
  !                      (C4 with adv_isoneutral), vertical as in vscheme;
  !                      SCHEME_MPDATA, SCHEME_HSIMT: horizontal and vertical
  !                      corrector advected together by that scheme
  !                      (tracer_adv_schemes_mod; HSIMT is monotone/TVD and
  !                      trims extrema, MPDATA is positive definite with a
  !                      beta-ratio limiter and third-order terms, or with
  !                      mpdata_plain without them; more diffusive than the
  !                      default scheme).
  !   vscheme(itrc)      vertical advection of the default scheme (advection.F90):
  !                      VSCHEME_U3: thickness-aware C4 predictor, U3 corrector;
  !                      VSCHEME_C4: thickness-aware C4 in both steps (no
  !                      upwind diffusion); VSCHEME_SPLINE: parabolic splines in
  !                      both steps. For MPDATA and HSIMT tracers only the
  !                      predictor uses it.
  !   posdef_limit(itrc) the positivity-only flux limiter is applied to the
  !                      corrector fluxes.
  !   split_flux(itrc)   the corrector keeps the horizontal and vertical
  !                      fluxes in 3-D arrays and applies them together,
  !                      (scheme /= default) .or. limiter. Tracers with
  !                      split_flux false run the original code unchanged.
  !
  ! Positivity-only limiter: Skamarock (2006) MWR 134, 2241-2250, one-sided
  ! variant of the flux-corrected transport limiter. The fluxes leaving a cell
  ! are scaled so that the cell cannot end up negative; the scaling is by the
  ! donor cell, so a face flux removed from one cell is added unchanged to its
  ! neighbour and the tracer is conserved exactly. It does not bound the
  ! tracer from above (not monotone), so it does not damp extrema. It is
  ! offered for the passive block only: temperature can be negative.
  !
  ! Batches: the split tracers are processed in batches of up to max_batch
  ! tracers, each with its own slot (slab of the 3-D flux arrays fx3, fe3, fc3
  ! and of rlim). step3d_t fills a slot per tracer; after the last tracer of a
  ! batch the batch is finished together (tracer_adv_schemes_mod), so the halo
  ! exchanges of the limiting factor R (and of the MPDATA intermediate field)
  ! are packed into one message set per batch. Each tracer sees exactly the
  ! operations of a one-tracer-at-a-time update, so the results do not depend
  ! on max_batch. Memory: about 4 tile-sized 3-D arrays per slot (5 with
  ! MPDATA), 1.6 MB per slot for a 21 x 42 x 40 tile. max_batch = 1 (one
  ! exchange per tracer, as before) is the fastest measured: on one 128-core
  ! node (CCS 16 km, 64 ranks bound to cores, 32 tracers) batches of 4 or 8
  ! made the limiter run ~35% and HSIMT ~10% slower, because a batch's flux
  ! slabs leave the cache before they are applied, while the exchanges they
  ! save are cheap there. A larger value may pay off where messages are
  ! expensive (high network latency, many ranks per tracer row).
  !
  ! Diagnostic of the limiter, off by default, not changing the model state:
  !   posdef_report      once a model day, per limited tracer and separately
  !                      for advection and lateral diffusion: the cells with
  !                      R < 1 per third of the levels, how many of them were
  !                      empty (content <= 0, R = 0: the outflow stops, but a
  !                      negative is not undone), the content withheld, (1-R)
  !                      times the content the faces would remove, and the
  !                      smallest R (report_posdef_limit). Counted by
  !                      posdef_tally in its own pass over R after
  !                      posdef_ratio, which is the same with it on or off.
  ! Nothing is allocated for it when it is off.

#include "set_global_definitions.h"
  use namelist_open_mod, only: open_namelist_file
  use error_handling_mod, only: error_log
  use scalars, only: nt, dt
  use tracers, only: t_vname, iTandS
  use param, only: mynode, np_xi, np_eta, ocean_grid_comm, nt_cdr_oae, nt_cdr_dor
  use dimensions, only: nx, ny, nz, bf, inode, jnode
  use grid, only: pm, pn, rmask
  use roms_mpi, only: exchange_xxx
  use open_boundary_mod, only: ew_periodic, ns_periodic   ! in WESTERN_EDGE etc.

  implicit none
  private

  public :: read_nml_tracer_adv, init_tracer_adv, record_tracer_adv_settings
  public :: posdef_ratio, exchange_posdef_ratio, posdef_tally, report_posdef_limit
  public :: LIM_ADV, LIM_DIFF
  public :: scheme, vscheme, split_flux, posdef_limit, mpdata_iters, mpdata_plain
  public :: first_thickness_aware
  public :: split_slot, split_flush, batch_trc, nslot
  public :: SCHEME_DEFAULT, SCHEME_MPDATA, SCHEME_HSIMT
  public :: VSCHEME_U3, VSCHEME_C4, VSCHEME_SPLINE
  public :: any_split, any_hsimt, any_mpdata, fx3, fe3, fc3, rlim

  integer(kind=4), parameter :: SCHEME_DEFAULT = 0
  integer(kind=4), parameter :: SCHEME_MPDATA  = 1
  integer(kind=4), parameter :: SCHEME_HSIMT   = 2
  integer(kind=4), parameter :: VSCHEME_U3     = 0
  integer(kind=4), parameter :: VSCHEME_C4     = 1
  integer(kind=4), parameter :: VSCHEME_SPLINE = 2

  ! Limiter paths, for posdef_report: advection, lateral diffusion
  integer(kind=4), parameter :: LIM_ADV = 1, LIM_DIFF = 2

  integer(kind=4), parameter :: max_batch = 1    ! split tracers per batch (slots)
  character(len=15) :: module_name = "tracer_adv_mod"

  ! Namelist TRACER_ADVECTION_SETTINGS (any case).
  ! *_horizontal: 'u3' (default), 'hsimt' or 'mpdata'; 'mpdata' for passive only,
  !               as MPDATA needs non-negative fields and temperature in degC
  !               can be below zero.
  ! *_vertical:   'default' (U3, or splines with parabolic_splines in
  !               NUMERICS_SETTINGS), 'u3', 'c4' or 'spline'; only 'default'
  !               with hsimt or mpdata, which advect vertically themselves.
  character(len=16) :: active_horizontal = 'u3'
  character(len=16) :: active_vertical = 'default'
  character(len=16) :: passive_horizontal = 'u3'
  character(len=16) :: passive_vertical = 'default'
  logical           :: passive_posdef_limit = .false.
  integer(kind=4)   :: mpdata_iters = 1       ! antidiffusive corrections (MPDATA)
  logical           :: mpdata_plain = .false. ! MPDATA without the third-order
                                              ! terms and the beta-ratio limiter
  ! Limiter diagnostic (see above): the daily report in the log
  logical           :: posdef_report = .false.
  namelist /TRACER_ADVECTION_SETTINGS/ active_horizontal, active_vertical,&
  &passive_horizontal, passive_vertical, passive_posdef_limit, mpdata_iters, mpdata_plain,&
  &posdef_report

  integer(kind=4), allocatable :: scheme(:), vscheme(:)
  logical, allocatable :: split_flux(:), posdef_limit(:)
  ! First tracer whose vertical advection uses the thickness-aware faces (U3 or
  ! C4); advection.F90 refreshes its Hz-only coefficients on that tracer
  integer(kind=4) :: first_thickness_aware = 1
  logical :: any_split = .false.                 ! some tracer is split_flux
  logical :: any_hsimt = .false., any_mpdata = .false.   ! some tracer has that scheme
  ! Batches: slot of each split tracer, whether the batch ends with it, and
  ! the tracer in each slot of the current batch
  integer(kind=4) :: nslot = 0
  integer(kind=4), allocatable :: split_slot(:), batch_trc(:)
  logical, allocatable :: split_flush(:)

  ! Corrector flux scratch, one slab per slot (one tile per rank: indices
  ! 1:nx, 1:ny), allocated once and only if some tracer is split.
  ! Faces: fx3(i) between cells i-1 and i, fe3(j) between j-1 and j,
  ! fc3(k) between k and k+1, with fc3(:,:,0) = fc3(:,:,nz) = 0.
  real(kind=8), allocatable :: fx3(:,:,:,:), fe3(:,:,:,:), fc3(:,:,:,:)
  ! Limiting factor of each cell, one slab per slot, with a halo of 1 for the
  ! donor lookup of the faces on the tile edge (shape expected by
  ! exchange_xxx: 1-bf:n+bf).
  real(kind=8), allocatable :: rlim(:,:,:,:)

  ! posdef_report: sums since the last report, (.., itrc, path): cells with
  ! R < 1 per third of the levels (1 top, 2 middle, 3 bottom; kband(k)), of
  ! them the empty cells, content withheld (tracer units times m3), smallest R
  integer(kind=8), allocatable :: lim_ncell(:,:,:), lim_nempty(:,:)
  real(kind=8), allocatable :: lim_wh(:,:), lim_rmin(:,:)
  integer(kind=4), allocatable :: kband(:)
  integer(kind=4) :: lim_nstep = 0

contains

  subroutine read_nml_tracer_adv
    ! Read the optional TRACER_ADVECTION_SETTINGS group; absent group = defaults
    use, intrinsic :: iso_fortran_env, only: iostat_end
    integer(kind=4) :: namelist_unit, ios
    character(len=20) :: sr_name = "read_nml_tracer_adv"
    character(len=256) :: msg

    call open_namelist_file(namelist_unit)
    rewind(namelist_unit)
    msg = ''
    read (unit=namelist_unit, nml=TRACER_ADVECTION_SETTINGS, iostat=ios, iomsg=msg)
    close(namelist_unit)
    if (ios /= 0 .and. ios /= iostat_end) then
      call error_log%raise_global(context=module_name//"/"//sr_name,&
      &info="could not read the TRACER_ADVECTION_SETTINGS section of the namelist file ("//trim(msg)//")")
    end if

  end subroutine read_nml_tracer_adv

!------------------------------------------------------------------------------
  subroutine record_tracer_adv_settings
    ! Add the group to the settings record of the output files (main.F90)
    use settings_record_mod, only: add_setting
    call add_setting('active_horizontal', trim(lowcase(active_horizontal)))
    call add_setting('active_vertical', trim(lowcase(active_vertical)))
    call add_setting('passive_horizontal', trim(lowcase(passive_horizontal)))
    call add_setting('passive_vertical', trim(lowcase(passive_vertical)))
    call add_setting('passive_posdef_limit', passive_posdef_limit)
    call add_setting('mpdata_iters', mpdata_iters)
    call add_setting('mpdata_plain', mpdata_plain)
    call add_setting('posdef_report', posdef_report)
  end subroutine record_tracer_adv_settings

!------------------------------------------------------------------------------
  subroutine init_tracer_adv
    ! Resolve the block settings into per-tracer settings. Needs t_vname and
    ! iTandS, so it runs after init_tracers.
    use numerics_settings_mod, only: adv_isoneutral, parabolic_splines
    use diagnostics, only: diag_trc
    use upscale_output, only: do_upscale
    integer(kind=4) :: itrc, n, last, k
    integer(kind=4) :: active_scheme, active_vscheme, passive_scheme, passive_vscheme
    character(len=15) :: sr_name = "init_tracer_adv"

    allocate(scheme(nt), vscheme(nt), split_flux(nt), posdef_limit(nt))

    call resolve_block('active', active_horizontal, active_vertical, active_scheme, active_vscheme)
    call resolve_block('passive', passive_horizontal, passive_vertical, passive_scheme, passive_vscheme)
    do itrc = 1, nt
      if (itrc <= iTandS) then
        scheme(itrc) = active_scheme
        vscheme(itrc) = active_vscheme
        posdef_limit(itrc) = .false.
      else
        scheme(itrc) = passive_scheme
        vscheme(itrc) = passive_vscheme
        posdef_limit(itrc) = passive_posdef_limit
      endif
    enddo
    first_thickness_aware = nt + 1
    do itrc = nt, 1, -1
      if (vscheme(itrc) /= VSCHEME_SPLINE) first_thickness_aware = itrc
    enddo

    do itrc = 1, nt
      split_flux(itrc) = (scheme(itrc) /= SCHEME_DEFAULT) .or. posdef_limit(itrc)
    enddo
    any_split = any(split_flux)
    ! Slots: the n-th split tracer goes to slot mod(n-1,max_batch)+1, and a
    ! batch ends when the slots are full or with the last split tracer
    allocate(split_slot(nt), split_flush(nt))
    split_slot = 0
    split_flush = .false.
    nslot = min(max_batch, count(split_flux))
    n = 0
    last = 0
    do itrc = 1, nt
      if (.not. split_flux(itrc)) cycle
      n = n + 1
      split_slot(itrc) = mod(n-1, max_batch) + 1
      split_flush(itrc) = (split_slot(itrc) == max_batch)
      last = itrc
    enddo
    if (last > 0) split_flush(last) = .true.
    allocate(batch_trc(max(nslot,1)))
    batch_trc = 0
    any_hsimt = any(scheme == SCHEME_HSIMT)
    any_mpdata = any(scheme == SCHEME_MPDATA)
    if (mpdata_iters < 1) then
      call error_log%raise_global(context=module_name//"/"//sr_name,&
      &info="TRACER_ADVECTION_SETTINGS: mpdata_iters must be >= 1")
    endif
    ! The limiter and MPDATA need non-negative fields; the CDR_LITE tracers are
    ! signed anomalies that must move exactly like DIC
    if ((nt_cdr_oae + nt_cdr_dor) > 0 .and.&
       &(passive_posdef_limit .or. passive_scheme == SCHEME_MPDATA)) then
      call error_log%raise_global(context=module_name//"/"//sr_name,&
      &info="TRACER_ADVECTION_SETTINGS: passive_posdef_limit and passive_horizontal = 'mpdata' "//&
      &"need non-negative tracers, and the CDR_LITE tracers (nt_cdr_oae, nt_cdr_dor in PARAM_SETTINGS) "//&
      &"are signed anomalies; use 'u3' or 'hsimt' without the limiter, or run without CDR_LITE tracers")
    endif

    if (any_split) then
      ! The split corrector skips the code paths of these switches
      if (adv_isoneutral .or. diag_trc .or. do_upscale) then
        call error_log%raise_global(context=module_name//"/"//sr_name,&
        &info="TRACER_ADVECTION_SETTINGS: hsimt, mpdata and passive_posdef_limit "//&
        &"do not work with adv_isoneutral (NUMERICS_SETTINGS), diag_trc (DIAGNOSTICS_SETTINGS) "//&
        &"or do_upscale (UPSCALE_SETTINGS); use 'u3' and passive_posdef_limit = .false. or switch those off")
      endif
      allocate(fx3(1:nx+1,1:ny,nz,nslot), fe3(1:nx,1:ny+1,nz,nslot), fc3(1:nx,1:ny,0:nz,nslot))
      fx3 = 0._8; fe3 = 0._8; fc3 = 0._8
      if (any(posdef_limit)) then
        allocate(rlim(1-bf:nx+bf,1-bf:ny+bf,nz,nslot))
        rlim = 1._8                     ! halo stays 1 at the domain edges
      endif
    endif
    if (posdef_report .and. .not. passive_posdef_limit) then
      call error_log%raise_global(context=module_name//"/"//sr_name,&
      &info="TRACER_ADVECTION_SETTINGS: posdef_report needs passive_posdef_limit = .true.")
    endif
    if (posdef_report .and. any(posdef_limit)) then
      allocate(lim_ncell(3,nt,2), lim_nempty(nt,2), lim_wh(nt,2), lim_rmin(nt,2), kband(nz))
      lim_ncell = 0; lim_nempty = 0; lim_wh = 0._8; lim_rmin = 1._8
      do k = 1, nz                      ! k = nz is the top level
        kband(k) = min(3, 1 + (3*(nz-k))/nz)
      enddo
    endif

    if (mynode == 0) then
      if (lowcase(trim(adjustl(active_vertical))) == 'default' .and.&
         &lowcase(trim(adjustl(passive_vertical))) == 'default') then
        if (parabolic_splines) then
          write(*,*) 'Vertical tracer advection: parabolic splines (parabolic_splines)'
        else
          write(*,*) 'Vertical tracer advection: thickness-aware U3 (default)'
          write(*,*) '  predictor: thickness-aware C4; corrector: thickness-aware U3'
        endif
      endif
      write(*,'(/1x,A)') 'Tracer advection (TRACER_ADVECTION_SETTINGS):'
      write(*,'(3x,A,A)') 'active tracers (temperature, salinity): ', describe(active_scheme, active_vscheme)
      if (nt > iTandS) then
        write(*,'(3x,A,A)') 'passive tracers (dye, CDR_LITE, MARBL): ', describe(passive_scheme, passive_vscheme)
        if (passive_posdef_limit) then
          write(*,'(3x,A)') 'passive tracers: positivity limiter on the advection '//&
          &'and lateral diffusion (tnu2, sponge) fluxes'
          if (posdef_report) write(*,'(3x,A)') 'positivity limiter: daily report (posdef_report)'
        endif
      endif
      if (any_mpdata) then
        if (mpdata_plain) then
          write(*,'(3x,A,I0,A)') 'MPDATA: plain (no third-order terms, no beta-ratio limiter), ',&
          &mpdata_iters, ' antidiffusive pass(es)'
        else
          write(*,'(3x,A,I0,A)') 'MPDATA: third-order terms and beta-ratio limiter, ',&
          &mpdata_iters, ' antidiffusive pass(es)'
        endif
      endif
    endif

    call error_log%abort_check()

  contains

    subroutine resolve_block(block, hkey, vkey, hcode, vcode)
      ! One block's two keys into its scheme and vscheme codes
      character(len=*), intent(in)  :: block, hkey, vkey
      integer(kind=4),  intent(out) :: hcode, vcode
      character(len=:), allocatable :: h, v, ctx, allowed

      h = trim(adjustl(lowcase(hkey)))
      v = trim(adjustl(lowcase(vkey)))
      ctx = module_name//"/"//sr_name
      allowed = "'u3', 'hsimt', 'mpdata'"
      if (block == 'active') allowed = "'u3', 'hsimt'"
      hcode = SCHEME_DEFAULT
      vcode = VSCHEME_U3
      if (parabolic_splines) vcode = VSCHEME_SPLINE

      select case (h)
      case ('u3')
      case ('hsimt')
        hcode = SCHEME_HSIMT
      case ('mpdata')
        if (block == 'active') then
          ! MPDATA gives a face an antidiffusive velocity only where the field is
          ! positive on both sides, so it falls back to first-order upwind where
          ! temperature is at or below 0 degC
          call error_log%raise_global(context=ctx, info="TRACER_ADVECTION_SETTINGS: "//&
          &"active_horizontal = 'mpdata' is not supported: MPDATA is for non-negative fields "//&
          &"and falls back to first-order upwind where a field is zero or negative, as "//&
          &"temperature in degC can be; use 'u3' or 'hsimt' ('mpdata' is for passive_horizontal)")
        endif
        hcode = SCHEME_MPDATA
      case default
        call error_log%raise_global(context=ctx, info="TRACER_ADVECTION_SETTINGS: "//&
        &block//"_horizontal = '"//trim(hkey)//"' is not one of "//allowed)
      end select

      select case (v)
      case ('default')
      case ('u3', 'c4')
        if (parabolic_splines) then
          call error_log%raise_global(context=ctx, info="TRACER_ADVECTION_SETTINGS: "//&
          &block//"_vertical = '"//v//"' conflicts with parabolic_splines = .true. "//&
          &"(NUMERICS_SETTINGS); set parabolic_splines = .false. and choose the vertical "//&
          &"scheme of each block here ('spline' for splines)")
        endif
        vcode = VSCHEME_U3
        if (v == 'c4') vcode = VSCHEME_C4
      case ('spline')
        vcode = VSCHEME_SPLINE
      case default
        call error_log%raise_global(context=ctx, info="TRACER_ADVECTION_SETTINGS: "//&
        &block//"_vertical = '"//trim(vkey)//"' is not one of 'default', 'u3', 'c4', 'spline'")
      end select

      if (hcode /= SCHEME_DEFAULT .and. v /= 'default') then
        call error_log%raise_global(context=ctx, info="TRACER_ADVECTION_SETTINGS: "//&
        &block//"_horizontal = '"//h//"' advects vertically as well; leave "//&
        &block//"_vertical = 'default'")
      endif
    end subroutine resolve_block

  end subroutine init_tracer_adv

!------------------------------------------------------------------------------
  function describe(hcode, vcode) result(s)
    ! Start-up description of a block's advection
    integer(kind=4), intent(in) :: hcode, vcode
    character(len=:), allocatable :: s
    select case (hcode)
    case (SCHEME_HSIMT)
      s = 'HSIMT, horizontal and vertical'
    case (SCHEME_MPDATA)
      s = 'MPDATA, horizontal and vertical'
    case default
      s = 'third-order upstream horizontally; vertically '
      select case (vcode)
      case (VSCHEME_C4)
        s = s//'thickness-aware C4 (predictor and corrector)'
      case (VSCHEME_SPLINE)
        s = s//'parabolic splines'
      case default
        s = s//'thickness-aware C4 predictor, U3 corrector'
      end select
    end select
  end function describe

!------------------------------------------------------------------------------
  function lowcase(s) result(u)
    character(len=*), intent(in) :: s
    character(len=len(s)) :: u
    integer(kind=4) :: i, c
    u = s
    do i = 1, len(s)
      c = iachar(s(i:i))
      if (c >= iachar('A') .and. c <= iachar('Z')) u(i:i) = achar(c + 32)
    enddo
  end function lowcase


!------------------------------------------------------------------------------
  ! Positivity-only limiter, in three steps so that the halo exchange of R can
  ! be shared by a batch of tracers: posdef_ratio (per tracer), then
  ! exchange_posdef_ratio (per batch), then each flux is scaled by the R of
  ! its donor cell where the flux divergence is applied
  ! (tracer_adv_schemes_mod, finish_batch; for the lateral diffusion
  ! fluxes, t3dmix_mod).
  !
  ! The face fluxes FX, FE, FC of slot s (fx3, fe3, fc3) are scaled so that
  ! the explicit update
  !   C -= dt*pm*pn*(FX(i+1)-FX(i) + FE(j+1)-FE(j) + FC(k)-FC(k-1))
  ! cannot make any cell negative. C is the cell content (Hz*tracer plus the
  ! sources so far), with the usual 2-point halo.
  !
  ! Q is the content that the faces would remove from the cell. The face flux
  ! SIGN decides which cell it leaves, not the velocity sign. R = 1 if the
  ! cell can pay it, else max(C,0)/Q, so R = 0 for an empty cell. Each flux is
  ! scaled by the R of its donor cell. At the domain edge the donor ghost has
  ! R = 1 (inflow carries data values); land cells have R = 1 (their fluxes
  ! are zero except river faces, which bring water in and are not limited).
  subroutine posdef_ratio(s, C, hz)
    ! R of every interior cell of slot s from its final fluxes and content C.
    ! With hz (lateral diffusion, t3dmix): the fluxes are horizontal only
    ! (fc3 is not used) and C is a concentration, the content being C*hz.
    integer(kind=4), intent(in) :: s
    real(kind=8), intent(in)    :: C(1-bf:nx+bf,1-bf:ny+bf,nz)
    real(kind=8), intent(in), optional :: hz(1-bf:nx+bf,1-bf:ny+bf,nz)
    integer(kind=4) :: i, j, k
    real(kind=8) :: q, cpos, cff
    ! A cell may lose at most this fraction of its content: a cell the limiter
    ! drains would otherwise land at zero +- the rounding of the flux update
    ! (a few eps of its content, often below zero). The update's relative
    ! rounding error is ~10-20 eps, 1e-15 was the smallest margin with no
    ! negatives on the CCS 16 km test (4e-16 left some), and 1e-14 leaves
    ! headroom for other compilers and FMA. Conservation is unaffected.
    real(kind=8), parameter :: posdef_margin = 1._8 - 1.e-14_8

    if (present(hz)) then
      do k = 1, nz
        do j = 1, ny
          do i = 1, nx
            cff = dt*pm(i,j)*pn(i,j)
            q = cff*( max(fx3(i+1,j,k,s),0._8) + max(-fx3(i,j,k,s),0._8)&
            &       + max(fe3(i,j+1,k,s),0._8) + max(-fe3(i,j,k,s),0._8) )
            cpos = max(C(i,j,k)*hz(i,j,k),0._8)*posdef_margin
            if (q <= cpos .or. rmask(i,j) == 0._8) then
              rlim(i,j,k,s) = 1._8
            else
              rlim(i,j,k,s) = cpos/q
            endif
          enddo
        enddo
      enddo
      return
    endif

    do k = 1, nz
      do j = 1, ny
        do i = 1, nx
          cff = dt*pm(i,j)*pn(i,j)
          q = cff*( max(fx3(i+1,j,k,s),0._8) + max(-fx3(i,j,k,s),0._8)&
          &       + max(fe3(i,j+1,k,s),0._8) + max(-fe3(i,j,k,s),0._8)&
          &       + max(fc3(i,j,k,s),0._8)   + max(-fc3(i,j,k-1,s),0._8) )
          cpos = max(C(i,j,k),0._8)*posdef_margin
          if (q <= cpos .or. rmask(i,j) == 0._8) then
            rlim(i,j,k,s) = 1._8
          else
            rlim(i,j,k,s) = cpos/q
          endif
        enddo
      enddo
    enddo

  end subroutine posdef_ratio

!------------------------------------------------------------------------------
  subroutine posdef_tally(s, itrc, path)
    ! posdef_report: add the cells of slot s (tracer itrc) that posdef_ratio
    ! limited to the sums of the daily report, for path LIM_ADV (advection,
    ! fx3, fe3, fc3) or LIM_DIFF (lateral diffusion, fx3, fe3). Its own pass
    ! over R, so posdef_ratio is the same with the report on or off; the
    ! outgoing flux is recomputed for the limited cells only. No-op when the
    ! report is off.
    integer(kind=4), intent(in) :: s, itrc, path
    integer(kind=4) :: i, j, k
    integer(kind=8) :: nk, nek
    real(kind=8) :: r, q, whk, rmn

    if (.not. allocated(lim_ncell)) return
    do k = 1, nz
      nk = 0
      nek = 0
      whk = 0._8
      rmn = 1._8
      do j = 1, ny
        do i = 1, nx
          r = rlim(i,j,k,s)
          if (r < 1._8) then
            nk = nk + 1
            if (r == 0._8) nek = nek + 1          ! R = 0 only for content <= 0
            q = max(fx3(i+1,j,k,s),0._8) + max(-fx3(i,j,k,s),0._8)&
            & + max(fe3(i,j+1,k,s),0._8) + max(-fe3(i,j,k,s),0._8)
            if (path == LIM_ADV) q = q + max(fc3(i,j,k,s),0._8) + max(-fc3(i,j,k-1,s),0._8)
            whk = whk + (1._8 - r)*dt*q          ! (1-R)*Q*area: Q is per area
            rmn = min(rmn, r)
          endif
        enddo
      enddo
      if (nk > 0) then
        lim_ncell(kband(k),itrc,path) = lim_ncell(kband(k),itrc,path) + nk
        lim_nempty(itrc,path) = lim_nempty(itrc,path) + nek
        lim_wh(itrc,path) = lim_wh(itrc,path) + whk
        lim_rmin(itrc,path) = min(lim_rmin(itrc,path), rmn)
      endif
    enddo

  end subroutine posdef_tally

!------------------------------------------------------------------------------
  subroutine report_posdef_limit
    ! posdef_report: once a model day of steps, sum the counts over all
    ! ranks, print them (master) and reset them. Collective: every rank calls
    ! it once per step (main, after t3dmix).
#ifdef MPI
    use mpi_f08, only: mpi_allreduce, mpi_integer8, mpi_double_precision,&
    &mpi_sum, mpi_min, mpi_in_place
#endif
    use scalars, only: diff_on
    integer(kind=4) :: nsteps_day, path, itrc, ierr
    character(len=17), parameter :: pname(2) = [character(len=17) :: 'advection', 'lateral diffusion']

    if (.not. allocated(lim_ncell)) return
    lim_nstep = lim_nstep + 1
    nsteps_day = max(1, nint(86400._8/dt))
    if (mod(lim_nstep, nsteps_day) /= 0) return

#ifdef MPI
    call mpi_allreduce(mpi_in_place, lim_ncell, size(lim_ncell), mpi_integer8, mpi_sum,&
    &ocean_grid_comm, ierr)
    call mpi_allreduce(mpi_in_place, lim_nempty, size(lim_nempty), mpi_integer8, mpi_sum,&
    &ocean_grid_comm, ierr)
    call mpi_allreduce(mpi_in_place, lim_wh, size(lim_wh), mpi_double_precision, mpi_sum,&
    &ocean_grid_comm, ierr)
    call mpi_allreduce(mpi_in_place, lim_rmin, size(lim_rmin), mpi_double_precision, mpi_min,&
    &ocean_grid_comm, ierr)
#endif
    if (mynode == 0) then
      do path = LIM_ADV, LIM_DIFF
        if (path == LIM_DIFF .and. .not. diff_on) cycle
        write(*,'(1x,A,I0,A,I0,A,ES10.3)') 'positivity limiter ('//trim(pname(path))//'), last ',&
        &nsteps_day, ' steps: limited tracer-cells ', sum(lim_ncell(:,:,path)), ', min R ',&
        &minval(lim_rmin(:,path))
        do itrc = 1, nt
          if (sum(lim_ncell(:,itrc,path)) == 0) cycle
          write(*,'(3x,A,1x,I0,A,I0,A,I0,A,I0,A,ES10.3,A,ES10.3)') trim(t_vname(itrc)),&
          &lim_ncell(1,itrc,path), '/', lim_ncell(2,itrc,path), '/', lim_ncell(3,itrc,path),&
          &' cells (top/mid/bottom third of k), ', lim_nempty(itrc,path), ' empty, withheld ',&
          &lim_wh(itrc,path), ' (units*m3), min R ', lim_rmin(itrc,path)
        enddo
      enddo
    endif
    lim_ncell = 0
    lim_nempty = 0
    lim_wh = 0._8
    lim_rmin = 1._8

  end subroutine report_posdef_limit

!------------------------------------------------------------------------------
  subroutine exchange_posdef_ratio(slots)
    ! The faces on the tile edge need the R of the neighbouring tile: one
    ! exchange for all the given slots; ghosts at the domain edge are 1
    integer(kind=4), intent(in) :: slots(:)
    integer(kind=4) :: m

    if (size(slots) == 0) return
    call exchange_xxx(rlim, slots, exch_bf=1, do_corn=.false.)
    do m = 1, size(slots)
      if (WESTERN_EDGE) rlim(0,:,:,slots(m)) = 1._8
      if (EASTERN_EDGE) rlim(nx+1,:,:,slots(m)) = 1._8
      if (SOUTHERN_EDGE) rlim(:,0,:,slots(m)) = 1._8
      if (NORTHERN_EDGE) rlim(:,ny+1,:,slots(m)) = 1._8
    enddo

  end subroutine exchange_posdef_ratio

end module tracer_adv_mod
