module tracer_adv_mod

  ! Per-tracer control of tracer advection, selected by tracer NAME at runtime
  ! in the TRACER_ADVECTION_SETTINGS namelist group (see namelist.nml).
  !
  ! This module is the single owner of the per-tracer decision. Consumers
  ! (step3d_t) read the arrays scheme, split_flux and posdef_limit and do not
  ! re-derive it:
  !   scheme(itrc)       SCHEME_DEFAULT: the scheme of NUMERICS_SETTINGS (third-
  !                      order upstream horizontally, thickness-aware U3 vertically);
  !                      SCHEME_MPDATA, SCHEME_HSIMT: horizontal and vertical
  !                      advected together by that scheme (tracer_adv_schemes_mod;
  !                      HSIMT is monotone/TVD and trims extrema, MPDATA is
  !                      positive definite with a beta-ratio limiter and
  !                      third-order terms, or with mpdata_plain without
  !                      them; more diffusive than the default scheme).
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
  ! tracer from above (not monotone), so it does not damp extrema.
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

#include "set_global_definitions.h"
  use namelist_open_mod, only: open_namelist_file
  use error_handling_mod, only: error_log
  use scalars, only: nt, dt
  use tracers, only: t_vname, iTandS
  use param, only: mynode, np_xi, np_eta
  use dimensions, only: nx, ny, nz, bf, inode, jnode
  use grid, only: pm, pn, rmask
  use roms_mpi, only: exchange_xxx
  use open_boundary_mod, only: ew_periodic, ns_periodic   ! in WESTERN_EDGE etc.

  implicit none
  private

  public :: read_nml_tracer_adv, init_tracer_adv, record_tracer_adv_settings
  public :: posdef_ratio, exchange_posdef_ratio
  public :: scheme, split_flux, posdef_limit, mpdata_iters, mpdata_plain
  public :: split_slot, split_flush, batch_trc, nslot
  public :: SCHEME_DEFAULT, SCHEME_MPDATA, SCHEME_HSIMT
  public :: any_split, any_hsimt, any_mpdata, fx3, fe3, fc3, rlim

  integer(kind=4), parameter :: SCHEME_DEFAULT = 0
  integer(kind=4), parameter :: SCHEME_MPDATA  = 1
  integer(kind=4), parameter :: SCHEME_HSIMT   = 2

  integer(kind=4), parameter :: max_listed = 200
  integer(kind=4), parameter :: max_batch = 1    ! split tracers per batch (slots)
  character(len=7), parameter :: all_bgc_token = 'ALL_BGC'
  character(len=15) :: module_name = "tracer_adv_mod"

  ! Namelist TRACER_ADVECTION_SETTINGS: tracer names (t_vname, any case), or
  ! ALL_BGC for every tracer with itrc > iTandS.
  character(len=32) :: mpdata_tracers(max_listed) = ''
  character(len=32) :: hsimt_tracers(max_listed) = ''
  character(len=32) :: posdef_limit_tracers(max_listed) = ''
  integer(kind=4)   :: mpdata_iters = 1       ! antidiffusive corrections (MPDATA)
  logical           :: mpdata_plain = .false. ! MPDATA without the third-order
                                              ! terms and the beta-ratio limiter
  namelist /TRACER_ADVECTION_SETTINGS/ mpdata_tracers, hsimt_tracers,&
  &posdef_limit_tracers, mpdata_iters, mpdata_plain

  integer(kind=4), allocatable :: scheme(:)
  logical, allocatable :: split_flux(:), posdef_limit(:)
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
    ! Add the group to the settings record of the output files (main.F90),
    ! each tracer list as given in the namelist, comma-separated
    use settings_record_mod, only: add_setting
    call add_setting('mpdata_tracers', joined(mpdata_tracers))
    call add_setting('hsimt_tracers', joined(hsimt_tracers))
    call add_setting('posdef_limit_tracers', joined(posdef_limit_tracers))
    call add_setting('mpdata_iters', mpdata_iters)
    call add_setting('mpdata_plain', mpdata_plain)
  end subroutine record_tracer_adv_settings

  function joined(names) result(s)
    character(len=*), intent(in) :: names(:)
    character(len=:), allocatable :: s
    integer(kind=4) :: m
    s = ''
    do m = 1, size(names)
      if (len_trim(names(m)) == 0) cycle
      if (len(s) > 0) s = s//','
      s = s//trim(adjustl(names(m)))
    enddo
  end function joined

!------------------------------------------------------------------------------
  subroutine init_tracer_adv
    ! Resolve the tracer names into per-tracer settings. Needs t_vname, so it
    ! runs after init_tracers.
    use numerics_settings_mod, only: adv_isoneutral
    use diagnostics, only: diag_trc
    use upscale_output, only: do_upscale
    integer(kind=4) :: itrc, n, last
    character(len=15) :: sr_name = "init_tracer_adv"
    character(len=8) :: sname

    allocate(scheme(nt), split_flux(nt), posdef_limit(nt))
    scheme = SCHEME_DEFAULT
    split_flux = .false.
    posdef_limit = .false.

    call resolve_list(mpdata_tracers, 'mpdata_tracers', SCHEME_MPDATA)
    call resolve_list(hsimt_tracers, 'hsimt_tracers', SCHEME_HSIMT)
    call resolve_list(posdef_limit_tracers, 'posdef_limit_tracers', -1)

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

    if (any_split) then
      ! The split corrector skips the code paths of these switches
      if (adv_isoneutral .or. diag_trc .or. do_upscale) then
        call error_log%raise_global(context=module_name//"/"//sr_name,&
        &info="TRACER_ADVECTION_SETTINGS: mpdata_tracers, hsimt_tracers and posdef_limit_tracers "//&
        &"do not work with adv_isoneutral (NUMERICS_SETTINGS), diag_trc (DIAGNOSTICS_SETTINGS) "//&
        &"or do_upscale (UPSCALE_SETTINGS); leave the tracer lists empty or switch those off")
      endif
      allocate(fx3(1:nx+1,1:ny,nz,nslot), fe3(1:nx,1:ny+1,nz,nslot), fc3(1:nx,1:ny,0:nz,nslot))
      fx3 = 0._8; fe3 = 0._8; fc3 = 0._8
      if (any(posdef_limit)) then
        allocate(rlim(1-bf:nx+bf,1-bf:ny+bf,nz,nslot))
        rlim = 1._8                     ! halo stays 1 at the domain edges
      endif
      if (mynode == 0) then
        write(*,'(/1x,A)') 'Tracer advection: non-default tracers'
        write(*,'(3x,A32,2x,A8,2x,A)') 'tracer', 'scheme', 'posdef limiter'
        do itrc = 1, nt
          if (.not. split_flux(itrc)) cycle
          select case (scheme(itrc))
          case (SCHEME_MPDATA)
            sname = 'MPDATA'
          case (SCHEME_HSIMT)
            sname = 'HSIMT'
          case default
            sname = 'default'
          end select
          write(*,'(3x,A32,2x,A8,2x,L1)') t_vname(itrc), trim(sname), posdef_limit(itrc)
        enddo
        if (any_mpdata) then
          if (mpdata_plain) then
            write(*,'(3x,A,I0,A)') 'MPDATA: plain (no third-order terms, no beta-ratio limiter), ',&
            &mpdata_iters, ' antidiffusive pass(es)'
          else
            write(*,'(3x,A,I0,A)') 'MPDATA: third-order terms and beta-ratio limiter, ',&
            &mpdata_iters, ' antidiffusive pass(es)'
          endif
        endif
        if (any(posdef_limit)) then
          write(*,'(3x,A)') 'posdef limiter: advection and lateral diffusion (tnu2, sponge) fluxes'
        endif
      endif
    endif

    call error_log%abort_check()

  end subroutine init_tracer_adv

!------------------------------------------------------------------------------
  subroutine resolve_list(names, key, code)
    ! Mark the tracers named in `names`: scheme(itrc) = code, or, for code < 0,
    ! posdef_limit(itrc). Unknown names and a tracer in both scheme lists are
    ! errors.
    character(len=32), intent(in) :: names(max_listed)
    character(len=*), intent(in)  :: key
    integer(kind=4), intent(in)   :: code
    integer(kind=4) :: n, itrc
    logical :: found
    character(len=:), allocatable :: valid

    do n = 1, max_listed
      if (len_trim(names(n)) == 0) cycle
      found = .false.
      do itrc = 1, nt
        if (upcase(trim(names(n))) == all_bgc_token) then
          if (itrc <= iTandS) cycle
        else if (upcase(trim(names(n))) /= upcase(trim(t_vname(itrc)))) then
          cycle
        endif
        found = .true.
        call mark(itrc)
      enddo
      if (.not. found .and. upcase(trim(names(n))) /= all_bgc_token) then
        valid = ''
        do itrc = 1, nt
          valid = valid//' '//trim(t_vname(itrc))
        enddo
        call error_log%raise_global(context=module_name//"/resolve_list",&
        &info="TRACER_ADVECTION_SETTINGS: unknown tracer '"//trim(names(n))//"' in "//key//&
        &"; valid names (or ALL_BGC):"//valid)
      endif
    enddo

  contains

    subroutine mark(i)
      integer(kind=4), intent(in) :: i
      if (code < 0) then
        posdef_limit(i) = .true.
      else
        if (scheme(i) /= SCHEME_DEFAULT .and. scheme(i) /= code) then
          call error_log%raise_global(context=module_name//"/resolve_list",&
          &info="TRACER_ADVECTION_SETTINGS: tracer '"//trim(t_vname(i))//&
          &"' is in both mpdata_tracers and hsimt_tracers")
        endif
        scheme(i) = code
      endif
    end subroutine mark

  end subroutine resolve_list

!------------------------------------------------------------------------------
  function upcase(s) result(u)
    character(len=*), intent(in) :: s
    character(len=len(s)) :: u
    integer(kind=4) :: i, c
    u = s
    do i = 1, len(s)
      c = iachar(s(i:i))
      if (c >= iachar('a') .and. c <= iachar('z')) u(i:i) = achar(c - 32)
    enddo
  end function upcase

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
