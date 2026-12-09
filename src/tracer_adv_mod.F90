module tracer_adv_mod

  ! Per-tracer control of tracer advection, selected by tracer NAME at runtime
  ! in the TRACER_ADVECTION_SETTINGS namelist group (see namelist.nml).
  !
  ! This module is the single owner of the per-tracer decision. Consumers
  ! (step3d_t) read the arrays scheme, split_flux and posdef_limit and do not
  ! re-derive it:
  !   scheme(itrc)       SCHEME_DEFAULT: the compiled scheme (UPSTREAM_TS
  !                      horizontally, thickness-aware U3 vertically);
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
  !
  ! Joint autotroph factor (posdef_joint_autotrophs): each tracer has its own
  ! R, so the pools of one phytoplankton type (diatC, diatChl, diatFe, ...)
  ! can be scaled differently and their ratios drift. With the switch on,
  ! the limited pools of each autotroph type share one factor per cell, the
  ! smallest R of the pools (joint_posdef_ratio). It is at most each pool's
  ! own R, so every pool stays >= 0, and it is still applied by donor cell,
  ! so every pool is still conserved. All of a type's R must be known before
  ! any of them is applied, so a batch never ends inside a type: the batch
  ! is extended until it holds the whole type (set_batches; the type's
  ! fluxes then wait in their slots, as they do in a batch of max_batch).
  ! This keeps the order of the tracer loop and needs no second pass over
  ! the tracers, at the cost of one slot per pool of the largest type.
  !
  ! Diagnostics: the cells with R < 1 (applied R, so the joint factor when
  ! it is on) and how many of them were empty (content <= 0: R = 0 stops
  ! the outflow but cannot undo a negative), the content withheld, (1-R)
  ! times the content the faces would remove, and the smallest R, per
  ! limited tracer and separately for
  ! advection and lateral diffusion; summed over ranks and printed once a
  ! model day by report_posdef_limit. Accumulated in the R < 1 branch of
  ! posdef_ratio (joint_posdef_ratio for the autotroph pools), so the cost
  ! is negligible and the model state is unchanged.
  !
  ! 3-D output (posdef_output_3d): where and how often the limiter acts on
  ! the advection fluxes (lateral diffusion is left out), per cell of each
  ! output tracer, over each output period: the fraction of steps with
  ! R < 1, the mean of 1-R and the fraction of steps the cell entered empty
  ! (content <= 0). R is the applied one (joint when that is on).
  ! Accumulated here (accum_posdef_3d, after the joint R), written by
  ! posdef_output. Nothing is allocated when it is off.

#include "cppdefs.opt"
  use namelist_open_mod, only: open_namelist_file
  use error_handling_mod, only: error_log
  use scalars, only: nt, dt
  use tracers, only: t_vname, iTandS
  use param, only: mynode, np_xi, np_eta, ocean_grid_comm
  use dimensions, only: nx, ny, nz, bf, inode, jnode
  use grid, only: pm, pn, rmask
  use roms_mpi, only: exchange_xxx

  implicit none
  private

  public :: read_nml_tracer_adv, init_tracer_adv
  public :: posdef_ratio, exchange_posdef_ratio, joint_posdef_ratio, report_posdef_limit
  public :: scheme, split_flux, posdef_limit, mpdata_iters, mpdata_plain
  public :: split_slot, split_flush, lim_flush, batch_trc, nslot
  public :: LIM_ADV, LIM_DIFF
  public :: accum_posdef_3d, posdef_output_3d, output_period_posdef, nrpf_posdef, wimp_output_3d
  public :: npd, pd_trc, pd_nstep, pd_frac, pd_1mr, pd_empty
  public :: SCHEME_DEFAULT, SCHEME_MPDATA, SCHEME_HSIMT
  public :: any_split, any_hsimt, any_mpdata, fx3, fe3, fc3, rlim

  integer(kind=4), parameter :: SCHEME_DEFAULT = 0
  integer(kind=4), parameter :: SCHEME_MPDATA  = 1
  integer(kind=4), parameter :: SCHEME_HSIMT   = 2
  ! Limiter paths, for the diagnostics: advection, lateral diffusion
  integer(kind=4), parameter :: LIM_ADV = 1, LIM_DIFF = 2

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
  logical           :: posdef_joint_autotrophs = .false. ! one limiting factor per
                                              ! cell for all pools of an autotroph type
  ! 3-D output of the limiter's activity (file <root>_posdef), its period
  ! (s) and records per file, and its tracers (default: the limited
  ! autotroph pools and NO3, NH4, PO4, Fe, SiO3)
  logical           :: posdef_output_3d = .false.
  real(kind=8)      :: output_period_posdef = 86400._8
  integer(kind=4)   :: nrpf_posdef = 30
  character(len=32) :: posdef_output_tracers(max_listed) = ''
  ! 3-D output, in the same file and periods, of the share of the vertical
  ! transport that is implicit (adaptive implicit advection, Wi of omega_mod)
  logical           :: wimp_output_3d = .false.
  namelist /TRACER_ADVECTION_SETTINGS/ mpdata_tracers, hsimt_tracers,&
  &posdef_limit_tracers, mpdata_iters, mpdata_plain, posdef_joint_autotrophs,&
  &posdef_output_3d, output_period_posdef, nrpf_posdef, posdef_output_tracers,&
  &wimp_output_3d

  integer(kind=4), allocatable :: scheme(:)
  logical, allocatable :: split_flux(:), posdef_limit(:)
  logical :: any_split = .false.                 ! some tracer is split_flux
  logical :: any_hsimt = .false., any_mpdata = .false.   ! some tracer has that scheme
  ! Batches: slot of each split tracer, whether the batch ends with it, and
  ! the tracer in each slot of the current batch
  integer(kind=4) :: nslot = 0
  integer(kind=4), allocatable :: split_slot(:), batch_trc(:)
  logical, allocatable :: split_flush(:)
  ! The same for the lateral diffusion limiter (t3dmix), over the limited
  ! tracers only: whether its batch ends with the tracer
  logical, allocatable :: lim_flush(:)
  ! posdef_joint_autotrophs: autotroph type of each tracer (0: none or off)
  integer(kind=4) :: ngrp = 0
  integer(kind=4), allocatable :: jgrp(:)

  ! Limiter diagnostics since the last report, (.., itrc, path): cells with
  ! R < 1 per third of the levels (1 top, 2 middle, 3 bottom), of them the
  ! cells that were empty (content <= 0, R = 0), content withheld (tracer
  ! units times m3), smallest R; kband(k) is the third
  integer(kind=8), allocatable :: lim_ncell(:,:,:), lim_nempty(:,:)
  real(kind=8), allocatable :: lim_wh(:,:), lim_rmin(:,:)
  integer(kind=4), allocatable :: kband(:)
  integer(kind=4) :: lim_nstep = 0

  ! posdef_output_3d: the npd output tracers pd_trc(n), their steps since
  ! the last write and, per cell (0:nx+1, 0:ny+1 so the written slices can
  ! include the domain-edge ghosts, which stay 0), the number of steps with
  ! R < 1, the sum of 1-R and the number of steps entered empty
  integer(kind=4) :: npd = 0
  integer(kind=4), allocatable :: pd_trc(:), pd_idx(:)
  integer(kind=8), allocatable :: pd_nstep(:)
  real(kind=8), allocatable :: pd_frac(:,:,:,:), pd_1mr(:,:,:,:), pd_empty(:,:,:,:)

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
  subroutine init_tracer_adv
    ! Resolve the tracer names into per-tracer settings. Needs t_vname, so it
    ! runs after init_tracers.
    integer(kind=4) :: itrc, g, k
    integer(kind=4), allocatable :: lim_slot(:)
    character(len=15) :: sr_name = "init_tracer_adv"
    character(len=8) :: sname
    character(len=256) :: line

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
    call init_joint_groups
    ! Batches of the split tracers (step3d_t) and of the limited tracers
    ! (t3dmix); nslot is the largest batch
    allocate(split_slot(nt), split_flush(nt), lim_flush(nt), lim_slot(nt))
    nslot = 0
    call set_batches(split_flux, split_slot, split_flush, nslot)
    call set_batches(posdef_limit, lim_slot, lim_flush, nslot)
    allocate(batch_trc(max(nslot,1)))
    batch_trc = 0
    any_hsimt = any(scheme == SCHEME_HSIMT)
    any_mpdata = any(scheme == SCHEME_MPDATA)
    if (mpdata_iters < 1) then
      call error_log%raise_global(context=module_name//"/"//sr_name,&
      &info="TRACER_ADVECTION_SETTINGS: mpdata_iters must be >= 1")
    endif

    if (any_split) then
#if defined ADV_ISONEUTRAL || defined DIAGNOSTICS || (defined MARBL_DIAGS && defined UPSCALING) \
    || defined BIO_1ST_USTREAM_TEST
      call error_log%raise_global(context=module_name//"/"//sr_name,&
      &info="TRACER_ADVECTION_SETTINGS: non-default tracer advection (mpdata_tracers, hsimt_tracers, "//&
      &"posdef_limit_tracers) is not supported with ADV_ISONEUTRAL, DIAGNOSTICS, "//&
      &"MARBL_DIAGS together with UPSCALING, or BIO_1ST_USTREAM_TEST; remove the listed "//&
      &"tracers or those CPP keys")
#else
      allocate(fx3(1:nx+1,1:ny,nz,nslot), fe3(1:nx,1:ny+1,nz,nslot), fc3(1:nx,1:ny,0:nz,nslot))
      fx3 = 0._8; fe3 = 0._8; fc3 = 0._8
      if (any(posdef_limit)) then
        allocate(rlim(1-bf:nx+bf,1-bf:ny+bf,nz,nslot))
        rlim = 1._8                     ! halo stays 1 at the domain edges
        allocate(lim_ncell(3,nt,2), lim_nempty(nt,2), lim_wh(nt,2), lim_rmin(nt,2), kband(nz))
        lim_ncell = 0; lim_nempty = 0; lim_wh = 0._8; lim_rmin = 1._8
        do k = 1, nz                    ! k = nz is the top level
          kband(k) = min(3, 1 + (3*(nz-k))/nz)
        enddo
      endif
#endif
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
#if defined TS_DIF2 && !defined TS_DIF4
          write(*,'(3x,A)') 'posdef limiter: advection and lateral diffusion (TS_DIF2) fluxes'
#elif defined TS_DIF2 || defined TS_DIF4
          write(*,'(3x,A)') 'WARNING posdef limiter: advection fluxes only; the lateral '//&
          &'diffusion (TS_DIF4) is not limited and can still make these tracers negative'
#else
          write(*,'(3x,A)') 'posdef limiter: advection fluxes (no lateral tracer diffusion)'
#endif
          if (ngrp > 0) then
            write(*,'(3x,A,I0,A)') 'posdef limiter: one factor per cell for the pools of each of ',&
            &ngrp, ' autotroph types (posdef_joint_autotrophs):'
            do g = 1, ngrp
              line = ''
              do itrc = 1, nt
                if (jgrp(itrc) == g) line = trim(line)//' '//trim(t_vname(itrc))
              enddo
              write(*,'(5x,A)') trim(line)
            enddo
          endif
        endif
      endif
    endif

    call init_posdef_output_3d

    call error_log%abort_check()

  end subroutine init_tracer_adv

!------------------------------------------------------------------------------
  subroutine init_posdef_output_3d
    ! posdef_output_3d: resolve the output tracers and allocate their sums
    character(len=4), parameter :: nutr(5) = [character(len=4) :: 'NO3', 'NH4', 'PO4', 'FE', 'SIO3']
    integer(kind=4) :: agrp(nt), na, itrc, n
    logical :: sel(nt), found

    if (.not. posdef_output_3d) return
    sel = .false.
    if (all(len_trim(posdef_output_tracers) == 0)) then
      call autotroph_types(agrp, na)
      do itrc = 1, nt
        sel(itrc) = posdef_limit(itrc) .and. (agrp(itrc) > 0 .or. any(upcase(trim(t_vname(itrc))) == nutr))
      enddo
    else
      do n = 1, max_listed
        if (len_trim(posdef_output_tracers(n)) == 0) cycle
        found = .false.
        do itrc = 1, nt
          if (upcase(trim(posdef_output_tracers(n))) /= upcase(trim(t_vname(itrc)))) cycle
          found = .true.
          if (.not. posdef_limit(itrc)) then
            call error_log%raise_global(context=module_name//"/init_posdef_output_3d",&
            &info="TRACER_ADVECTION_SETTINGS: posdef_output_tracers: '"//trim(t_vname(itrc))//&
            &"' is not in posdef_limit_tracers")
          endif
          sel(itrc) = .true.
        enddo
        if (.not. found) then
          call error_log%raise_global(context=module_name//"/init_posdef_output_3d",&
          &info="TRACER_ADVECTION_SETTINGS: unknown tracer '"//trim(posdef_output_tracers(n))//&
          &"' in posdef_output_tracers")
        endif
      enddo
    endif
    npd = count(sel)
    if (npd == 0) then
      call error_log%raise_global(context=module_name//"/init_posdef_output_3d",&
      &info="TRACER_ADVECTION_SETTINGS: posdef_output_3d is on but no output tracer is limited")
      return
    endif
    allocate(pd_trc(npd), pd_idx(nt), pd_nstep(npd))
    pd_idx = 0
    n = 0
    do itrc = 1, nt
      if (.not. sel(itrc)) cycle
      n = n + 1
      pd_trc(n) = itrc
      pd_idx(itrc) = n
    enddo
    pd_nstep = 0
    allocate(pd_frac(0:nx+1,0:ny+1,nz,npd), pd_1mr(0:nx+1,0:ny+1,nz,npd), pd_empty(0:nx+1,0:ny+1,nz,npd))
    pd_frac = 0._8; pd_1mr = 0._8; pd_empty = 0._8
    if (mynode == 0) write(*,'(3x,A,I0,A,F10.1,A)') 'posdef limiter: 3-D output of ', npd,&
    &' tracers (posdef_output_3d), every ', output_period_posdef, ' s'

  end subroutine init_posdef_output_3d

!------------------------------------------------------------------------------
  subroutine accum_posdef_3d(slots, trcs, C)
    ! posdef_output_3d: add one advection step of the output tracers among
    ! trcs (slots) to the sums, with the R the fluxes are scaled by. C is
    ! the tracer content array (t of the time level being updated).
    integer(kind=4), intent(in) :: slots(:), trcs(:)
    real(kind=8), intent(in)    :: C(1-bf:,1-bf:,:,:)
    integer(kind=4) :: n, ip, s, i, j, k
    real(kind=8) :: r

    if (npd == 0) return
    do n = 1, size(slots)
      ip = pd_idx(trcs(n))
      if (ip == 0) cycle
      s = slots(n)
      pd_nstep(ip) = pd_nstep(ip) + 1
      do k = 1, nz
        do j = 1, ny
          do i = 1, nx
            r = rlim(i,j,k,s)
            pd_frac(i,j,k,ip) = pd_frac(i,j,k,ip) + merge(1._8, 0._8, r < 1._8)
            pd_1mr(i,j,k,ip) = pd_1mr(i,j,k,ip) + (1._8 - r)
            pd_empty(i,j,k,ip) = pd_empty(i,j,k,ip)&
            &+ merge(rmask(i,j), 0._8, C(i,j,k,trcs(n)) <= 0._8)
          enddo
        enddo
      enddo
    enddo

  end subroutine accum_posdef_3d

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
  subroutine autotroph_types(agrp, na)
    ! The autotroph types and their pools, from the tracer names: agrp(itrc)
    ! is the type of tracer itrc (0: none), na the number of types. MARBL
    ! names the pools of autotroph <sname> <sname>C, <sname>Chl, <sname>Fe,
    ! <sname>P, <sname>Si and <sname>CaCO3 (those it has), and every type
    ! has Chl, so a type is the prefix of a tracer named <prefix>Chl.
    integer(kind=4), intent(out) :: agrp(nt), na
    character(len=5), parameter :: pool(6) = [character(len=5) :: 'C', 'CHL', 'FE', 'P', 'SI', 'CACO3']
    integer(kind=4) :: ichl, itrc, p, l
    character(len=42) :: prefix

    agrp = 0
    na = 0
    do ichl = 1, nt
      l = len_trim(t_vname(ichl))
      if (l <= 3) cycle
      if (upcase(t_vname(ichl)(l-2:l)) /= 'CHL') cycle
      prefix = upcase(t_vname(ichl)(1:l-3))
      na = na + 1
      do itrc = 1, nt
        do p = 1, size(pool)
          if (upcase(trim(t_vname(itrc))) /= trim(prefix)//trim(pool(p))) cycle
          if (agrp(itrc) /= 0) then
            call error_log%raise_global(context=module_name//"/autotroph_types",&
            &info="TRACER_ADVECTION_SETTINGS: tracer '"//trim(t_vname(itrc))//&
            &"' belongs to two autotroph types")
          endif
          agrp(itrc) = na
        enddo
      enddo
    enddo

  end subroutine autotroph_types

!------------------------------------------------------------------------------
  subroutine init_joint_groups
    ! posdef_joint_autotrophs: one group per autotroph type; every pool of a
    ! type must be limited.
    integer(kind=4) :: itrc

    allocate(jgrp(nt))
    jgrp = 0
    ngrp = 0
    if (.not. posdef_joint_autotrophs) return
    call autotroph_types(jgrp, ngrp)
    do itrc = 1, nt
      if (jgrp(itrc) > 0 .and. .not. posdef_limit(itrc)) then
        call error_log%raise_global(context=module_name//"/init_joint_groups",&
        &info="TRACER_ADVECTION_SETTINGS: posdef_joint_autotrophs needs every pool of each "//&
        &"autotroph type in posdef_limit_tracers; '"//trim(t_vname(itrc))//"' is not")
      endif
    enddo
    if (ngrp == 0) then
      call error_log%raise_global(context=module_name//"/init_joint_groups",&
      &info="TRACER_ADVECTION_SETTINGS: posdef_joint_autotrophs is on but there is no autotroph "//&
      &"tracer (none is named <type>Chl)")
    endif

  end subroutine init_joint_groups

!------------------------------------------------------------------------------
  subroutine set_batches(sel, slot, flush, nmax)
    ! Batches of the tracers with sel: the n-th tracer of a batch goes to
    ! slot n; a batch ends when it has max_batch tracers or with the last
    ! tracer, but never inside an autotroph type of posdef_joint_autotrophs
    ! (all of the type's R are needed before any is applied). nmax is raised
    ! to the largest batch.
    logical, intent(in)            :: sel(nt)
    integer(kind=4), intent(out)   :: slot(nt)
    logical, intent(out)           :: flush(nt)
    integer(kind=4), intent(inout) :: nmax
    integer(kind=4) :: itrc, i2, n, last
    logical :: inside

    slot = 0
    flush = .false.
    n = 0
    last = 0
    do itrc = 1, nt
      if (.not. sel(itrc)) cycle
      n = n + 1
      slot(itrc) = n
      nmax = max(nmax, n)
      last = itrc
      inside = .false.                  ! a type has pools before and after itrc
      do i2 = itrc+1, nt
        if (jgrp(i2) > 0) inside = inside .or. any(jgrp(1:itrc) == jgrp(i2))
      enddo
      if (n >= max_batch .and. .not. inside) then
        flush(itrc) = .true.
        n = 0
      endif
    enddo
    if (last > 0) flush(last) = .true.

  end subroutine set_batches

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
  subroutine posdef_ratio(s, itrc, C, hz)
    ! R of every interior cell of slot s (tracer itrc) from its final fluxes
    ! and content C. With hz (lateral diffusion, t3dmix): the fluxes are
    ! horizontal only (fc3 is not used) and C is a concentration, the content
    ! being C*hz. The diagnostics are added here, except for the pools of
    ! posdef_joint_autotrophs (joint_posdef_ratio). (1-R)*Q = Q - cpos.
    integer(kind=4), intent(in) :: s, itrc
    real(kind=8), intent(in)    :: C(1-bf:nx+bf,1-bf:ny+bf,nz)
    real(kind=8), intent(in), optional :: hz(1-bf:nx+bf,1-bf:ny+bf,nz)
    integer(kind=4) :: i, j, k, path
    integer(kind=8) :: nk, nek
    real(kind=8) :: q, cpos, cff, whk, rmn
    ! A cell may lose at most this fraction of its content: a cell the limiter
    ! drains would otherwise land at zero +- the rounding of the flux update
    ! (a few eps of its content, often below zero). The update's relative
    ! rounding error is ~10-20 eps, 1e-15 was the smallest margin with no
    ! negatives on the CCS 16 km test (4e-16 left some), and 1e-14 leaves
    ! headroom for other compilers and FMA. Conservation is unaffected.
    real(kind=8), parameter :: posdef_margin = 1._8 - 1.e-14_8

    path = merge(LIM_DIFF, LIM_ADV, present(hz))
    do k = 1, nz
      nk = 0
      nek = 0
      whk = 0._8
      rmn = 1._8
      if (present(hz)) then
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
              nk = nk + 1
              if (cpos == 0._8) nek = nek + 1
              whk = whk + (q - cpos)/(pm(i,j)*pn(i,j))
              rmn = min(rmn, rlim(i,j,k,s))
            endif
          enddo
        enddo
      else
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
              nk = nk + 1
              if (cpos == 0._8) nek = nek + 1
              whk = whk + (q - cpos)/(pm(i,j)*pn(i,j))
              rmn = min(rmn, rlim(i,j,k,s))
            endif
          enddo
        enddo
      endif
      if (nk > 0 .and. jgrp(itrc) == 0) then
        lim_ncell(kband(k),itrc,path) = lim_ncell(kband(k),itrc,path) + nk
        lim_nempty(itrc,path) = lim_nempty(itrc,path) + nek
        lim_wh(itrc,path) = lim_wh(itrc,path) + whk
        lim_rmin(itrc,path) = min(lim_rmin(itrc,path), rmn)
      endif
    enddo

  end subroutine posdef_ratio

!------------------------------------------------------------------------------
  subroutine joint_posdef_ratio(slots, trcs, path)
    ! posdef_joint_autotrophs: in every cell, the pools of an autotroph type
    ! (tracers trcs in slots, R from posdef_ratio) all take the smallest of
    ! their R. Called before the exchange of R, so the halos get it too. The
    ! batches hold whole types (set_batches). Adds the diagnostics of the
    ! pools, with the joint R.
    integer(kind=4), intent(in) :: slots(:), trcs(:), path
    integer(kind=4) :: g, n, nm, m, s, itrc, i, j, k
    integer(kind=4) :: mem(size(slots))
    real(kind=8) :: r, q

    if (ngrp == 0) return
    do g = 1, ngrp
      nm = 0
      do n = 1, size(slots)
        if (jgrp(trcs(n)) == g) then
          nm = nm + 1
          mem(nm) = n
        endif
      enddo
      if (nm == 0) cycle
      do k = 1, nz
        do j = 1, ny
          do i = 1, nx
            r = rlim(i,j,k,slots(mem(1)))
            do m = 2, nm
              r = min(r, rlim(i,j,k,slots(mem(m))))
            enddo
            if (r < 1._8) then
              do m = 1, nm
                s = slots(mem(m))
                itrc = trcs(mem(m))
                if (rlim(i,j,k,s) == 0._8) lim_nempty(itrc,path) = lim_nempty(itrc,path) + 1
                rlim(i,j,k,s) = r
                q = dt*( max(fx3(i+1,j,k,s),0._8) + max(-fx3(i,j,k,s),0._8)&
                &      + max(fe3(i,j+1,k,s),0._8) + max(-fe3(i,j,k,s),0._8) )
                if (path == LIM_ADV) q = q + dt*( max(fc3(i,j,k,s),0._8) + max(-fc3(i,j,k-1,s),0._8) )
                lim_ncell(kband(k),itrc,path) = lim_ncell(kband(k),itrc,path) + 1
                lim_wh(itrc,path) = lim_wh(itrc,path) + (1._8 - r)*q
                lim_rmin(itrc,path) = min(lim_rmin(itrc,path), r)
              enddo
            endif
          enddo
        enddo
      enddo
    enddo

  end subroutine joint_posdef_ratio

!------------------------------------------------------------------------------
  subroutine report_posdef_limit
    ! Once a model day of steps, sum the limiter diagnostics over all ranks,
    ! print them (master) and reset them. Collective: every rank calls it
    ! once per step (main, after t3dmix).
#ifdef MPI
    use mpi_f08, only: mpi_allreduce, mpi_integer8, mpi_double_precision,&
    &mpi_sum, mpi_min, mpi_in_place
#endif
    integer(kind=4) :: nsteps_day, path, itrc, ierr
    character(len=19), parameter :: pname(2) = [character(len=19) :: 'advection', 'lateral diffusion']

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
#if !(defined TS_DIF2 && !defined TS_DIF4)
        if (path == LIM_DIFF) cycle          ! lateral diffusion is not limited
#endif
        write(*,'(1x,A,I0,A,I0,A,ES10.3,A,L1)') 'posdef limiter ('//trim(pname(path))//') last ',&
        &nsteps_day, ' steps: limited tracer-cells ', sum(lim_ncell(:,:,path)), ', min R ',&
        &minval(lim_rmin(:,path)), ', joint autotrophs ', ngrp > 0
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
#ifndef EW_PERIODIC
      if (WESTERN_EDGE) rlim(0,:,:,slots(m)) = 1._8
      if (EASTERN_EDGE) rlim(nx+1,:,:,slots(m)) = 1._8
#endif
#ifndef NS_PERIODIC
      if (SOUTHERN_EDGE) rlim(:,0,:,slots(m)) = 1._8
      if (NORTHERN_EDGE) rlim(:,ny+1,:,slots(m)) = 1._8
#endif
    enddo

  end subroutine exchange_posdef_ratio

end module tracer_adv_mod
