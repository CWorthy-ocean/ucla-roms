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
  !                      positive definite with a beta-ratio limiter, more
  !                      diffusive than the default and about twice its cost).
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
  ! Cost: every split tracer holds the 3-D fluxes of one tracer at a time (tile
  ! scratch shared by all tracers) and, with the limiter, pays one halo exchange
  ! per step (the limiting factor R); the cost therefore grows with the number
  ! of split tracers, which is why the default is to list none.

#include "cppdefs.opt"
  use namelist_open_mod, only: open_namelist_file
  use error_handling_mod, only: error_log
  use scalars, only: nt, dt
  use tracers, only: t_vname, iTandS
  use param, only: mynode, np_xi, np_eta
  use dimensions, only: nx, ny, nz, bf, inode, jnode
  use grid, only: pm, pn, rmask
  use roms_mpi, only: exchange_xxx

  implicit none
  private

  public :: read_nml_tracer_adv, init_tracer_adv, limit_posdef_fluxes
  public :: scheme, split_flux, posdef_limit, mpdata_iters
  public :: SCHEME_DEFAULT, SCHEME_MPDATA, SCHEME_HSIMT
  public :: any_split, any_hsimt, any_mpdata, fx3, fe3, fc3

  integer(kind=4), parameter :: SCHEME_DEFAULT = 0
  integer(kind=4), parameter :: SCHEME_MPDATA  = 1
  integer(kind=4), parameter :: SCHEME_HSIMT   = 2

  integer(kind=4), parameter :: max_listed = 200
  character(len=7), parameter :: all_bgc_token = 'ALL_BGC'
  character(len=15) :: module_name = "tracer_adv_mod"

  ! Namelist TRACER_ADVECTION_SETTINGS: tracer names (t_vname, any case), or
  ! ALL_BGC for every tracer with itrc > iTandS.
  character(len=32) :: mpdata_tracers(max_listed) = ''
  character(len=32) :: hsimt_tracers(max_listed) = ''
  character(len=32) :: posdef_limit_tracers(max_listed) = ''
  integer(kind=4)   :: mpdata_iters = 1       ! antidiffusive corrections (MPDATA)
  namelist /TRACER_ADVECTION_SETTINGS/ mpdata_tracers, hsimt_tracers,&
  &posdef_limit_tracers, mpdata_iters

  integer(kind=4), allocatable :: scheme(:)
  logical, allocatable :: split_flux(:), posdef_limit(:)
  logical :: any_split = .false.                 ! some tracer is split_flux
  logical :: any_hsimt = .false., any_mpdata = .false.   ! some tracer has that scheme

  ! Corrector flux scratch of the tracer being processed (one tile per rank:
  ! indices 1:nx, 1:ny), allocated once and only if some tracer is split.
  ! Faces: fx3(i) between cells i-1 and i, fe3(j) between j-1 and j,
  ! fc3(k) between k and k+1, with fc3(:,:,0) = fc3(:,:,nz) = 0.
  real(kind=8), allocatable :: fx3(:,:,:), fe3(:,:,:), fc3(:,:,:)
  ! Limiting factor of each cell, with a halo of 1 for the donor lookup of the
  ! faces on the tile edge (shape expected by exchange_xxx: 1-bf:n+bf).
  real(kind=8), allocatable :: rlim(:,:,:)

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
    integer(kind=4) :: itrc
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
      allocate(fx3(1:nx+1,1:ny,nz), fe3(1:nx,1:ny+1,nz), fc3(1:nx,1:ny,0:nz))
      fx3 = 0._8; fe3 = 0._8; fc3 = 0._8
      allocate(rlim(1-bf:nx+bf,1-bf:ny+bf,nz))
      rlim = 1._8                       ! halo stays 1 at the domain edges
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
  subroutine limit_posdef_fluxes(FX, FE, FC, C)
    ! Scale the face fluxes FX, FE, FC (tile arrays of this module, indices
    ! 1:nx, 1:ny) so that the explicit update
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
    real(kind=8), intent(inout) :: FX(1:nx+1,1:ny,nz), FE(1:nx,1:ny+1,nz), FC(1:nx,1:ny,0:nz)
    real(kind=8), intent(in)    :: C(1-bf:nx+bf,1-bf:ny+bf,nz)
    integer(kind=4) :: i, j, k
    real(kind=8) :: q, cpos, cff

    do k = 1, nz
      do j = 1, ny
        do i = 1, nx
          cff = dt*pm(i,j)*pn(i,j)
          q = cff*( max(FX(i+1,j,k),0._8) + max(-FX(i,j,k),0._8)&
          &       + max(FE(i,j+1,k),0._8) + max(-FE(i,j,k),0._8)&
          &       + max(FC(i,j,k),0._8)   + max(-FC(i,j,k-1),0._8) )
          cpos = max(C(i,j,k),0._8)
          if (q <= cpos .or. rmask(i,j) == 0._8) then
            rlim(i,j,k) = 1._8
          else
            rlim(i,j,k) = cpos/q
          endif
        enddo
      enddo
    enddo

    ! The faces on the tile edge need the R of the neighbouring tile
    call exchange_xxx(rlim, exch_bf=1, do_corn=.false.)
#ifndef EW_PERIODIC
    if (WESTERN_EDGE) rlim(0,:,:) = 1._8
    if (EASTERN_EDGE) rlim(nx+1,:,:) = 1._8
#endif
#ifndef NS_PERIODIC
    if (SOUTHERN_EDGE) rlim(:,0,:) = 1._8
    if (NORTHERN_EDGE) rlim(:,ny+1,:) = 1._8
#endif

    do k = 1, nz
      do j = 1, ny
        do i = 1, nx+1
          if (FX(i,j,k) > 0._8) then
            FX(i,j,k) = FX(i,j,k)*rlim(i-1,j,k)
          else
            FX(i,j,k) = FX(i,j,k)*rlim(i,j,k)
          endif
        enddo
      enddo
      do j = 1, ny+1
        do i = 1, nx
          if (FE(i,j,k) > 0._8) then
            FE(i,j,k) = FE(i,j,k)*rlim(i,j-1,k)
          else
            FE(i,j,k) = FE(i,j,k)*rlim(i,j,k)
          endif
        enddo
      enddo
    enddo
    do k = 1, nz-1
      do j = 1, ny
        do i = 1, nx
          if (FC(i,j,k) > 0._8) then
            FC(i,j,k) = FC(i,j,k)*rlim(i,j,k)
          else
            FC(i,j,k) = FC(i,j,k)*rlim(i,j,k+1)
          endif
        enddo
      enddo
    enddo

  end subroutine limit_posdef_fluxes

end module tracer_adv_mod
