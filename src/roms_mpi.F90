
module roms_mpi

#include "set_global_definitions.h"
  ! This module provides mpi based parrallelization to roms

!------------------------------------
!      Pack data in buffers (depends on bf,2d/3d/, and nvars)
!      Use mpi to send and receive buffers
!      Unpack data in buffers (depends on bf,2d/3d/, and nvars)

!      We can have bf size and number of mpi-exchanged rows be
!      different (for instance, for the nhmg solver, we need only 1 row
!      of u, and v. Also, in that case, we only need to transfer to the
!      left and south

!      possible options for mpi_buffer_exchange: full 8, 4 (no corners),
!      2 (left, down only), send NE, recv SW

  use param, only: max_name_size
  use param, only:&
  &ieast, iwest, jnorth, jsouth, llm,&
  &lm, mm, mmm, ocean_grid_comm,&
  &np_xi, np_eta, mynode, nnodes, nsize,&
  &iSW_corn, jSW_corn, nz
  use mpi_f08, only: mpi_comm_world
  use dimensions, only: bf, i0, i1, j0, j1, nz, npx, npy,&
  &inode, jnode, eta_rho, eta_v, xi_rho, xi_u, grdname, nx, ny,&
  &gnx, gny, analytical_grid,&
  &ds_xr, ds_xu, ds_yr, ds_yv, ds_zr, ds_zw
  use mpi_f08, only: mpi_double_precision, mpi_status_size
  use error_handling_mod, only: error_log
  use netcdf, only: nf90_nowrite, nf90_open, nf90_global, nf90_noerr,&
  &nf90_close, nf90_get_att
#ifdef PARALLEL_IO
  use pio_roms, only: pio_xi_rho, pio_xi_u, pio_eta_rho, pio_eta_v,&
  &pio_xi_rho_start, pio_xi_u_start, pio_eta_rho_start, pio_eta_v_start,&
  &pio_xi_rho_start_bry, pio_xi_u_start_bry, pio_eta_rho_start_bry, pio_eta_v_start_bry,&
  &pio_s_start, PIO_WESTERN_EDGE, PIO_EASTERN_EDGE, PIO_SOUTHERN_EDGE, PIO_NORTHERN_EDGE,&
  &pio_i0, pio_i1, pio_j0, pio_j1
#endif

  use open_boundary_mod, only: ew_periodic, ns_periodic
  implicit none

  private

  character(len=8) :: module_name = "roms_mpi"
  integer(kind=4),public :: p_W, p_SW, p_S, p_SE, p_E, p_NE, p_N,p_NW

  real(kind=8),dimension(:),allocatable :: sendW,sendE
  real(kind=8),dimension(:),allocatable :: sendN,sendS
  real(kind=8),dimension(:),allocatable :: sendNE,sendSE
  real(kind=8),dimension(:),allocatable :: sendNW,sendSW
  real(kind=8),dimension(:),allocatable :: recvW,recvE
  real(kind=8),dimension(:),allocatable :: recvN,recvS
  real(kind=8),dimension(:),allocatable :: recvNE,recvSE
  real(kind=8),dimension(:),allocatable :: recvNW,recvSW
  integer(kind=4) :: szEW,szNS,szCr
  integer(kind=4) :: szW,szE,szN,szS,szNE,szNW,szSE,szSW
  logical :: init_buffer_done = .false.
  logical,public :: new_part
  character(len=1024) :: error_info = ''

  integer(kind=4) :: hl         ! Exchange halo can be less than the buffer size
  logical :: do_corners ! Argument to modify the some of the exchanges
  integer(kind=4) :: bl         ! possible argument to make the buffer size of
  ! the arrays flexible

  ! Default values are halo=bf, do_corners = .true., and bl = bf

  interface exchange_xxx
    module procedure &
    &exchange_2,exchange_22,exchange_222,exchange_2222&
    &,exchange_3,exchange_33,exchange_333,exchange_3333&
    &,exchange_32,exchange_332&
    &,exchange_3x10
    ! etc, etc
  end interface exchange_xxx

  public :: exchange_xxx
  public :: mpi_setup
  public :: exchange_3_start, exchange_3_finish

  ! split-phase exchange of one 3D variable (exchange_3_start, exchange_3_finish; used by
  ! imex_igw): the posted requests; nothing else may use the buffers in between
  integer(kind=4) :: sp_nreq = 0, sp_req(16)
  logical :: sp_active = .false.

contains

!--------------------------------------------------------
  subroutine mpi_setup      ![
#ifdef PARALLEL_IO
    use insert_node_mod, only: insert_node
#endif
    use utils_mod, only: lenstr
    use param, only: NP_XI, NP_ETA, LLm, MMm, mpi_masking
    use dimensions, only: npx, npy, gnx, gny
    use mpi_masking_mod, only: build_mpi_masking_map, get_mpi_masking_topology
    implicit none
    integer(kind=4) :: ierr,ncid
    integer(kind=4),dimension(8) :: neighbors
    integer(kind=4),dimension(2) :: subdompos
    integer(kind=4),dimension(4) :: partition
    integer(kind=4) :: offx,offy
    character(len=9) :: sr_name = "mpi_setup"
    character(len=max_name_size) :: grdname_tile
    integer(kind=4) :: lstr
    logical :: grid_tile_open

    npx = NP_XI
    npy = NP_ETA
    gnx = LLm
    gny = MMm

    grdname_tile = trim(grdname)
#ifdef PARALLEL_IO
    lstr = lenstr(grdname_tile)
    call insert_node(grdname_tile, lstr, mynode, nsize)
#endif

    if (analytical_grid) then
      nnodes = np_xi*np_eta
      new_part = .false.
    else if (mpi_masking) then
      ! Runtime tiling: neighbors / partition / subdompos from roms_part logic
      new_part = .true.
      call build_mpi_masking_map(npx, npy)
      call get_mpi_masking_topology(mynode, neighbors, subdompos, nnodes)
      if (mynode.eq.0) then
        print *,'MPI_MASKING :: runtime neighbors for rank 0', neighbors
      endif
    else
      ! Check in gridfile to check if mpi masking is present
      ierr=nf90_open(grdname_tile,nf90_nowrite,ncid)
#ifndef PARALLEL_IO
!        if (ierr/=nf90_noerr) call handle_ierr(ierr)
      call error_log%check_netcdf_status(&
      &netcdf_status=ierr,&
      &context=module_name//"/"//sr_name,&
      &info=("error opening "//grdname_tile))
#endif
      ! With PARALLEL_IO the grid may be a single joined file read via PIO,
      ! in which case there are no per-node tiles carrying mpi-masking
      ! attributes and the standard rectangular layout applies
      grid_tile_open = ierr.eq.nf90_noerr
      if (grid_tile_open) then
        ierr=nf90_get_att(ncid,nf90_global,"neighbors",neighbors)
      endif
      ! new style partitioning has the neighbors global attribute
      if (grid_tile_open .and. ierr.eq.nf90_noerr) then
        if (mynode.eq.0) print * ,'neighbors att found',grdname_tile
        new_part = .true.
        ierr=nf90_get_att(ncid,nf90_global,"partition",partition)
        nnodes=partition(2)
        ierr=nf90_get_att(ncid,nf90_global,"neighbors",neighbors)
        ierr=nf90_get_att(ncid,nf90_global,"subdompos",subdompos)
      else
        if (mynode.eq.0) print * ,'neighbors att not found',grdname_tile
        new_part = .false.
        nnodes = np_xi*np_eta
      endif
      if (grid_tile_open) ierr=nf90_close(ncid)
    endif


    if (mpi_masking .and. (ew_periodic .or. ns_periodic)) then
      ! mpi_masking_mod's neighbor ranks do not wrap, so the seam would never be exchanged
      call error_log%raise_global(&
      &info='PARAM_SETTINGS mpi_masking = .true. cannot be used with ew_periodic or ns_periodic'&
      &//' (PERIODIC_SETTINGS): its tiling does not exchange across the periodic seam',&
      &context=sr_name)
    endif
#ifndef PARALLEL_IO
    if (new_part) then
      call error_log%raise_global(&
      &info="ERROR: MPI Masking initiated without Parallel IO",&
      &context=sr_name)
    endif
#endif

    ! Check whether the number of expected nodes
    ! matches the mpirun or mpiexec argument

    ! Also check npx,npy somewhere

    if (nsize/=nnodes) then
      write(error_info,*)&
      &'Number of MPI-nodes should be',&
      &NNODES, 'instead of ', nsize, '.'
      call error_log%raise_global(&
      &info=error_info,&
      &context=sr_name)
    endif
    call error_log%abort_check()

!     Determine position of subdomain in logical grid. inodes, jnodes
!     will be needed to determine whether the subdomain is at a physical
!     boundary.
!     Afterwards, determine the mpi ranks of the neighboring subdomains.
!     These are needed to designate MPI ranks for sources of
!     incoming and targets for outgoing messages. Negative numbers are invalid
!     and indicate that there is not a valid subdomain in that direction

    if (new_part) then
      inode=subdompos(1)
      jnode=subdompos(2)
      p_N  = neighbors(1)
      p_NE = neighbors(2)
      p_E  = neighbors(3)
      p_SE = neighbors(4)
      p_S  = neighbors(5)
      p_SW = neighbors(6)
      p_W  = neighbors(7)
      p_NW = neighbors(8)
    else
      jnode=mynode/npx
      inode=mynode-jnode*npx
      p_N = ijnode2rank(inode  ,jnode+1,npx,npy)
      p_NE= ijnode2rank(inode+1,jnode+1,npx,npy)
      p_E = ijnode2rank(inode+1,jnode  ,npx,npy)
      p_SE= ijnode2rank(inode+1,jnode-1,npx,npy)
      p_S = ijnode2rank(inode  ,jnode-1,npx,npy)
      p_SW= ijnode2rank(inode-1,jnode-1,npx,npy)
      p_W = ijnode2rank(inode-1,jnode  ,npx,npy)
      p_NW= ijnode2rank(inode-1,jnode+1,npx,npy)
    endif

!     Determine the sizes of subdomains.
!     The first and last subdomain are possibly smaller to add
!     to the exact size of the domain. Half of the surplus is
!     removed from those. If the surplus (offx,offy) is odd, the
!     last subdomain will be the smallest.

    nx = ceiling(1.0_8*gnx/npx)
    ny = ceiling(1.0_8*gny/npy)

    ! Check against original weird integer devision
    if (nx.ne.(gnx+npx-1)/npx ) then

      call error_log%raise_global(&
      &context=module_name//"/"//sr_name,&
      &info='integer division error in mpi_setup')
    end if
    if (ny.ne.(gny+npy-1)/npy ) then
      call error_log%raise_global(&
      &context=module_name//"/"//sr_name,&
      &info='integer division error in mpi_setup')
    end if


    offx = npx*nx-gnx
    if (inode.eq.0) then
      iSW_corn = 0
    else
      iSW_corn = inode*nx - offx/2
    endif

    if (inode.eq.0) then
      nx = nx - offx/2
    endif
    if (inode.eq.npx-1) then
      nx = nx -(offx+1)/2
    endif

    offy= npy*ny-gny
    if (jnode == 0) then
      jSW_corn = 0
    else
      jSW_corn = jnode*ny - offy/2
    endif

    if (jnode == 0) then
      ny = ny - offy/2
    endif
    if (jnode == NP_ETA-1) then
      ny = ny -(offy+1)/2
    endif

    Lm = nx
    Mm = ny
    iwest = 1;  ieast = nx
    jsouth = 1; jnorth = ny

    ! Set sizes for output files. The first and last partial files
    ! include the buffers (for the rho-dimension), the others are
    ! all sized: [1:nx],[1:ny]

    i0 = 1; i1 = nx
    j0 = 1; j1 = ny

    ! Each physical boundary the tile touches adds one rho ghost column/
    ! row. The additions are incremental so that a tile that is both
    ! the first AND last in a direction (i.e. NP_XI==1 or NP_ETA==1)
    ! gets both ghost points.

    ! u/v points have one fewer point globally, so they only gain the
    ! east/north extra and keep the absolute "= nx+1"/"= ny+1" form.
    xi_rho = nx
    xi_u   = nx
    if (inode.eq.0) then
      i0 = 0
      xi_rho = xi_rho+1
    endif
    if (inode.eq.npx-1) then
      i1 = nx+1
      xi_rho = xi_rho+1
      xi_u   = nx+1
    endif

    eta_rho = ny
    eta_v   = ny
    if (jnode.eq.0) then
      j0=0
      eta_rho = eta_rho+1
    endif
    if (jnode.eq.npy-1) then
      j1=ny+1
      eta_rho = eta_rho+1
      eta_v   = ny+1
    endif

#ifdef PARALLEL_IO
    ds_xr = LLm+2
    ds_yr = MMm+2
    ds_xu = LLm+1
    ds_yv = MMm+1
    ds_zr = nz
    ds_zw = nz+1
#else
    ds_xr = xi_rho
    ds_yr = eta_rho
    ds_xu = xi_u
    ds_yv = eta_v
    ds_zr = nz
    ds_zw = nz+1
#endif


#ifdef PARALLEL_IO
    ! Set basic tile sizes
    pio_xi_rho = xi_rho
    pio_xi_u = xi_u
    pio_eta_rho = eta_rho
    pio_eta_v = eta_v

    ! Set variables to account for the halos
    if (inode == 0) then
      pio_i0 = 0
    else
      pio_i0 = 2
    endif

    if (inode == NP_XI-1) then
      pio_i1 = 0
    else
      pio_i1 = 2
    endif

    if (jnode == 0) then
      pio_j0 = 0
    else
      pio_j0 = 2
    endif

    if (jnode == NP_ETA-1) then
      pio_j1 = 0
    else
      pio_j1 = 2
    endif

    ! Set tile starting locations
!        if (inode == 0) then
!          pio_xi_rho_start = iSW_corn+iwest
!          pio_xi_u_start   = iSW_corn+iwest
!        else
!          pio_xi_rho_start= iSW_corn+iwest+1
!          pio_xi_u_start   = iSW_corn+iwest
!        endif
!
!        if (jnode == 0) then
!          pio_eta_rho_start= jSW_corn+jsouth
!          pio_eta_v_start  = jSW_corn+jsouth
!        else
!          pio_eta_rho_start= jSW_corn+jsouth+1
!          pio_eta_v_start  = jSW_corn+jsouth
!        endif

    if (inode == 0) then
      pio_xi_rho_start = iSW_corn+iwest-pio_i0
      pio_xi_u_start   = iSW_corn+iwest-pio_i0 !?
      pio_xi_rho_start_bry = iSW_corn+iwest
      pio_xi_u_start_bry = iSW_corn+iwest
    else
      pio_xi_rho_start= iSW_corn+iwest+1-pio_i0
!          pio_xi_u_start   = iSW_corn+iwest-pio_i0
      pio_xi_u_start   = iSW_corn+iwest-pio_i0
      pio_xi_rho_start_bry = iSW_corn+iwest+1
      pio_xi_u_start_bry = iSW_corn+iwest
    endif

    if (jnode == 0) then
      pio_eta_rho_start= jSW_corn+jsouth-pio_j0
      pio_eta_v_start  = jSW_corn+jsouth-pio_j0 !?
      pio_eta_rho_start_bry= jSW_corn+jsouth
      pio_eta_v_start_bry  = jSW_corn+jsouth
    else
      pio_eta_rho_start= jSW_corn+jsouth+1-pio_j0
      pio_eta_v_start  = jSW_corn+jsouth-pio_j0
      pio_eta_rho_start_bry= jSW_corn+jsouth+1
      pio_eta_v_start_bry  = jSW_corn+jsouth
    endif
    pio_s_start = 1

    ! Identify domain edges
    PIO_WESTERN_EDGE = (inode == 0)
    PIO_EASTERN_EDGE = (inode == npx-1)
    PIO_SOUTHERN_EDGE = (jnode == 0)
    PIO_NORTHERN_EDGE = (jnode == npy-1)

#endif

  end subroutine mpi_setup !]
!--------------------------------------------------------
  function ijnode2rank(inode,jnode,npx,npy) result(rank) ![

! Convert processor-grid indices inode,jnode into MPI rank. Check whether
! the indices are within the bounds of processor grid. Return them back
! into periodicity domain, if there is periodicity in either direction,
! but only if the number of subdomains is greater than one (hence
! periodicity must go through message passing).

    implicit none

    ! import/export
    integer(kind=4),intent(in) :: inode,jnode
    integer(kind=4),intent(in) :: npx,npy

    integer(kind=4) :: rank

    ! local
    integer(kind=4) :: i,j

    i=inode ; j=jnode
    if (ew_periodic) then
      if (i < 0) then
        i=i+npx
      elseif (i > npx-1) then
        i=i-np_xi
      endif
    endif

    if (ns_periodic) then
      if (j < 0) then
        j=j+np_eta
      elseif (j > np_eta-1) then
        j=j-np_eta
      endif
    endif

    if (0<=i .and. i<npx .and. 0<=j .and. j<npy) then
      rank = i + j*npx
    else
      rank = -1  ! meaning that the rank does not exist
    endif
  end function ijnode2rank !]
!--------------------------------------------------------
  subroutine exchange_2(A,exch_bf,array_bf,do_corn,skip) ![
    ! 2D variable, 2 at the time
    ! Can exchange less data than the allocated buffer space
    implicit none

    !input/output
    real(kind=8),intent(inout),dimension(:,:) :: A
    integer(kind=4),optional :: exch_bf  ! amount of data to exchange: exch_bf <= bf
    integer(kind=4),        optional :: array_bf ! non-default allocated buffer for array
    logical,optional :: do_corn
    logical,optional :: skip

#ifdef PARALLEL_IO
    if (present(skip)) then   ! not .and.: an absent skip must not be referenced
      if (skip) return
    endif
#endif

    if (.not.init_buffer_done) call init_mpi_buffers

    ! Provide the ability to work with arrays with non-standard
    ! allocated buffer sizes
    bl = bf
    if (present(array_bf)) then
      bl = array_bf
    endif

    ! Provide the ability to exchange less than the allocated buffer
    hl = bl
    if (present(exch_bf)) hl = exch_bf

    do_corners = .true.
    if (present(do_corn)) do_corners = do_corn

    call reset_buffer_sizes
    call pack_2dvar(A)

    call mpi_buffer_exchange

    call reset_buffer_sizes
    call unpack_2dvar(A)

  end subroutine exchange_2 !]
!--------------------------------------------------------
  subroutine exchange_22(A,B,exch_bf,do_corn,skip) ![
    ! 2D variable, 2 at the time
    ! Can exchange less data than the allocated buffer space
    implicit none

    !input/output
    real(kind=8),intent(inout),dimension(:,:) :: A
    real(kind=8),intent(inout),dimension(:,:) :: B
    integer(kind=4),optional :: exch_bf  ! amount of data to exchange: exch_bf <= bf
    logical,optional :: do_corn
    logical,optional :: skip

#ifdef PARALLEL_IO
    if (present(skip)) then   ! not .and.: an absent skip must not be referenced
      if (skip) return
    endif
#endif

    if (.not.init_buffer_done) call init_mpi_buffers

    bl = bf
    hl = bf
    if (present(exch_bf)) hl = exch_bf

    do_corners = .true.
    if (present(do_corn)) do_corners = do_corn

    call reset_buffer_sizes
    call pack_2dvar(A)
    call pack_2dvar(B)

    call mpi_buffer_exchange

    call reset_buffer_sizes
    call unpack_2dvar(A)
    call unpack_2dvar(B)

  end subroutine exchange_22 !]
!--------------------------------------------------------
  subroutine exchange_222(A,B,C,exch_bf,do_corn,skip) ![
    ! 2D variable, 2 at the time
    ! Can exchange less data than the allocated buffer space
    implicit none

    !input/output
    real(kind=8),intent(inout),dimension(:,:) :: A
    real(kind=8),intent(inout),dimension(:,:) :: B
    real(kind=8),intent(inout),dimension(:,:) :: C
    integer(kind=4),optional :: exch_bf  ! amount of data to exchange: exch_bf <= bf
    logical,optional :: do_corn
    logical,optional :: skip

#ifdef PARALLEL_IO
    if (present(skip)) then   ! not .and.: an absent skip must not be referenced
      if (skip) return
    endif
#endif

    if (.not.init_buffer_done) call init_mpi_buffers

    bl = bf
    hl = bf
    if (present(exch_bf)) hl = exch_bf

    do_corners = .true.
    if (present(do_corn)) do_corners = do_corn

    call reset_buffer_sizes
    call pack_2dvar(A)
    call pack_2dvar(B)
    call pack_2dvar(C)

    call mpi_buffer_exchange

    call reset_buffer_sizes
    call unpack_2dvar(A)
    call unpack_2dvar(B)
    call unpack_2dvar(C)

  end subroutine exchange_222 !]
!--------------------------------------------------------
  subroutine exchange_2222(A,B,C,D,exch_bf,do_corn,skip) ![
    ! 2D variable, 2 at the time
    ! Can exchange less data than the allocated buffer space
    implicit none

    !input/output
    real(kind=8),intent(inout),dimension(:,:) :: A
    real(kind=8),intent(inout),dimension(:,:) :: B
    real(kind=8),intent(inout),dimension(:,:) :: C
    real(kind=8),intent(inout),dimension(:,:) :: D
    integer(kind=4),optional :: exch_bf  ! amount of data to exchange: exch_bf <= bf
    logical,optional :: do_corn
    logical,optional :: skip

#ifdef PARALLEL_IO
    if (present(skip)) then   ! not .and.: an absent skip must not be referenced
      if (skip) return
    endif
#endif

    if (.not.init_buffer_done) call init_mpi_buffers

    bl = bf
    hl = bf
    if (present(exch_bf)) hl = exch_bf

    do_corners = .true.
    if (present(do_corn)) do_corners = do_corn

    call reset_buffer_sizes
    call pack_2dvar(A)
    call pack_2dvar(B)
    call pack_2dvar(C)
    call pack_2dvar(D)

    call mpi_buffer_exchange

    call reset_buffer_sizes
    call unpack_2dvar(A)
    call unpack_2dvar(B)
    call unpack_2dvar(C)
    call unpack_2dvar(D)

  end subroutine exchange_2222 !]
!--------------------------------------------------------
  subroutine exchange_3(A,exch_bf,do_corn,skip) ![
    ! 3D variable, 1 at the time
    ! Can exchange less data than the allocated buffer space
    implicit none

    !input/output
    real(kind=8),intent(inout),dimension(:,:,:) :: A
    integer(kind=4),optional :: exch_bf  ! amount of data to exchange: exch_bf <= bf
    logical,optional :: do_corn
    logical,optional :: skip

#ifdef PARALLEL_IO
    if (present(skip)) then   ! not .and.: an absent skip must not be referenced
      if (skip) return
    endif
#endif

    if (.not.init_buffer_done) call init_mpi_buffers

    bl = bf
    hl = bf
    if (present(exch_bf)) hl = exch_bf

    do_corners = .true.
    if (present(do_corn)) do_corners = do_corn

    call reset_buffer_sizes
    call pack_3dvar(A)

    call mpi_buffer_exchange

    call reset_buffer_sizes
    call unpack_3dvar(A)

  end subroutine exchange_3 !]
!--------------------------------------------------------
  subroutine exchange_3_start(A, exch_bf, do_corn) ![
    ! Split-phase exchange_3: pack A and post the receives and sends; the
    ! caller may compute on data that does not need the halo, then call
    ! exchange_3_finish(A). Same messages as exchange_3 (same halo width,
    ! same corners), so the result is identical. No other exchange may run
    ! in between (the module's buffers are in use).
    implicit none
    real(kind=8),intent(inout),dimension(:,:,:) :: A
    integer(kind=4),optional :: exch_bf
    logical,optional :: do_corn
    integer(kind=4) ierr
    if (.not.init_buffer_done) call init_mpi_buffers
    if (sp_active) then
      error_info = 'exchange_3_start: a split-phase exchange is already active'
      call error_log%raise_global(context=module_name//"/exchange_3_start", info=trim(error_info))
      return
    endif
    bl = bf
    hl = bf
    if (present(exch_bf)) hl = exch_bf
    do_corners = .true.
    if (present(do_corn)) do_corners = do_corn
    call reset_buffer_sizes
    call pack_3dvar(A)
    sp_nreq = 0
    if (p_w>=0) then
      sp_nreq=sp_nreq+1
      call MPI_Irecv (recvW, szW, MPI_DOUBLE_PRECISION, p_W, 8, ocean_grid_comm, sp_req(sp_nreq), ierr)
    endif
    if (p_e>=0) then
      sp_nreq=sp_nreq+1
      call MPI_Irecv (recvE, szE, MPI_DOUBLE_PRECISION, p_E, 7, ocean_grid_comm, sp_req(sp_nreq), ierr)
    endif
    if (p_s>=0) then
      sp_nreq=sp_nreq+1
      call MPI_Irecv (recvS, szS, MPI_DOUBLE_PRECISION, p_S, 6, ocean_grid_comm, sp_req(sp_nreq), ierr)
    endif
    if (p_n>=0) then
      sp_nreq=sp_nreq+1
      call MPI_Irecv (recvN, szN, MPI_DOUBLE_PRECISION, p_N, 5, ocean_grid_comm, sp_req(sp_nreq), ierr)
    endif
    if (do_corners) then
      if (p_sw>=0) then
        sp_nreq=sp_nreq+1
        call MPI_Irecv (recvSW, szSW, MPI_DOUBLE_PRECISION, p_SW, 2, ocean_grid_comm, sp_req(sp_nreq), ierr)
      endif
      if (p_ne>=0) then
        sp_nreq=sp_nreq+1
        call MPI_Irecv (recvNE, szNE, MPI_DOUBLE_PRECISION, p_NE, 1, ocean_grid_comm, sp_req(sp_nreq), ierr)
      endif
      if (p_se>=0) then
        sp_nreq=sp_nreq+1
        call MPI_Irecv (recvSE, szSE, MPI_DOUBLE_PRECISION, p_SE, 4, ocean_grid_comm, sp_req(sp_nreq), ierr)
      endif
      if (p_nw>=0) then
        sp_nreq=sp_nreq+1
        call MPI_Irecv (recvNW, szNW, MPI_DOUBLE_PRECISION, p_NW, 3, ocean_grid_comm, sp_req(sp_nreq), ierr)
      endif
    endif
    if (p_w>=0) then
      sp_nreq=sp_nreq+1
      call MPI_Isend (sendW, szW, MPI_DOUBLE_PRECISION, p_W, 7, ocean_grid_comm, sp_req(sp_nreq), ierr)
    endif
    if (p_e>=0) then
      sp_nreq=sp_nreq+1
      call MPI_Isend (sendE, szE, MPI_DOUBLE_PRECISION, p_E, 8, ocean_grid_comm, sp_req(sp_nreq), ierr)
    endif
    if (p_s>=0) then
      sp_nreq=sp_nreq+1
      call MPI_Isend (sendS, szS, MPI_DOUBLE_PRECISION, p_S, 5, ocean_grid_comm, sp_req(sp_nreq), ierr)
    endif
    if (p_n>=0) then
      sp_nreq=sp_nreq+1
      call MPI_Isend (sendN, szN, MPI_DOUBLE_PRECISION, p_N, 6, ocean_grid_comm, sp_req(sp_nreq), ierr)
    endif
    if (do_corners) then
      if (p_sw>=0) then
        sp_nreq=sp_nreq+1
        call MPI_Isend (sendSW, szSW, MPI_DOUBLE_PRECISION, p_SW, 1, ocean_grid_comm, sp_req(sp_nreq), ierr)
      endif
      if (p_ne>=0) then
        sp_nreq=sp_nreq+1
        call MPI_Isend (sendNE, szNE, MPI_DOUBLE_PRECISION, p_NE, 2, ocean_grid_comm, sp_req(sp_nreq), ierr)
      endif
      if (p_se>=0) then
        sp_nreq=sp_nreq+1
        call MPI_Isend (sendSE, szSE, MPI_DOUBLE_PRECISION, p_SE, 3, ocean_grid_comm, sp_req(sp_nreq), ierr)
      endif
      if (p_nw>=0) then
        sp_nreq=sp_nreq+1
        call MPI_Isend (sendNW, szNW, MPI_DOUBLE_PRECISION, p_NW, 4, ocean_grid_comm, sp_req(sp_nreq), ierr)
      endif
    endif
    sp_active = .true.
  end subroutine exchange_3_start !]

  subroutine exchange_3_finish(A) ![
    ! Second half of exchange_3_start: wait for the messages, unpack into A.
    implicit none
    real(kind=8),intent(inout),dimension(:,:,:) :: A
    integer(kind=4) ierr, statuses(MPI_STATUS_SIZE,16)
    if (.not. sp_active) return
    if (sp_nreq > 0) call MPI_Waitall (sp_nreq, sp_req, statuses, ierr)
    call reset_buffer_sizes
    call unpack_3dvar(A)
    sp_active = .false.
  end subroutine exchange_3_finish !]

  subroutine exchange_33(A,B,exch_bf,do_corn,skip) ![
    ! 3D variable, 1 at the time
    ! Can exchange less data than the allocated buffer space
    implicit none

    !input/output
    real(kind=8),intent(inout),dimension(:,:,:) :: A
    real(kind=8),intent(inout),dimension(:,:,:) :: B
    integer(kind=4),optional :: exch_bf  ! amount of data to exchange: exch_bf <= bf
    logical,optional :: do_corn
    logical,optional :: skip

#ifdef PARALLEL_IO
    if (present(skip)) then   ! not .and.: an absent skip must not be referenced
      if (skip) return
    endif
#endif

    if (.not.init_buffer_done) call init_mpi_buffers

    bl = bf
    hl = bf
    if (present(exch_bf)) hl = exch_bf

    do_corners = .true.
    if (present(do_corn)) do_corners = do_corn

    call reset_buffer_sizes
    call pack_3dvar(A)
    call pack_3dvar(B)

    call mpi_buffer_exchange

    call reset_buffer_sizes
    call unpack_3dvar(A)
    call unpack_3dvar(B)

  end subroutine exchange_33 !]
!--------------------------------------------------------
  subroutine exchange_333(A,B,C,exch_bf,do_corn,skip) ![
    ! 3D variable, 1 at the time
    ! Can exchange less data than the allocated buffer space
    implicit none

    !input/output
    real(kind=8),intent(inout),dimension(:,:,:) :: A
    real(kind=8),intent(inout),dimension(:,:,:) :: B
    real(kind=8),intent(inout),dimension(:,:,:) :: C
    integer(kind=4),optional :: exch_bf  ! amount of data to exchange: exch_bf <= bf
    logical,optional :: do_corn
    logical,optional :: skip

#ifdef PARALLEL_IO
    if (present(skip)) then   ! not .and.: an absent skip must not be referenced
      if (skip) return
    endif
#endif

    if (.not.init_buffer_done) call init_mpi_buffers

    bl = bf
    hl = bf
    if (present(exch_bf)) hl = exch_bf

    do_corners = .true.
    if (present(do_corn)) do_corners = do_corn

    call reset_buffer_sizes
    call pack_3dvar(A)
    call pack_3dvar(B)
    call pack_3dvar(C)

    call mpi_buffer_exchange

    call reset_buffer_sizes
    call unpack_3dvar(A)
    call unpack_3dvar(B)
    call unpack_3dvar(C)

  end subroutine exchange_333 !]
!--------------------------------------------------------
  subroutine exchange_3333(A,B,C,D,exch_bf,do_corn,skip) ![
    ! 3D variable, 1 at the time
    ! Can exchange less data than the allocated buffer space
    implicit none

    !input/output
    real(kind=8),intent(inout),dimension(:,:,:) :: A
    real(kind=8),intent(inout),dimension(:,:,:) :: B
    real(kind=8),intent(inout),dimension(:,:,:) :: C
    real(kind=8),intent(inout),dimension(:,:,:) :: D
    integer(kind=4),optional :: exch_bf  ! amount of data to exchange: exch_bf <= bf
    logical,optional :: do_corn
    logical,optional :: skip

#ifdef PARALLEL_IO
    if (present(skip)) then   ! not .and.: an absent skip must not be referenced
      if (skip) return
    endif
#endif

    if (.not.init_buffer_done) call init_mpi_buffers

    bl = bf
    hl = bf
    if (present(exch_bf)) hl = exch_bf

    do_corners = .true.
    if (present(do_corn)) do_corners = do_corn

    call reset_buffer_sizes
    call pack_3dvar(A)
    call pack_3dvar(B)
    call pack_3dvar(C)
    call pack_3dvar(D)

    call mpi_buffer_exchange

    call reset_buffer_sizes
    call unpack_3dvar(A)
    call unpack_3dvar(B)
    call unpack_3dvar(C)
    call unpack_3dvar(D)

  end subroutine exchange_3333 !]
!--------------------------------------------------------
  subroutine exchange_3x10(A1,A2,A3,A4,A5,A6,A7,A8,A9,A10) ![
    ! ten 3D variables in one exchange (full buffers, corners), as exchange_3333 does four; the buffers
    ! grow as needed (pack_buffers)
    implicit none
    real(kind=8),intent(inout),dimension(:,:,:) :: A1,A2,A3,A4,A5,A6,A7,A8,A9,A10

    if (.not.init_buffer_done) call init_mpi_buffers

    bl = bf
    hl = bf
    do_corners = .true.

    call reset_buffer_sizes
    call pack_3dvar(A1) ; call pack_3dvar(A2) ; call pack_3dvar(A3) ; call pack_3dvar(A4) ; call pack_3dvar(A5)
    call pack_3dvar(A6) ; call pack_3dvar(A7) ; call pack_3dvar(A8) ; call pack_3dvar(A9) ; call pack_3dvar(A10)

    call mpi_buffer_exchange

    call reset_buffer_sizes
    call unpack_3dvar(A1) ; call unpack_3dvar(A2) ; call unpack_3dvar(A3) ; call unpack_3dvar(A4)
    call unpack_3dvar(A5) ; call unpack_3dvar(A6) ; call unpack_3dvar(A7) ; call unpack_3dvar(A8)
    call unpack_3dvar(A9) ; call unpack_3dvar(A10)

  end subroutine exchange_3x10 !]
!--------------------------------------------------------
  subroutine exchange_32(A,B,exch_bf,do_corn,skip) ![
    ! 3D variable, 1 at the time
    ! Can exchange less data than the allocated buffer space
    implicit none

    !input/output
    real(kind=8),intent(inout),dimension(:,:,:) :: A
    real(kind=8),intent(inout),dimension(:,:)   :: B
    integer(kind=4),optional :: exch_bf  ! amount of data to exchange: exch_bf <= bf
    logical,optional :: do_corn
    logical,optional :: skip

#ifdef PARALLEL_IO
    if (present(skip)) then   ! not .and.: an absent skip must not be referenced
      if (skip) return
    endif
#endif

    if (.not.init_buffer_done) call init_mpi_buffers

    bl = bf
    hl = bf
    if (present(exch_bf)) hl = exch_bf

    do_corners = .true.
    if (present(do_corn)) do_corners = do_corn

    call reset_buffer_sizes
    call pack_3dvar(A)
    call pack_2dvar(B)

    call mpi_buffer_exchange

    call reset_buffer_sizes
    call unpack_3dvar(A)
    call unpack_2dvar(B)

  end subroutine exchange_32 !]
!--------------------------------------------------------
  subroutine exchange_332(A,B,C,exch_bf,do_corn,skip) ![
    ! 3D variable, 1 at the time
    ! Can exchange less data than the allocated buffer space
    implicit none

    !input/output
    real(kind=8),intent(inout),dimension(:,:,:) :: A
    real(kind=8),intent(inout),dimension(:,:,:) :: B
    real(kind=8),intent(inout),dimension(:,:)   :: C
    integer(kind=4),optional :: exch_bf  ! amount of data to exchange: exch_bf <= bf
    logical,optional :: do_corn
    logical,optional :: skip

#ifdef PARALLEL_IO
    if (present(skip)) then   ! not .and.: an absent skip must not be referenced
      if (skip) return
    endif
#endif

    if (.not.init_buffer_done) call init_mpi_buffers

    bl = bf
    hl = bf
    if (present(exch_bf)) hl = exch_bf

    do_corners = .true.
    if (present(do_corn)) do_corners = do_corn

    call reset_buffer_sizes
    call pack_3dvar(A)
    call pack_3dvar(B)
    call pack_2dvar(C)

    call mpi_buffer_exchange

    call reset_buffer_sizes
    call unpack_3dvar(A)
    call unpack_3dvar(B)
    call unpack_2dvar(C)

  end subroutine exchange_332 !]
!--------------------------------------------------------
  subroutine reset_buffer_sizes ![
    ! reset the current size of the mpi buffers
    implicit none

    szW = 0
    szE = 0
    szS = 0
    szN = 0
    szSW = 0
    szSE = 0
    szNW = 0
    szNE = 0

  end subroutine reset_buffer_sizes !]
!--------------------------------------------------------
  subroutine pack_2dvar(A) ![
    ! add a single 2D variable to the mpi exchange buffers
    implicit none

    !input/output
    real(kind=8),intent(inout),dimension(:,:) :: A

    !local
    integer(kind=4),dimension(2) :: dims
    integer(kind=4) :: nxl,nyl

    dims = shape(A)
    nxl = dims(1) -2*bl
    nyl = dims(2) -2*bl
    call pack_buffers(A,nxl,nyl,1)

  end subroutine pack_2dvar !]
!--------------------------------------------------------
  subroutine pack_3dvar(A) ![
    ! add a single 2D variable to the mpi exchange buffers
    implicit none

    !input/output
    real(kind=8),intent(inout),dimension(:,:,:) :: A

    !local
    integer(kind=4),dimension(3) :: dims
    integer(kind=4) :: nxl,nyl,nzl

    dims = shape(A)
    nxl = dims(1) -2*bl
    nyl = dims(2) -2*bl
    nzl = dims(3)
    call pack_buffers(A,nxl,nyl,nzl)

  end subroutine pack_3dvar !]
!--------------------------------------------------------
  subroutine unpack_2dvar(A) ![
    ! add a single 2D variable to the mpi exchange buffers
    implicit none

    !input/output
    real(kind=8),intent(inout),dimension(:,:) :: A

    !local
    integer(kind=4),dimension(2) :: dims
    integer(kind=4) :: nxl,nyl

    dims = shape(A)
    nxl = dims(1) -2*bl
    nyl = dims(2) -2*bl
    call unpack_buffers(A,nxl,nyl,1)

  end subroutine unpack_2dvar !]
!--------------------------------------------------------
  subroutine unpack_3dvar(A) ![
    ! add a single 2D variable to the mpi exchange buffers
    implicit none

    !input/output
    real(kind=8),intent(inout),dimension(:,:,:) :: A

    !local
    integer(kind=4),dimension(3) :: dims
    integer(kind=4) :: nxl,nyl,nzl

    dims = shape(A)
    nxl = dims(1) -2*bl
    nyl = dims(2) -2*bl
    nzl = dims(3)
    call unpack_buffers(A,nxl,nyl,nzl)

  end subroutine unpack_3dvar !]
!--------------------------------------------------------
  subroutine init_mpi_buffers ![
    ! Allocate space for mpi exchange buffers
    implicit none

    !local
    integer(kind=4) :: mxEW,mxNS,mxCr

    if (mynode.eq.0) print *, 'init buffers'
    init_buffer_done = .true.

    mxEW = 4*bf*(j1+1-j0)*(nz+1)  ! maximum of 4 3D arrays at the time
    mxNS = 4*bf*(i1+1-i0)*(nz+1)  ! maximum of 4 3D arrays at the time
    mxCr = 4*bf*bf*(nz+1)         ! maximum of 4 3D arrays at the time

    allocate(sendW(mxEW))
    allocate(sendE(mxEW))
    allocate(sendN(mxNS))
    allocate(sendS(mxNS))
    allocate(sendNE(mxCr))
    allocate(sendSE(mxCr))
    allocate(sendNW(mxCr))
    allocate(sendSW(mxCr))

    allocate(recvW(mxEW))
    allocate(recvE(mxEW))
    allocate(recvN(mxNS))
    allocate(recvS(mxNS))
    allocate(recvNE(mxCr))
    allocate(recvSE(mxCr))
    allocate(recvNW(mxCr))
    allocate(recvSW(mxCr))

  end subroutine init_mpi_buffers !]
!--------------------------------------------------------
  subroutine grow_buffers(sendbuf,recvbuf,needed) ![
    ! Ensure a send/recv buffer pair can hold at least "needed" elements,
    ! growing both (and preserving the already-packed send data) if not.
    !
    ! init_mpi_buffers sizes the buffers assuming a 3D exchange packs at
    ! most 4*(nz+1) two-dimensional slices (<=4 arrays, each with <=nz+1
    ! vertical levels). That assumption is violated when an exchanged 3D
    ! array's third dimension is NOT vertical levels -- e.g. the tidal
    ! arrays ztide_r/ztide_i(GLOBAL_2D_ARRAY,ntides). With a small N and a
    ! larger ntides, 2*ntides slices can exceed the default allocation, so
    ! grow on demand instead. Buffers are module-level, so once grown they
    ! stay grown and this cost is paid at most once per direction.
    implicit none
    real(kind=8),allocatable,intent(inout) :: sendbuf(:),recvbuf(:)
    integer(kind=4),intent(in) :: needed
    real(kind=8),allocatable :: tmp(:)
    integer(kind=4) :: oldsize

    oldsize = size(sendbuf)
    if (needed <= oldsize) return

    allocate(tmp(needed))
    tmp(1:oldsize) = sendbuf(1:oldsize)
    call move_alloc(tmp,sendbuf)

    ! recv buffer holds the neighbour's matching message (same size for a
    ! regular decomposition); contents need not be preserved.
    if (size(recvbuf) < needed) then
      deallocate(recvbuf)
      allocate(recvbuf(needed))
    endif

  end subroutine grow_buffers !]
!--------------------------------------------------------
  subroutine pack_buffers(A,nxl,nyl,nzl) ![
    use timers, only: reg_tic, reg_toc, rg_xpack   ! packing timed
    implicit none

    !input/output
    integer(kind=4),intent(in) :: nxl,nyl,nzl
    real(kind=8),intent(in),dimension(1-bl:nxl+bl,1-bl:nyl+bl,nzl) :: A

    !local
    integer(kind=4) :: il0,il1,jl0,jl1

    call reg_tic(rg_xpack)
    il0=1; il1=nxl; jl0=1; jl1=nyl

    if (inode==0)        il0=0
    if (inode==NP_XI-1)  il1=nxl+1
    if (jnode==0)        jl0=0
    if (jnode==NP_ETA-1) jl1=nyl+1

    szEW = hl*(jl1+1-jl0)*nzl
    szNS = hl*(il1+1-il0)*nzl
    szCr = hl*hl*nzl

! Append buffers with data from the array to be send
!----------------------------------------------
    if (p_w>=0) then
      call grow_buffers(sendW,recvW,szW+szEW)
      sendW(szW+1:szW+szEW) = reshape(A(1:hl,jl0:jl1,:),(/szEW/))
      szW = szW+szEW
    endif

    if (p_e>=0) then
      call grow_buffers(sendE,recvE,szE+szEW)
      sendE(szE+1:szE+szEW) = reshape(A(nxl+1-hl:nxl,jl0:jl1,:),(/szEW/))
      szE = szE+szEW
    endif

    if (p_s>=0) then
      call grow_buffers(sendS,recvS,szS+szNS)
      sendS(szS+1:szS+szNS) = reshape(A(il0:il1,1:hl,:),(/szNS/))
      szS = szS+szNS
    endif

    if (p_n>=0) then
      call grow_buffers(sendN,recvN,szN+szNS)
      sendN(szN+1:szN+szNS) = reshape(A(il0:il1,nyl+1-hl:nyl,:),(/szNS/))
      szN = szN+szNS
    endif

    if (p_sw>=0.and.do_corners) then
      call grow_buffers(sendSW,recvSW,szSW+szCr)
      sendSW(szSW+1:szSW+szCr) = reshape(A(1:hl,1:hl,:),(/szCr/))
      szSW = szSW+szCr
    endif

    if (p_se>=0.and.do_corners) then
      call grow_buffers(sendSE,recvSE,szSE+szCr)
      sendSE(szSE+1:szSE+szCr) = reshape(A(nxl+1-hl:nxl,1:hl,:),(/szCr/))
      szSE = szSE+szCr
    endif

    if (p_ne>=0.and.do_corners) then
      call grow_buffers(sendNE,recvNE,szNE+szCr)
      sendNE(szNE+1:szNE+szCr) = reshape(A(nxl+1-hl:nxl,nyl+1-hl:nyl,:),(/szCr/))
      szNE = szNE+szCr
    endif

    if (p_nw>=0.and.do_corners) then
      call grow_buffers(sendNW,recvNW,szNW+szCr)
      sendNW(szNW+1:szNW+szCr) = reshape(A(1:hl,nyl+1-hl:nyl,:),(/szCr/))
      szNW = szNW+szCr
    endif
    call reg_toc(rg_xpack)

  end subroutine pack_buffers !]
!--------------------------------------------------------
  subroutine unpack_buffers(A,nxl,nyl,nzl) ![
    use timers, only: reg_tic, reg_toc, rg_xpack   ! unpacking timed
    implicit none

    !input/output
    integer(kind=4),intent(in) :: nxl,nyl,nzl
    real(kind=8),intent(inout),dimension(1-bl:nxl+bl,1-bl:nyl+bl,nzl) :: A

    !local
    integer(kind=4),dimension(3) :: shEW,shNS,shCr
    integer(kind=4) :: il0,il1,jl0,jl1

    call reg_tic(rg_xpack)
    il0=1; il1=nxl; jl0=1; jl1=nyl

    if (inode==0)        il0=0
    if (inode==NP_XI-1)  il1=nxl+1
    if (jnode==0)        jl0=0
    if (jnode==NP_ETA-1) jl1=nyl+1

    shEW = shape(A(1:hl,jl0:jl1,:))
    shNS = shape(A(il0:il1,1:hl,:))
    shCr = shape(A(1:hl,1:hl,:))
    szEW = hl*(jl1+1-jl0)*nzl
    szNS = hl*(il1+1-il0)*nzl
    szCr = hl*hl*nzl

! Unpack data from exchanged buffers into array
!----------------------------------------------
    if (p_w>=0) then
      A(1-hl:0,jl0:jl1,:) = reshape(recvW(szW+1:szW+szEW),shEW)
      szW = szW+szEW
!#ifndef PARALLEL_IO
!      elseif (inode>0) then
!        A(1-hl:0,jl0:jl1,:) = A(1:hl,jl0:jl1,:)
!#endif
    endif
    if (p_e>=0) then
      A(nxl+1:nxl+hl,jl0:jl1,:) = reshape(recvE(szE+1:szE+szEW),shEW)
      szE = szE+szEW
!#ifndef PARALLEL_IO
!      elseif (inode<npx-1) then
!        A(nxl+1:nxl+hl,jl0:jl1,:) =  A(nxl+1-hl:nxl,jl0:jl1,:)
!#endif
    endif

    if (p_s>=0) then
      A(il0:il1,1-hl:0,:) = reshape(recvS(szS+1:szS+szNS),shNS)
      szS = szS+szNS
!#ifndef PARALLEL_IO
!      elseif (jnode>0) then
!        A(il0:il1,1-hl:0,:) = A(il0:il1,1:hl,:)
!#endif
    endif

    if (p_n>=0) then
      A(il0:il1,nyl+1:nyl+hl,:) = reshape(recvN(szN+1:szN+szNS),shNS)
      szN = szN+szNS
!#ifndef PARALLEL_IO
!      elseif (jnode<npy-1) then
!        A(il0:il1,nyl+1:nyl+hl,:) = A(il0:il1,nyl+1-hl:nyl,:)
!#endif
    endif

    if (p_sw>=0.and.do_corners) then
      A(1-hl:0,1-hl:0,:) = reshape(recvSW(szSW+1:szSW+szCr),shCr)
      szSW = szSW+szCr
!#ifndef PARALLEL_IO
!      elseif (inode>0.and.jnode>0) then
!        A(1-hl:0,1-hl:0,:) = A(1:hl,1:hl,:)
!#endif
    endif

    if (p_se>=0.and.do_corners) then
      A(nxl+1:nxl+hl,1-hl:0,:) = reshape(recvSE(szSE+1:szSE+szCr),shCr)
      szSE = szSE+szCr
!#ifndef PARALLEL_IO
!      elseif (inode<npx-1.and.jnode>0) then
!        A(nxl+1:nxl+hl,1-hl:0,:) = A(nxl+1-hl:nxl,1:hl,:)
!#endif
    endif

    if (p_nw>=0.and.do_corners) then
      A(1-hl:0,nyl+1:nyl+hl,:) = reshape(recvNW(szNW+1:szNW+szCr),shCr)
      szNW = szNW+szCr
!#ifndef PARALLEL_IO
!      elseif (inode>0.and.jnode<npy-1) then
!        A(1-hl:0,nyl+1:nyl+hl,:) = A(1:hl,nyl+1-hl:nyl,:)
!#endif
    endif

    if (p_ne>=0.and.do_corners) then
      A(nxl+1:nxl+hl,nyl+1:nyl+hl,:) = reshape(recvNE(szNE+1:szNE+szCr),shCr)
      szNE = szNE+szCr
!#ifndef PARALLEL_IO
!      elseif (inode<npx-1.and.jnode<npy-1) then
!        A(nxl+1:nxl+hl,nyl+1:nyl+hl,:) = A(nxl+1-hl:nxl,nyl+1-hl:nyl,:)
!#endif
    endif
    call reg_toc(rg_xpack)

  end subroutine unpack_buffers !]
!--------------------------------------------------------
  subroutine mpi_buffer_exchange ![
    use timers, only: reg_tic, reg_toc, rg_exchange, rg_xwait   ! the wait timed apart
    implicit none

    ! local
    integer(kind=4) nreq, req(16), statuses(MPI_STATUS_SIZE,16)
    integer(kind=4) ierr

    call reg_tic(rg_exchange)

! Post a receive and a send for every neighbour that exists, keeping the
! active request handles packed in req(1:nreq), then wait for all of
! them. Corner messages are skipped when the caller passed
! do_corn=.false.; every rank makes the same exchange call, so both
! sides of a corner agree on whether it is sent.
!
    ! tags for receive      for send        ! each sub-domain can receive up to 8 exchanges.
    !         3  5  1        4  6  2        ! the 'tag' value indicates which side/corner
    !         8     7        7     8        ! the message came from.
    !         2  6  4        1  5  3
    nreq=0

! Prepare to receive:
    if (p_w>=0) then
      nreq=nreq+1
      call MPI_Irecv (recvW, szW, MPI_DOUBLE_PRECISION,&
      &p_W, 8, ocean_grid_comm, req(nreq), ierr)
    endif
    if (p_e>=0) then
      nreq=nreq+1
      call MPI_Irecv (recvE, szE, MPI_DOUBLE_PRECISION,&
      &p_E, 7, ocean_grid_comm, req(nreq), ierr)
    endif
    if (p_s>=0) then
      nreq=nreq+1
      call MPI_Irecv (recvS, szS, MPI_DOUBLE_PRECISION,&
      &p_S, 6, ocean_grid_comm, req(nreq), ierr)
    endif
    if (p_n>=0) then
      nreq=nreq+1
      call MPI_Irecv (recvN, szN, MPI_DOUBLE_PRECISION,&
      &p_N, 5, ocean_grid_comm, req(nreq), ierr)
    endif
    if (do_corners) then
      if (p_sw>=0) then
        nreq=nreq+1
        call MPI_Irecv (recvSW, szSW, MPI_DOUBLE_PRECISION,&
        &p_SW, 2, ocean_grid_comm, req(nreq), ierr)
      endif
      if (p_ne>=0) then
        nreq=nreq+1
        call MPI_Irecv (recvNE, szNE, MPI_DOUBLE_PRECISION,&
        &p_NE, 1, ocean_grid_comm, req(nreq), ierr)
      endif
      if (p_se>=0) then
        nreq=nreq+1
        call MPI_Irecv (recvSE, szSE, MPI_DOUBLE_PRECISION,&
        &p_SE, 4, ocean_grid_comm, req(nreq), ierr)
      endif
      if (p_nw>=0) then
        nreq=nreq+1
        call MPI_Irecv (recvNW, szNW, MPI_DOUBLE_PRECISION,&
        &p_NW, 3, ocean_grid_comm, req(nreq), ierr)
      endif
    endif

! Send everything
!----------------------------------------------
    if (p_w>=0) then
      nreq=nreq+1
      call MPI_Isend (sendW, szW, MPI_DOUBLE_PRECISION,&
      &p_W,7,ocean_grid_comm, req(nreq), ierr)
    endif
    if (p_e>=0) then
      nreq=nreq+1
      call MPI_Isend (sendE, szE, MPI_DOUBLE_PRECISION,&
      &p_E,8,ocean_grid_comm, req(nreq), ierr)
    endif
    if (p_s>=0) then
      nreq=nreq+1
      call MPI_Isend (sendS, szS, MPI_DOUBLE_PRECISION,&
      &p_S, 5, ocean_grid_comm, req(nreq), ierr)
    endif
    if (p_n>=0) then
      nreq=nreq+1
      call MPI_Isend (sendN, szN, MPI_DOUBLE_PRECISION,&
      &p_N, 6, ocean_grid_comm, req(nreq), ierr)
    endif
    if (do_corners) then
      if (p_sw>=0) then
        nreq=nreq+1
        call MPI_Isend (sendSW, szSW, MPI_DOUBLE_PRECISION,&
        &p_SW, 1, ocean_grid_comm, req(nreq), ierr)
      endif
      if (p_ne>=0) then
        nreq=nreq+1
        call MPI_Isend (sendNE, szNE, MPI_DOUBLE_PRECISION,&
        &p_NE, 2, ocean_grid_comm, req(nreq), ierr)
      endif
      if (p_se>=0) then
        nreq=nreq+1
        call MPI_Isend (sendSE, szSE, MPI_DOUBLE_PRECISION,&
        &p_SE, 3, ocean_grid_comm, req(nreq), ierr)
      endif
      if (p_nw>=0) then
        nreq=nreq+1
        call MPI_Isend (sendNW, szNW, MPI_DOUBLE_PRECISION,&
        &p_NW, 4, ocean_grid_comm, req(nreq), ierr)
      endif
    endif

! Wait until every message has been sent and received
!----------------------------------------------
    call reg_tic(rg_xwait)
    if (nreq > 0) call MPI_Waitall (nreq, req, statuses, ierr)
    call reg_toc(rg_xwait)
    call reg_toc(rg_exchange)

  end subroutine mpi_buffer_exchange !]
! ----------------------------------------------------------------------

end module roms_mpi
