module boundary

  ! boundary forcing module

#include "set_global_definitions.h"

!      use param, only: nt
!      use param, only:
!     &     lm, mm, n
!      use roms_read_write, only:
!     &     ncforce, bc_options, set_frc_data,
!     &     frctype, store_string_att
!      use dimensions, only: i0, i1, j0, j1, nz
!      use hidden_mpi_vars, only: inode
!      use error_handling_mod, only: error_log
  use param, only: nt
  use param, only:&
  &lm, mm, nz
  use roms_read_write, only:&
  &ncforce, bc_options, set_frc_data,&
  &frctype, store_string_att
  use dimensions, only: i0, i1, j0, j1, nz, npx, npy,&
  &inode, jnode
  use error_handling_mod, only: error_log
  use pio_roms, only: pio_gtype
  use nhmg_settings_mod, only: nhmg_on
#ifdef PARALLEL_IO
  use pio_roms, only: pio_file_is_open, pio_FileDesc
  use pio, only : PIO_closefile
#endif
  use open_boundary_mod, only: obc_west, obc_east, obc_south, obc_north, obc_m2_flather,&
  &  obc_m3_orlanski, obc_t_orlanski, use_m3_boundary_data, use_t_boundary_data,&
  &  use_m2_boundary_data
  implicit none

  ! Set module to private and make vars explicitly public

  real(kind=8),allocatable,dimension(:)     :: zeta_west
  real(kind=8),allocatable,dimension(:)     :: ubar_west, vbar_west
  real(kind=8),allocatable,dimension(:,:)   :: u_west, v_west, w_west
  real(kind=8),allocatable,dimension(:,:,:) :: t_west

  real(kind=8),allocatable,dimension(:)     :: zeta_east
  real(kind=8),allocatable,dimension(:)     :: ubar_east, vbar_east
  real(kind=8),allocatable,dimension(:,:)   :: u_east, v_east, w_east
  real(kind=8),allocatable,dimension(:,:,:) :: t_east

  real(kind=8),allocatable,dimension(:)     :: zeta_south
  real(kind=8),allocatable,dimension(:)     :: ubar_south, vbar_south
  real(kind=8),allocatable,dimension(:,:)   :: u_south, v_south, w_south
  real(kind=8),allocatable,dimension(:,:,:) :: t_south

  real(kind=8),allocatable,dimension(:)     :: zeta_north
  real(kind=8),allocatable,dimension(:)     :: ubar_north, vbar_north
  real(kind=8),allocatable,dimension(:,:)   :: u_north, v_north, w_north
  real(kind=8),allocatable,dimension(:,:,:) :: t_north

  public :: set_bry_all
  public :: tracer_bry_data_here

  type (ncforce) :: nc_z_w = ncforce( vname='zeta_west', tname='bry_time')
  type (ncforce) :: nc_ub_w = ncforce( vname='ubar_west', tname='bry_time')
  type (ncforce) :: nc_vb_w = ncforce( vname='vbar_west', tname='bry_time')
  type (ncforce) :: nc_u_w = ncforce( vname='u_west', tname='bry_time')
  type (ncforce) :: nc_v_w = ncforce( vname='v_west', tname='bry_time')
  type (ncforce), dimension(:), allocatable :: nc_t_w

  type (ncforce) :: nc_z_e = ncforce( vname='zeta_east', tname='bry_time')
  type (ncforce) :: nc_ub_e = ncforce( vname='ubar_east', tname='bry_time')
  type (ncforce) :: nc_vb_e = ncforce( vname='vbar_east', tname='bry_time')
  type (ncforce) :: nc_u_e = ncforce( vname='u_east', tname='bry_time')
  type (ncforce) :: nc_v_e = ncforce( vname='v_east', tname='bry_time')
  type (ncforce), dimension(:), allocatable :: nc_t_e

  type (ncforce) :: nc_z_s = ncforce( vname='zeta_south', tname='bry_time')
  type (ncforce) :: nc_ub_s = ncforce( vname='ubar_south', tname='bry_time')
  type (ncforce) :: nc_vb_s = ncforce( vname='vbar_south', tname='bry_time')
  type (ncforce) :: nc_u_s = ncforce( vname='u_south', tname='bry_time')
  type (ncforce) :: nc_v_s = ncforce( vname='v_south', tname='bry_time')
  type (ncforce), dimension(:), allocatable :: nc_t_s

  type (ncforce) :: nc_z_n = ncforce( vname='zeta_north', tname='bry_time')
  type (ncforce) :: nc_ub_n = ncforce( vname='ubar_north', tname='bry_time')
  type (ncforce) :: nc_vb_n = ncforce( vname='vbar_north', tname='bry_time')
  type (ncforce) :: nc_u_n = ncforce( vname='u_north', tname='bry_time')
  type (ncforce) :: nc_v_n = ncforce( vname='v_north', tname='bry_time')
  type (ncforce), dimension(:), allocatable :: nc_t_n

  ! NHMG only (nhmg = .true.)
  type (ncforce) :: nc_w_w = ncforce( vname='w_west', tname='bry_time')
  type (ncforce) :: nc_w_e = ncforce( vname='w_east', tname='bry_time')
  type (ncforce) :: nc_w_s = ncforce( vname='w_south', tname='bry_time')
  type (ncforce) :: nc_w_n = ncforce( vname='w_north', tname='bry_time')

contains

!----------------------------------------------------------------------
  subroutine init_arrays_boundary  ![
    use tracers, only: t_vname
    implicit none

    ! local
    integer(kind=4) :: itrc
    allocate(nc_t_w(nt))
    allocate(nc_t_e(nt))
    allocate(nc_t_s(nt))
    allocate(nc_t_n(nt))

    nc_t_w = ncforce( vname=' ', tname='bry_time')
    nc_t_e = ncforce( vname=' ', tname='bry_time')
    nc_t_s = ncforce( vname=' ', tname='bry_time')
    nc_t_n = ncforce( vname=' ', tname='bry_time')

    if (obc_west.or.obc_east.or.obc_north.or.obc_south) then
      bc_options = ''
    endif
    if (obc_west)  call store_string_att(bc_options,'OBC_WEST, ')
    if (obc_east)  call store_string_att(bc_options,'OBC_EAST, ')
    if (obc_north) call store_string_att(bc_options,'OBC_NORTH, ')
    if (obc_south) call store_string_att(bc_options,'OBC_SOUTH, ')
    bc_options = trim(adjustl(bc_options))
    if (obc_west.or.obc_east.or.obc_north.or.obc_south) then
      if (obc_m3_orlanski) call store_string_att(bc_options,'OBC_M3ORLANSKI, ')
      if (obc_t_orlanski)  call store_string_att(bc_options,'OBC_TORLANSKI, ')
    endif


    if (obc_west) then
      if (obc_m2_flather) then
        allocate( zeta_west(0:Mm+1) )
        allocate( nc_z_w%vdata(j0:j1,1,2) )
      endif
      if (use_m2_boundary_data) then
        allocate( ubar_west(0:Mm+1), vbar_west(0:Mm+1) )
        allocate( nc_ub_w%vdata(j0:j1,1,2) )
        allocate( nc_vb_w%vdata( 1:j1,1,2) )
      endif
      if (use_m3_boundary_data) then
        allocate( u_west(0:Mm+1,nz), v_west(0:Mm+1,nz) )
        allocate( nc_u_w%vdata(j0:j1,nz,2) )
        allocate( nc_v_w%vdata( 1:j1,nz,2) )
        if (nhmg_on) allocate( w_west(0:Mm+1,nz), nc_w_w%vdata(j0:j1,nz,2) )
      endif
      if (use_t_boundary_data) then
        allocate( t_west(0:Mm+1,nz,NT) ); t_west=0._8
        do itrc=1,nt
          nc_t_w(itrc)%vname = trim(t_vname(itrc)) // '_west'
          call set_tracer_bry_rule(nc_t_w(itrc), itrc)
          allocate( nc_t_w(itrc)%vdata(j0:j1,nz,2) )
          nc_t_w(itrc)%vdata=0._8
        enddo
      endif
    endif

    if (obc_east) then
      if (obc_m2_flather) then
        allocate( zeta_east(0:Mm+1) )
        allocate( nc_z_e%vdata(j0:j1,1,2) )
      endif
      if (use_m2_boundary_data) then
        allocate( ubar_east(0:Mm+1), vbar_east(0:Mm+1) )
        allocate( nc_ub_e%vdata(j0:j1,1,2) )
        allocate( nc_vb_e%vdata( 1:j1,1,2) )
      endif
      if (use_m3_boundary_data) then
        allocate( u_east(0:Mm+1,nz), v_east(0:Mm+1,nz) )
        allocate( nc_u_e%vdata(j0:j1,nz,2) )
        allocate( nc_v_e%vdata( 1:j1,nz,2) )
        if (nhmg_on) allocate( w_east(0:Mm+1,nz), nc_w_e%vdata(j0:j1,nz,2) )
      endif
      if (use_t_boundary_data) then
        allocate( t_east(0:Mm+1,nz,NT) ); t_east=0._8
        do itrc=1,nt
          nc_t_e(itrc)%vname = trim(t_vname(itrc)) // '_east'
          call set_tracer_bry_rule(nc_t_e(itrc), itrc)
          allocate( nc_t_e(itrc)%vdata(j0:j1,nz,2) )
          nc_t_e(itrc)%vdata=0._8
        enddo
      endif
    endif

    if (obc_south) then
      if (obc_m2_flather) then
        allocate( zeta_south(0:Lm+1) )
        allocate( nc_z_s%vdata(i0:i1,1,2) )
      endif
      if (use_m2_boundary_data) then
        allocate( ubar_south(0:Lm+1), vbar_south(0:Lm+1) )
        allocate( nc_ub_s%vdata( 1:i1,1,2) )
        allocate( nc_vb_s%vdata(i0:i1,1,2) )
      endif
      if (use_m3_boundary_data) then
        allocate( u_south(0:Lm+1,nz), v_south(0:Lm+1,nz) )
        allocate( nc_u_s%vdata( 1:i1,nz,2) )
        allocate( nc_v_s%vdata(i0:i1,nz,2) )
        if (nhmg_on) allocate( w_south(0:Lm+1,nz), nc_w_s%vdata(i0:i1,nz,2) )
      endif
      if (use_t_boundary_data) then
        allocate( t_south(0:Lm+1,nz,NT) ); t_south=0._8
        do itrc=1,nt
          nc_t_s(itrc)%vname = trim(t_vname(itrc)) // '_south'
          call set_tracer_bry_rule(nc_t_s(itrc), itrc)
          allocate( nc_t_s(itrc)%vdata(i0:i1,nz,2) )
          nc_t_s(itrc)%vdata=0._8
        enddo
      endif
    endif

    if (obc_north) then
      if (obc_m2_flather) then
        allocate( zeta_north(0:Lm+1) )
        allocate( nc_z_n%vdata(i0:i1,1,2) )
      endif
      if (use_m2_boundary_data) then
        allocate( ubar_north(0:Lm+1), vbar_north(0:Lm+1) )
        allocate( nc_ub_n%vdata( 1:i1,1,2) )
        allocate( nc_vb_n%vdata(i0:i1,1,2) )
      endif
      if (use_m3_boundary_data) then
        allocate( u_north(0:Lm+1,nz), v_north(0:Lm+1,nz) )
        allocate( nc_u_n%vdata( 1:i1,nz,2) )
        allocate( nc_v_n%vdata(i0:i1,nz,2) )
        if (nhmg_on) allocate( w_north(0:Lm+1,nz), nc_w_n%vdata(i0:i1,nz,2) )
      endif
      if (use_t_boundary_data) then
        allocate( t_north(0:Lm+1,nz,NT) ); t_north=0._8
        do itrc=1,nt
          nc_t_n(itrc)%vname = trim(t_vname(itrc)) // '_north'
          call set_tracer_bry_rule(nc_t_n(itrc), itrc)
          allocate( nc_t_n(itrc)%vdata(i0:i1,nz,2) )
          nc_t_n(itrc)%vdata=0._8
        enddo
      endif
    endif

  end subroutine init_arrays_boundary !]
!----------------------------------------------------------------------
  logical function tracer_bry_data_here(itrc)  ![
    ! Does this rank read boundary data for tracer itrc on an open side it holds: is the
    ! tracer in the boundary files (not nc%missing, found by the first set_bry_all call;
    ! only the ranks that read a side learn it, so only they are asked)? Rank-local.
    implicit none
    integer(kind=4), intent(in) :: itrc

    tracer_bry_data_here = .false.
    if (.not. use_t_boundary_data) return
    if (obc_west) then
      if (inode==0) tracer_bry_data_here = tracer_bry_data_here .or. .not. nc_t_w(itrc)%missing
    endif
    if (obc_east) then
      if (inode==npx-1) tracer_bry_data_here = tracer_bry_data_here .or. .not. nc_t_e(itrc)%missing
    endif
    if (obc_south) then
      if (jnode==0) tracer_bry_data_here = tracer_bry_data_here .or. .not. nc_t_s(itrc)%missing
    endif
    if (obc_north) then
      if (jnode==npy-1) tracer_bry_data_here = tracer_bry_data_here .or. .not. nc_t_n(itrc)%missing
    endif
  end function tracer_bry_data_here !]
!----------------------------------------------------------------------
  subroutine set_tracer_bry_rule(nc, itrc)  ![
    ! Whether tracer itrc may be absent from the boundary files (see
    ! tracer_required), and what to tell the user if a BGC tracer is: a zero
    ! BGC boundary would let a run go on with no nutrients or carbon flowing in.
    use tracers, only: ibgc0, tracer_required
    implicit none
    type(ncforce),   intent(inout) :: nc
    integer(kind=4), intent(in)    :: itrc

    nc%allow_missing = .not. tracer_required(itrc)
    if (itrc > ibgc0) then
      nc%missing_hint = "A BGC run needs every BGC tracer at each open "//&
      &"boundary: make the boundary forcing with BGC (roms-tools "//&
      &"BoundaryForcing type='bgc'), or, for a nested child, the parent's "//&
      &"nesting file with make_nesting_info(include_bgc=True)."
    endif

  end subroutine set_tracer_bry_rule !]
!----------------------------------------------------------------------
  subroutine set_bry_all  ![
!      use param, only: east_exchng, north_exchng, south_exchng
    implicit none

    integer(kind=4) :: itrc
    logical :: on_bry   ! this rank holds part of the boundary being set

#ifdef PARALLEL_IO
    pio_file_is_open = 0
#endif

! Under PARALLEL_IO the boundary reads are collective, so every rank
! calls set_frc_data for every open boundary; only the ranks on that
! boundary use the result, so the rest pass interp=.false. to skip the
! time interpolation.

    if (obc_west) then
#ifndef PARALLEL_IO
      if (inode==0) then
#endif
        on_bry = (inode==0)
        if (obc_m2_flather) then
          pio_gtype='w1rr'
          call set_frc_data( nc_z_w, zeta_west(j0:j1), obry=2, interp=on_bry )
  !       call exch_bry_EW_tile(1, ny, zeta_west, 1)      ! DevinD - exchange did not make a difference
        endif
        if (use_m2_boundary_data) then
          pio_gtype='w1ur'
          call set_frc_data( nc_ub_w, ubar_west(j0:j1), obry=1, interp=on_bry )
          pio_gtype='w1vr'
          call set_frc_data( nc_vb_w, vbar_west( 1:j1), obry=1, interp=on_bry )
        endif
        if (use_m3_boundary_data) then
          pio_gtype='w2ur'
          call set_frc_data( nc_u_w, var2d=u_west(j0:j1,:), obry=1, interp=on_bry )
          pio_gtype='w2vr'
          call set_frc_data( nc_v_w, var2d=v_west( 1:j1,:), obry=1, interp=on_bry )
  !       call set_frc_data( nc_w_w, var2d=w_west(j0:j1,:), obry=1 )
          if (nhmg_on) w_west = 0
        endif
        if (use_t_boundary_data) then
          pio_gtype='w2rr'
          do itrc=1,nt
            call set_frc_data( nc_t_w(itrc), var2d=t_west(j0:j1,:,itrc), obry=1, interp=on_bry )
          enddo
        endif
      endif
#ifndef PARALLEL_IO
    endif
#endif

    if (obc_east) then
#ifndef PARALLEL_IO
      if (inode==npx-1) then
#endif
        on_bry = (inode==npx-1)
        if (obc_m2_flather) then
          pio_gtype='e1rr'
          call set_frc_data( nc_z_e, zeta_east(j0:j1), obry=2, interp=on_bry )
        endif
        if (use_m2_boundary_data) then
          pio_gtype='e1ur'
          call set_frc_data( nc_ub_e, ubar_east(j0:j1), obry=1, interp=on_bry )
          pio_gtype='e1vr'
          call set_frc_data( nc_vb_e, vbar_east( 1:j1), obry=1, interp=on_bry )
        endif
        if (use_m3_boundary_data) then
          pio_gtype='e2ur'
          call set_frc_data( nc_u_e, var2d=u_east(j0:j1,:), obry=1, interp=on_bry )
          pio_gtype='e2vr'
          call set_frc_data( nc_v_e, var2d=v_east( 1:j1,:), obry=1, interp=on_bry )
  !       call set_frc_data( nc_w_e, var2d=w_east(j0:j1,:), obry=1 )
          if (nhmg_on) w_east = 0
        endif
        if (use_t_boundary_data) then
          pio_gtype='e2rr'
          do itrc=1,NT
            call set_frc_data( nc_t_e(itrc), var2d=t_east(j0:j1,:,itrc), obry=1, interp=on_bry )
          enddo
        endif
      endif
#ifndef PARALLEL_IO
    endif
#endif

    if (obc_south) then
#ifndef PARALLEL_IO
      if (jnode==0) then
#endif
        on_bry = (jnode==0)
        if (obc_m2_flather) then
          pio_gtype='s1rr'
          call set_frc_data( nc_z_s, zeta_south(i0:i1), obry=2, interp=on_bry )
        endif
        if (use_m2_boundary_data) then
          pio_gtype='s1ur'
          call set_frc_data( nc_ub_s, ubar_south( 1:i1), obry=1, interp=on_bry )
          pio_gtype='s1vr'
          call set_frc_data( nc_vb_s, vbar_south(i0:i1), obry=1, interp=on_bry )
        endif
        if (use_m3_boundary_data) then
          pio_gtype='s2ur'
          call set_frc_data( nc_u_s, var2d=u_south( 1:i1,:), obry=1, interp=on_bry )
          pio_gtype='s2vr'
          call set_frc_data( nc_v_s, var2d=v_south(i0:i1,:), obry=1, interp=on_bry )
  !       call set_frc_data( nc_w_s, var2d=w_south(i0:i1,:), obry=1 )
          if (nhmg_on) w_south = 0
        endif
        if (use_t_boundary_data) then
          pio_gtype='s2rr'
          do itrc=1,nt
            call set_frc_data( nc_t_s(itrc), var2d=t_south(i0:i1,:,itrc), obry=1, interp=on_bry )
          enddo
        endif
      endif
#ifndef PARALLEL_IO
    endif
#endif

    if (obc_north) then
#ifndef PARALLEL_IO
      if (jnode==npy-1) then
#endif
        on_bry = (jnode==npy-1)
        if (obc_m2_flather) then
          pio_gtype='n1rr'
          call set_frc_data( nc_z_n, zeta_north(i0:i1), obry=2, interp=on_bry )
        endif
        if (use_m2_boundary_data) then
          pio_gtype='n1ur'
          call set_frc_data( nc_ub_n, ubar_north( 1:i1), obry=1, interp=on_bry )
          pio_gtype='n1vr'
          call set_frc_data( nc_vb_n, vbar_north(i0:i1), obry=1, interp=on_bry )
        endif
        if (use_m3_boundary_data) then
          pio_gtype='n2ur'
          call set_frc_data( nc_u_n, var2d=u_north( 1:i1,:), obry=1, interp=on_bry )
          pio_gtype='n2vr'
          call set_frc_data( nc_v_n, var2d=v_north(i0:i1,:), obry=1, interp=on_bry )
  !       call set_frc_data( nc_w_n, var2d=w_north(i0:i1,:), obry=1 )
          if (nhmg_on) w_north = 0
        endif
        if (use_t_boundary_data) then
          pio_gtype='n2rr'
          do itrc=1,NT
            call set_frc_data( nc_t_n(itrc), var2d=t_north(i0:i1,:,itrc), obry=1, interp=on_bry )
          enddo
        endif
      endif
#ifndef PARALLEL_IO
    endif
#endif

#ifdef PARALLEL_IO
    if (pio_file_is_open == 1) then
      call PIO_closefile(pio_FileDesc)
    endif
    pio_file_is_open = 0
#endif

    call error_log%abort_check()
  end subroutine set_bry_all  !]

!----------------------------------------------------------------------

end module boundary
