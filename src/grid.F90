module grid

#include "set_global_definitions.h"

  ! possible choices for an .opt file
  ! ana_grid
  ! curvgrid
  ! spherical
  ! non-traditional (horizontal coriolis components

  use param, only: max_name_size
  use param, only:&
  &mynode, isw_corn, jsw_corn, lm, mm,&
  &ocean_grid_comm,&
  &ieast, iwest, jnorth, jsouth, nsub_e, nsub_x, isalt, itemp
  use netcdf, only:&
  &nf90_noerr, nf90_nowrite, nf90_write,&
  &nf90_open, nf90_strerror, nf90_inq_varid, nf90_get_var,&
  &nf90_close
  use nc_read_write, only: ncread
  use dimensions, only:&
  &i0, i1, j0, j1, gnx, gny, nx, ny, nz, ds_xr, ds_yr, grdname,&
  &x0,x1,y0,y1, analytical_grid, spherical, curvgrid
  use numerics_settings_mod, only: uv_adv
  use roms_read_write, only:&
  &dn_xr, dn_yr, dn_tm, particle_opt, nrrec, create_file, store_string_att
  use scalars, only: init
  use roms_mpi, only: exchange_xxx
  use pio_roms, only: use_pio, pio_gtype
#ifdef PARALLEL_IO
  use pio_roms, only: pio_FileDesc, pio_IoSystem, pio_type, pio_open_or_abort, pio_direct_close
  use pio, only : PIO_closefile, PIO_write
  use mpi_f08, only: MPI_Bcast, MPI_Barrier, MPI_CHARACTER
#endif
  use netcdf, only: nf90_redef, nf90_enddef
  use instant_output, only: wrt_instant
  use open_boundary_mod, only: obc_west, obc_east, obc_south, obc_north
  implicit none
!
! h         Model bottom topography (depth [m] at RHO-points.)
! f, fomn   Coriolis parameter [1/s] and compound term f/[pm*pn]
!                                                   at RHO points.
! angler      Angle [radians] between XI-axis and the direction
!                                       to the EAST at RHO-points.
! latr, lonr  Latitude (degrees north) and Longitude (degrees east)
!                                                  at RHO-points.
! xr, xp      XI-coordinates [m] at RHO- and PSI-points.
! yr, yp      ETA-coordinates [m] at RHO- and PSI-points.
!
! pm, pm  Coordinate transformation metric "m" and "n" associated
!         with the differential distances in XI- and ETA-directions.
!
! dm_u, dm_r  Grid spacing [meters] in the XI-direction
! dm_v, dm_p       at U-, RHO-,  V- and vorticity points.
! dn_u, dn_r  Grid spacing [meters] in the ETA-direction
! dn_v, dn_p      at U-, RHO-,  V- and vorticity points.
!
! dmde     ETA-derivative of inverse metric factor "m" d(1/M)/d(ETA)
! dndx     XI-derivative  of inverse metric factor "n" d(1/N)/d(XI)
!          (curv_uv_metric only)
!
! latr, lonr exist with spherical (GRID_SETTINGS), xr, yr, xp, yp without
! it, and angler with curvgrid.
!
! pmon_u   Compound term, pm/pn at U-points.
! pnom_v   Compound term, pn/pm at V-points.
!
! umask, rmask  Land-sea masking arrays at RHO-,U-,V- and PSI-points
! pmask, vmask      (rmask,umask,vmask) = (0=Land, 1=Sea);
!                    pmask = (0=Land, 1=Sea, 1-gamma2 =boundary).
!
  real(kind=8),allocatable,dimension(:,:) :: h
  real(kind=8),allocatable,dimension(:,:) :: hinv
  real(kind=8),allocatable,dimension(:,:) :: f
  real(kind=8),allocatable,dimension(:,:) :: fomn

  real(kind=8),allocatable,dimension(:,:) :: angler

  real(kind=8),allocatable,dimension(:,:) :: latr
  real(kind=8),allocatable,dimension(:,:) :: lonr
  real(kind=8),allocatable,dimension(:,:) :: xp
  real(kind=8),allocatable,dimension(:,:) :: xr
  real(kind=8),allocatable,dimension(:,:) :: yp
  real(kind=8),allocatable,dimension(:,:) :: yr

  real(kind=8),allocatable,dimension(:,:) :: pm
  real(kind=8),allocatable,dimension(:,:) :: pn
  real(kind=8),allocatable,dimension(:,:) :: dm_r
  real(kind=8),allocatable,dimension(:,:) :: dn_r
  real(kind=8),allocatable,dimension(:,:) :: pn_u
  real(kind=8),allocatable,dimension(:,:) :: dm_u
  real(kind=8),allocatable,dimension(:,:) :: dn_u
  real(kind=8),allocatable,dimension(:,:) :: dm_v
  real(kind=8),allocatable,dimension(:,:) :: pm_v
  real(kind=8),allocatable,dimension(:,:) :: dn_v
  real(kind=8),allocatable,dimension(:,:) :: dm_p
  real(kind=8),allocatable,dimension(:,:) :: dn_p

  real(kind=8),allocatable,dimension(:,:) :: iA_u
  real(kind=8),allocatable,dimension(:,:) :: iA_v

  real(kind=8),allocatable,dimension(:,:) :: dmde
  real(kind=8),allocatable,dimension(:,:) :: dndx
  ! The curvilinear metric terms of momentum advection: curvgrid (GRID_SETTINGS) and
  ! uv_adv (NUMERICS_SETTINGS); set by init_arrays_grid.
  logical, public :: curv_uv_metric = .false.
  ! Marks the coordinates that an analytical grid's ana_grid.h has not set (get_grid).
  real(kind=8), parameter :: ana_unset = -9.87654321D+300
  real(kind=8),allocatable,dimension(:,:) :: pmon_u
  real(kind=8),allocatable,dimension(:,:) :: pnom_v
  real(kind=8),allocatable,dimension(:,:) :: grdscl

  real(kind=8),allocatable,dimension(:,:) :: rmask
  real(kind=8),allocatable,dimension(:,:) :: pmask
  real(kind=8),allocatable,dimension(:,:) :: umask
  real(kind=8),allocatable,dimension(:,:) :: vmask
  real(kind=8),allocatable,dimension(:,:) :: riv_umask
  real(kind=8),allocatable,dimension(:,:) :: riv_vmask

  real(kind=8) :: xl,el

  character(len=max_name_size),public  :: ana_grdname

  public :: get_grid

contains

!----------------------------------------------------------------------
  subroutine init_arrays_grid  ![
    implicit none

    ! WARNING: "rmask" MUST BE initialized to all-one (=1) state in order to
    ! read grid variables (coordinates, metric, topography), which should
    ! not be masked.

    allocate( rmask(GLOBAL_2D_ARRAY) ) ; rmask=1._8
    allocate( pmask(GLOBAL_2D_ARRAY) ) ; pmask=init
    allocate( umask(GLOBAL_2D_ARRAY) ) ; umask=init
    allocate( vmask(GLOBAL_2D_ARRAY) ) ; vmask=init
    allocate( riv_umask(GLOBAL_2D_ARRAY) ); riv_umask = init
    allocate( riv_vmask(GLOBAL_2D_ARRAY) ); riv_vmask = init

    allocate( h(GLOBAL_2D_ARRAY) )    ; h=init           ! potential first touch issue.
    allocate( hinv(GLOBAL_2D_ARRAY) ) ; hinv=init        ! before only rmask was set in init_arrays...
    allocate( f(GLOBAL_2D_ARRAY) )    ; f=init
    allocate( fomn(GLOBAL_2D_ARRAY) ) ; fomn=init

    curv_uv_metric = curvgrid .and. uv_adv

    ! angler is read only with curvgrid; without it the grid is not rotated (0), which
    ! extract_data's parent angle interpolation also uses
    allocate( angler(GLOBAL_2D_ARRAY) )
    if (curvgrid) then
      angler=init
    else
      angler=0._8
    endif

    ! An analytical grid gets both sets until get_grid has checked that ana_grid.h set
    ! the one for spherical (check_ana_grid_coords), which then frees the other.
    if (spherical .or. analytical_grid) then
      allocate( latr(GLOBAL_2D_ARRAY) ) ; latr=init
      allocate( lonr(GLOBAL_2D_ARRAY) ) ; lonr=init
    endif
    if (.not. spherical .or. analytical_grid) then
      allocate( xp(GLOBAL_2D_ARRAY) ) ; xp=init
      allocate( xr(GLOBAL_2D_ARRAY) ) ; xr=init
      allocate( yp(GLOBAL_2D_ARRAY) ) ; yp=init
      allocate( yr(GLOBAL_2D_ARRAY) ) ; yr=init
    endif

    allocate( pm(GLOBAL_2D_ARRAY) )   ; pm=init
    allocate( pn(GLOBAL_2D_ARRAY) )   ; pn=init
    allocate( dm_r(GLOBAL_2D_ARRAY) ) ; dm_r=init
    allocate( dn_r(GLOBAL_2D_ARRAY) ) ; dn_r=init
    allocate( pn_u(GLOBAL_2D_ARRAY) ) ; pn_u=init
    allocate( dm_u(GLOBAL_2D_ARRAY) ) ; dm_u=init
    allocate( dn_u(GLOBAL_2D_ARRAY) ) ; dn_u=init
    allocate( dm_v(GLOBAL_2D_ARRAY) ) ; dm_v=init
    allocate( pm_v(GLOBAL_2D_ARRAY) ) ; pm_v=init
    allocate( dn_v(GLOBAL_2D_ARRAY) ) ; dn_v=init
    allocate( dm_p(GLOBAL_2D_ARRAY) ) ; dm_p=init
    allocate( dn_p(GLOBAL_2D_ARRAY) ) ; dn_p=init

    allocate( iA_u(GLOBAL_2D_ARRAY) ) ; iA_u=init
    allocate( iA_v(GLOBAL_2D_ARRAY) ) ; iA_v=init

    if (curv_uv_metric) then
      allocate( dmde(GLOBAL_2D_ARRAY) ) ; dmde=init
      allocate( dndx(GLOBAL_2D_ARRAY) ) ; dndx=init
    endif
    allocate( pmon_u(GLOBAL_2D_ARRAY) ) ; pmon_u=init
    allocate( pnom_v(GLOBAL_2D_ARRAY) ) ; pnom_v=init
    allocate( grdscl(GLOBAL_2D_ARRAY) ) ; grdscl=init

  end subroutine init_arrays_grid  !]
!----------------------------------------------------------------------
  subroutine ana_grid ![
!     Provide analytical definition of coordinates, grid scale, coriolis, and depth
    ! for a case's ana_grid.h that places pipes (pipes_ana_grid.h) or rivers
    ! (rivers_ana_grid.h)
    use pipe_frc, only: pipe_fraction, pipe_idx, pipe_source
    use param, only: llm, mmm
    implicit none

#include "ana_grid.h"

  end subroutine ana_grid !]
! ----------------------------------------------------------------------
  subroutine wrt_ana_grid ![
    ! write analytical grid to file
    implicit none

    integer(kind=4) :: ncid,ierr

#ifdef PARALLEL_IO
    ! One joined file: rank 0 creates it, defines the variables and writes the
    ! scalars; then every rank writes its part of the 2D fields through PIO.
    ncid = -1
    if (mynode == 0) then
      call create_file('_grd',ana_grdname,.true.,.true.)   ! no date label, no node number
      ierr=nf90_open(ana_grdname,nf90_write,ncid)
      ierr=nf90_redef(ncid)       ! a classic-format file: define mode for def_grid
      call def_grid(ncid)
      ierr=nf90_enddef(ncid)
      call wrt_grid_scalars(ncid)
      ierr=nf90_close(ncid)
    endif
    call MPI_Bcast(ana_grdname,max_name_size,MPI_CHARACTER,0,ocean_grid_comm,ierr)
    call MPI_Barrier(ocean_grid_comm, ierr)
    call pio_open_or_abort(trim(ana_grdname), 'grid/wrt_ana_grid', PIO_write)
    call wrt_grid_fields(ncid)
    call PIO_closefile(pio_FileDesc)
#else
    call create_file('_grd',ana_grdname,.true.) ! last argument is to skip date label

    ierr=nf90_open(ana_grdname,nf90_write,ncid)
    ierr=nf90_redef(ncid)         ! a classic-format file: define mode for def_grid
    call def_grid(ncid)
    ierr=nf90_enddef(ncid)
    call wrt_grid(ncid)
    ierr=nf90_close(ncid)
#endif

  end subroutine wrt_ana_grid  !]
!----------------------------------------------------------------------
  subroutine def_grid(ncid)  ![

! Define grid variables in output NetCDF file, which may be
! restart, history, averages, etc...
!
! Arguments: ncid    NetCDF unit-ID of NetCDF file, which must be
!                            already opened and in definition mode;

    use nc_read_write, only: nccreate
    use netcdf, only:&
    &nf90_char, nf90_double, nf90_def_var,&
    &nf90_put_att
    implicit none

    ! inport/export
    integer(kind=4), intent(in) :: ncid

    ! local
    integer(kind=4) :: varid,ierr

! Grid type switch: Spherical or Cartesian.
    ierr=nf90_def_var(ncid, 'spherical', nf90_char,varid=varid)
    ierr=nf90_put_att(ncid, varid, 'long_name',&
    &'grid type logical switch')     ! need to be new line <72 else big space in .nc
    ierr=nf90_put_att(ncid, varid, 'option_T', 'spherical')
    ierr=nf90_put_att(ncid, varid, 'option_F', 'cartesian')

! Physical dimensions of model domain, xl,el (Cartesian grid only).
    if (.not. spherical) then
      ierr=nf90_def_var(ncid, 'xl', nf90_double, varid=varid)
      ierr=nf90_put_att(ncid, varid, 'long_name',&
      &'domain length in the XI-direction')
      ierr=nf90_put_att(ncid, varid, 'units', 'meter')

      ierr=nf90_def_var(ncid, 'el', nf90_double, varid)
      ierr=nf90_put_att(ncid, varid, 'long_name',&
      &'domain length in the ETA-direction')
      ierr=nf90_put_att(ncid, varid, 'units', 'meter')
    endif

! Bathymetry.
    varid = nccreate(ncid,'h',(/dn_xr,dn_yr/),(/ds_xr,ds_yr/), nf90_double)
    ierr=nf90_put_att(ncid, varid, 'long_name',&
    &'bathymetry at RHO-points')
    ierr=nf90_put_att(ncid, varid, 'units', 'meter')
    ierr=nf90_put_att(ncid, varid, 'field', 'bath, scalar')

! Coriolis Parameter.
    varid = nccreate(ncid,'f',(/dn_xr,dn_yr/),(/ds_xr,ds_yr/), nf90_double)
    ierr=nf90_put_att(ncid, varid, 'long_name',&
    &'Coriolis parameter at RHO-points')
    ierr=nf90_put_att(ncid, varid, 'units', 'second-1')
    ierr=nf90_put_att(ncid, varid, 'field', 'coriolis, scalar')

! Curvilinear coordinate metric coefficients pm,pn.
    varid = nccreate(ncid,'pm',(/dn_xr,dn_yr/),(/ds_xr,ds_yr/), nf90_double)
    ierr=nf90_put_att(ncid, varid, 'long_name',&
    &'curvilinear coordinate metric in XI')
    ierr=nf90_put_att(ncid, varid, 'units', 'meter-1')
    ierr=nf90_put_att(ncid, varid, 'field', 'pm, scalar')
    varid = nccreate(ncid,'pn',(/dn_xr,dn_yr/),(/ds_xr,ds_yr/), nf90_double)
    ierr=nf90_put_att(ncid, varid, 'long_name',&
    &'curvilinear coordinate metric in ETA')
    ierr=nf90_put_att(ncid, varid, 'units', 'meter-1')
    ierr=nf90_put_att(ncid, varid, 'field', 'pn, scalar')

! Longitude-latitude or cartesian coordinates of RHO-points.
    if (spherical) then
      varid = nccreate(ncid,'lon_rho',(/dn_xr,dn_yr/),(/ds_xr,ds_yr/), nf90_double)
      ierr=nf90_put_att(ncid, varid, 'long_name',&
      &'longitude of RHO-points')
      ierr=nf90_put_att(ncid, varid, 'units', 'degree_east')
      ierr=nf90_put_att(ncid, varid, 'field', 'lon_rho, scalar')
      varid = nccreate(ncid,'lat_rho',(/dn_xr,dn_yr/),(/ds_xr,ds_yr/), nf90_double)
      ierr=nf90_put_att(ncid,varid,'long_name',&
      &'latitude of RHO-points')
      ierr=nf90_put_att(ncid, varid, 'units', 'degree_north')
      ierr=nf90_put_att(ncid, varid, 'field', 'lat_rho, scalar')
    else
      varid = nccreate(ncid,'x_rho',(/dn_xr,dn_yr/),(/ds_xr,ds_yr/), nf90_double)
      ierr=nf90_put_att(ncid, varid, 'long_name',&
      &'x-locations of RHO-points')
      ierr=nf90_put_att(ncid, varid, 'units', 'meter')
      ierr=nf90_put_att(ncid, varid, 'field', 'x_rho, scalar')
      varid = nccreate(ncid,'y_rho',(/dn_xr,dn_yr/),(/ds_xr,ds_yr/), nf90_double)
      ierr=nf90_put_att(ncid, varid, 'long_name',&
      &'y-locations of RHO-points')
      ierr=nf90_put_att(ncid, varid, 'units', 'meter')
      ierr=nf90_put_att(ncid, varid, 'field', 'y_rho, scalar')
    endif
    if (curvgrid) then
! Angle between XI-axis and EAST at RHO-points
      varid = nccreate(ncid,'angle',(/dn_xr,dn_yr/),(/ds_xr,ds_yr/), nf90_double)
      ierr=nf90_put_att(ncid, varid, 'long_name',&
      &'angle between XI-axis and EAST')
      ierr=nf90_put_att(ncid, varid, 'units', 'radians')
      ierr=nf90_put_att(ncid, varid, 'field', 'angle, scalar')
    endif
! Land-Sea mask at RHO-points.
    varid = nccreate(ncid,'mask_rho',(/dn_xr,dn_yr/),(/ds_xr,ds_yr/), nf90_double)
    ierr=nf90_put_att(ncid, varid, 'long_name',&
    &'mask on RHO-points')
    ierr=nf90_put_att(ncid, varid, 'option_0', 'land' )
    ierr=nf90_put_att(ncid, varid, 'option_1', 'water')

  end subroutine def_grid  !]
!----------------------------------------------------------------------
  subroutine wrt_grid(ncid)  ![
    ! Write grid variables in output NetCDF file, which may be restart,
    ! history, averages, etc. All variables are assumed to be previously
    ! defined by def_grid.
    !
    ! Arguments: ncid    netCDF unit-ID of NetCDF file, which must be
    !                            already opened and in definition mode
    implicit none
    integer(kind=4),intent(in) :: ncid

    call wrt_grid_scalars(ncid)
    call wrt_grid_fields(ncid)

  end subroutine wrt_grid  !]
!----------------------------------------------------------------------
  subroutine wrt_grid_scalars(ncid)  ![
    ! The scalar part of wrt_grid (grid type, domain lengths).

    use netcdf, only: nf90_put_var
    use error_handling_mod, only: error_log ! do not abort here, mynode==0

    implicit none
    ! input
    integer(kind=4),intent(in) :: ncid
    ! local
    integer(kind=4) :: varid, ierr, ncdf_write
    character(len=8) :: sr_name = "wrt_grid"


! Grid type switch: Spherical or Cartesian.

      ierr=nf90_inq_varid(ncid, 'spherical', varid)
      if (ierr == nf90_noerr) then
        if (spherical) then
          ierr=nf90_put_var(ncid, varid, 'T')
        else
          ierr=nf90_put_var(ncid, varid, 'F')
        endif
        if (ierr /= nf90_noerr) then
          call error_log%check_netcdf_status(&
          &netcdf_status=ierr,&
          &context=sr_name,&
          &info="failed to put variable `spherical`")
        endif
      else
        call error_log%check_netcdf_status(&
        &netcdf_status=ierr,&
        &context=sr_name,&
        &info="spherical var not found")
      endif

! Physical Dimensions of Model Domain, xl,el (Cartesian grid only).
      if (.not. spherical) then
        ierr=nf90_inq_varid(ncid, 'xl', varid)
        if (ierr == nf90_noerr) then
          ierr=nf90_put_var(ncid, varid, xl)
          if (ierr /= nf90_noerr) then
            call error_log%check_netcdf_status(&
            &netcdf_status=ierr,&
            &context=sr_name,&
            &info="failed to put variable `xl`")
          endif
        else
          call error_log%check_netcdf_status(&
          &netcdf_status=ierr,&
          &context=sr_name,&
          &info="`xl` var not found")
        endif
        ierr=nf90_inq_varid(ncid, 'el', varid)
        if (ierr == nf90_noerr) then
          ierr=nf90_put_var(ncid, varid, el)
          if (ierr /= nf90_noerr) then
            call error_log%check_netcdf_status(&
            &netcdf_status=ierr,&
            &context=sr_name,&
            &info="failed to put variable `el`")
          endif
        else
          call error_log%check_netcdf_status(&
          &netcdf_status=ierr,&
          &context=sr_name,&
          &info="`el` var not found")
        endif
      endif


  end subroutine wrt_grid_scalars  !]
!----------------------------------------------------------------------
  subroutine wrt_grid_fields(ncid)  ![
    ! The 2D part of wrt_grid. Under PARALLEL_IO every rank writes its part
    ! through PIO into pio_FileDesc, which the caller has opened (ncid unused).

    use nc_read_write, only: ncwrite

    implicit none
    ! input
    integer(kind=4),intent(in) :: ncid
#ifdef PARALLEL_IO
    ! local
    character(len=4) :: gtype_save

    gtype_save = pio_gtype
    pio_gtype = '2Drw'
#endif

    call put2d('h', h(i0:i1,j0:j1))                    ! Bathymetry.
    call put2d('f', f(i0:i1,j0:j1))                    ! Coriolis parameter.

    call put2d('pm', pm(i0:i1,j0:j1))                  ! pm=1._8/dx, pn=1._8/dy
    call put2d('pn', pn(i0:i1,j0:j1))

    if (spherical) then
      call put2d('lon_rho', lonr(i0:i1,j0:j1))         ! longitude-latitude
      call put2d('lat_rho', latr(i0:i1,j0:j1))         !
    else
      call put2d('x_rho', xr(i0:i1,j0:j1))             ! Cartesian coordinates
      call put2d('y_rho', yr(i0:i1,j0:j1))
    endif
    if (curvgrid) then
      call put2d('angle', angler(i0:i1,j0:j1))         ! angle between XI-axis and EAST at RHO-points
    endif
    call put2d('mask_rho', rmask(i0:i1,j0:j1))         ! masking fields at RHO-points.
    if (mynode == 0) then
      write(*,'(6x,A)')  'wrt_grid :: wrote grid data '
    endif
#ifdef PARALLEL_IO
    pio_gtype = gtype_save
#endif

  contains

    subroutine put2d(vname, a)
      character(len=*), intent(in) :: vname
      real(kind=8), dimension(:,:) :: a
#ifdef PARALLEL_IO
      call ncwrite(ncid, vname, a, PP=.true.)
#else
      call ncwrite(ncid, vname, a)
#endif
    end subroutine put2d

  end subroutine wrt_grid_fields  !]
!----------------------------------------------------------------------
  subroutine get_grid  ![
! read in grid data from NetCDF file or define analytical grid
    use error_handling_mod, only: error_log
    implicit none

    character(len=1) char1
    integer(kind=4) :: ierr, ncid, varid, lstr
    integer(kind=4),dimension(4) :: start
    character(len=8) :: sr_name = "get_grid"
    character(len=1024) :: error_info = ''

    if (analytical_grid) then
      ! Mark the coordinates, so that a grid whose coordinates do not match spherical
      ! (GRID_SETTINGS) stops here instead of running on zeros or unallocated arrays.
      lonr = ana_unset ; latr = ana_unset
      xr = ana_unset ; yr = ana_unset
      call ana_grid
      call check_ana_grid_coords
      ! ana_grid.h evaluates its formulas on the ghost points too. In a periodic
      ! direction those values are not the periodic images, and at MPI interfaces
      ! they can differ from the neighbour's interior values by rounding (or be
      ! left unset). Exchange the same fields, in the same combinations, as the
      ! file-based path below does. Spherical: f is not read there, it is computed
      ! from latr on the extended range in setup_Corls_tile.
      call exchange_xxx(h)
      call exchange_xxx(pm,pn)
      if (spherical) then
        call exchange_xxx(lonr,latr)
      else
        call exchange_xxx(xr,yr,f)
      endif
      if (curvgrid) call exchange_xxx(angler)
      call exchange_xxx(rmask)
      call wrt_ana_grid
      return
    end if

#ifndef PARALLEL_IO
    call precheck
#endif

    ierr=nf90_open(grdname, nf90_nowrite, ncid)
#ifdef PARALLEL_IO
    call error_log%check_netcdf_status(netcdf_status=ierr, context=sr_name,&
    &info="Cannot open input NetCDF file '"//trim(grdname)//"'.")
    call check_grid_type(ncid, sr_name)   ! precheck does it without PIO
#endif
! Read in grid arrays.
!===== == ==== =======

#ifdef PARALLEL_IO
    call pio_open_or_abort(grdname, sr_name, direct=.true.)   ! direct reads (pio_direct_read)
#endif

    start=1; start(3)=0      ! starting indices in netcdf file. Might not be needed here

    ! The i0,i1,j0,j1 indices are needed because the netcdf files do
    ! include 1 more row/column for subdomains at the physical boundary

    pio_gtype = '2Drr'
    call ncread(ncid,'h',h(x0:x1,y0:y1))!,fname=grdname)         ! Bathymetry
    call exchange_xxx(h)!,skip=use_pio)                         ! (2,.true.)

! Coordinate transformation metrics (m,n) associated with
! differential distances in XI- and ETA-directions.

    call ncread(ncid,'pm',pm(x0:x1,y0:y1))!,fname=grdname)
    call ncread(ncid,'pn',pn(x0:x1,y0:y1))!,fname=grdname)
    call exchange_xxx(pm,pn)!,skip=use_pio)

    if (spherical) then
      call ncread(ncid,'lon_rho',lonr(x0:x1,y0:y1))!,fname=grdname)  ! Coordinates (lon,lat [degrees]) or (x,y [meters])
      call ncread(ncid,'lat_rho',latr(x0:x1,y0:y1))!,fname=grdname)
      call exchange_xxx(lonr,latr)!,skip=use_pio)
    else
      ! check this with analytical filament example
      call ncread(ncid,'x_rho',xr(x0:x1,y0:y1))!,fname=grdname)
      call ncread(ncid,'y_rho',yr(x0:x1,y0:y1))!,fname=grdname)

      ! Only use if non-spherical grid, otherwise computed in setup_grid1
      call ncread(ncid,'f',f(x0:x1,y0:y1))!,fname=grdname)         ! Coriolis parameter.
      call exchange_xxx(xr,yr,f)!,skip=use_pio)

    endif
    if (curvgrid) then
      ! grid angle is used to compute non-traditional coriolis components
      ! and for in-place rotation for data extraction
      call ncread(ncid,'angle',angler(x0:x1,y0:y1))!,fname=grdname)  ! Angle (radians) between XI-axis and EAST at RHO-p
      call exchange_xxx(angler)!,skip=use_pio)
    endif
    call ncread(ncid,'mask_rho',rmask(x0:x1,y0:y1))!,fname=grdname)! Mask at RHO-points.
    call exchange_xxx(rmask)!,skip=use_pio)
    ierr=nf90_close(ncid)
    if (ierr==nf90_noerr) then
      if (mynode==0) then
        write(*,'(6x,4A,1x,A,I4)') 'get_grid :: read grid data ',&
        &'from file ''',  trim(grdname), '''.' MYID
      endif
    else
      write(error_info, *)&
      &'Cannot close file ''', trim(grdname), '''.',&
      &nf90_strerror(ierr) MYID
      call error_log%check_netcdf_status(&
      &netcdf_status=ierr,&
      &context=sr_name,&
      &info=error_info)

    endif
#ifdef PARALLEL_IO
    call pio_direct_close
    call PIO_closefile(pio_FileDesc)
#endif
    call error_log%abort_check()
    return                                     !--> NORMAL RETURN

  end subroutine get_grid  !]

!----------------------------------------------------------------------
  subroutine check_ana_grid_coords  ![
    ! After ana_grid: stop unless ana_grid.h set the coordinates that spherical
    ! (GRID_SETTINGS) uses, lonr, latr or xr, yr, on the interior of the tile. Then the
    ! points it left alone get init again, as before, and the other set is freed.
    use error_handling_mod, only: error_log
    implicit none
    character(len=30) :: sr_name = "get_grid/check_ana_grid_coords"
    logical :: missing

    if (spherical) then
      missing = any(lonr(1:nx,1:ny) == ana_unset) .or. any(latr(1:nx,1:ny) == ana_unset)
      if (missing) call error_log%raise_from_rank(context=sr_name,&
      &info="ana_grid.h did not set lon_rho/lat_rho (lonr, latr); set spherical = .false. in"&
      &//" GRID_SETTINGS for a Cartesian analytical grid (xr, yr and f)")
    else
      missing = any(xr(1:nx,1:ny) == ana_unset) .or. any(yr(1:nx,1:ny) == ana_unset)
      if (missing) call error_log%raise_from_rank(context=sr_name,&
      &info="ana_grid.h did not set x_rho/y_rho (xr, yr); set spherical = .true. in"&
      &//" GRID_SETTINGS for a spherical analytical grid (lonr, latr)")
    endif
    call error_log%abort_check()

    if (spherical) then
      where (lonr == ana_unset) lonr = init
      where (latr == ana_unset) latr = init
      deallocate(xr, yr, xp, yp)
    else
      where (xr == ana_unset) xr = init
      where (yr == ana_unset) yr = init
      deallocate(lonr, latr)
    endif
  end subroutine check_ana_grid_coords  !]

!----------------------------------------------------------------------
  subroutine check_grid_type(ncid, sr_name)  ![
    ! The grid file's variable spherical ('T' or 'F') must agree with GRID_SETTINGS
    ! spherical, either way; a Cartesian file also gives the domain size xl, el. Called
    ! from precheck on each rank's own file, and in a PIO build from get_grid on the
    ! joined file (precheck's dimension checks are for per-rank files).
    use error_handling_mod, only: error_log
    implicit none
    integer(kind=4), intent(in) :: ncid
    character(len=*), intent(in) :: sr_name
    character(len=1) char1
    integer(kind=4) :: ierr, varid
    character(len=1024) :: error_info = ''

! Logical switch for spherical grid configuration:

    ierr=nf90_inq_varid (ncid, 'spherical', varid)
    if (ierr == nf90_noerr) then
      ierr=nf90_get_var(ncid, varid, char1)
      if (ierr /= nf90_noerr) then
        write(error_info, *)&
        &"Cannot read variable ",&
        &"'spherical'",&
        &" from netCDF file ",&
        &trim(grdname),&
        &"."
        call error_log%check_netcdf_status(&
        &netcdf_status=ierr,&
        &context=sr_name,&
        &info=error_info)
      end if

    else
      write(error_info, *)&
      &'Cannot find variable ''',&
      &'spherical',&
      &''' within netCDF file ''',&
      &trim(grdname),&
      &'''.'
      call error_log%check_netcdf_status(&
      &netcdf_status=ierr,&
      &context=sr_name,&
      &info=error_info)
    endif !ierr / inq_varid

    if (char1=='t' .or. char1=='T') then
      if (spherical) then
        mpi_master_only write(*,'(/1x,A/)') 'Spherical grid detected.'
      else
        write(error_info, '(3A)')&
        &'The grid file ', trim(grdname), ' is spherical (spherical = ''T''), but'&
        &//' GRID_SETTINGS spherical = .false.: set spherical = .true.'
        call error_log%raise_global(&
        &context=sr_name,&
        &info=error_info)
      endif
    else if (spherical) then  ! char1 = t/T
      write(error_info, '(3A)')&
      &'The grid file ', trim(grdname), ' is Cartesian (spherical = ''F''), but'&
      &//' GRID_SETTINGS spherical = .true. (the default): set spherical = .false.'
      call error_log%raise_global(&
      &context=sr_name,&
      &info=error_info)
    else ! char1 = t/T

! Physical dimensions of the basin in XI- and ETA-directions:
      ierr=nf90_inq_varid (ncid, 'xl', varid)
      if (ierr == nf90_noerr) then
        ierr=nf90_get_var(ncid, varid, xl)
        if (ierr /= nf90_noerr) then
          write(error_info, *)&
          &"Cannot read variable ",&
          &"xl",&
          &" from netCDF file ",&
          &trim(grdname),&
          &"."
          call error_log%check_netcdf_status(&
          &netcdf_status=ierr,&
          &context=sr_name,&
          &info=error_info)
        endif
      else
        write(error_info, *)&
        &"Cannot find variable ",&
        &"'xl'",&
        &" within netCDF file ",&
        &trim(grdname),&
        &"."
        call error_log%check_netcdf_status(&
        &netcdf_status=ierr,&
        &context=sr_name,&
        &info=error_info)
      endif


      ierr=nf90_inq_varid (ncid, 'el', varid)
      if (ierr == nf90_noerr) then
        ierr=nf90_get_var(ncid, varid, el)
        if (ierr /= nf90_noerr) then
          write(error_info, *)&
          &"Cannot read variable ",&
          &"'el'",&
          &" from netCDF file ",&
          &trim(grdname),&
          &"."
          call error_log%check_netcdf_status(&
          &netcdf_status=ierr,&
          &context=sr_name,&
          &info=error_info)
        endif
      else
        write(error_info, *)&
        &"Cannot find variable ",&
        &"'el'",&
        &" within netCDF file ",&
        &trim(grdname),&
        &"."
        call error_log%check_netcdf_status(&
        &netcdf_status=ierr,&
        &context=sr_name,&
        &info=error_info)
      endif
    endif                     !char1 = t/T
    call error_log%abort_check()
  end subroutine check_grid_type  !]
!----------------------------------------------------------------------
  subroutine precheck  ![
    use error_handling_mod, only: error_log
    use checkdims_mod, only: checkdims
    implicit none

    integer(kind=4) :: ierr, ncid, varid, lstr
    integer(kind=4),dimension(4) :: start
    character(len=17) :: sr_name = "get_grid/precheck"
    character(len=1024) :: error_info = ''


! Open grid netCDF file for reading. Check that dimensions in the file
! are consistent with the model, then read all necessary variables.

    ierr=nf90_open(grdname, nf90_nowrite, ncid)
    if (ierr == nf90_noerr) then
      ierr=checkdims (ncid, grdname, varid)
      if (ierr .ne. nf90_noerr) then
        call error_log%check_netcdf_status(&
        &netcdf_status=ierr,&
        &context=sr_name,&
        &info="Cause of termination: netCDF input.")
      end if
    else
      write(error_info, *)  'Cannot ',&
      &'open input NetCDF file ''', trim(grdname), '''.'
      call error_log%check_netcdf_status(&
      &netcdf_status=ierr,&
      &context=sr_name,&
      &info=error_info)
    endif

    call check_grid_type(ncid, sr_name)
    call error_log%abort_check()

    ierr=nf90_close(ncid)

  end subroutine precheck  !]
!----------------------------------------------------------------------

end module grid
