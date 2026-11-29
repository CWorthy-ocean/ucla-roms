module dimensions

#include "set_global_definitions.h"
  ! ========================================
  ! Contains global and subdomain dimensions
  ! ========================================

  ! coded by Jeroen Molemaker
  use param, only: llm, mmm, nz, lm, mm, np_eta, np_xi, max_name_size
  use insert_node_mod, only: insert_node
#ifdef PARALLEL_IO
  use pio_roms, only: use_pio,pio_i0, pio_i1, pio_j0, pio_j1
#endif

  implicit none
  private

!#include "set_global_definitions.h"

  integer(kind=4), public :: gnx
  integer(kind=4), public :: gny
  public :: nz   ! re-exported from param (single canonical number of vertical levels)

  integer(kind=4), public :: npx
  integer(kind=4), public :: npy

  integer(kind=4),parameter, public ::  bf = 2 ! allocation buffer size


  integer(kind=4),public            :: nx   ! Can vary between subdomains so not compile time parameters
  integer(kind=4),public            :: ny

  integer(kind=4),public :: i0,i1,j0,j1     ! accounts for physical boundary buffers
  integer(kind=4), public ::  xi_rho, xi_u, eta_rho, eta_v
  integer(kind=4),public :: inode,jnode     ! location of subdomain in the grid
  integer(kind=4),public :: x0,x1,y0,y1,x_,y_

  ! Dimension sizes for netcdf files
  integer(kind=4), public :: ds_xr
  integer(kind=4), public :: ds_yr
  integer(kind=4), public :: ds_xu
  integer(kind=4), public :: ds_yv
  integer(kind=4), public :: ds_zr
  integer(kind=4), public :: ds_zw

  ! GRID_SETTINGS ana_grid: the grid from the case's ana_grid.h (grid.F90
  ! ana_grid) instead of grdname
  logical, public :: analytical_grid = .false.
  logical :: ana_grid = .false.
  ! GRID_SETTINGS spherical (was the cpp key SPHERICAL): the grid has longitudes and
  ! latitudes (lon_rho, lat_rho; f is computed from the latitude); .false.: Cartesian
  ! coordinates (x_rho, y_rho, f and the domain lengths xl, el).
  logical, public :: spherical = .true.
  ! GRID_SETTINGS curvgrid (was the cpp key CURVGRID): an orthogonal curvilinear grid,
  ! with the grid angle (angle) and, with uv_adv (NUMERICS_SETTINGS), the curvilinear
  ! metric terms of momentum advection.
  logical, public :: curvgrid = .true.

  public :: init_dimensions, read_nml_grid
  character(len=10) :: module_name = "dimensions"
  character(len=max_name_size), public :: grdname = "roms_grid.nc"
  namelist /GRID_SETTINGS/ grdname, ana_grid, spherical, curvgrid
contains

!     ----------------------------------------------------------------------
  subroutine read_nml_grid
    use param, only: mynode, nsize
    use error_handling_mod, only: error_log
    use namelist_open_mod, only: open_namelist_file, check_nml_string
    use utils_mod, only: lenstr
!     Read the "GRID_SETTINGS" section of the namelist file
    integer(kind=4) ::  namelist_unit, ios, lstr
    integer(kind=4) :: testunit
    logical :: fits
!$  $$      character(len=256) :: fname
    character(len=20) :: sr_name = "read_nml_grid"
    character(len=512) :: msg = ""
    ! Read namelist
    call open_namelist_file(namelist_unit)
    rewind(namelist_unit)

    read (unit=namelist_unit, nml=GRID_SETTINGS, iostat=ios, iomsg=msg)

    if (ios /= 0) then
      call error_log%raise_global(&
      &context = module_name//'/'//sr_name,&
      &info='could not read GRID_SETTINGS'&
      &//' section of namelist file: '&
      &//trim(msg)&
      &)
    end if
    analytical_grid = ana_grid
    mpi_master_only write(*,'(/1x,2(A,L1))')&
    &  'GRID_SETTINGS: spherical = ', spherical, ', curvgrid = ', curvgrid
    if (analytical_grid) then   ! grdname is not used
      mpi_master_only write(*,'(1x,A)') 'grid :: analytical (GRID_SETTINGS ana_grid = .true.)'
      close(namelist_unit)
      return
    end if
    call check_nml_string(grdname, 'GRID_SETTINGS grdname', module_name//'/'//sr_name, fits)
    if (.not. fits) return


    lstr = lenstr(grdname)

# if defined MPI && !defined PARALLEL_IO
    call insert_node(grdname, lstr, mynode, nsize)
# endif
    open(newunit=testunit, file=trim(grdname), status='old',&
    &iostat=ios)
    if (ios /= 0) then
      call error_log%raise_from_rank(&
      &info="Cannot find input file '" // trim(grdname) // "'",&
      &context=module_name)
      return
    end if
    close(testunit)

    mpi_master_only write(*,'(1x,2A)')&
    &'grid file: ', trim(grdname)

    close(namelist_unit)


  end subroutine read_nml_grid

  subroutine init_dimensions  ![
    implicit none

    ! need to do this here because Lm, Mm change in mpi_setup and are not known at compile time.

!$  $$      nx = Lm
!$  $$  ny = Mm
    Lm = nx
    Mm = ny

    i0=1; i1=nx; j0=1; j1=ny

    if (inode==0)        i0=0
    if (inode==NP_XI-1)  i1=nx+1
    if (jnode==0)        j0=0
    if (jnode==NP_ETA-1) j1=ny+1

#ifdef PARALLEL_IO
    if (use_pio) then
      x_ = 1-pio_i0
      x0 = i0-pio_i0
      x1 = i1+pio_i1
      y_ = 1-pio_j0
      y0 = j0-pio_j0
      y1 = j1+pio_j1
    else
#else
    x_ = 1
    x0 = i0
    x1 = i1
    y_ = 1
    y0 = j0
    y1 = j1
#endif

#ifdef PARALLEL_IO
  endif
#endif

end subroutine init_dimensions  !]

! ----------------------------------------------------------------------

end module dimensions
