module roms_read_write
  ! ROMS specific read write functionality
  !
  ! output_root_name is the prefix of every output file name. ROMS appends a
  ! suffix, the date, the rank and '.nc' (at most max_fname_tail characters),
  ! so it can be up to max_name_size - max_fname_tail characters long.
#include "set_global_definitions.h"

  use add_git_hash_mod, only: add_git_hash, git_hash
  use netcdf, only:&
  &nf90_noerr, nf90_nowrite, nf90_double,&
  &nf90_global, nf90_enotatt, nf90_open,&
  &nf90_inq_varid, nf90_get_att, nf90_close, nf90_create,&
  &nf90_put_att, nf90_inquire_variable, nf90_inquire_dimension,&
  &nf90_get_var, nf90_clobber, nf90_64bit_data, nf90_max_name, nf90_inquire
  use scalars, only: time, dt, sec2day, tdays, akt_bak, akv_bak, reference_date
  use nc_read_write, only: nccreate, ncread
  use open_boundary_mod, only: ubind_used, ubind
  use dimensions, only:&
  &bf, nx, ny, gnx, gny, i0, i1, j0, j1,&
  &eta_rho, xi_rho, xi_u, eta_v,&
  &x_,x0,x1,y_,y0,y1, nz
  use dimensions, only: ds_xr, ds_xu, ds_yr, ds_yv, ds_zr, ds_zw
  use param, only: mynode, nnodes, max_name_size
  use dimensions, only: inode, jnode, analytical_grid
  use roms_mpi, only: exchange_xxx, new_part
  use pio_roms, only: use_pio, pio_gtype
#ifdef PARALLEL_IO
  use pio_roms, only: pio_xi_rho_coarse_start, pio_eta_rho_coarse_start,pio_xi_u_coarse_start, pio_eta_v_coarse_start,&
  &pio_xi_rho_coarse, pio_eta_rho_coarse, pio_xi_u_coarse, pio_eta_v_coarse,&
  &pio_i0c, pio_i1c, pio_j0c, pio_j1c, pio_initialize_coarse, pio_IoSystem, pio_FileDesc, pio_type,&
  &pio_file_is_open, pio_current_file, pio_open_or_abort
  use pio, only : PIO_closefile
#endif
  use error_handling_mod, only: error_log ! Note, abort_check should be called by caller of set_frc_data
  use instant_output, only: wrt_instant, instant_root_name
  implicit none
  character(len=15) :: module_name="roms_read_write"

  private


  ! Time is in seconds relative to a reference date

  ! ---- user input begins
  integer(kind=4),parameter :: dt_format = 0
  integer(kind=4) :: cbf = 5  ! buffer size for coarse data array
  character(len=7),public :: frc_time

  ! Dimension names for in netcdf files
  character(len=7),public,parameter :: dn_xr = 'xi_rho'
  character(len=7),public,parameter :: dn_yr = 'eta_rho'
  character(len=7),public,parameter :: dn_xu = 'xi_u'
  character(len=7),public,parameter :: dn_yv = 'eta_v'
  character(len=7),public,parameter :: dn_zr = 's_rho'
  character(len=7),public,parameter :: dn_zw = 's_w'
  character(len=7),public,parameter :: dn_tm = 'time'

  ! ---- user input ends
  character(len=1024) :: error_info = ''
  character(len=21) :: refdatestr
  integer(kind=8) :: offset = 0   ! seconds from 1970-01-01 to reference_date

  real(kind=8),parameter :: eps=1e-2 ! prevent rounding error failures in get_frc_data


  ! Type ncforce contains all required netcdf variables and input data array for frc variable.
  ! Set the name and time_name of variable to match what is in the input forcing files.
  ! Use same name as bulk_frc variable name, e.g. uwnd has nc_uwnd for netcdf vars.
  type,public  :: ncforce
    character(len=64)                 :: vname     ! name of variable in input file
    character(len=64)                 :: tname     ! time variable name for variable
    real(kind=8),dimension(:,:,:),allocatable :: vdata     ! currently must be exact size of sub-domain (no buffer)
    integer(kind=4)                           :: coarse=0  ! Flag to indicate interpolation of the input data
    integer(kind=4)                           :: ifile=0   ! Index to file in list of filenames
    integer(kind=4)                           :: irec =0   ! Record number in file
    integer(kind=4)                           :: it1 = 1, it2 = 2              ! used to cycle between correct entri
    real(kind=8),dimension(2)                 :: times = -99 ! [-99,-99]       ! stores 2 times that go with 'data'
    logical                           :: ungridded = .false.
    character(len=max_name_size)       :: ungridded_forcing_file=''
    logical                           :: time_interpolation = .true.
    ! If true, the time variable is converted to days from its 'units'
    ! attribute (see time_scale_to_days). For files that do not carry the ROMS
    ! forcing convention of days, e.g. saved history files (ocean_time in seconds).
    logical                           :: convert_time_units = .false.
    ! If true and the variable is absent from all forcing files, leave
    ! the field at zero instead of aborting (used for optional tracers).
    ! Honoured by set_frc_data_1d/2d/surf; ncforce3d has no equivalent.
    logical                           :: allow_missing = .false.
    logical                           :: missing = .false.  ! set once var is confirmed absent
    ! Appended to the error when a required (not allow_missing) var is
    ! absent; unallocated (no hint) unless set
    character(len=:), allocatable     :: missing_hint
  end type ncforce

  type,public  :: ncforce3d
    character(len=64)                 :: vname     ! name of variable in input file
    character(len=64)                 :: tname     ! time variable name for variable
    real(kind=8),dimension(:,:,:,:),allocatable :: vdata     ! currently must be exact size of sub-domain (no buffer
    integer(kind=4)                           :: coarse=0  ! Flag to indicate interpolation of the input data
    integer(kind=4)                           :: ifile=0   ! Index to file in list of filenames
    integer(kind=4)                           :: irec =0   ! Record number in file
    integer(kind=4)                           :: it1 = 1, it2 = 2              ! used to cycle between correct entri
    real(kind=8),dimension(2)                 :: times = -99 ! [-99,-99]       ! stores 2 times that go with 'data'
    logical                           :: ungridded = .false.
    character(len=max_name_size)       :: ungridded_forcing_file=''
    logical                           :: time_interpolation = .true.
    logical                           :: convert_time_units = .false.  ! see ncforce
    ! 0 (default): the whole record is read and returned. >0: only level klev of the
    ! record is wanted and set_frc_data returns it in var3d(:,:,1). The caller's
    ! allocation decides what is read: a vdata of one level reads that level only
    ! (start k = klev, count 1; with PARALLEL_IO only level nz of a gridded rho-grid
    ! field, through the offline-only read decomposition '3Dtr'), a vdata of every
    ! level reads them all.
    integer(kind=4)                           :: klev = 0
  end type ncforce3d

  integer(kind=4), target :: test_var
  character(len=max_name_size), public  :: output_root_name = "roms"
  ! Most characters an output file name adds to its root name: the longest
  ! suffix ('_bgc_dia_avg', 12), the date (15), the rank (6) and '.nc' (3).
  ! Raise it if a longer suffix is added.
  integer(kind=4), parameter, public :: max_fname_tail = 36
  ! Dimension names for in and output in netcdf files
  ! All dimension names need to be strings of 7 characters
!     character(len=7), public,parameter  :: xdim = 'xi_rho '
!    &                                      ,ydim = 'eta_rho'
!    &                                      ,zdim = 's_rho  '
!    &                                      ,tdim = 'time   '
!    &                                      ,xdimu= 'xi_u   '
!    &                                      ,ydimv= 'eta_v  '
!    &                                      ,zdimw= 's_w    '

  ! index ranges for netcdf output (See init_output_indices)
  integer(kind=4),public :: bfx,bfy

  ! index ranges for coarse netcdf input
  integer(kind=4) :: ic0,ic1,jc0,jc1
  integer(kind=4) :: xc_,xc0,xc1,yc_,yc0,yc1
  integer(kind=4) :: iSWc,jSWc
  integer(kind=4) :: nxc,nyc
  real(kind=8),dimension(:,:),allocatable   :: cdata     ! Array to read in coarse surface forcing data

  integer(kind=4),parameter :: max_options_string=20000
  ! Most entries FORCING_FILES can hold. frcfiles is read into an array this
  ! long and then cut to the files listed, so the cap costs memory only while
  ! the namelist is read.
  integer(kind=4), parameter, public :: max_frc_files=10000

  ! option string to go into output file attributes

  character(len=max_options_string),public::bc_options   = 'OFF'
  character(len=max_options_string),public::pipe_frc_opt ='OFF'
  character(len=max_options_string),public::river_frc_opt='OFF'
  character(len=max_options_string),public::tide_opt='OFF'
  character(len=max_options_string),public::bulk_frc_opt='OFF'
  character(len=max_options_string),public::flux_frc_opt='OFF'
  character(len=max_options_string),public::particle_opt='OFF'
  character(len=max_options_string),public::cdr_frc_opt  ='OFF'
  ! forcing file specifications
  character(len=max_options_string),public::grid_files='N/A'
  character(len=max_options_string),public::ini_files='N/A'
  ! forcing file list attribute, sized in read_nml_roms_read_write to hold
  ! every listed file plus a separating ', ' each, so it can't overflow
  character(len=:),allocatable,public::force_files
  character(len=max_options_string),public::force_info='N/A'
  character(len=100),public::frctype ! variable across netcdf files (forcing module)
  ! average files
  character(len=100),public::avg_output=''
  character(len=max_options_string),&
  &public::diagnostic_opt='diagnostics OFF'
  ! average diagnostic options
  character(len=100),public::diag_avg_output=''


  ! from old ncvars **************:
  integer(kind=4), public :: max_frc   ! number of forcing files listed
  integer(kind=4), public :: nrrec = 2   ! IC record index: hardcoded, no longer namelist-configurable
  ! Horizontal Grid Type Codes =  0,1,2,3 for RHO-, U-, V-, PSI-points
  integer(kind=4), parameter, public :: r_var=0, u_var=1, v_var=2, q_var=3
  !            Horizontal array dimensions in netCDF files. In the case
  ! xi_rho     of MPI code with PARALLEL_FILES activated these dimensions
  ! xi_u       depend on the corresponding sizes of individual subdomains
  ! eta_rho    rather than the whole physical grid, therefore they become
  ! eta_v      live variables placed in common block and assigned values
  !            in "mpi_setup" rather tnan be parameters defined here.

  integer(kind=4) :: irec_stride
  integer(kind=4) :: ifile_stride

  ! Exact restart at a forcing record time t_k. A run that passes through
  ! t_k still holds the record pair (k-1,k) there (the slots are refreshed
  ! only once the model time exceeds the second record), while the first
  ! record search of a run started at t_k picks (k,k+1). Both interpolate
  ! the record value, but with different weights, which (division done as a
  ! reciprocal multiply) can differ by an ulp, so the restarted run would
  ! not reproduce the continuous one. get_init sets frc_restart_exact for an
  ! exact restart; then, until the end of the first time step, the initial
  ! search of each variable (set_frc_data passes first_fill while it fills
  ! both slots) takes a record at exactly the model time as the second slot
  ! (when an earlier record exists), as the continuous run has.
  logical, public :: frc_restart_exact = .false.
  integer(kind=4), allocatable, public :: ifile_max_recs(:)   ! records in each forcing file

  ! The record pair of an exact restart, from the restart file. The rule above holds only
  ! when the continuous run's previous lookup fell strictly between records. When successive lookups fall on
  ! successive record times (3600 s steps with half-hourly boundary records: n+1/2 and n+1 are both record times),
  ! a refresh at a lookup exactly at t_k skips t_k (the search takes the first record later than the model time,
  ! and refills the first slot with t_k), so the continuous run holds (k,k+1) at every other such lookup and
  ! (k-1,k) at the others, depending on its whole history; the two pairs' weights then differ by an ulp.
  ! So the restart file also holds, with each record, the times of the pair each
  ! time-interpolated forcing variable holds when the record is written (frc_slots: frc_rst_def,
  ! frc_rst_wrt_scal; the pairs held are noted at every slot fill, frc_slot_note), and an exact restart reads
  ! those of the record it continues from (frc_rst_get). The first record search of a variable that has one
  ! (find_new_record with first_fill under frc_restart_exact) then takes that pair, or, when the first lookup
  ! is past its second record, the pair the continuous run's refresh takes there; so the restarted run holds
  ! the continuous run's pair and makes its later refreshes. Files without frc_slots: the rule above.
  ! Without PARALLEL_IO a rank reads only the boundary forcing of its own sides, so each rank notes the pairs of
  ! the variables it reads; before each restart record, frc_slots_merge gathers those of all ranks into one
  ! table sorted by name (frc_tab), the same on every rank, and every rank's file holds that table. A variable's
  ! pair is the same on every rank that reads it (the record times are broadcast with the record).
  integer(kind=4), parameter :: frc_nsl = 128, frc_nky = 64       ! variables, characters of a name
  integer(kind=4), parameter :: frc_nrec = 1 + frc_nsl*(frc_nky+2)  ! length of a frc_slots record
  integer(kind=4) :: frc_nnow = 0, frc_nrst = 0                  ! pairs noted now, pairs read from the file
  character(len=frc_nky) :: frc_nm_now(frc_nsl) = '', frc_nm_rst(frc_nsl) = ''
  real(kind=8) :: frc_t_now(2,frc_nsl) = 0._8, frc_t_rst(2,frc_nsl) = 0._8
  real(kind=8) :: frc_tab(frc_nrec+1) = 0._8      ! all ranks' pairs (a frc_slots record), then 1 if some were dropped
  logical :: frc_cap_warned = .false.                            ! the warning that the table is full was printed
  logical :: frc_merge_warned = .false.                          ! the same for the table of all ranks
  public :: frc_rst_def, frc_rst_wrt_scal, frc_rst_get, frc_slots_merge

  ! Forcing-file metadata cache of find_new_record. The record search used to
  ! open the forcing file (nf90_open/nf90_close) and read the time values one
  ! at a time for every variable at every new record; under PARALLEL_IO rank 0
  ! does this while all other ranks wait in the broadcast that follows. The
  ! first search in a file now records the names of its variables, and the
  ! first search for a time variable reads that variable's values (and its
  ! cycle_length attribute) once; later searches use the cached copies and do
  ! not open the file. The values are the ones the element-wise reads returned,
  ! so the record chosen is the same. Slots 1..max_frc are frcfiles(1..max_frc);
  ! the ungridded files (named by the caller) follow.
  type frc_time_axis
    character(len=nf90_max_name)        :: tname = ''
    logical                             :: cyclic = .false.  ! has a cycle_length attribute
    real(kind=8)                        :: cycle_length = -1._8
    logical                             :: in_days = .false. ! t and cycle_length were converted to days (the cache key
                                                             ! is tname and in_days, so a request never gets the other)
    real(kind=8), allocatable           :: t(:)              ! all values of tname
  end type frc_time_axis
  type frc_file_meta
    character(len=max_name_size)        :: fname = ''
    logical                             :: loaded = .false.  ! vnames holds the file's variables
    character(len=nf90_max_name), allocatable :: vnames(:)
    type(frc_time_axis), allocatable    :: tax(:)
  end type frc_file_meta
  type(frc_file_meta), allocatable :: frc_meta(:)
  integer(kind=4) :: n_frc_meta = 0       ! slots in use beyond max_frc (ungridded files)
  ! Read size (bytes) netCDF uses when frc_file_has_var and frc_time_axis_index
  ! open a file to fill this cache (nf90_open's chunksize hint). A time
  ! variable along the record dimension has one value per record, a record
  ! apart (tens of MB in a gridded surface file), so netCDF reads one block per
  ! value. Its default block is the file system's preferred I/O size (4 MiB on
  ! Lustre): a 700-record time axis then reads about 3 GB. Classic files only
  ! (netCDF-4 ignores the hint); the values read are the same. Keep it at 256
  ! bytes or more: netCDF ignores a smaller hint and falls back to that block.
  integer(kind=4), parameter :: frc_meta_read_size = 8192

  ! Read handles kept open across records by the serial netCDF reads of the
  ! forcing data (every rank without PARALLEL_IO, rank 0 for ungridded data):
  ! up to max_open_frc files, the least recently used one is closed first.
  ! Each record is read once, so a chunk cache would only hold memory: with
  ! netCDF's default (16 MiB per variable) an open netCDF-4 file keeps the
  ! chunks it has read, up to that size for every variable read.
  ! frc_chunk_cache (1 byte; netCDF rejects 0) is smaller than any chunk, so
  ! HDF5 keeps none.
  integer(kind=4), parameter :: max_open_frc = 8
  integer(kind=4), parameter :: frc_chunk_cache = 1
  character(len=max_name_size) :: open_frc_name(max_open_frc) = ''
  integer(kind=4) :: open_frc_ncid(max_open_frc) = -1
  integer(kind=8) :: open_frc_used(max_open_frc) = 0
  integer(kind=8) :: open_frc_clock = 0

#ifdef MPI
!      integer, public ::  xi_rho, xi_u, eta_rho, eta_v
#else
!      integer, parameter, public :: xi_rho=LLm+2, eta_rho=MMm+2,
!     &                              xi_u=xi_rho-1, eta_v=eta_rho-1
#endif

  character, public :: date_str*44
  character(len=80), public :: title = "my roms run"
  character(len=max_name_size), public :: inifile = ""
  ! INITIAL_CONDITIONS ana_initial: start from the case's ana_init.h (analytical
  ! ana_init); a file named by inifile is then read over the analytical state
  logical, public :: ana_initial = .false.
  character(len=max_name_size), allocatable, public :: frcfiles(:)
  namelist /SIMULATION_NAME_SETTINGS/ output_root_name, title
  namelist /INITIAL_CONDITIONS/ inifile, ana_initial
  namelist /FORCING_FILES/ frcfiles

  ! barotropic scheme of the run (namelist IMPLICIT_FS) for the global attributes of the output files; set
  ! by read_nml_implicit_fs through set_fs_global_atts (implicit_fs_mod uses this module, so it cannot be
  ! read from there)
  character(len=8) :: gatt_fs_mode = 'split'
  real(kind=8) :: gatt_fs_rho_inf = 0._8
  integer(kind=4) :: gatt_fs_nsub = 0

  public :: insert_nodes
  public :: findstr,append_date_node
  public :: set_frc_data
  public :: set_frc_step_record, set_frc_step_record_2d
  public :: init_output_indices
  public :: find_new_record
  public :: time_scale_to_days
  public :: close_frc_read_files
  public :: get_frc_dim_len
  public :: nc_check_units
  public :: put_global_atts
  public :: set_fs_global_atts
  public :: refdatestr
  public :: store_string_att
  public :: create_file
  public :: def_avg_window_times

  public :: offset
  public :: sec2date
  public :: init_refdate
  public :: read_nml_roms_read_write

  interface set_frc_data
    module procedure &
    &set_frc_data_1d,set_frc_data_2d,set_frc_data_3d,set_frc_data_surf
  end interface set_frc_data
  interface fill_frc_slice
    module procedure &
    &fill_frc_slice_aux, fill_frc_slice_aux3d, fill_frc_slice_surf
  end interface fill_frc_slice

contains

!     ----------------------------------------------------------------------
  subroutine read_nml_roms_read_write
    use insert_node_mod, only: insert_node
    use param, only: mynode, nsize
    use error_handling_mod, only: error_log
    use namelist_open_mod, only: open_namelist_file, check_nml_string, check_required_nml
    use utils_mod, only: lenstr
    integer(kind=4) ::  namelist_unit, ios, lstr, testunit, nlisted
    logical :: fits
    character(len=25) :: sr_name = "read_nml_roms_read_write"
    character(len=512) :: msg = ""
    character(len=max_name_size) :: fname
    character(len=max_name_size), allocatable :: listed(:)
    ! Read namelist
    call open_namelist_file(namelist_unit)
    rewind(namelist_unit)
!     Read the "SIMULATION_NAME_SETTINGS", "INITIAL_CONDITIONS" section of the namelist file
    read (unit=namelist_unit, nml=SIMULATION_NAME_SETTINGS, iostat=ios, iomsg=msg)

    call check_required_nml(ios, msg, 'SIMULATION_NAME_SETTINGS', module_name//'/'//sr_name)
!     Every output file name is output_root_name plus up to max_fname_tail
!     characters, and has to fit in max_name_size
    if (len_trim(output_root_name) > max_name_size - max_fname_tail) then
      write(error_info,'(A,I0,4A)')&
      &'SIMULATION_NAME_SETTINGS output_root_name is longer than ',&
      &max_name_size - max_fname_tail, ' characters, the most that leaves ',&
      &'room for the suffix, date, rank and ".nc" of an output file name: ''',&
      &trim(output_root_name), '''. Use a shorter root, e.g. one relative to the run directory.'
      call error_log%raise_global(&
      &context = module_name//'/'//sr_name,&
      &info=error_info)
    end if
    output_root_name=trim(output_root_name)
    instant_root_name = output_root_name
    mpi_master_only write(*,'(/1x,A)') trim(title)
!==========================================================================================
    rewind(namelist_unit)
    read (unit=namelist_unit, nml=INITIAL_CONDITIONS, iostat=ios, iomsg=msg)
    ! With ana_initial = .true. and inifile empty the run starts from ana_init;
    ! a file named here is read over the analytical state (main.F90), e.g. to
    ! restart an analytical case.

    call check_required_nml(ios, msg, 'INITIAL_CONDITIONS', module_name//'/'//sr_name)
    call check_nml_string(inifile, 'INITIAL_CONDITIONS inifile',&
    &module_name//'/'//sr_name, fits)
    if (.not. fits) return

    if (ana_initial .and. len_trim(inifile) == 0) then
      mpi_master_only write(*,'(1x,A)') 'initial condition :: analytical '//&
      &'(INITIAL_CONDITIONS ana_initial = .true., inifile empty)'
    else

    lstr = lenstr(inifile)

# ifdef MPI
#ifndef PARALLEL_IO
    call insert_node(inifile, lstr, mynode, nsize)
#endif
# endif
    open(newunit=testunit, file=trim(inifile), status='old',&
    &iostat=ios)
    if (ios /= 0) then
      error_info = "Cannot find input file '" // trim(inifile) // "'"
      if (ana_initial) error_info = trim(error_info) // " (INITIAL_CONDITIONS inifile; with "//&
      &"ana_initial = .true., leave it empty to start from the analytical state)"
      call error_log%raise_from_rank(&
      &info=trim(error_info),&
      &context=module_name)
      return
    end if
    close(testunit)
    inifile = trim(inifile)
    mpi_master_only write(*,'(1x,A,I3,2x,3A)')&
    &'initial condition :: rec =', nrrec,&
    &'file = ''', trim(inifile), ''''

    if (ana_initial) then
      mpi_master_only write(*,'(1x,A)') 'initial condition :: read over '//&
      &'the analytical state (ana_initial = .true.)'
    end if
    endif   ! inifile given or no ana_initial
!==========================================================================================
!     Read the list into max_frc_files entries; only the files listed are kept (below).
    if (allocated(frcfiles)) deallocate(frcfiles)
    allocate(frcfiles(max_frc_files))
    frcfiles = ''
    rewind(namelist_unit)
    read (unit=namelist_unit, nml=FORCING_FILES, iostat=ios, iomsg=msg)

    ! Optional group: without it there are no forcing files
    if (ios /= 0 .and. .not. is_iostat_end(ios)) then
      write(error_info,'(A,I0,2A)') 'could not read FORCING_FILES section '//&
      &'of namelist file (frcfiles holds at most ', max_frc_files,&
      &' files): ', trim(msg)
      call error_log%raise_global(&
      &context = module_name//'/'//sr_name,&
      &info=error_info)
    end if

!     Files are listed up to the first blank entry
    nlisted = 0
    do while (nlisted < max_frc_files)
      if (len_trim(frcfiles(nlisted+1)) == 0) exit
      nlisted = nlisted + 1
    end do

!     Reset forcing storage.
    if (allocated(force_files)) deallocate(force_files)
    allocate(character(len=max(1, nlisted*(max_name_size+2))) :: force_files)
    force_files(:) = ''      ! (:) keeps the length; force_files = '' would reallocate it
    if (allocated(ifile_max_recs)) deallocate(ifile_max_recs)
    allocate(ifile_max_recs(nlisted))
    ifile_max_recs = 0
    force_info  = ''
    max_frc     = 0

    do while (max_frc < nlisted)

      call check_nml_string(frcfiles(max_frc+1), 'FORCING_FILES frcfiles',&
      &module_name//'/'//sr_name, fits)
      if (.not. fits) return
      fname = trim(frcfiles(max_frc+1))
      lstr = lenstr(trim(fname))
# ifdef MPI
#ifndef PARALLEL_IO
      call insert_node(fname, lstr, mynode, nsize)
#endif
# endif
! Test file availability

      open(newunit=testunit, file=fname,&
      &status='old', iostat=ios)
      if (ios /= 0) then
        call error_log%raise_from_rank(&
        &info="Cannot find input file '" // fname // "'",&
        &context=module_name&
        &)
        return
      end if
      close(testunit)

      max_frc = max_frc + 1
      frcfiles(max_frc) = trim(fname)
! Write file info to output stream
      if (mynode == 0) then
        if (max_frc == 1) then
          write(*,'(1x,2A)') 'forcing data file(s): ',&
          &trim(frcfiles(max_frc))
        else
          write(*,'(23x,A)') trim(frcfiles(max_frc))
        endif

! Add to attributes
      end if
      call store_string_att(force_files,&
      &frcfiles(max_frc)(1:lstr))
    end do      ! filename loop

!     Keep only the files listed
    allocate(listed(max_frc))
    listed = frcfiles(1:max_frc)
    call move_alloc(listed, frcfiles)
!================================================================================

    close(namelist_unit)

  end subroutine read_nml_roms_read_write
  subroutine init_output_indices  ![
    ! these indices also relate to reading input fields!
    !
    ! There are 2 approaches to outputting to netcdf files
    ! in the interior, we alway output (1:nx,1:ny), the boundary
    ! subdomains netcdf files are larger because they include buffers
    ! Method 1:
    ! For arrays that have buffers, we use i0:i1,j0:j1.
    ! These indices are expanded for boundary adjacent
    ! subdomains because there, we output domain buffers

    ! Method 2:
    ! Some arrays are size (nx,ny) only. For those, we just
    ! skip the buffers for the boundary subdomain outputs.

    implicit none

    ! Method 1
!     i0=1; i1=nx; j0=1; j1=ny

!     if (inode==0)        i0=0
!     if (inode==NP_XI-1)  i1=nx+1
!     if (jnode==0)        j0=0
!     if (jnode==NP_ETA-1) j1=ny+1

    ! Method 2
    bfx = 1
    bfy = 1
    if (inode==0) bfx = 2  ! Start writing at 2 to skip buffer
    if (jnode==0) bfy = 2  ! Start writing at 2 to skip buffer

  end subroutine init_output_indices  !]
! ----------------------------------------------------------------------
  subroutine init_coarse  ![
    ! Work out sizes for coarse arrays
    ! Used so we can read in coarse surface
    ! forcing data
    !
    use param, only: np_eta, np_xi
    implicit none

    integer(kind=4) :: gnxc,gnyc
!     integer :: nxc,nyc
    integer(kind=4) :: off_xc,off_yc

    integer(kind=4) :: nxc_left,nxc_righ,nx_righ,nx_left,dfx
    integer(kind=4) :: nyc_left,nyc_righ,ny_righ,ny_left,dfy
    integer(kind=4) :: off_x,off_y
    integer(kind=4) :: iwestc, ieastc, jsouthc, jnorthc

    gnxc = gnx/2
    gnyc = gny/2
    nxc = (gnxc+NP_xi-1)/np_xi
    nyc = (gnyc+NP_eta-1)/np_eta

    ! Coarse tiles of <= 2 points cannot hold the interpolation halo
    ! (cbf >= 3): the exchange would need data from beyond adjacent
    ! tiles and the PIO decomposition below gets out-of-range starts.
    ! Fail loudly here rather than corrupt the interpolated forcing.
    if ((nxc <= 2) .or. (nyc <= 2)) then
      call error_log%raise_global(&
      &context=module_name//'/init_coarse',&
      &info='tiling too fine for coarse-resolution forcing inputs'//&
      &' (coarse tile <= 2 points); disable interp_*_frc or run'//&
      &' with fewer subdomains.')
      call error_log%abort_check()
      return
    endif

    off_xc = NP_XI*nxc - gnxc
    if (inode==0) then
      iSWc = 0
    else
      iSWc = inode*nxc - off_xc/2
    endif

    if (inode==0) then
      nxc = nxc - off_xc/2
    elseif (inode==np_xi-1) then
      nxc = nxc - (off_xc+1)/2
    endif

    off_yc = NP_eta*nyc - gnyc
    if (jnode==0) then
      jSWc = 0
    else
      jSWc = jnode*nyc - off_yc/2
    endif

    if (jnode==0) then
      nyc = nyc - off_yc/2
    elseif (jnode==np_eta-1) then
      nyc = nyc - (off_yc+1)/2
    endif

    iwestc=1; ieastc=nxc; jsouthc=1; jnorthc=nyc
    ic0=1; ic1=nxc; jc0=1; jc1=nyc

    if (inode==0)        ic0=0
    if (inode==NP_XI-1)  ic1=nxc+1
    if (jnode==0)        jc0=0
    if (jnode==NP_ETA-1) jc1=nyc+1

    ! figure out how much buffer space we need for cdata
    ! The biggest offsets between coarse and fine subdomains
    ! are at the ends of the physical domain due to differences
    ! off_x,off_y
    off_x = np_xi*ceiling(1.0_8*gnx/np_xi) - gnx
    nxc_left = ceiling(1.0_8*gnxc/np_xi) - floor(off_xc/2.0_8)
    nx_left  = ceiling(1.0_8*gnx/np_xi)  - floor(off_x/2.0_8)
    nxc_righ = ceiling(1.0_8*gnxc/np_xi) - floor(off_xc/2.0_8)
    nx_righ  = ceiling(1.0_8*gnx/np_xi)  - floor(off_x/2.0_8)
    dfx  = max(nx_left - nxc_left*2, nx_righ-nxc_righ*2)

    off_y = np_eta*ceiling(1.0_8*gny/np_eta) - gny
    nyc_left = ceiling(1.0_8*gnyc/np_eta) - floor(off_yc/2.0_8)
    ny_left  = ceiling(1.0_8*gny/np_eta)  - floor(off_y/2.0_8)
    nyc_righ = ceiling(1.0_8*gnyc/np_eta) - floor(off_yc/2.0_8)
    ny_righ  = ceiling(1.0_8*gny/np_eta)  - floor(off_y/2.0_8)
    dfy  = max(ny_left - nyc_left*2, ny_righ-nyc_righ*2)
    cbf = max(ceiling(0.5_8*dfx)+1,2)
    cbf = max(ceiling(0.5_8*dfy)+1,cbf)
    cbf = cbf + 1

    allocate(cdata(1-cbf:nxc+cbf,1-cbf:nyc+cbf) ); cdata(:,:) = 0

#ifdef PARALLEL_IO
    if (inode==0) then
      pio_i0c=0
    else
      pio_i0c=cbf
    endif

    if (inode==NP_XI-1) then
      pio_i1c=0
    else
      pio_i1c=cbf
    endif

    if (jnode==0) then
      pio_j0c=0
    else
      pio_j0c=cbf
    endif

    if (jnode==NP_ETA-1) then
      pio_j1c=0
    else
      pio_j1c=cbf
    endif

    pio_xi_rho_coarse = ic1-ic0+1
    pio_eta_rho_coarse = jc1-jc0+1
    pio_xi_u_coarse = ic1
    pio_eta_v_coarse = jc1

    if (inode == 0) then
      pio_xi_rho_coarse_start = iSWc+iwestc-pio_i0c
      pio_xi_u_coarse_start   = iSWc+iwestc-pio_i0c !?
    else
      pio_xi_rho_coarse_start = iSWc+iwestc+1-pio_i0c
      pio_xi_u_coarse_start   = iSWc+iwestc-pio_i0c
    endif

    if (jnode == 0) then
      pio_eta_rho_coarse_start= jSWc+jsouthc-pio_j0c
      pio_eta_v_coarse_start  = jSWc+jsouthc-pio_j0c !?
    else
      pio_eta_rho_coarse_start= jSWc+jsouthc+1-pio_j0c
      pio_eta_v_coarse_start  = jSWc+jsouthc-pio_j0c
    endif

    xc_ = 1-pio_i0c
    xc0 = ic0-pio_i0c
    xc1 = ic1+pio_i1c
    yc_ = 1-pio_j0c
    yc0 = jc0-pio_j0c
    yc1 = jc1+pio_j1c

    call pio_initialize_coarse
#else
    xc_ = 1
    xc0 = ic0
    xc1 = ic1
    yc_ = 1
    yc0 = jc0
    yc1 = jc1
#endif

  end subroutine init_coarse !]
! ----------------------------------------------------------------------
  subroutine frc_slot_note(vn, tt)  ![
    ! a forcing variable's slots were filled: note the times of the pair it holds (earlier,
    ! later), under its name (frc_nm_now, frc_t_now; for frc_slots_merge). Bookkeeping only: no forcing value
    ! depends on it. Every rank that reads the variable (the slot times are broadcast with the record).
    !DIR$ ATTRIBUTES NOINLINE :: frc_slot_note
    implicit none
    character(len=*), intent(in) :: vn
    real(kind=8), dimension(2), intent(in) :: tt
    integer(kind=4) :: k
    do k = 1, frc_nnow
      if (frc_nm_now(k) == vn) exit
    enddo
    if (k > frc_nnow) then
      if (frc_nnow >= frc_nsl) then                ! more variables than the table holds: this one is not kept
        if (.not. frc_cap_warned) then
          if (mynode == 0) write(*,'(1x,A,I0,3A)') 'FRC_SLOTS WARNING: more than ', frc_nsl,&
          &  ' time-interpolated forcing variables; ''', trim(vn), ''' and any later ones are not kept'&
          &//' in the restart file, so an exact restart may not be bit for bit for them'
          frc_cap_warned = .true.
        endif
        return
      endif
      frc_nnow = frc_nnow + 1
      k = frc_nnow
      frc_nm_now(k) = vn
    endif
    frc_t_now(1,k) = min(tt(1), tt(2))
    frc_t_now(2,k) = max(tt(1), tt(2))
  end subroutine frc_slot_note  !]
! ----------------------------------------------------------------------
  subroutine frc_rst_pair(vn, found, t2)  ![
    ! the time of the second record of the pair the restart file holds for this variable
    implicit none
    character(len=*), intent(in) :: vn
    logical, intent(out) :: found
    real(kind=8), intent(out) :: t2
    integer(kind=4) :: k
    found = .false.
    t2 = 0._8
    do k = 1, frc_nrst
      if (frc_nm_rst(k) == vn) then
        found = frc_t_rst(2,k) > frc_t_rst(1,k)       ! (a pair of two records)
        t2 = frc_t_rst(2,k)
        return
      endif
    enddo
  end subroutine frc_rst_pair  !]
! ----------------------------------------------------------------------
  subroutine frc_rst_def(ncid)  ![
    ! the restart file's frc_slots (per record): the number of variables, then per variable
    ! its name (frc_nky character codes) and the times of its pair (earlier, later)
    implicit none
    integer(kind=4), intent(in) :: ncid
    integer(kind=4) :: varid, ierr
    varid = nccreate(ncid,'frc_slots',[character(len=10) :: 'frc_nslval', dn_tm],(/1+frc_nsl*(frc_nky+2),0/),&
    &                nf90_double)
    ierr = nf90_put_att(ncid, varid, 'long_name', 'forcing record pairs held (count; per variable: name codes,'&
    &//' earlier and later record time) (roms_read_write frc_rst_def)')
  end subroutine frc_rst_def  !]
! ----------------------------------------------------------------------
  subroutine frc_rst_wrt_scal(ncid, rec)  ![
    ! frc_slots of record rec, the table of all ranks of frc_slots_merge (plain netCDF, as imex_rst_wrt_scal:
    ! rank 0 with PARALLEL_IO, every rank's own file without)
    use netcdf, only: nf90_put_var
    implicit none
    integer(kind=4), intent(in) :: ncid, rec
    integer(kind=4) :: varid, ierr
    ierr = nf90_inq_varid(ncid, 'frc_slots', varid)
    if (ierr == nf90_noerr) ierr = nf90_put_var(ncid, varid, frc_tab(1:frc_nrec), start=(/1,rec/),&
    &                                           count=(/frc_nrec,1/))
  end subroutine frc_rst_wrt_scal  !]
! ----------------------------------------------------------------------
  subroutine frc_slots_merge  ![
    ! every rank, before each restart record (collective): the pairs noted on all ranks, in one table sorted by
    ! name (frc_tab), for frc_rst_wrt_scal. Each rank's own pairs (frc_nm_now, frc_t_now) stay as they are.
    ! Rank 0 sends its table to every rank, the ranks send back the pairs it does not have (only ranks on
    ! other open boundaries have any), and rank 0 adds them and sends the table to every rank.
    use param, only: ocean_grid_comm
    use mpi_f08, only: MPI_Comm_rank, MPI_Comm_size, MPI_Bcast, MPI_Gather, MPI_Gatherv,&
    &MPI_DOUBLE_PRECISION, MPI_INTEGER
    implicit none
    real(kind=8) :: own(frc_nrec+1), e(frc_nky+2)
    real(kind=8), allocatable :: xs(:), xall(:)
    integer(kind=4), allocatable :: cnt(:), dsp(:)
    integer(kind=4) :: k, j, w, n, nx, me, np, ierr
    w = frc_nky+2
    call MPI_Comm_rank(ocean_grid_comm, me, ierr)
    call MPI_Comm_size(ocean_grid_comm, np, ierr)
    own = 0._8                                       ! this rank's pairs, sorted by name
    do k = 1, frc_nnow
      do j = 1, frc_nky
        e(j) = dble(ichar(frc_nm_now(k)(j:j)))
      enddo
      e(frc_nky+1:frc_nky+2) = frc_t_now(:,k)
      call frc_tab_add(own, e)
    enddo
    if (me == 0) frc_tab = own
    call MPI_Bcast(frc_tab, frc_nrec+1, MPI_DOUBLE_PRECISION, 0, ocean_grid_comm, ierr)
    n = nint(own(1))
    allocate(xs(max(1,n*w)))
    nx = 0                                           ! the pairs whose names rank 0 does not have
    do k = 1, n
      e = own(2+(k-1)*w:1+k*w)
      if (.not. frc_tab_has(frc_tab, e)) then
        xs(nx+1:nx+w) = e
        nx = nx + w
      endif
    enddo
    if (me == 0) then
      allocate(cnt(np), dsp(np))
    else
      allocate(cnt(1), dsp(1))
    endif
    call MPI_Gather(nx, 1, MPI_INTEGER, cnt, 1, MPI_INTEGER, 0, ocean_grid_comm, ierr)
    if (me == 0) then
      dsp(1) = 0
      do k = 2, np
        dsp(k) = dsp(k-1) + cnt(k-1)
      enddo
      allocate(xall(max(1,sum(cnt))))
    else
      allocate(xall(1))
    endif
    call MPI_Gatherv(xs, nx, MPI_DOUBLE_PRECISION, xall, cnt, dsp, MPI_DOUBLE_PRECISION, 0, ocean_grid_comm, ierr)
    if (me == 0) then
      do k = 1, sum(cnt)/w
        call frc_tab_add(frc_tab, xall(1+(k-1)*w:k*w))
      enddo
    endif
    call MPI_Bcast(frc_tab, frc_nrec+1, MPI_DOUBLE_PRECISION, 0, ocean_grid_comm, ierr)
    deallocate(xs, xall, cnt, dsp)
    if (frc_tab(frc_nrec+1) > 0._8 .and. .not. frc_merge_warned) then
      if (mynode == 0) write(*,'(1x,A,I0,A)') 'FRC_SLOTS WARNING: the ranks together read more than ', frc_nsl,&
      &' time-interpolated forcing variables; the restart file keeps the first by name, so an exact restart'&
      &//' may not be bit for bit for the others'
      frc_merge_warned = .true.
    endif
  end subroutine frc_slots_merge  !]
! ----------------------------------------------------------------------
  logical function frc_tab_has(tab, e)  ![
    ! the table tab has an entry with e's name
    implicit none
    real(kind=8), intent(in) :: tab(frc_nrec+1), e(frc_nky+2)
    integer(kind=4) :: k, o
    frc_tab_has = .false.
    do k = 1, nint(tab(1))
      o = 1 + (k-1)*(frc_nky+2)
      if (all(tab(o+1:o+frc_nky) == e(1:frc_nky))) then
        frc_tab_has = .true.
        return
      endif
    enddo
  end function frc_tab_has  !]
! ----------------------------------------------------------------------
  subroutine frc_tab_add(tab, e)  ![
    ! add the entry e (name codes, earlier and later record time) to the table tab, kept sorted by name codes.
    ! A name already there keeps the later of the two pairs (they are the same: every rank reads the same records).
    ! A full table keeps the first frc_nsl names and sets its last element (some were dropped).
    implicit none
    real(kind=8), intent(inout) :: tab(frc_nrec+1)
    real(kind=8), intent(in) :: e(frc_nky+2)
    integer(kind=4) :: n, k, m, o, c, j, w
    w = frc_nky+2
    n = nint(tab(1))
    c = 1
    do k = 1, n                                      ! the first entry whose name is not before e's
      o = 1 + (k-1)*w
      c = 0
      do j = 1, frc_nky
        if (tab(o+j) /= e(j)) then
          c = merge(-1, 1, tab(o+j) < e(j))
          exit
        endif
      enddo
      if (c >= 0) exit
    enddo
    if (k <= n .and. c == 0) then                    ! the same name
      if (e(w) > tab(o+w) .or. (e(w) == tab(o+w) .and. e(w-1) > tab(o+w-1))) tab(o+1:o+w) = e
      return
    endif
    if (n == frc_nsl) then
      tab(frc_nrec+1) = 1._8
      if (k > n) return                              ! e's name is after every kept one
      n = n - 1                                      ! the last name is dropped
    endif
    do m = n, k, -1                                  ! entries k..n move up one place
      o = 1 + (m-1)*w
      tab(o+w+1:o+2*w) = tab(o+1:o+w)
    enddo
    o = 1 + (k-1)*w
    tab(o+1:o+w) = e
    tab(1) = dble(n+1)
  end subroutine frc_tab_add  !]
! ----------------------------------------------------------------------
  subroutine frc_rst_get(ncid, record, tindx)  ![
    ! get_init (tindx = 1, the record the run continues from), exact restart: the pairs of
    ! frc_slots for find_new_record's first searches; a file without them leaves frc_restart_exact's rule alone
    use scalars, only: forw_start
    implicit none
    integer(kind=4), intent(in) :: ncid, record, tindx
    real(kind=8) :: v(1+frc_nsl*(frc_nky+2))
    integer(kind=4) :: varid, ierr, k, j, b
    if (tindx /= 1) return
    frc_nrst = 0
    if (forw_start /= 1) return
    ierr = nf90_inq_varid(ncid, 'frc_slots', varid)
    if (ierr /= nf90_noerr) then
      if (mynode == 0) write(*,'(1x,A)') 'FRC_SLOTS: no forcing record pairs in the initial file: the first record'&
      &//' searches as before'
      return
    endif
    v = 0._8
    ierr = nf90_get_var(ncid, varid, v, start=(/1,record/), count=(/size(v),1/))
    if (ierr /= nf90_noerr) return
    frc_nrst = max(0, min(frc_nsl, nint(v(1))))
    do k = 1, frc_nrst
      b = 1 + (k-1)*(frc_nky+2)
      frc_nm_rst(k) = ''
      do j = 1, frc_nky
        frc_nm_rst(k)(j:j) = achar(nint(v(b+j)))
      enddo
      frc_t_rst(1,k) = v(b+frc_nky+1)
      frc_t_rst(2,k) = v(b+frc_nky+2)
    enddo
    if (mynode == 0) write(*,'(1x,A,I4,A,I3)') 'FRC_SLOTS: forcing record pairs of', frc_nrst,&
    &' variables read from the initial file (exact restart), record', record
  end subroutine frc_rst_get  !]
! ----------------------------------------------------------------------
  subroutine set_frc_data_1d(nc,var1d,obry,interp)  ![
    implicit none

    character(len=15) :: sr_name = "set_frc_data_1d"
    ! input/outputs
    type(ncforce),    intent(inout) :: nc    ! derived type containing all neccesary supporting data
    real(kind=8),dimension(:),intent(inout) :: var1d ! time interpolated forcing data (left as is when interp=.false.)
    integer(kind=4),optional, intent(in)    :: obry  ! bry=1, suppress terminal info, bry=2 display boundary
    logical,optional,intent(in) :: interp        ! .false.: refresh the data slots only
                                                 ! (a collective read under PARALLEL_IO),
                                                 ! leaving var1d unset

    ! local
    real(kind=8)    :: cff1,cff2  ! for time interpolations
    real(kind=8)    :: modtime    ! model time
    real(kind=8)    :: dummy_modtime=0  ! a dummy variable that does nothing
    logical :: d1
    integer(kind=4) :: bry
    logical :: do_interp

    integer(kind=4)           :: it1,it2
    logical :: first_fill     ! filling both slots for the first time (see frc_restart_exact)
    real(kind=8),dimension(2) :: vtimes

    if (nc%missing) then
      var1d = 0._8
      return
    endif

    d1 = .true.

    if (present(obry)) then
      bry = obry
    else
      bry = 0
    endif

    if (frc_time == 'current') then
      modtime = tdays
    elseif (frc_time == '1/2 fwd') then
      modtime = tdays + 0.5_8*dt*sec2day
    elseif (frc_time == 'forward') then
      modtime = tdays + dt*sec2day
    endif

    it1 = nc%it1
    it2 = nc%it2

    if (nc%times(it2) < modtime) then  ! need to refresh data

      first_fill = (nc%ifile == 0)
      if (first_fill) then      ! the first time, we need to fill both slots
        call fill_frc_slice(nc,modtime,it1,d1,bry,first_fill=first_fill)
      else ! cycle it1,it2 between 1 and 2
        it1 = mod(it1,2) + 1
        it2 = mod(it2,2) + 1
      endif

      call fill_frc_slice(nc,modtime,it2,d1,bry,first_fill=first_fill)

      ! If (new irec) is greater than (old irec-1), this means we skipped one or more
      ! forcing entries. Then we need to also do fill_frc_slice for it1,
      ! and we will read in the greatest irec that is less than (new irec)
      if (irec_stride > 1) then

        if ((ifile_stride == 0) .or. (nc%irec>2)) then
          nc%irec = nc%irec-2
        else
          nc%ifile = nc%ifile-1
          nc%irec = ifile_max_recs(nc%ifile) + nc%irec - 2
        endif

        call fill_frc_slice(nc,dummy_modtime,it1,d1,bry)

      endif
    endif

    nc%it1 = it1
    nc%it2 = it2

    ! Temporal interpolation
    do_interp = .true.
    if (present(interp)) do_interp = interp

    if (nc%time_interpolation) then
      vtimes  = nc%times
      cff1=( vtimes(it2)-modtime )/( vtimes(it2)-vtimes(it1) )
      cff2=( modtime-vtimes(it1) )/( vtimes(it2)-vtimes(it1) )

      if (do_interp) var1d = cff1*nc%vdata(:,1,it1) + cff2*nc%vdata(:,1,it2)

      if (vtimes(it1)>modtime+dt.or.vtimes(it2)<modtime-dt) then
        write(error_info,*) 'set_frc_data :: ', nc%vname,frcfiles(nc%ifile),&
        &'set_frc_data :: ', vtimes(it1), vtimes(it2), modtime,&
        &". time interpolation_error"
        call error_log%raise_global(&
        &context=module_name//"/"//sr_name,&
        &info=error_info)
      endif
    else
      if (do_interp) var1d = nc%vdata(:,1,it1)
    endif
  end subroutine set_frc_data_1d  !]
! ----------------------------------------------------------------------
  subroutine set_frc_data_2d(nc,var2d,obry,interp)  ![
    implicit none
    character(len=15) :: sr_name="set_frc_data_2d"
    ! input/outputs
    type(ncforce),      intent(inout) :: nc    ! derived type containing all neccesary supporting data
    real(kind=8),dimension(:,:),intent(inout) :: var2d ! time interpolated forcing data (left as is when interp=.false.)
    integer(kind=4),optional,   intent(in)    :: obry  ! bry=1, suppress terminal info, bry=2 display boundary
    logical,optional,intent(in) :: interp        ! .false.: refresh the data slots only
                                                 ! (a collective read under PARALLEL_IO),
                                                 ! leaving var2d unset

    ! local
    real(kind=8)    :: cff1,cff2  ! for time interpolations
    real(kind=8)    :: modtime    ! model time
    real(kind=8)    :: dummy_modtime=0  ! a dummy variable that does nothing
    logical :: d1
    integer(kind=4) :: bry
    logical :: do_interp

    integer(kind=4)           :: it1,it2
    logical :: first_fill     ! filling both slots for the first time (see frc_restart_exact)
    real(kind=8),dimension(2) :: vtimes

    if (nc%missing) then
      var2d = 0._8
      return
    endif

    d1 = .false.

    if (present(obry)) then
      bry = obry
    else
      bry = 0
    endif

    if (frc_time == 'current') then
      modtime = tdays
    elseif (frc_time == '1/2 fwd') then
      modtime = tdays + 0.5_8*dt*sec2day
    elseif (frc_time == 'forward') then
      modtime = tdays + dt*sec2day
    endif

    it1 = nc%it1
    it2 = nc%it2

    if (nc%times(it2) < modtime) then  ! need to refresh data

      first_fill = (nc%ifile == 0)
      if (first_fill) then      ! the first time, we need to fill both slots
        call fill_frc_slice(nc,modtime,it1,d1,bry,first_fill=first_fill)
      else ! cycle it1,it2 between 1 and 2
        it1 = mod(it1,2) + 1
        it2 = mod(it2,2) + 1
      endif

      call fill_frc_slice(nc,modtime,it2,d1,bry,first_fill=first_fill)
      ! If (new irec) is greater than (old irec-1), this means we skipped one or more
      ! forcing entries. Then we need to also do fill_frc_slice for it1,
      ! and we will read in the greatest irec that is less than (new irec)
      if (irec_stride > 1) then

        if ((ifile_stride == 0) .or. (nc%irec>2)) then
          nc%irec = nc%irec-2
        else
          nc%ifile = nc%ifile-1
          nc%irec = ifile_max_recs(nc%ifile) + nc%irec - 2
        endif

        call fill_frc_slice(nc,dummy_modtime,it1,d1,bry)

      endif
    endif

    nc%it1 = it1
    nc%it2 = it2

    ! Temporal interpolation
    do_interp = .true.
    if (present(interp)) do_interp = interp
    if (nc%time_interpolation) then
      vtimes  = nc%times
      cff1=( vtimes(it2)-modtime )/( vtimes(it2)-vtimes(it1) )
      cff2=( modtime-vtimes(it1) )/( vtimes(it2)-vtimes(it1) )

      if (do_interp) var2d = cff1*nc%vdata(:,:,it1) + cff2*nc%vdata(:,:,it2)

      if (vtimes(it1)>modtime+dt.or.vtimes(it2)<modtime-dt) then
        write(error_info,*) 'set_frc_data :: ', nc%vname,frcfiles(nc%ifile),&
        &'set_frc_data :: ', vtimes(it1), vtimes(it2), modtime,&
        &". time interpolation_error"
        call error_log%raise_global(&
        &context=module_name//"/"//sr_name,&
        &info=error_info)
      endif
    else
      if (do_interp) var2d = nc%vdata(:,:,it1)
    endif
  end subroutine set_frc_data_2d  !]
! ----------------------------------------------------------------------
  subroutine set_frc_data_3d(nc,var3d,obry,gtype)  ![
    implicit none
    character(len=15) :: sr_name = "set_frc_data_3d"
! input/outputs

    type(ncforce3d),      intent(inout) :: nc    ! derived type containing all neccesary supporting data
    real(kind=8),dimension(:,:,:),intent(out)   :: var3d ! time interpolated forcing data
    integer(kind=4),optional,   intent(in)    :: obry  ! bry=1, suppress terminal info, bry=2 display boundary
    character(len=1),optional,  intent(in)    :: gtype ! horizontal grid of the field: 'r' (default), 'u' or 'v'

    ! local
    real(kind=8)    :: cff1,cff2  ! for time interpolations
    real(kind=8)    :: modtime    ! model time
    real(kind=8)    :: dummy_modtime=0  ! a dummy variable that does nothing
    integer(kind=4) :: bry
    integer(kind=4) :: kk      ! level of vdata returned when nc%klev > 0
    character(len=1) :: gt

    integer(kind=4)           :: it1,it2
    logical :: first_fill     ! filling both slots for the first time (see frc_restart_exact)
    real(kind=8),dimension(2) :: vtimes

    ! nc%klev > 0: the level of vdata returned, 1 when vdata holds only that level
    ! (read alone, see fill_frc_slice_aux3d), klev when it holds them all
    kk = 0
    if (nc%klev > 0) then
      if (size(nc%vdata,3) == 1) then
        kk = 1
      elseif (size(nc%vdata,3) >= nc%klev) then
        kk = nc%klev
      else
        call error_log%raise_global(context=module_name//"/"//sr_name,&
        &info="'"//trim(nc%vname)//"': vdata holds neither one level nor level klev")
        call error_log%abort_check()
      endif
    endif

    if (present(obry)) then
      bry = obry
    else
      bry = 0
    endif

    gt = 'r'
    if (present(gtype)) gt = gtype

    if (frc_time == 'current') then
      modtime = tdays
    elseif (frc_time == '1/2 fwd') then
      modtime = tdays + 0.5_8*dt*sec2day
    elseif (frc_time == 'forward') then
      modtime = tdays + dt*sec2day
    endif

    it1 = nc%it1
    it2 = nc%it2

    if (nc%times(it2) < modtime) then  ! need to refresh data

      first_fill = (nc%ifile == 0)
      if (first_fill) then      ! the first time, we need to fill both slots
        call fill_frc_slice_aux3d(nc,modtime,it1,bry,gtype=gt,first_fill=first_fill)
      else ! cycle it1,it2 between 1 and 2
        it1 = mod(it1,2) + 1
        it2 = mod(it2,2) + 1
      endif

      call fill_frc_slice_aux3d(nc,modtime,it2,bry,gtype=gt,first_fill=first_fill)

      ! If (new irec) is greater than (old irec-1), this means we skipped one or more
      ! forcing entries. Then we need to also do fill_frc_slice for it1,
      ! and we will read in the greatest irec that is less than (new irec)
      if (irec_stride > 1) then

        if ((ifile_stride == 0) .or. (nc%irec>2)) then
          nc%irec = nc%irec-2
        else
          nc%ifile = nc%ifile-1
          nc%irec = ifile_max_recs(nc%ifile) + nc%irec - 2
        endif

        call fill_frc_slice_aux3d(nc,dummy_modtime,it1,bry,gtype=gt)

      endif
    endif

    nc%it1 = it1
    nc%it2 = it2
    ! Temporal interpolation
    if (nc%time_interpolation) then
      vtimes  = nc%times
      cff1=( vtimes(it2)-modtime )/( vtimes(it2)-vtimes(it1) )
      cff2=( modtime-vtimes(it1) )/( vtimes(it2)-vtimes(it1) )
      if (nc%klev > 0) then
        var3d(:,:,1) = cff1*nc%vdata(:,:,kk,it1) + cff2*nc%vdata(:,:,kk,it2)
      else
        var3d = cff1*nc%vdata(:,:,:,it1) + cff2*nc%vdata(:,:,:,it2)
      endif

      if (vtimes(it1)>modtime+dt.or.vtimes(it2)<modtime-dt) then
        write(error_info,*) 'set_frc_data :: ', nc%vname,frcfiles(nc%ifile),&
        &'set_frc_data :: ', vtimes(it1), vtimes(it2), modtime,&
        &". time interpolation error"
        call error_log%raise_global(&
        &context=module_name//"/"//sr_name,&
        &info=error_info)
      endif
    else
      if (nc%klev > 0) then
        var3d(:,:,1) = nc%vdata(:,:,kk,it1)
      else
        var3d = nc%vdata(:,:,:,it1)
      endif
    endif
  end subroutine set_frc_data_3d  !]
! ----------------------------------------------------------------------
  subroutine set_frc_step_record(nc,var3d,gtype)  ![
    ! The one record of a 3-D variable that is stamped with the start of the
    ! current step (tdays), with no time interpolation: the offline replay of
    ! the per-step fields (offline_read_step_fields). nc%vdata has one time slot.
    ! set_frc_data would need a record after the target time (the last step has
    ! none), so the search asks for the first record after tdays minus a quarter
    ! step and then requires that record to be at tdays within a quarter step.
    ! The search goes on from the record read last, across the files of frcfiles.
    ! The caller has set pio_gtype and opens/closes the PIO file around the reads.
    implicit none
    character(len=19) :: sr_name = "set_frc_step_record"
    type(ncforce3d),            intent(inout) :: nc
    real(kind=8),dimension(:,:,:),intent(out) :: var3d
    character(len=1), optional, intent(in)    :: gtype ! horizontal grid of the field: 'r' (default), 'u' or 'v'
    real(kind=8)     :: modtime, tol
    character(len=1) :: gt
    character(len=512) :: msg

    gt = 'r'
    if (present(gtype)) gt = gtype
    tol = 0.25_8*dt*sec2day
    modtime = tdays - tol

    ! find_new_record's first-search branch wants a record before the target:
    ! start at the first file, before its first record
    if (nc%ifile == 0) then
      nc%ifile = 1
      nc%irec  = 0
    endif

    call fill_frc_slice_aux3d(nc,modtime,1,1,gtype=gt)   ! bry = 1: no log line per read

    if (abs(nc%times(1) - tdays) > tol) then
      write(msg,'(A,F16.6,A,F16.6,A)') "'"//trim(nc%vname)//"': no record at the start of the step, t =",&
      &tdays*86400._8, ' s; the first record after it is at t =', nc%times(1)*86400._8,&
      &' s (the per-step file must hold a record for every step start of the run)'
      call error_log%raise_global(context=module_name//"/"//sr_name, info=trim(msg))
    endif
    call error_log%abort_check()

    var3d = nc%vdata(:,:,:,1)

  end subroutine set_frc_step_record  !]

  subroutine set_frc_step_record_2d(nc,var2d,gtype)  ![
    ! The 2-D counterpart of set_frc_step_record, through the surface slice reader (which
    ! exchanges the halos itself): the record of nc%vname stamped with the start of the step,
    ! same rule (first record after tdays minus a quarter step, which must be within a quarter step of tdays).
    ! nc%vdata is allocated as for set_frc_data_surf (the reader fills slot 1).
    implicit none
    character(len=22) :: sr_name = "set_frc_step_record_2d"
    type(ncforce),                 intent(inout) :: nc
    real(kind=8),dimension(1-bf:nx+bf,1-bf:ny+bf),intent(out) :: var2d
    character(len=1),              intent(in)    :: gtype
    real(kind=8)     :: tol
    character(len=512) :: msg

    tol = 0.25_8*dt*sec2day
    if (nc%ifile == 0) then
      nc%ifile = 1
      nc%irec  = 0
    endif

    call fill_frc_slice_surf(nc,tdays-tol,1,gtype,quiet=.true.)

    if (abs(nc%times(1) - tdays) > tol) then
      write(msg,'(A,F16.6,A,F16.6,A)') "'"//trim(nc%vname)//"': no record at the start of the step, t =",&
      &tdays*86400._8, ' s; the first record after it is at t =', nc%times(1)*86400._8,&
      &' s (the per-step file must hold a record for every step start of the run)'
      call error_log%raise_global(context=module_name//"/"//sr_name, info=trim(msg))
    endif
    call error_log%abort_check()

    var2d = nc%vdata(:,:,1)

  end subroutine set_frc_step_record_2d  !]

  subroutine set_frc_data_surf(nc,var2d,gtype)  ![
    implicit none
    ! Specifically for 2-dimensional surface forcing data
    ! Deals with u,v, or rho-grids and performs a mpi exchange if needed
    ! vdata must be allocated with the same 'standard' 2D size as var2d
    character(len=17) :: sr_name = "set_frc_data_surf"
    ! input/outputs
    type(ncforce)                        ,intent(inout):: nc    ! Derived type containing all neccesary supporting dat
    real(kind=8),dimension(1-bf:nx+bf,1-bf:ny+bf),intent(out)  :: var2d ! time interpolated forcing data
    character(len=1)                     ,intent(in)   :: gtype ! 'u','v','r'

    ! local
    real(kind=8)    :: cff1,cff2  ! for time interpolations
    real(kind=8)    :: modtime    ! model time
    real(kind=8)    :: dummy_modtime=0  ! a dummy variable that does nothing
    logical :: d1
    integer(kind=4) :: bry

    integer(kind=4)           :: it1,it2
    logical :: first_fill     ! filling both slots for the first time (see frc_restart_exact)
    real(kind=8),dimension(2) :: vtimes

    if (nc%missing) then
      var2d = 0._8
      return
    endif

    d1 = .false.

    if (frc_time == 'current') then
      modtime = tdays
    elseif (frc_time == '1/2 fwd') then
      modtime = tdays + 0.5_8*dt*sec2day
    elseif (frc_time == 'forward') then
      modtime = tdays + dt*sec2day
    endif

    it1 = nc%it1
    it2 = nc%it2

    if (nc%times(it2) < modtime) then  ! need to refresh data

      first_fill = (nc%ifile == 0)
      if (first_fill) then      ! the first time, we need to fill both slots
        call fill_frc_slice_surf(nc,modtime,it1,gtype,first_fill=first_fill)
      else ! cycle it1,it2 between 1 and 2
        it1 = mod(it1,2) + 1
        it2 = mod(it2,2) + 1
      endif

      call fill_frc_slice_surf(nc,modtime,it2,gtype,first_fill=first_fill)

      ! If (new irec) is greater than (old irec-1), this means we skipped one or more
      ! forcing entries. Then we need to also do fill_frc_slice for it1,
      ! and we will read in the greatest irec that is less than (new irec)
      if (irec_stride > 1) then

        if ((ifile_stride == 0) .or. (nc%irec>2)) then
          nc%irec = nc%irec-2
        else
          nc%ifile = nc%ifile-1
          nc%irec = ifile_max_recs(nc%ifile) + nc%irec - 2
        endif

        call fill_frc_slice_surf(nc,dummy_modtime,it1,gtype)

      endif
    endif

    nc%it1 = it1
    nc%it2 = it2

    if (nc%missing) then   ! found absent by the fill above (first call)
      var2d = 0._8
      return
    endif

    ! Temporal interpolation
    ! surf_flux's interp_missing_sensitivity recomputes modtime and cff1/cff2
    ! for ddic_dco2: keep its copy in step with any change here
    if (nc%time_interpolation) then
      vtimes  = nc%times
      cff1=( vtimes(it2)-modtime )/( vtimes(it2)-vtimes(it1) )
      cff2=( modtime-vtimes(it1) )/( vtimes(it2)-vtimes(it1) )

      var2d = cff1*nc%vdata(:,:,it1) + cff2*nc%vdata(:,:,it2)

      if (vtimes(it1)>modtime+dt.or.vtimes(it2)<modtime-dt) then
        write(error_info,*) 'set_frc_data :: ', nc%vname,frcfiles(nc%ifile),&
        &'set_frc_data :: ', vtimes(it1), vtimes(it2), modtime,&
        &". time interpolation error"
        call error_log%raise_global(&
        &context=module_name//"/"//sr_name,&
        &info=error_info)
      endif
    else
      var2d = nc%vdata(:,:,it1)
    endif

  end subroutine set_frc_data_surf  !]
! ----------------------------------------------------------------------
  subroutine find_new_record(vname,tname,time,ifile,irec,vtime,ungridded_filename,allow_missing,var_absent,first_fill,&
  &hint,convert_units) ![
    ! Finds the index for the filename and record number of the first record
    ! with a time that is larger than the model time. It will stores
    ! the corresponding time of the record in vtime.

    ! When called for the first time, it will find the last record with a
    ! time smaller than the model time.
    implicit none
    character(len=16) :: sr_name = "find_new_record"
    ! input/output
    character(len=*)              ,intent(in)   :: vname   ! name of the variable
    character(len=*)              ,intent(in)   :: tname   ! name of the corresponding time
    real(kind=8)                          ,intent(in)   :: time    ! target time
    integer(kind=4)                       ,intent(inout):: ifile   ! index for file name in list
    integer(kind=4)                       ,intent(inout):: irec    ! variable record entry
    real(kind=8)                          ,intent(out)  :: vtime   ! read in variable time
    character(len=*), optional    ,intent(in)   :: ungridded_filename ! If this variable is present,
    ! read this file only on the head node.
    ! It is assumed that this function is only being called on
    ! local
    logical, optional             ,intent(in)   :: allow_missing ! if .true., absent var is not fatal
    logical, optional             ,intent(out)  :: var_absent    ! .true. if var was not in any file
    logical, optional             ,intent(in)   :: first_fill    ! set_frc_data is filling both slots for the first time
    character(len=*), optional    ,intent(in)   :: hint          ! appended to the error if the var is in no file
    logical, optional             ,intent(in)   :: convert_units ! record times in days, from the 'units' of tname
    real(kind=8)    :: time_old
    logical :: found_var                ! is variable in file
    logical :: found_rec                ! is correct record found of var
    logical :: found_var_ever           ! if variable was found in any previous files
    logical :: allow_miss
    logical :: to_days                  ! convert_units
    integer(kind=4) :: nfiles                   ! number of files to search
    integer(kind=4) :: irec_old, ifile_old
    integer(kind=4) :: max_recs                 ! total variable records in file
    integer(kind=4) :: islot, itax              ! cache slot of the file and of its time variable
    real(kind=8)    :: cycle_length             ! cyclical data
    logical :: first                    ! first time call for this variable
    logical :: exact_rst                ! initial search of an exact restart (see frc_restart_exact)
    logical :: rst_pair                 ! the restart file holds this variable's pair
    real(kind=8)    :: rst_t2           ! and the time of its second record

    allow_miss = .false.
    if (present(allow_missing)) allow_miss = allow_missing
    if (present(var_absent)) var_absent = .false.
    to_days = .false.
    if (present(convert_units)) to_days = convert_units
    exact_rst = .false.
    if (present(first_fill)) then
      if (first_fill) exact_rst = frc_restart_exact
    endif
    rst_pair = .false. ; rst_t2 = 0._8
    if (exact_rst) call frc_rst_pair(vname, rst_pair, rst_t2)

    if (ifile==0) then                                             ! first time for this variable
      first = .true.
      ifile = 1
      irec_old  = 0
      ifile_old = 0
    else
      first = .false.
    endif

    found_rec      = .false.
    found_var_ever = .false.

    ! An ungridded variable lives in its one named file, which need not be
    ! listed in frcfiles: search that file once, whatever max_frc is (with
    ! frcfiles empty the loop used to end before it started).
    nfiles = max_frc
    if (present(ungridded_filename)) nfiles = 1

    irec_stride = 0
    ifile_stride = 0
    do while (.not.found_rec .and. ifile <= nfiles)                ! while record not found & still more files to chec

      found_var = .false.                                          ! reset for new file
      if (present(ungridded_filename)) then
        islot = frc_meta_slot(ifile, ungridded_filename)
      else
        islot = frc_meta_slot(ifile)
      end if

      if (frc_file_has_var(islot, vname)) then                     ! variable found, now check if file times contain m

        found_var      = .true.
        found_var_ever = .true.

        itax = frc_time_axis_index(islot, tname, to_days)          ! time values and cycle_length, read once
        ! Check if the time has a cycle length
        if (frc_meta(islot)%tax(itax)%cyclic) then
          cycle_length = frc_meta(islot)%tax(itax)%cycle_length
          call find_new_record_cycle(frc_meta(islot)%tax(itax)%t,time,irec,vtime,cycle_length,first,exact_rst)
          found_rec = .true.
        else                                                       ! non-cyclical var won't have attribute
          cycle_length = -1
        endif

        ! Number of records in file
        max_recs = size(frc_meta(islot)%tax(itax)%t)
        if (.not. present(ungridded_filename)) ifile_max_recs(ifile) = max_recs  ! frcfiles(ifile) only
        do while (irec<max_recs .and. .not. found_rec)             ! Search through the records until correct time is

          irec_stride = irec_stride+1
          irec=irec+1
          vtime = frc_meta(islot)%tax(itax)%t(irec)

          if (rst_pair) then                                       ! the restart file's pair
            if (rst_t2 >= time) then                               ! (the first search returns the record before)
              found_rec = vtime >= rst_t2
            else                                                   ! past it: the continuous run's refresh
              found_rec = vtime > time
            endif
          else
          found_rec = vtime>time                                   ! correct time
          if (vtime==time .and. exact_rst) then                   ! see frc_restart_exact
            if (.not. first) then
              found_rec = .true.
            elseif (irec_old > 0) then                             ! an earlier record exists
              found_rec = .true.
            endif
          endif
          endif
          if (.not. found_rec) then                                ! not yet
            irec_old = irec
            ifile_old = ifile                                      ! only needed initially. See label (A)
            time_old = vtime
          endif

        enddo                                                      ! while not found and irec<nrecs

      endif                                                        ! found var in file

      if (.not.found_rec) then                                     ! correct record not found, try next file
        ifile_stride = ifile_stride+1
        ifile = ifile+1
        irec = 0                                                   ! Reset irec for new file
        if (present(ungridded_filename)) then
          ! An optional variable that is simply absent from the file is not an
          ! error: stop searching so the found_var_ever check below can return
          ! var_absent. raise_from_rank only logs, so raising here would still
          ! abort the run at the next abort_check(). End the search through the
          ! loop condition rather than 'exit'.
          if (allow_miss .and. .not.found_var_ever) then
            ifile = nfiles + 1
          else
            write(error_info, *)&
            &'find_new_record: Ran out of time records ',&
            &'for ', vname, ' in single file ', ungridded_filename
            call error_log%raise_from_rank(&
            &context=module_name//"/"//sr_name,&
            &info=error_info)
          endif
        endif
      endif

    enddo                            ! search through files: while .not. found_rec .and. ifile<=nfiles.


    if (.not. found_var_ever) then
      if (allow_miss) then
        if (present(var_absent)) var_absent = .true.
        ifile = 0
        irec = 0
        vtime = 0._8
        return
      endif
      write(error_info, *)&
      &'Could not find var: ', trim(vname), ' in forcing files.'
      if (present(hint)) then
        if (len_trim(hint) > 0) error_info = trim(error_info)//' '//trim(hint)
      endif
      call error_log%raise_from_rank(&
      &context=module_name//"/"//sr_name,&
      &info=error_info)
    endif

    if (.not. found_rec) then
      write(error_info, *)&
      &'Ran out of time records for ',&
      &vname
      call error_log%raise_from_rank(&
      &context=module_name//"/"//sr_name,&
      &info=error_info)
    endif
    if (first) then  ! Handle initital timestep. Need vtime < model_time. As per (A) above.

      ! find_new_rec_cycle deals internally with this
      if(cycle_length<0) then     ! not cyclical data
        if (irec==1) then         ! model time between input files.
          ifile = ifile_old
        endif
        irec = irec_old
        vtime = time_old
      endif
    endif ! Handle initital timestep.

    if (irec==0) then
      write(error_info, *)&
      &'First available forcing record is past current time for var: ',&
      &vname
      call error_log%raise_from_rank(&
      &context=module_name//"/"//sr_name,&
      &info=error_info)
    endif
  end subroutine find_new_record  !]
! ----------------------------------------------------------------------
  subroutine find_new_record_cycle(tim,time,irec,vtime,cycle_length,first,exact_rst) ![
    ! Find the first record that has vtime>time, or if it's
    ! the first time calling, the record preceeding that one.
    implicit none
    character(len=22) :: sr_name = "find_new_record_cycle"
    ! input/output
    real(kind=8),dimension(:)             ,intent(in)  :: tim  ! all values of the time variable
    real(kind=8)                          ,intent(in)  :: time ! target time
    integer(kind=4)                       ,intent(out) :: irec ! correct record number
    real(kind=8)                          ,intent(out) :: vtime! correct record time
    real(kind=8)                          ,intent(in)  :: cycle_length
    logical                       ,intent(in)  :: first
    logical                       ,intent(in)  :: exact_rst   ! see frc_restart_exact

    ! local
    integer(kind=4)                       :: icycle,max_rec

    ! Number of records in file
    max_rec = size(tim)

    icycle = floor((time - tim(max_rec))/cycle_length) + 1

    do irec = 1,max_rec
      vtime = tim(irec) + icycle*cycle_length
      if (vtime>time) then
        exit
      endif
      if (vtime==time .and. exact_rst) exit                   ! see frc_restart_exact
    enddo

    if (first) then
      irec = irec-1;
      if (irec==0) then
        icycle = icycle-1
        irec = max_rec
      endif
      vtime = tim(irec) + icycle*cycle_length
    endif

  end subroutine find_new_record_cycle !]
! ----------------------------------------------------------------------
  function frc_meta_slot(ifile, ungridded_filename) result(islot) ![
    ! Slot of the metadata cache for frcfiles(ifile), or for the named
    ! ungridded file when ungridded_filename is present.
    implicit none
    integer(kind=4), intent(in)             :: ifile
    character(len=*), optional, intent(in)  :: ungridded_filename
    integer(kind=4) :: islot
    type(frc_file_meta), allocatable :: grown(:)
    integer(kind=4) :: k

    if (.not. allocated(frc_meta)) then
      allocate(frc_meta(max_frc + 4))
      frc_meta(1:max_frc)%fname = frcfiles(1:max_frc)
      n_frc_meta = 0
    endif

    if (.not. present(ungridded_filename)) then
      islot = ifile
      return
    endif

    do k = max_frc + 1, max_frc + n_frc_meta
      if (trim(frc_meta(k)%fname) == trim(ungridded_filename)) then
        islot = k
        return
      endif
    enddo
    if (max_frc + n_frc_meta == size(frc_meta)) then
      allocate(grown(2*size(frc_meta)))
      grown(1:size(frc_meta)) = frc_meta
      call move_alloc(grown, frc_meta)
    endif
    n_frc_meta = n_frc_meta + 1
    islot = max_frc + n_frc_meta
    frc_meta(islot)%fname = ungridded_filename

  end function frc_meta_slot !]
! ----------------------------------------------------------------------
  function frc_file_has_var(islot, vname) result(has_var) ![
    ! Is vname a variable of the file in cache slot islot? The first call for
    ! a file records the names of all its variables.
    implicit none
    character(len=16) :: sr_name = "frc_file_has_var"
    integer(kind=4), intent(in)  :: islot
    character(len=*), intent(in) :: vname
    logical :: has_var
    integer(kind=4) :: ncid, ierr, nvars, iv, read_size

    has_var = .false.
    if (.not. frc_meta(islot)%loaded) then
      read_size = frc_meta_read_size                 ! chunksize is intent(inout): pass a copy
      ierr = nf90_open(frc_meta(islot)%fname, nf90_nowrite, ncid, chunksize=read_size)
      if (ierr/=nf90_noerr) then
        call error_log%check_netcdf_status(&
        &netcdf_status=ierr,&
        &context=module_name//"/"//sr_name,&
        &info=("error opening "//trim(frc_meta(islot)%fname)))
        return                                   ! not cached: the next search reports it again
      endif
      ierr = nf90_inquire(ncid, nVariables=nvars)
      allocate(frc_meta(islot)%vnames(nvars))
      do iv = 1, nvars
        ierr = nf90_inquire_variable(ncid, iv, name=frc_meta(islot)%vnames(iv))
      enddo
      ierr = nf90_close(ncid)
      allocate(frc_meta(islot)%tax(0))
      frc_meta(islot)%loaded = .true.
    endif

    has_var = any(frc_meta(islot)%vnames == trim(vname))

  end function frc_file_has_var !]
! ----------------------------------------------------------------------
  function frc_time_axis_index(islot, tname, to_days) result(itax) ![
    ! Index into frc_meta(islot)%tax of the time variable tname: on the first
    ! call for this file and tname, read all its values and its cycle_length
    ! attribute. Errors are raised as the element-wise search raised them; the
    ! entry then has no records, and the run aborts at the next abort_check.
    ! With to_days the entry holds the times (and cycle_length) in days, from the
    ! variable's 'units' attribute; it is a separate entry from the unconverted
    ! one of the same tname, so the two kinds of request never share values.
    implicit none
    character(len=19) :: sr_name = "frc_time_axis_index"
    integer(kind=4), intent(in)  :: islot
    character(len=*), intent(in) :: tname
    logical,          intent(in) :: to_days
    integer(kind=4) :: itax
    type(frc_time_axis), allocatable :: grown(:)
    integer(kind=4) :: ncid, tid, ierr, nrec, n, read_size
    integer(kind=4), dimension(1) :: dimids
    real(kind=8) :: tscale

    n = size(frc_meta(islot)%tax)
    do itax = 1, n
      if (trim(frc_meta(islot)%tax(itax)%tname) == trim(tname) .and.&
      &   (frc_meta(islot)%tax(itax)%in_days .eqv. to_days)) return
    enddo

    allocate(grown(n+1))
    grown(1:n) = frc_meta(islot)%tax
    call move_alloc(grown, frc_meta(islot)%tax)
    itax = n + 1
    frc_meta(islot)%tax(itax)%tname = tname
    frc_meta(islot)%tax(itax)%in_days = to_days

    read_size = frc_meta_read_size                   ! chunksize is intent(inout): pass a copy
    ierr = nf90_open(frc_meta(islot)%fname, nf90_nowrite, ncid, chunksize=read_size)
    if (ierr/=nf90_noerr) then
      call error_log%check_netcdf_status(&
      &netcdf_status=ierr,&
      &context=module_name//"/"//sr_name,&
      &info=("error opening "//trim(frc_meta(islot)%fname)))
      allocate(frc_meta(islot)%tax(itax)%t(0))
      return
    endif
    ierr = nf90_inq_varid(ncid,tname,tid)                      ! get time ID
    if (ierr/=nf90_noerr) then
      call error_log%check_netcdf_status(netcdf_status=ierr,&
      &context=module_name//"/"//sr_name,&
      &info="error searching for "//tname)
      allocate(frc_meta(islot)%tax(itax)%t(0))
      ierr = nf90_close(ncid)
      return
    end if
    ! Check if the time has a cycle length
    ierr=nf90_get_att(ncid, tid, 'cycle_length', frc_meta(islot)%tax(itax)%cycle_length)
    if (ierr==nf90_noerr) then
      frc_meta(islot)%tax(itax)%cyclic = .true.
    elseif (ierr==nf90_enotatt) then                           ! non-cyclical var won't have attribute
      frc_meta(islot)%tax(itax)%cyclic = .false.               ! nf90_enotatt = attribute not found
      frc_meta(islot)%tax(itax)%cycle_length = -1._8
    else                   ! any other netcdf error is a problem.
      call error_log%check_netcdf_status(netcdf_status=ierr,&
      &context=module_name//"/"//sr_name,&
      &info="error getting cycle_length attribute")
    endif

    ! Number of records in file, and all their times
    ierr = nf90_inquire_variable(ncid,tid, dimids = dimids)
    ierr = nf90_inquire_dimension(ncid, dimids(1), len=nrec)
    allocate(frc_meta(islot)%tax(itax)%t(nrec))
    ierr = nf90_get_var(ncid, tid, frc_meta(islot)%tax(itax)%t)
    if (ierr/=nf90_noerr) then
      call error_log%check_netcdf_status(netcdf_status=ierr,&
      &context=module_name//"/"//sr_name,&
      &info="error reading "//trim(tname)//" from "//trim(frc_meta(islot)%fname))
    end if
    if (to_days) then
      tscale = time_scale_to_days(ncid, tid, tname, frc_meta(islot)%fname)
      frc_meta(islot)%tax(itax)%t = frc_meta(islot)%tax(itax)%t*tscale
      if (frc_meta(islot)%tax(itax)%cyclic)&
      &frc_meta(islot)%tax(itax)%cycle_length = frc_meta(islot)%tax(itax)%cycle_length*tscale
    endif
    ierr = nf90_close(ncid)

  end function frc_time_axis_index !]
! ----------------------------------------------------------------------
  function time_scale_to_days(ncid, tid, tname, fname) result(scale) ![
    ! Factor that takes the values of time variable tid (name tname) of the open
    ! file ncid to days, from its 'units' attribute: 'seconds since ...' ->
    ! 1/86400, 'hours since ...' -> 1/24, 'days since ...' -> 1. ROMS forcing
    ! times are in days, saved ROMS output carries ocean_time in seconds. A
    ! missing or other units attribute is an error (fname, if given, names the
    ! file in it).
    implicit none
    character(len=18) :: sr_name = "time_scale_to_days"
    integer(kind=4), intent(in)           :: ncid, tid
    character(len=*), intent(in)          :: tname
    character(len=*), intent(in), optional :: fname
    real(kind=8) :: scale
    integer(kind=4) :: ierr
    character(len=128) :: units

    scale = 1._8
    units = ''
    ierr = nf90_get_att(ncid, tid, 'units', units)
    if (ierr == nf90_noerr) then
      units = adjustl(units)
      if (units(1:6) == 'second') then
        scale = 1._8/86400._8
        return
      elseif (units(1:4) == 'hour') then
        scale = 1._8/24._8
        return
      elseif (units(1:3) == 'day') then
        return
      endif
      write(error_info,*) 'time variable ', trim(tname), ' has units "', trim(units),&
      &'": expected seconds, hours or days since ...'
    else
      write(error_info,*) 'time variable ', trim(tname), ' has no units attribute'
    endif
    if (present(fname)) error_info = trim(error_info)//' in file '//trim(fname)
    call error_log%raise_from_rank(&
    &context=module_name//"/"//sr_name,&
    &info=error_info)

  end function time_scale_to_days !]
! ----------------------------------------------------------------------
  function frc_read_ncid(fname) result(ncid) ![
    ! netCDF id of fname, opened read-only and kept open across records (see
    ! open_frc_name). A file that cannot be opened is reported, not kept,
    ! and -1 is returned.
    implicit none
    character(len=13) :: sr_name = "frc_read_ncid"
    character(len=*), intent(in) :: fname
    integer(kind=4) :: ncid
    integer(kind=4) :: k, kfree, ierr

    open_frc_clock = open_frc_clock + 1
    do k = 1, max_open_frc
      if (open_frc_ncid(k) >= 0 .and. trim(open_frc_name(k)) == trim(fname)) then
        open_frc_used(k) = open_frc_clock
        ncid = open_frc_ncid(k)
        return
      endif
    enddo

    kfree = minloc(open_frc_used, dim=1)        ! an unused slot (0) or the least recently used
    if (open_frc_ncid(kfree) >= 0) ierr = nf90_close(open_frc_ncid(kfree))
    open_frc_ncid(kfree) = -1
    open_frc_used(kfree) = 0
    open_frc_name(kfree) = ''

    ierr = nf90_open(fname, nf90_nowrite, ncid, cache_size=frc_chunk_cache)
    if (ierr /= nf90_noerr) then
      call error_log%check_netcdf_status(&
      &netcdf_status=ierr,&
      &context=module_name//"/"//sr_name,&
      &info=("error opening "//trim(fname)))
      ncid = -1
      return
    endif
    open_frc_name(kfree) = fname
    open_frc_ncid(kfree) = ncid
    open_frc_used(kfree) = open_frc_clock

  end function frc_read_ncid !]
! ----------------------------------------------------------------------
  subroutine close_frc_read_files ![
    ! Close the files kept open by frc_read_ncid (at the end of the run).
    ! Nothing to do when none is open (e.g. on ranks > 0 under PARALLEL_IO).
    implicit none
    integer(kind=4) :: k, ierr

    do k = 1, max_open_frc
      if (open_frc_ncid(k) >= 0) ierr = nf90_close(open_frc_ncid(k))
      open_frc_ncid(k) = -1
      open_frc_used(k) = 0
      open_frc_name(k) = ''
    enddo

  end subroutine close_frc_read_files !]
! ----------------------------------------------------------------------
  subroutine abort_if_no_frc_record(ifile,irec,vname,sr_name,check_file) ![
    ! find_new_record only records its failures ("First available forcing
    ! record is past current time", "Ran out of time records", "Could not
    ! find var") in the error log and leaves irec=0 and ifile=0 (or
    ! ifile>max_frc). Stop here, before the caller opens frcfiles(ifile):
    ! with PARALLEL_IO that open aborts every rank with PIO's misleading
    ! "Invalid file name (e.g., path name too long)" and the recorded message
    ! is never printed; the serial path fails later with "Not a valid ID".
    !
    ! Under PARALLEL_IO only rank 0 ran find_new_record and holds the message,
    ! so rank 0 prints and aborts while the other ranks park in a barrier
    ! until its MPI_Abort takes the job down. With gather_errors_on_main_rank
    ! abort_check is collective and every rank calls it instead.
    use param, only: ocean_grid_comm
    use mpi_f08, only: MPI_Barrier
    use error_handling_mod, only: gather_errors_on_main_rank
    implicit none

    ! input
    integer(kind=4), intent(in) :: ifile, irec
    character(len=*), intent(in) :: vname   ! forcing variable being read
    character(len=*), intent(in) :: sr_name ! calling routine, for the log context
    logical, intent(in) :: check_file       ! .false. for ungridded data (fixed file)

    ! local
    integer(kind=4) :: ierr

    if (irec >= 1) then
      if (.not. check_file) return
      if (ifile >= 1 .and. ifile <= max_frc) return
    endif

    if (mynode == 0 .and. .not. error_log%abort_requested) then
      write(error_info, *) 'no usable forcing record for ', trim(vname)
      call error_log%raise_from_rank(&
      &context=module_name//"/"//sr_name,&
      &info=error_info)
    endif

    if (gather_errors_on_main_rank) then
      call error_log%abort_check()
    elseif (mynode == 0) then
      call error_log%abort_check()
    else
      call MPI_Barrier(ocean_grid_comm, ierr)  ! wait to be killed by rank 0's abort
    endif

  end subroutine abort_if_no_frc_record !]
! ----------------------------------------------------------------------
  subroutine fill_frc_slice_aux(nc,modtime,it,d1,bry,first_fill) ![
    ! Fill a time slice of forcing data, not surface forcing

    use param, only: ocean_grid_comm
    use mpi_f08, only: mpi_double_precision, mpi_integer, mpi_bcast, mpi_barrier,&
    &mpi_logical

    implicit none
    character(len=19) :: sr_name = "fill_frc_slice_aux"
    ! input/outputs
    type(ncforce)      ,intent(inout) :: nc      ! derived type containing all neccesary supporting data
    real(kind=8)               ,intent(in)    :: modtime ! current time of the model
    integer(kind=4)            ,intent(in)    :: it      ! index (1 or 2) of the forcing data
    logical            ,intent(in)    :: d1      ! 1 or 2 dimensional forcing data
    integer(kind=4)            ,intent(in)    :: bry     ! suppress terminal output of boundary
    logical, optional          ,intent(in)    :: first_fill ! passed on to find_new_record

    ! local
    integer(kind=4) :: ierr,ncid

    character(len=64)  :: vname  ! name of variable in input file
    character(len=64)  :: tname  ! time variable name for variable
    character(len=100) :: forcing_version ! version of forcing input data
    character(len=300) :: frcstr
    integer(kind=4)            :: irec,ifile
    integer(kind=4)            :: msg_size
    logical :: var_absent

    if (nc%missing) return

    irec  = nc%irec
    ifile = nc%ifile
    vname = nc%vname
    tname = nc%tname
    var_absent = .false.

    if (nc%ungridded) then
      pio_gtype = '----'  ! ungridded data is read serially on rank 0 only;
                          ! a stale gtype here would turn the ncread below
                          ! into a rank-0-only PIO collective (deadlock)
      if (mynode == 0) then
        call find_new_record(vname,tname,modtime,ifile,irec,&
        &nc%times(it), nc%ungridded_forcing_file,&
        &allow_missing=nc%allow_missing, var_absent=var_absent, first_fill=first_fill,&
        &hint=nc%missing_hint, convert_units=nc%convert_time_units)

        if (.not. var_absent) then
          ncid = frc_read_ncid(nc%ungridded_forcing_file)
          if (d1) then
            call ncread(ncid,vname,nc%vdata(:,1,it),(/1,irec/))
          else
            call ncread(ncid,vname,nc%vdata(:,:,it),(/1,1,irec/))
          endif
        endif
      endif
      call MPI_Barrier(ocean_grid_comm, ierr)
      call MPI_Bcast(var_absent,1,MPI_LOGICAL,0,ocean_grid_comm,ierr)
      if (var_absent) then
        call mark_ncforce_missing(nc, bry)
        return
      endif
      msg_size = size(nc%vdata(:,:,it))
      ! These are needed to make sure each rank follows the same
      ! code pathway in set_frc_data
      call MPI_Bcast(irec,1,MPI_INTEGER,0,ocean_grid_comm,ierr)
      call MPI_Bcast(irec_stride,1,MPI_INTEGER,0,ocean_grid_comm,ierr)
      call MPI_Bcast(ifile,1,MPI_INTEGER,0,ocean_grid_comm,ierr)
      call MPI_Bcast(ifile_stride,1,MPI_INTEGER,0,ocean_grid_comm,ierr)
      call abort_if_no_frc_record(ifile,irec,vname,sr_name,check_file=.false.)
!     Send time and vdata to each rankg
      call MPI_Bcast(nc%times(it),1,MPI_DOUBLE_PRECISION,0,ocean_grid_comm,ierr)
      call MPI_Bcast(nc%vdata(:,:,it),msg_size,MPI_DOUBLE_PRECISION,0,ocean_grid_comm,ierr)
    else

#ifdef PARALLEL_IO
      if (mynode == 0) then
        call find_new_record(vname,tname,modtime,ifile,irec,&
        &nc%times(it),&
        &allow_missing=nc%allow_missing, var_absent=var_absent, first_fill=first_fill,&
        &hint=nc%missing_hint, convert_units=nc%convert_time_units)
      endif
      call MPI_Bcast(var_absent,1,MPI_LOGICAL,0,ocean_grid_comm,ierr)
      if (var_absent) then
        call mark_ncforce_missing(nc, bry)
        return
      endif
      call MPI_Bcast(irec,1,MPI_INTEGER,0,ocean_grid_comm,ierr)
      call MPI_Bcast(irec_stride,1,MPI_INTEGER,0,ocean_grid_comm,ierr)
      call MPI_Bcast(ifile,1,MPI_INTEGER,0,ocean_grid_comm,ierr)
      call MPI_Bcast(ifile_stride,1,MPI_INTEGER,0,ocean_grid_comm,ierr)
      call MPI_Bcast(ifile_max_recs,size(ifile_max_recs),MPI_INTEGER,0,ocean_grid_comm,ierr)
      call MPI_Bcast(nc%times(it),1,MPI_DOUBLE_PRECISION,0,ocean_grid_comm,ierr)
#else
      call find_new_record(vname,tname,modtime,ifile,irec,&
      &nc%times(it),&
      &allow_missing=nc%allow_missing, var_absent=var_absent, first_fill=first_fill,&
      &hint=nc%missing_hint, convert_units=nc%convert_time_units)
      if (var_absent) then
        call mark_ncforce_missing(nc, bry)
        return
      endif
#endif

      call abort_if_no_frc_record(ifile,irec,vname,sr_name,check_file=.true.)

!      ierr=nf90_open(frcfiles(ifile),nf90_nowrite, ncid)
#ifdef PARALLEL_IO
      if (pio_gtype /= '----') then
        ! close and re-open if a different forcing file is currently open
        ! (e.g. physical and bgc boundary data read in the same pass)
        if ((pio_file_is_open == 1) .and.&
        &   (trim(pio_current_file) /= trim(frcfiles(ifile)))) then
          call PIO_closefile(pio_FileDesc)
          pio_file_is_open = 0
        endif
        if (pio_file_is_open == 0) then
          call pio_open_or_abort(frcfiles(ifile), module_name//"/"//sr_name)
          pio_file_is_open = 1
        endif
      else
        ! Non-distributed forcing (pio_gtype=='----', e.g. river fluxes) is read
        ! serially through the plain netCDF handle below, exactly as in the
        ! non-PIO build. Open it here so ncid is valid: otherwise ncread hits an
        ! unopened ncid and fails with NF90 EBADID ("Not a valid ID").
        ierr=nf90_open(frcfiles(ifile),nf90_nowrite, ncid)
      endif
#else
      ncid = frc_read_ncid(frcfiles(ifile))
#endif
      ! The size of vdata must match the size of the data in the
      ! file. Ensure this in the allocation of vdata
      ! This is in contrast with the _surf version of fill_frc_slice
      if (d1) then
        call ncread(ncid,vname,nc%vdata(:,1,it),start=(/1,irec/))
      else
        call ncread(ncid,vname,nc%vdata(:,:,it),start=(/1,1,irec/))
      endif
#ifdef PARALLEL_IO
      ! The serial (pio_gtype=='----') branch above opened its own ncid; close it.
      if (pio_gtype == '----') then
        ierr = nf90_close(ncid)
      endif
#endif
      ! add force file info to output nc
#ifndef PARALLEL_IO
      if (mynode == 0) then
        forcing_version = ''
        ierr = nf90_get_att(ncid,nf90_global,'data_source',forcing_version)
        ! if forcing netcdf has information (attribute present and non-empty)
        if (ierr == nf90_noerr .and. len_trim(forcing_version) /= 0) then
!     if attribute has not been set yet
          if (index(force_info,trim(forcing_version)) == 0) then
            write(frcstr,'(2A)') trim(adjustl(frctype)),&
            &trim(adjustl(forcing_version))
            frcstr = trim(adjustl(frcstr))
            call store_string_att(force_info,frcstr)
          endif
        endif
      endif
#endif
    endif ! ungridded

    if (bry==0) then
      if (mynode==0)&
      &call display_read_time_to_log(vname,nc%times(it),irec )
    elseif (bry==1) then
      ! do nothing (suppress terminal output)
    elseif (bry==2) then
      if (mynode==0 .or. mynode==nnodes-1)& ! 2 nodes catch e/w/s/n boundaries
      &call display_read_time_to_log(vname,nc%times(it),irec )
    else
      call error_log%raise_from_rank(&
      &context=module_name//"/"//sr_name,&
      &info="bry error")
    endif

    nc%irec  = irec
    nc%ifile = ifile
    call frc_slot_note(nc%vname, nc%times)   ! the pair held now, for the restart file

  end subroutine fill_frc_slice_aux !]
! ----------------------------------------------------------------------
  subroutine mark_ncforce_missing(nc, bry) ![
    ! Mark an optional forcing field as absent and leave it at zero.
    implicit none
    type(ncforce), intent(inout) :: nc
    integer(kind=4), intent(in) :: bry

    nc%missing = .true.
    nc%vdata = 0._8
    ! Spanning times so set_frc_data never retries find_new_record.
    nc%times(1) = -1.0d30
    nc%times(2) =  1.0d30
    nc%ifile = 1
    nc%irec = 1
    ! The callers return before broadcasting the strides, so rank 0 (which ran
    ! find_new_record) and the other ranks would otherwise disagree on them and
    ! take different branches in set_frc_data. All ranks reach this after the
    ! var_absent broadcast, so reset them here on every rank.
    irec_stride = 0
    ifile_stride = 0
#ifdef PARALLEL_IO
    if (mynode==0) then                          ! every rank gets here, warn once
#else
    ! 2 nodes catch e/w/s/n boundaries; a surface field (bry==0) warns once
    if (mynode==0 .or. (bry/=0 .and. mynode==nnodes-1)) then
#endif
      if (bry==0) then
        write(*,*) ' --- WARNING: ', trim(nc%vname),&
        & ' not in forcing files.  Initialized to 0.0'
      else
        write(*,*) ' --- WARNING: ', trim(nc%vname),&
        & ' not in boundary forcing files.  Initialized to 0.0'
      endif
    endif
  end subroutine mark_ncforce_missing !]
! ----------------------------------------------------------------------
  function get_frc_dim_len(vname, dimname) result(dimlen) ![
    ! Return the length of dimension dimname in the forcing files
    ! (frcfiles) that contain variable vname. Used to size forcing buffers
    ! before the first set_frc_data call, when nc%ifile is not yet known.
    ! Every file holding vname is checked, since set_frc_data steps through
    ! them as time advances and reads each one into the same buffer.
    ! Returns:
    !   >= 0 : the length, the same in every file holding vname
    !   -1   : vname is in no forcing file
    !   -2   : a file holding vname has no dimension dimname
    !   -3   : the files holding vname disagree on the length
    ! For -2, -3 and for a forcing file that cannot be opened, an error
    ! naming the file(s) is raised, so the caller must call abort_check.
    ! Collective: rank 0 looks up and broadcasts, so every rank must call it.

    use param, only: ocean_grid_comm
    use mpi_f08, only: mpi_integer, mpi_bcast
    use netcdf, only: nf90_inq_dimid

    implicit none
    character(len=15) :: sr_name = "get_frc_dim_len"
    ! input
    character(len=*), intent(in) :: vname, dimname
    ! output
    integer(kind=4) :: dimlen
    ! local
    integer(kind=4) :: ifile, ifile1, ncid, varid, dimid, ierr, file_len
    character(len=1024) :: info

    dimlen = -1
    ifile1 = 0
    if (mynode == 0) then
      do ifile = 1, max_frc
        ierr = nf90_open(frcfiles(ifile), nf90_nowrite, ncid)
        if (ierr /= nf90_noerr) then
          call error_log%check_netcdf_status(&
          &netcdf_status=ierr,&
          &context=module_name//"/"//sr_name,&
          &info="error opening "//trim(frcfiles(ifile)))
          cycle
        endif
        if (nf90_inq_varid(ncid, vname, varid) == nf90_noerr) then
          if (nf90_inq_dimid(ncid, dimname, dimid) /= nf90_noerr) then
            call error_log%raise_from_rank(&
            &context=module_name//"/"//sr_name,&
            &info=trim(frcfiles(ifile))//" has variable "//trim(vname)//&
            &" but no "//trim(dimname)//" dimension")
            dimlen = -2
            ierr = nf90_close(ncid)
            exit
          endif
          ierr = nf90_inquire_dimension(ncid, dimid, len=file_len)
          if (dimlen == -1) then                     ! first file holding vname
            dimlen = file_len
            ifile1 = ifile
          elseif (file_len /= dimlen) then
            write(info,'(4A,I0,3A,I0,2A)') trim(dimname),&
            &' differs between files holding ', trim(vname), ': ',&
            &dimlen, ' in ', trim(frcfiles(ifile1)), ', ',&
            &file_len, ' in ', trim(frcfiles(ifile))
            call error_log%raise_from_rank(&
            &context=module_name//"/"//sr_name,&
            &info=info)
            dimlen = -3
            ierr = nf90_close(ncid)
            exit
          endif
        endif
        ierr = nf90_close(ncid)
      enddo
    endif
    call MPI_Bcast(dimlen, 1, MPI_INTEGER, 0, ocean_grid_comm, ierr)

  end function get_frc_dim_len !]
! ----------------------------------------------------------------------
  subroutine fill_frc_slice_aux3d(nc,modtime,it,bry,first_fill,gtype) ![
    ! Fill a time slice of forcing data, not surface forcing

    use param, only: ocean_grid_comm
    use mpi_f08, only: mpi_double_precision, mpi_integer, mpi_bcast, mpi_barrier

    implicit none
    character(len=21) :: sr_name="fill_frc_slice_aux3d"
    ! input/outputs
    type(ncforce3d)      ,intent(inout) :: nc    ! derived type containing all neccesary supporting data
    real(kind=8)               ,intent(in)    :: modtime ! current time of the model
    integer(kind=4)            ,intent(in)    :: it      ! index (1 or 2) of the forcing data
    integer(kind=4)            ,intent(in)    :: bry     ! suppress terminal output of boundary
    logical, optional          ,intent(in)    :: first_fill ! passed on to find_new_record
    character(len=1), optional ,intent(in)    :: gtype   ! 'r' (default), 'u' or 'v': horizontal grid of the field
    ! local
    integer(kind=4) :: ierr,ncid
    character(len=1) :: gt

    character(len=64)  :: vname  ! name of variable in input file
    character(len=64)  :: tname  ! time variable name for variable
    character(len=100) :: forcing_version ! version of forcing input data
    character(len=300) :: frcstr
    integer(kind=4)            :: irec,ifile
    integer(kind=4)            :: msg_size
    integer(kind=4)            :: k0     ! first level read
    logical                    :: one_level  ! vdata holds level klev alone
#ifdef PARALLEL_IO
    character(len=4)           :: gtype_caller  ! pio_gtype around the one-level read
#endif

    irec  = nc%irec
    ifile = nc%ifile
    vname = nc%vname
    tname = nc%tname
    gt = 'r'
    if (present(gtype)) gt = gtype

    ! nc%klev > 0 with a one-level vdata reads that level only (start k = klev,
    ! ncread's count is the shape of vdata: one level). With PARALLEL_IO the only
    ! one-level read decomposition is '3Dtr' (offline only): level nz of a gridded
    ! rho-grid field. The read below switches to it and back to the caller's
    ! pio_gtype. Any other one-level read needs a vdata of every level, from which
    ! set_frc_data_3d returns level klev.
    one_level = .false.
    if (nc%klev > 0) then
      if (size(nc%vdata,3) == 1) one_level = .true.
    endif
    k0 = 1
    if (one_level) k0 = nc%klev
#ifdef PARALLEL_IO
    if (one_level .and. (nc%klev /= nz .or. gt /= 'r' .or. nc%ungridded .or. pio_gtype == '----')) then
      call error_log%raise_global(context=module_name//"/"//sr_name,&
      &info="'"//trim(vname)//"': with PARALLEL_IO a one-level read exists only for level nz "//&
      &"of a gridded rho-grid field read through PIO (read decomposition '3Dtr'): "//&
      &"allocate vdata with every level")
      call error_log%abort_check()
    endif
#endif

    if (nc%ungridded) then
      pio_gtype = '----'  ! ungridded data is read serially on rank 0 only;
                          ! a stale gtype here would turn the ncread below
                          ! into a rank-0-only PIO collective (deadlock)
      if (mynode == 0) then
        call find_new_record(vname,tname,modtime,ifile,irec,&
        &nc%times(it), nc%ungridded_forcing_file, first_fill=first_fill,&
        &convert_units=nc%convert_time_units)
        ncid = frc_read_ncid(nc%ungridded_forcing_file)
        call ncread(ncid,vname,nc%vdata(:,:,:,it),(/1,1,k0,irec/))
      endif
      call MPI_Barrier(ocean_grid_comm, ierr)
      msg_size = size(nc%vdata(:,:,:,it))
      ! These are needed to make sure each rank follows the same
      ! code pathway in set_frc_data
      call MPI_Bcast(irec,1,MPI_INTEGER,0,ocean_grid_comm,ierr)
      call MPI_Bcast(irec_stride,1,MPI_INTEGER,0,ocean_grid_comm,ierr)
      call MPI_Bcast(ifile,1,MPI_INTEGER,0,ocean_grid_comm,ierr)
      call MPI_Bcast(ifile_stride,1,MPI_INTEGER,0,ocean_grid_comm,ierr)
      call abort_if_no_frc_record(ifile,irec,vname,sr_name,check_file=.false.)
! Send time and vdata to each rank
      call MPI_Bcast(nc%times(it),1,MPI_DOUBLE_PRECISION,0,ocean_grid_comm,ierr)
      call MPI_Bcast(nc%vdata(:,:,:,it),msg_size,MPI_DOUBLE_PRECISION,0,ocean_grid_comm,ierr)
    else
#ifdef PARALLEL_IO
      if (mynode == 0) then
        call find_new_record(vname,tname,modtime,ifile,irec,&
        &nc%times(it), first_fill=first_fill, convert_units=nc%convert_time_units)
      endif
      call MPI_Bcast(irec,1,MPI_INTEGER,0,ocean_grid_comm,ierr)
      call MPI_Bcast(irec_stride,1,MPI_INTEGER,0,ocean_grid_comm,ierr)
      call MPI_Bcast(ifile,1,MPI_INTEGER,0,ocean_grid_comm,ierr)
      call MPI_Bcast(ifile_stride,1,MPI_INTEGER,0,ocean_grid_comm,ierr)
      call MPI_Bcast(ifile_max_recs,size(ifile_max_recs),MPI_INTEGER,0,ocean_grid_comm,ierr)
      call MPI_Bcast(nc%times(it),1,MPI_DOUBLE_PRECISION,0,ocean_grid_comm,ierr)
#else
      call find_new_record(vname,tname,modtime,ifile,irec,&
      &nc%times(it), first_fill=first_fill, convert_units=nc%convert_time_units)
#endif

      call abort_if_no_frc_record(ifile,irec,vname,sr_name,check_file=.true.)
!      ierr=nf90_open(frcfiles(ifile),nf90_nowrite, ncid)
#ifdef PARALLEL_IO
      if (pio_gtype /= '----') then
        ! close and re-open if a different forcing file is currently open
        ! (e.g. physical and bgc boundary data read in the same pass)
        if ((pio_file_is_open == 1) .and.&
        &   (trim(pio_current_file) /= trim(frcfiles(ifile)))) then
          call PIO_closefile(pio_FileDesc)
          pio_file_is_open = 0
        endif
        if (pio_file_is_open == 0) then
          call pio_open_or_abort(frcfiles(ifile), module_name//"/"//sr_name)
          pio_file_is_open = 1
        endif
      else
        ! Non-distributed forcing (pio_gtype=='----', e.g. river fluxes) is read
        ! serially through the plain netCDF handle below, exactly as in the
        ! non-PIO build. Open it here so ncid is valid: otherwise ncread hits an
        ! unopened ncid and fails with NF90 EBADID ("Not a valid ID").
        ierr=nf90_open(frcfiles(ifile),nf90_nowrite, ncid)
      endif
#else
      ncid = frc_read_ncid(frcfiles(ifile))
#endif
      ! x0:x1,y0:y1 is the range the PIO decompositions read (as for the 2D
      ! gridded reads below); without PARALLEL_IO it equals i0:i1,j0:j1.
      ! A u- or v-grid field has one point fewer in xi or eta: read it with the
      ! staggered range, as fill_frc_slice_surf does for 2D. The caller sets
      ! pio_gtype; for 'u' and 'v' it is set here to the matching decomposition, and
      ! for a one-level rho read to '3Dtr' around the read alone.
      if (gt=='u') then
#ifdef PARALLEL_IO
        pio_gtype = '3Dur'
#endif
        call ncread(ncid,vname,nc%vdata(x_:x1,y0:y1,:,it),(/1,1,k0,irec/))
      elseif (gt=='v') then
#ifdef PARALLEL_IO
        pio_gtype = '3Dvr'
#endif
        call ncread(ncid,vname,nc%vdata(x0:x1,y_:y1,:,it),(/1,1,k0,irec/))
      else
#ifdef PARALLEL_IO
        if (one_level) then          ! level nz alone: its own read decomposition, then
          gtype_caller = pio_gtype   ! back to the caller's, so that no later read inherits it
          pio_gtype = '3Dtr'
        endif
#endif
        call ncread(ncid,vname,nc%vdata(x0:x1,y0:y1,:,it),(/1,1,k0,irec/))
#ifdef PARALLEL_IO
        if (one_level) pio_gtype = gtype_caller
#endif
      endif
#ifdef PARALLEL_IO
      ! The serial (pio_gtype=='----') branch above opened its own ncid; close it.
      if (pio_gtype == '----') then
        ierr = nf90_close(ncid)
      endif
#endif
      ! add force file info to output nc
#ifndef PARALLEL_IO
      if (mynode == 0) then
        forcing_version = ''
        ierr = nf90_get_att(ncid,nf90_global,'data_source',forcing_version)
        ! if forcing netcdf has information (attribute present and non-empty)
        if (ierr == nf90_noerr .and. len_trim(forcing_version) /= 0) then
          ! if attribute has not been set yet
          if (index(force_info,trim(forcing_version)) == 0) then
            write(frcstr,'(2A)') trim(adjustl(frctype)),&
            &trim(adjustl(forcing_version))
            frcstr = trim(adjustl(frcstr))
            call store_string_att(force_info,frcstr)
          endif
        endif
      endif
#endif
    endif ! ungridded

    if (bry==0) then
      if (mynode==0)&
      &call display_read_time_to_log(vname,nc%times(it),irec )
    elseif (bry==1) then
      ! do nothing (suppress terminal output)
    elseif (bry==2) then
      if (mynode==0 .or. mynode==nnodes-1)&                         ! 2 nodes catch e/w/s/n boundaries
      &call display_read_time_to_log(vname,nc%times(it),irec )
    else
      call error_log%raise_from_rank(&
      &context=module_name//"/"//sr_name,&
      &info="bry error")
    endif

    nc%irec  = irec
    nc%ifile = ifile
    call frc_slot_note(nc%vname, nc%times)   ! the pair held now, for the restart file

  end subroutine fill_frc_slice_aux3d !]
! ----------------------------------------------------------------------
  subroutine fill_frc_slice_surf(nc,modtime,it,gtype,first_fill,quiet) ![
    ! Fill a time slice of forcing data
    use param, only: ocean_grid_comm
    use mpi_f08, only: mpi_double_precision, mpi_integer, mpi_bcast, mpi_barrier,&
    &mpi_logical

    implicit none
    character(len=19) :: sr_name = "fill_frc_slice_surf"

    ! input/outputs
    type(ncforce)      ,intent(inout) :: nc      ! derived type containing all neccesary supporting data
    real(kind=8)               ,intent(in)    :: modtime ! current time of the model
    integer(kind=4)            ,intent(in)    :: it      ! index (1 or 2) of the forcing data
    character(len=1)   ,intent(in)    :: gtype   ! 'u','v','r' grid type
    logical, optional  ,intent(in)    :: first_fill ! passed on to find_new_record
    logical, optional  ,intent(in)    :: quiet      ! no log line for the read (the per-step reads)

    ! local
    integer(kind=4) :: ierr,ncid

    character(len=64)  :: vname  ! name of variable in input file
    character(len=64)  :: tname  ! time variable name for variable
    character(len=100) :: forcing_version ! version of forcing input data
    character(len=300) :: frcstr
    integer(kind=4)            :: irec,ifile
    logical :: var_absent, log_read

    if (nc%missing) return

    log_read = .true.
    if (present(quiet)) log_read = .not. quiet
    irec  = nc%irec
    ifile = nc%ifile
    vname = nc%vname
    tname = nc%tname
    var_absent = .false.

#ifdef PARALLEL_IO
    if (mynode == 0) then
      call find_new_record(vname,tname,modtime,ifile,irec,&
      &nc%times(it),&
      &allow_missing=nc%allow_missing, var_absent=var_absent, first_fill=first_fill,&
      &hint=nc%missing_hint, convert_units=nc%convert_time_units)
    endif
    call MPI_Bcast(var_absent,1,MPI_LOGICAL,0,ocean_grid_comm,ierr)
    if (var_absent) then
      call mark_ncforce_missing(nc, 0)
      return
    endif
    call MPI_Bcast(irec,1,MPI_INTEGER,0,ocean_grid_comm,ierr)
    call MPI_Bcast(irec_stride,1,MPI_INTEGER,0,ocean_grid_comm,ierr)
    call MPI_Bcast(ifile,1,MPI_INTEGER,0,ocean_grid_comm,ierr)
    call MPI_Bcast(ifile_stride,1,MPI_INTEGER,0,ocean_grid_comm,ierr)
    call MPI_Bcast(ifile_max_recs,size(ifile_max_recs),MPI_INTEGER,0,ocean_grid_comm,ierr)
    call MPI_Bcast(nc%times(it),1,MPI_DOUBLE_PRECISION,0,ocean_grid_comm,ierr)
#else
    call find_new_record(vname,tname,modtime,ifile,irec,&
    &nc%times(it),&
    &allow_missing=nc%allow_missing, var_absent=var_absent, first_fill=first_fill,&
    &hint=nc%missing_hint, convert_units=nc%convert_time_units)
    if (var_absent) then
      call mark_ncforce_missing(nc, 0)
      return
    endif
#endif

    call abort_if_no_frc_record(ifile,irec,vname,sr_name,check_file=.true.)

!      ierr=nf90_open(frcfiles(ifile),nf90_nowrite, ncid)
#ifdef PARALLEL_IO
    if (pio_gtype /= '----') then
      ! close and re-open if a different forcing file is currently open
      ! (e.g. physical and bgc boundary data read in the same pass)
      if ((pio_file_is_open == 1) .and.&
      &   (trim(pio_current_file) /= trim(frcfiles(ifile)))) then
        call PIO_closefile(pio_FileDesc)
        pio_file_is_open = 0
      endif
      if (pio_file_is_open == 0) then
        call pio_open_or_abort(frcfiles(ifile), module_name//"/"//sr_name)
        pio_file_is_open = 1
      endif
    endif
#else
    ncid = frc_read_ncid(frcfiles(ifile))
#endif
    if (nc%coarse>0) then
      if (.not.allocated(cdata)) then
        call init_coarse
      endif

      if (gtype=='u') then
        pio_gtype='2Cur'
        call ncread(ncid,vname,cdata(xc_:xc1,yc0:yc1),start=(/1,1,irec/))
      elseif (gtype=='v') then
        pio_gtype='2Cvr'
        call ncread(ncid,vname,cdata(xc0:xc1,yc_:yc1),start=(/1,1,irec/))
      else
        pio_gtype='2Crr'
        call ncread(ncid,vname,cdata(xc0:xc1,yc0:yc1),start=(/1,1,irec/))
      endif
      call exchange_xxx(cdata,array_bf=cbf)
      call coarse2fine(cdata,nc%vdata(:,:,it),gtype)
    else
      if (gtype=='u') then
        pio_gtype = '2Dur'
        call ncread(ncid,vname,nc%vdata(x_:x1,y0:y1,it),start=(/1,1,irec/))
      elseif (gtype=='v') then
        pio_gtype = '2Dvr'
        call ncread(ncid,vname,nc%vdata(x0:x1,y_:y1,it),start=(/1,1,irec/))
      else    ! rho-grid
        pio_gtype = '2Drr'
        call ncread(ncid,vname,nc%vdata(x0:x1,y0:y1,it),start=(/1,1,irec/))
      endif
    endif
#ifndef PARALLEL_IO
    ! add force file info to output nc
!      if (mynode == 0) then
    forcing_version = ''
    ierr = nf90_get_att(ncid,nf90_global,'data_source',forcing_version)
    ! if forcing netcdf has information (attribute present and non-empty)
    if (ierr == nf90_noerr .and. len_trim(forcing_version) /= 0) then
      ! if attribute has not been set yet
      if (index(force_info,trim(forcing_version)) == 0) then
        write(frcstr,'(2A)') trim(adjustl(frctype)),trim(adjustl(forcing_version))
        frcstr = trim(adjustl(frcstr))
        call store_string_att(force_info,frcstr)
      endif
    endif
!      endif
#endif
    call exchange_xxx(nc%vdata(:,:,it))

    if (mynode==0 .and. log_read) then
      call display_read_time_to_log(vname,nc%times(it),irec )
    endif

    nc%irec  = irec
    nc%ifile = ifile
    call frc_slot_note(nc%vname, nc%times)   ! the pair held now, for the restart file

  end subroutine fill_frc_slice_surf !]
! ----------------------------------------------------------------------
  subroutine display_read_time_to_log(var_name, var_time, var_irec)  ![
    implicit none

    character(len=*), intent(in) :: var_name
    integer(kind=4),          intent(in) :: var_irec
    real(kind=8),             intent(in) :: var_time

    write(*,'(9x,A,A12,5x,A,G14.6,1x,A,I4)')&
    &'set_frc :: ',         var_name,&
    &'input time (days) =', var_time,&
    &'rec =',               var_irec

  end subroutine display_read_time_to_log  !]
! ----------------------------------------------------------------------

  subroutine create_file(ftype,fname,nodate,nonode)  ![
    ! Creates a file using the root_name plus the extension
    ! It appends a date/time string and, if neccesary, a node number
    ! It puts the global attributes and creates an ocean_time variable
    implicit none
    character(len=11) :: sr_name = "create_file"
    ! input/output
    character(len=*), intent(in) :: ftype     ! desired netcdf file extension
    character(len=*), intent(out):: fname     ! desired netcdf file name
    logical,optional, intent(in) :: nodate    ! optional argument to skip date label and time variable
    logical,optional, intent(in) :: nonode    ! optional argument to skip node

    ! local
    integer(kind=4) :: ierr,ncid,varid
    fname=trim(adjustl(output_root_name)) // trim(ftype)
    if (present(nodate) .and. present(nonode)) then
      call append_date_node(fname,nodate=nodate,nonode=nonode)
    else if (present(nodate)) then
      call append_date_node(fname,nodate=nodate)
    else if (present(nonode)) then
      call append_date_node(fname,nonode=nonode)
    else
      call append_date_node(fname)
    endif

    ! Classic CDF-5 with and without PARALLEL_IO (the per-rank files of a
    ! build without it used to be netCDF-4)
    ierr = nf90_create(trim(fname), ior(nf90_clobber, nf90_64bit_data), ncid)
    if (ierr/=nf90_noerr) then
      call error_log%check_netcdf_status(netcdf_status=ierr,&
      &context=module_name//"/"//sr_name,&
      &info="unable to create file "//trim(fname))
    end if
    if (.not.present(nodate)) then
      varid = nccreate(ncid,'ocean_time',(/dn_tm/),(/0/),nf90_double)
      ierr = nf90_put_att(ncid,varid,'long_name', refdatestr)
      ierr = nf90_put_att(ncid,varid,'units','second' )
    endif
    call put_global_atts(ncid, ierr)                     ! put global attributes in file
!      if (ierr/=nf90_noerr) then
!         call error_log%check_netcdf_status(netcdf_status=ierr,
!     &        context=module_name//"/"//sr_name,
!     &        info="unable to create attributes in file"//trim(fname))
!      end if
    ierr = nf90_close(ncid)
!      call error_log%abort_check()
    if (mynode == 0) then
      write(*,'(7x,2A)')&
      &'created new netcdf file ', trim(fname)
    endif

  end subroutine create_file !]
! ----------------------------------------------------------------------
  subroutine def_avg_window_times(ncid)  ![
    ! Define avg_begin_time and avg_end_time, the bounds of the averaging
    ! window of each record of an averages file, in define mode. They are in
    ! the units of ocean_time (seconds since the reference date). Each record
    ! averages the states at the ends of the model steps in
    ! (avg_begin_time, avg_end_time].
    implicit none
    integer(kind=4), intent(in) :: ncid
    integer(kind=4) :: ierr, varid

    varid = nccreate(ncid,'avg_begin_time',(/dn_tm/),(/0/),nf90_double)
    ierr = nf90_put_att(ncid,varid,'long_name','Time at beginning of averaging period')
    ierr = nf90_put_att(ncid,varid,'units','second')
    varid = nccreate(ncid,'avg_end_time',(/dn_tm/),(/0/),nf90_double)
    ierr = nf90_put_att(ncid,varid,'long_name','Time at end of averaging period')
    ierr = nf90_put_att(ncid,varid,'units','second')

  end subroutine def_avg_window_times !]
! ----------------------------------------------------------------------
  subroutine coarse2fine(cdata,fdata,gtype) ![
    ! interpolates from (possibly partitioned) coarse to fine surface forcing data
    ! NOT correct for u-grid or v-grid variables
    use param, only: isw_corn, jsw_corn
    implicit none

    ! input/output
    real(kind=8),dimension(1-cbf:nxc+cbf,1-cbf:nyc+cbf),intent(in) :: cdata   ! coarse data
    real(kind=8),dimension(1-bf:nx +bf,1-bf:ny +bf),intent(out):: fdata   ! fine data
    character(len=1)                       ,intent(in) :: gtype   ! 'u','v','r' grid type

    ! local
    integer(kind=4) :: i,j
    integer(kind=4) :: ic,jc
    real(kind=8)    :: xl,yl

!  ic,jc in terms of i,j
!  rho-points:
!     gi  = 2*gic - 0.5_8 -> i + iSW = 2*(ic + iSWc) -0.5_8
!     ic = 0.5_8*(i+iSW) - iSWc + 0.25_8
!  u-points:
!     gi  = 2*gic - 1.0_8 -> i + iSW = 2*(ic + iSWc) -1.0_8
!     ic = 0.5_8*(i+iSW) - iSWc + 0.50_8
!  v-points:
!     gj  = 2*gjc - 1.0_8 -> j + jSW = 2*(jc + jSWc) -1.0_8
!     jc = 0.5_8*(j+jSW) - jSWc + 0.50_8


    if (gtype=='u') then
      do j=j0,j1
        do i=1,i1
          ic = floor(0.5_8*(i+iSW_corn) - iSWc +0.5_8)
          xl = 0.5_8*(i+iSW_corn) - iSWc +0.5_8 - ic
          jc = floor(0.5_8*(j+jSW_corn) - jSWc +0.25_8)
          yl = 0.5_8*(j+jSW_corn) - jSWc +0.25_8 - jc
          fdata(i,j) = (1-yl)*((1-xl)*cdata(ic,jc  )+xl*cdata(ic+1,jc  ))&
          &+    yl *((1-xl)*cdata(ic,jc+1)+xl*cdata(ic+1,jc+1))
        enddo
      enddo
    elseif (gtype=='v') then
      do j= 1,j1
        do i=i0,i1
          ic = floor(0.5_8*(i+iSW_corn) - iSWc +0.25_8)
          xl = 0.5_8*(i+iSW_corn) - iSWc +0.25_8 - ic
          jc = floor(0.5_8*(j+jSW_corn) - jSWc +0.5_8)
          yl = 0.5_8*(j+jSW_corn) - jSWc +0.5_8 - jc
          fdata(i,j) = (1-yl)*((1-xl)*cdata(ic,jc  )+xl*cdata(ic+1,jc  ))&
          &+    yl *((1-xl)*cdata(ic,jc+1)+xl*cdata(ic+1,jc+1))
        enddo
      enddo
    else   ! rho-grid
      do j=j0,j1
        do i=i0,i1
          ic = floor(0.5_8*(i+iSW_corn) - iSWc +0.25_8)
          xl = 0.5_8*(i+iSW_corn) - iSWc +0.25_8 - ic
          jc = floor(0.5_8*(j+jSW_corn) - jSWc +0.25_8)
          yl = 0.5_8*(j+jSW_corn) - jSWc +0.25_8 - jc
          fdata(i,j) = (1-yl)*((1-xl)*cdata(ic,jc  )+xl*cdata(ic+1,jc  ))&
          &+    yl *((1-xl)*cdata(ic,jc+1)+xl*cdata(ic+1,jc+1))
        enddo
      enddo
    endif

  end subroutine coarse2fine !]
! ----------------------------------------------------------------------
  logical function findstr(string,pattern,istart) ![
    ! Should be in roms_read_write and then that module should be available to
    ! Tools-Roms/ as well as src/
    ! didn't do it now because roms_read_write depends on other modules so would
    ! require a bit of work (do once ncvars is removed)
    implicit none

    !input/output
    character(len=*),intent(in)  :: string        ! string
    character(len=*),intent(in)  :: pattern       ! desired pattern to find within string
    integer(kind=4),optional,intent(out) :: istart

    !local
    integer(kind=4) :: nl,nlv,i

    nl  = len(trim(string))
    nlv = len(pattern)

    findstr = .false.
    do i = 1,nl-nlv+1
      if (string(i:i+nlv-1) == pattern) then
        findstr = .true.
        exit
      endif
    enddo

    if (present(istart)) then
      if (findstr) then
        istart=i                                  ! return string starting index
      else
        istart=0
      endif
    endif

  end function findstr !]
! ----------------------------------------------------------------------
  subroutine sec2date(time,date) ![
    ! input  time in seconds since 1970.0
    ! output date  Array: 1=year, 2=month, 3=date, 4=hour, 5=minute, 6=secs
    ! Adapted from: Clive Page, Leicester University, UK.   1995-may-2
    implicit none

    ! import/export
    real(kind=8),                intent(in)  :: time
    integer(kind=4),dimension(6),intent(out) :: date

    ! Local
    integer(kind=8) :: mjday, nsecs, utime   ! kind 8: seconds since 1970 pass 2**31 in 2038
    real(kind=8)    :: day

    !! number of seconds from 1970,1,1 0:00:00 to 2000,1,1 0:00:00
    if (offset==0) then
      call init_refdate
    endif

    utime = time + offset

    ! Note the MJD algorithm only works from years 1901 to 2099.
    mjday   = int(utime/86400 + 40587)
    date(1) = 1858 + int( (mjday + 321.51_8) / 365.25_8)
    day     = aint( mod(mjday + 262.25_8, 365.25_8) ) + 0.5_8
    date(2) = 1 + int(mod(day / 30.6_8 + 2.0_8, 12.0_8) )
    date(3) = 1 + int(mod(day,30.6_8))
    nsecs   = mod(utime, 86400_8)
    date(6) = mod(nsecs, 60_8)
    nsecs   = nsecs / 60
    date(5) = mod(nsecs, 60_8)
    date(4) = nsecs / 60

  end subroutine sec2date !]
! ----------------------------------------------------------------------
  subroutine init_refdate ![
    ! input: date  Array: 1=year, 2=month, 3=date, 4=hour, 5=minute, 6=secs
    ! output  time in seconds since 1970.1,1 0:00:00
    implicit none

    ! Local
    integer(kind=4) :: jul0,jul,y,m,d
    real(kind=8)    :: day

    y = 1970
    m = 1
    d = 1

    jul0 = d-32075 + 1461*(y + 4800 + (m-14)/12)/4 +&
    &367*(m-2-((m-14)/12)*12)/12 -&
    &3*((y+4900+(m-14)/12)/100)/4

!     jul0 = floor(jul0)

    y = reference_date(1)
    m = reference_date(2)
    d = reference_date(3)

    jul = d-32075 + 1461*(y + 4800 + (m-14)/12)/4 +&
    &367*(m-2-((m-14)/12)*12)/12 -&
    &3*((y+4900+(m-14)/12)/100)/4

    offset = int(jul-jul0, 8)*86400_8

    write(refdatestr,'(A,I4,A,I0.2,A,I0.2)')&
    &'Time since ',reference_date(1),'/'&
    &,       reference_date(2),'/',reference_date(3)

    if (mynode==0) then
      print *,'Reference time used for simulation is: ',&
      &refdatestr(12:21)
    endif




  end subroutine init_refdate !]
! ----------------------------------------------------------------------
  subroutine append_date_node(fname,nodate,nonode) ![
    ! Insert date and node number string into filename
    ! If the nodate argument is present, only add the node number
    implicit none

    ! import/export
    character(len=*),intent(inout):: fname
    logical,optional,intent(in)   :: nodate    ! leave out date extention
    logical,optional,intent(in)   :: nonode    ! leave out node

    ! Local
    integer(kind=4),dimension(6) :: date
    character(len=15)  :: datestr
    character(len=6)   :: indxstr
    integer(kind=4) :: label
    integer(kind=4),parameter :: period=900

    character(len=17) :: sr_name = "append_date_node"

    if (.not.present(nodate)) then
      call sec2date(time,date)
      select case (dt_format)
       case(1)  !! omit the year
        write(datestr,'(A,5I0.2)') '.',date(2:6)
       case(2)  !! omit the year and the month
        write(datestr,'(A,4I0.2)') '.',date(3:6)
       case(3)  !! omit the seconds
        write(datestr,'(A,I4,4I0.2)') '.',date(1:5)
       case(4)  !! Get old style number, based on output period
        label = int(time/period)
        write(datestr,'(A,I0.5)') '.',label
       case default
        write(datestr,'(A,I4,5I0.2)') '.',date
      end select
      fname = trim(fname) //datestr
    endif

    if (.not. present(nonode)) then
#ifdef MPI
      if (nnodes<10) then
        write(indxstr,'(A,I0.1)') '.',mynode
      elseif (nnodes<100) then
        write(indxstr,'(A,I0.2)') '.',mynode
      elseif (nnodes<1000) then
        write(indxstr,'(A,I0.3)') '.',mynode
      elseif (nnodes<10000) then
        write(indxstr,'(A,I0.4)') '.',mynode
      elseif (nnodes<100000) then
        write(indxstr,'(A,I0.5)') '.',mynode
      elseif (nnodes>100000) then
        call error_log%raise_global(&
        &info='ROMS is not ready for this future',&
        &context=module_name//"/"//sr_name)
        call error_log%abort_check()
      endif
      fname = trim(fname) //trim(indxstr)
#endif
    endif
    fname = trim(fname) // '.nc'

    ! A name that fills fname was cut off. read_nml_roms_read_write leaves room
    ! for max_fname_tail characters after the root, so a suffix outgrew it.
    if (len_trim(fname) == len(fname)) then
      call error_log%raise_from_rank(&
      &context=module_name//"/"//sr_name,&
      &info="output file name '"//fname//"' was cut off at its "//&
      &"length; raise max_fname_tail in roms_read_write.F90")
    endif

  end subroutine append_date_node !]
!-----------------------------------------------------------------------
  subroutine insert_nodes(fname) ![
    ! Insert date and node number string into filename
    ! If the nodate argument is present, only add the node number
    implicit none

    character(len=12) :: sr_name = "insert_nodes"
    ! import/export
    character(len=*),intent(inout):: fname

    ! Local
    character(len=6)   :: indxstr
    integer(kind=4) :: label
    logical :: ncf
    integer(kind=4) :: istart

    ncf =  findstr(fname,'.nc',istart)
    if (ncf) then
      fname(istart:istart+2) = '   '
    else
      call error_log%raise_from_rank(&
      &context=module_name//"/"//sr_name,&
      &info="no .nc in file name")
    endif

#ifdef MPI
    if (nnodes<10) then
      write(indxstr,'(A,I0.1)') '.',mynode
    elseif (nnodes<100) then
      write(indxstr,'(A,I0.2)') '.',mynode
    elseif (nnodes<1000) then
      write(indxstr,'(A,I0.3)') '.',mynode
    elseif (nnodes<10000) then
      write(indxstr,'(A,I0.4)') '.',mynode
    elseif (nnodes<100000) then
      write(indxstr,'(A,I0.5)') '.',mynode
    elseif (nnodes>100000) then
      call error_log%raise_global(&
      &info='ROMS is not ready for this future',&
      &context=module_name//"/"//sr_name)
      call error_log%abort_check()
    endif
    fname = trim(fname) //trim(indxstr)
#endif

    fname = trim(fname) // '.nc'

  end subroutine insert_nodes !]
!-----------------------------------------------------------------------
  subroutine nc_check_units(file_name,var_name, var_units )  ![
!     subroutine nc_check_units(ifile,var_name, var_units )
    implicit none
    character(len=15) :: sr_name = "nc_check_units"
    ! input/output
!     integer,          intent(in) :: ifile      ! index
    character(len=*), intent(in) :: file_name
    character(len=*), intent(in) :: var_name
    character(len=*), intent(in) :: var_units

    ! local
    integer(kind=4)           :: ierr,ncid
    integer(kind=4)           :: var_id
    character(len=20) :: file_var_units ! variable units in forcing file

!     ierr = nf90_open(frcfiles(ifile), nf90_nowrite, ncid)
    ierr = nf90_open(file_name,nf90_nowrite,ncid)
    if (ierr/=nf90_noerr) then
      call error_log%check_netcdf_status(netcdf_status=ierr,&
      &context=module_name//"/"//sr_name,&
      &info = "error opening "//file_name)
    end if

    ierr = nf90_inq_varid(ncid, var_name, var_id)
    if (ierr/=0) then
      call error_log%check_netcdf_status(netcdf_status=ierr,&
      &info="cannot find var "//var_name,&
      &context=module_name//"/"//sr_name)
    end if
    ierr = nf90_get_att(ncid, var_id, 'units', file_var_units)
    if (ierr/=0) then
      call error_log%check_netcdf_status(netcdf_status=ierr,&
      &context=module_name//"/"//sr_name,&
      &info="cannot find units.")
    end if

    if (trim(var_units) /= trim(file_var_units)) then
      write(error_info, *)&
      &trim(file_var_units),' for var: ',&
      &trim(var_name),',  Units must be: ', trim(var_units)
      call error_log%raise_from_rank(&
      &context=module_name//"/"//sr_name,&
      &info=error_info)
    end if
    ierr = nf90_close(ncid)
  end subroutine nc_check_units  !]
! ---------------------------------------------------------------------
  subroutine set_fs_global_atts(fs_mode, fs_rho_inf, fs_nsub)
    ! the barotropic scheme that put_global_atts records (read_nml_implicit_fs)
    implicit none
    character(len=*), intent(in) :: fs_mode
    real(kind=8), intent(in) :: fs_rho_inf
    integer(kind=4), intent(in) :: fs_nsub
    gatt_fs_mode = fs_mode
    gatt_fs_rho_inf = fs_rho_inf
    gatt_fs_nsub = fs_nsub
  end subroutine set_fs_global_atts
! ---------------------------------------------------------------------
  subroutine put_global_atts (ncid, ierr)  ![

    use scalars, only:&
    &sponge_on, v_sponge, v_sponge_trc,&
    &dtfast, gamma2, ndtfast, ntimes, rdrg, rdrg2,&
    &rho0, tnu2, visc2, zob, lmd_mixing
    use scoord, only:&
    &cs_r, cs_w, hc, theta_b, theta_s
    use eos_vars, only: S0, Scoef, T0, Tcoef
    use numerics_settings_mod, only: nonlin_eos
    use settings_record_mod, only: settings_record
    use netcdf, only: nf90_def_dim
    use param, only: np_eta, np_xi, isw_corn, iwest, jsouth, jsw_corn, salinity

    implicit none
    character(len=15) :: sr_name = "put_global_atts"
    integer(kind=4) :: ncid, ierr, dimid


#ifdef MPI
    integer(kind=4) :: ibuff(4), npart

    npart=4                                    ! Put global attribute 'partition' which identifies subdomain
    ibuff(1)=mynode                            ! within the processor grid individually for each file.
    ibuff(2)=nnodes
    if (WESTERN_MPI_EDGE) then
      ibuff(3)=iSW_corn+iwest
    else
      ibuff(3)=iSW_corn+iwest+1
    endif
    if (SOUTHERN_MPI_EDGE) then
      ibuff(4)=jSW_corn+jsouth
    else
      ibuff(4)=jSW_corn+jsouth+1
    endif

    ! Add 4 main x and y dimensions so that ncjoin will work,
    ! With PIO, files are joined and always need global dimensions;
    ! pio_gtype is transient read/write state and must not be used here
    if (.not. use_pio) then
      ierr=nf90_def_dim(ncid,'xi_rho', xi_rho, dimid)
      ierr=nf90_def_dim(ncid,'xi_u',   xi_u,   dimid)
      ierr=nf90_def_dim(ncid,'eta_rho',eta_rho,dimid)
      ierr=nf90_def_dim(ncid,'eta_v',  eta_v,  dimid)
    else
      ierr=nf90_def_dim(ncid,'xi_rho', ds_xr, dimid)
      ierr=nf90_def_dim(ncid,'xi_u',   ds_xu,   dimid)
      ierr=nf90_def_dim(ncid,'eta_rho',ds_yr,dimid)
      ierr=nf90_def_dim(ncid,'eta_v',  ds_yv,  dimid)
    endif
    ierr=nf90_put_att(ncid, nf90_global, 'partition', ibuff)
#endif
!     ierr=nf90_put_att(ncid, nf90_global, 'global_x', gnx)
!     ierr=nf90_put_att(ncid, nf90_global, 'global_y', gny)
    if (new_part) then
      ierr=nf90_put_att(ncid, nf90_global, 'ij_nodes', (/NP_XI,NP_ETA/))
      ierr=nf90_put_att(ncid, nf90_global, 'subdompos', (/inode,jnode/))
    endif
    ierr=nf90_put_att(ncid, nf90_global, 'globaldims', (/gnx+2,gny+2/))

    ierr=nf90_put_att(ncid, nf90_global, 'global_x', gnx)
    ierr=nf90_put_att(ncid, nf90_global, 'global_y', gny)

    ierr=nf90_put_att(ncid, nf90_global, 'title',title)         ! Title of the run

    if (.not. analytical_grid) then
      ierr=nf90_put_att(ncid, nf90_global, 'grid_file',grid_files)
      ierr=nf90_put_att (ncid, nf90_global, 'forcing_files', force_files)
      ierr=nf90_put_att (ncid, nf90_global, 'forcing_info', adjustl(force_info))
    end if
    ierr=nf90_put_att(ncid, nf90_global, 'init_file',ini_files)

    ierr=nf90_put_att(ncid, nf90_global, 'ntimes', ntimes)         ! Time stepping parameters
    ierr=nf90_put_att(ncid, nf90_global, 'ndtfast',ndtfast)
    ierr=nf90_put_att(ncid, nf90_global, 'dt', dt)
    ierr=nf90_put_att(ncid, nf90_global, 'dtfast', dtfast)
    ierr=nf90_put_att(ncid, nf90_global, 'fs_mode', trim(gatt_fs_mode))  ! barotropic scheme (IMPLICIT_FS)
    if (trim(gatt_fs_mode) == 'implicit') then
      ierr=nf90_put_att(ncid, nf90_global, 'fs_rho_inf', gatt_fs_rho_inf)
      ierr=nf90_put_att(ncid, nf90_global, 'fs_nsub', gatt_fs_nsub)
    endif

! Vertical coordinate type, control parameters "theta_s", "theta_b",
! "hc", and stretching curves "Cs_w", "Cs_r" at W- and RHO-points.


    ierr=nf90_put_att(ncid, nf90_global, 'theta_s', theta_s)
    ierr=nf90_put_att(ncid, nf90_global, 'theta_b', theta_b)
    ierr=nf90_put_att(ncid, nf90_global, 'hc', hc)
    ierr=nf90_put_att(ncid, nf90_global, 'Cs_w', Cs_w)
    ierr=nf90_put_att(ncid, nf90_global, 'Cs_r', Cs_r)

! Boussinesq reference density and EOS coefficients for linear EOS.

    ierr=nf90_put_att(ncid, nf90_global, 'rho0', rho0)
    ierr=nf90_put_att (ncid, nf90_global, 'rho0_units', 'kg/m^3')
    if (.not. nonlin_eos) then
      ierr=nf90_put_att(ncid,nf90_global,'Tcoef', Tcoef)
      ierr=nf90_put_att(ncid,nf90_global,'Tcoef_units','deg Celsius-1')

      ierr=nf90_put_att(ncid, nf90_global, 'T0', T0)
      ierr=nf90_put_att (ncid, nf90_global, 'T0_units', 'deg Celsius')

      if (salinity) then
        ierr=nf90_put_att(ncid, nf90_global, 'Scoef', Scoef)
        ierr=nf90_put_att (ncid, nf90_global, 'Scoef_units', 'PSU-1')

        ierr=nf90_put_att(ncid, nf90_global, 'S0', S0)
        ierr=nf90_put_att (ncid, nf90_global, 'S0_units', 'PSU')
      endif
    endif

    ierr=nf90_put_att(ncid,nf90_global, 'visc2', visc2)            ! Horizontal viscosity and mixing coefficients.
    ierr=nf90_put_att (ncid,nf90_global, 'visc2_units', 'm^2/s')

    ierr=nf90_put_att(ncid, nf90_global, 'gamma2', gamma2)         ! Lateral slipperiness parameter
    ierr=nf90_put_att(ncid,nf90_global, 'tnu2', tnu2)
    ierr=nf90_put_att (ncid,nf90_global, 'tnu2_units', 'm^2/s')
    if (.not. lmd_mixing) then

      ierr=nf90_put_att(ncid, nf90_global, 'Akv_bak', Akv_bak)       ! Background vertical viscosity tracer mixing
      ierr=nf90_put_att (ncid, nf90_global, 'Akv_bak_units', 'm^2/s')

      ierr=nf90_put_att(ncid, nf90_global, 'Akt_bak', Akt_bak)
      ierr=nf90_put_att (ncid, nf90_global, 'Akt_bak_units', 'm^2/s')
    endif

    if (ubind_used) then
      ierr=nf90_put_att(ncid, nf90_global, 'ubind', ubind) ! Binding velocity for external data forcing at open boundari
      ierr=nf90_put_att (ncid, nf90_global, 'ubind_units', 'm/s')
    endif

    if (sponge_on) then
      ierr=nf90_put_att(ncid, nf90_global, 'v_sponge', v_sponge)   ! Maximum viscosity in sponge layer
      ierr=nf90_put_att (ncid, nf90_global, 'v_sponge_units','m^2/s')
      ierr=nf90_put_att(ncid, nf90_global, 'v_sponge_trc', v_sponge_trc) ! Maximum tracer diffusivity in sponge layer
      ierr=nf90_put_att (ncid, nf90_global, 'v_sponge_trc_units','m^2/s')
    endif

    ierr=nf90_put_att(ncid,nf90_global, 'rdrg', rdrg)              ! Bottom drag parameters.
    ierr=nf90_put_att (ncid,nf90_global, 'rdrg_units', 'm/s')

    ierr=nf90_put_att(ncid,nf90_global, 'rdrg2',rdrg2)
    ierr=nf90_put_att (ncid,nf90_global, 'rdrg2_units',&
    &'nondimensional')
    ierr=nf90_put_att(ncid,nf90_global, 'Zob', Zob)
    ierr=nf90_put_att (ncid,nf90_global, 'Zob_units', 'm')

    ! The build options and the namelist settings that replaced the cpp keys (main.F90's
    ! record_settings), as blank-separated key=value pairs
    ierr=nf90_put_att (ncid, nf90_global, 'settings', settings_record)

    ! string set added to get values from modules without struggling with circular references
    ! as those modules use roms_read_write so this module can't use them.
    ! rather the string is filled in the module's init and can be written here to all files.
    ierr=nf90_put_att (ncid, nf90_global, 'bc_options', bc_options)
    ierr=nf90_put_att (ncid, nf90_global, 'bulk_frc_options', bulk_frc_opt)
    ierr=nf90_put_att (ncid, nf90_global, 'flux_frc_options', flux_frc_opt)
    ierr=nf90_put_att (ncid, nf90_global, 'tide_options', tide_opt)
    ierr=nf90_put_att (ncid, nf90_global, 'river_frc_options', river_frc_opt)
    ierr=nf90_put_att (ncid, nf90_global, 'pipe_frc_options', pipe_frc_opt)
    ierr=nf90_put_att (ncid, nf90_global, 'particle_options', particle_opt)
    call add_git_hash(ncid)

  end subroutine put_global_atts  !]
! ---------------------------------------------------------------------
  subroutine store_string_att( char_string, string_add )  ![
    ! Add settings that affect the solution to a string
    ! which will be added to global attributes of all nc files.
    ! These strings are provenance metadata only: nothing reads them
    ! back, so running out of room truncates with a warning rather
    ! than aborting the run.
    implicit none
    ! input
    character(len=*),intent(inout) :: char_string
    character(len=*),intent(in)    :: string_add

    ! local
    integer(kind=4) :: is, ie, ie_fit
    is=len_trim( char_string )
    is=is+2
    ie=len_trim( string_add )
    ie=ie+is-1

    if (ie > len(char_string)) then
      if (mynode == 0) then
        write(*,'(1x,4A,I0,A)') 'WARNING: store_string_att: ',&
        &'output attribute string full, truncating entry: ',&
        &trim(string_add), ' (limit ', len(char_string),&
        &' chars). Run unaffected; only file metadata is incomplete.'
      endif
      ie_fit = len(char_string)
      if (is <= ie_fit) then    ! store whatever fits
        char_string(is:ie_fit) = string_add(1:ie_fit-is+1)
      endif
      return    ! don't write past the end of char_string
    endif
    char_string(is:ie) = trim(string_add)

  end subroutine store_string_att  !]
! ---------------------------------------------------------------------
  function  log2str(arg) ![
    ! Translate a logical into a string
    implicit none

    ! input
    logical,intent(in) :: arg

    character(len=5) :: log2str

    if (arg) then
      log2str = 'True '
    else
      log2str = 'False'
    endif


  end function log2str  !]
! ---------------------------------------------------------------------

end module roms_read_write
