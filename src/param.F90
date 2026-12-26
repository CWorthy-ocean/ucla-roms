module param

  ! Master module containing key roms variables used throughout the code
! and by other modules. Direct copy of param.h into module format.
#include "set_global_definitions.h"
#ifdef MPI
  use mpi_f08, only: mpi_comm
#endif
  implicit none

! DevinD: normally this was above param.opt in subroutines but since compiled alone need it here

! Need this here above param.opt for BGC to work:
  integer(kind=4), parameter :: itemp=1,isalt=2

  integer(kind=4), public :: NP_XI = 1
  integer(kind=4), public :: NP_ETA = 1
  integer(kind=4), public :: Lm, Mm
  ! "not set" markers of namelist keys that have no default (required keys): each reader
  ! checks its keys against them after the read. Not 0, which is a valid value of most.
  real(kind=8), parameter, public :: nml_unset = -9.99e33_8
  integer(kind=4), parameter, public :: nml_unset_int = -huge(1_4)
  ! LLm, MMm and nz have no default: read_nml_param stops without them
  integer(kind=4), public :: LLm = nml_unset_int, MMm = nml_unset_int
  integer(kind=4), public :: nz = nml_unset_int
  integer(kind=4), parameter, public :: NSUB_X = 1, NSUB_E = 1  ! shared-memory tiling: hardcoded, no longer namelist-configurable
  integer(kind=4), public :: nt = 1
  integer(kind=4), public :: nt_cdr_oae = 0, nt_cdr_dor = 0
  logical, public :: cdr_lite_on = .false.   ! the run has CDR_LITE tracers (read_nml_param)
  integer(kind=4), public :: nt_passive = 0, nt_bgc = 0
  ! use_marbl (MARBL_BIOGEOCHEMISTRY_SETTINGS, read by marbl_driver's
  ! read_nml_marbl in every build): MARBL runs. It needs a build with
  ! make MARBL=yes, and nt_bgc must then be MARBL's tracer count; without it
  ! nt_bgc must be 0.
  logical, public :: use_marbl = .false.
  ! salinity: the run carries salinity (tracer isalt). Without it the only
  ! active tracer is temperature, and the tracers that follow start at isalt.
  logical, public :: salinity = .true.
  ! mpi_masking: choose NP_XI x NP_ETA at start-up from the land mask and run
  ! without the all-land tiles (mpi_masking_mod). Needs a build with PIO (make PIO=yes).
  logical, public :: mpi_masking = .false.
  namelist /PARAM_SETTINGS/ NP_XI, NP_ETA, LLm, MMm,&
  &nz, nt_passive, nt_cdr_oae, nt_cdr_dor, nt_bgc, salinity, mpi_masking
  ! Maximum number of child domains extract_data writes boundary data for
  ! (the length of its per-child EXTRACT_DATA_SETTINGS arrays).
  integer(kind=4), parameter, public :: max_extract_chd = 8
  ! Length of every file-name variable: the paths read from the namelist
  ! (grdname, inifile, frcfiles, ...) and the output file names built from them.
  integer(kind=4), parameter, public :: max_name_size = 256
! Array dimensions and bounds of the used portions of sub-arrays:

#ifdef MPI
  integer(kind=4) :: nnodes,nsize

  integer(kind=4) mynode,  iSW_corn, jSW_corn,&
  &iwest, ieast, jsouth, jnorth
  type(mpi_comm) :: ocean_grid_comm
#endif

! Derived dimension parameters, number of tracers and tracer
! identification indices:

!     integer, parameter :: padd_X=(Lm_old+2)/2-(Lm_old+1)/2,
!    &                      padd_E=(Mm_old+2)/2-(Mm_old+1)/2
  integer(kind=4), parameter :: padd_X= 0,padd_E= 0

contains

  subroutine read_nml_param
!-----------------------------------------------------------------------
!     SUBROUTINE: read_nml_param
!     DESCRIPTION:
!     Read the `PARAM_SETTINGS` section of the namelist file
!
!     METHOD:
!     - Gets the name of the namelist file from the first arg to ROMS
!     - Opens the file and rewinds to the beginning
!     - Reads the relevant section
!     - Sets any variables owned by this module that depend on nml vars
!     - Close the fle
!
!     NOTES:
!     Unlike other `read_nml_` subroutines elsewhere in the code, this
!     does not call helper functions (to avoid circular dependencies).
!     The namelist opening code thus repeats `open_namelist_file` and
!     `get_namelist_fname` from `namelist_open_mod.F90`.
!-----------------------------------------------------------------------

    use mpi_f08, only: MPI_BYTE, MPI_Bcast, MPI_Abort
    use, intrinsic :: iso_fortran_env, only: iostat_end
!     Read the "FRC_OUTPUT_SETTINGS" section of the namelist file
    integer(kind=4) ::  namelist_unit, ios, is, ierr
    character(len=20) :: sr_name = "read_nml_frc_output"
    character(len=512) :: msg = ""
    character(len=max_name_size) :: nml_fname = ""

! Get the name of the namelist file
#ifdef MPI
    if (mynode == 0) then
#endif
      is=iargc() ; if (is == 1) call getarg(is,nml_fname)
#ifdef MPI
    endif
    call MPI_Bcast(nml_fname,max_name_size,MPI_BYTE, 0, ocean_grid_comm, ierr)
#endif

! Open the namelist file
    open (newunit=namelist_unit, file=nml_fname, status="old",&
    &action="read", iostat=ios)
    if (ios/=0) then
      write(*,*) "ERROR [param.F]: could not open namelist file"
#ifdef MPI
      call MPI_Abort(ocean_grid_comm, 1)
      call sleep(30) ! MPI_Abort can return: stop further output leaking through
#else
      error stop
#endif
    end if
! Go back to the beginning and find PARAM_SETTINGS section
    rewind(namelist_unit)
    read (unit=namelist_unit, nml=PARAM_SETTINGS, iostat=ios, iomsg=msg)

! Abort if not found
    if (ios /= 0) then
      if (ios == iostat_end) then
        write(*,*) "ERROR [param.F]: the PARAM_SETTINGS section is required in the namelist file, ",&
        &"but it is missing"
      else
        write(*,*) "ERROR [param.F]: could not read section ",&
        &"PARAM_SETTINGS of namelist file: ", trim(msg)
      end if
#ifdef MPI
      call MPI_Abort(ocean_grid_comm, 1)
      call sleep(30) ! MPI_Abort can return: stop further output leaking through
#else
      error stop
#endif
    end if

! Close the namelist file
    close(namelist_unit)

! Keys without a default
    if (LLm == nml_unset_int .or. MMm == nml_unset_int .or. nz == nml_unset_int) then
      if (LLm == nml_unset_int) write(*,*) "ERROR [param.F]: PARAM_SETTINGS LLm is required (no default)"
      if (MMm == nml_unset_int) write(*,*) "ERROR [param.F]: PARAM_SETTINGS MMm is required (no default)"
      if (nz == nml_unset_int) write(*,*) "ERROR [param.F]: PARAM_SETTINGS nz is required (no default)"
#ifdef MPI
      call MPI_Abort(ocean_grid_comm, 1)
      call sleep(30) ! MPI_Abort can return: stop further output leaking through
#else
      error stop
#endif
    end if

! Set relevant variables based on namelist values
#ifdef MPI
    Lm=(LLm+NP_XI-1)/NP_XI
    Mm=(MMm+NP_ETA-1)/NP_ETA
    if (mynode==0) then
    end if
#else
    Lm = LLm
    Mm = MMm
#endif

    nt = nt_passive + nt_bgc + 2*nt_cdr_oae + nt_cdr_dor + 1
    if (salinity) nt = nt+ 1


    cdr_lite_on = nt_cdr_oae > 0 .or. nt_cdr_dor > 0

  end subroutine read_nml_param


end module param
