module cpp_keys_mod
  ! The cpp keys of this build as logical parameters: key_<key in lower case> is .true. when
  ! cppdefs.opt defines the key, e.g. key_marbl for MARBL. There is one parameter for each key
  ! that the source tests, grouped by the kind of key. Nothing uses them yet: they let code test
  ! a key in an ordinary if statement, a step towards selecting these features at run time.
#include "cppdefs.opt"
  implicit none
  private

  ! (d) Link and build: select libraries or fixed build properties.
#ifdef MARBL
  logical, parameter, public :: key_marbl = .true.
#else
  logical, parameter, public :: key_marbl = .false.
#endif
#ifdef PARALLEL_IO
  logical, parameter, public :: key_parallel_io = .true.
#else
  logical, parameter, public :: key_parallel_io = .false.
#endif
#ifdef MPI
  logical, parameter, public :: key_mpi = .true.
#else
  logical, parameter, public :: key_mpi = .false.
#endif
#ifdef DBLEPREC
  logical, parameter, public :: key_dbleprec = .true.
#else
  logical, parameter, public :: key_dbleprec = .false.
#endif

  ! (e) Inner-loop numerics: change expressions inside the computational loops.
#ifdef MASKING
  logical, parameter, public :: key_masking = .true.
#else
  logical, parameter, public :: key_masking = .false.
#endif
#ifdef NEUMANN_UV
  logical, parameter, public :: key_neumann_uv = .true.
#else
  logical, parameter, public :: key_neumann_uv = .false.
#endif

end module cpp_keys_mod
