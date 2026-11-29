module work_mod  ! was work .h but changed to work_mod for name clash with work array

#include "set_global_definitions.h"

  use param, only: lm, mm
  implicit none

! This is "work": declaration of utility work array.
!
  real(kind=8),allocatable,dimension(:,:,:) :: work

contains

  !----------------------------------------------------------------
  subroutine init_arrays_work_mod  ![
    use scalars, only: nz, init
    implicit none

    allocate( work(GLOBAL_2D_ARRAY,0:nz) ); work=init

  end subroutine init_arrays_work_mod  !]
  !----------------------------------------------------------------

end module work_mod

