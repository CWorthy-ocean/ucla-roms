module check_switches_mod

#include "set_global_definitions.h"

  implicit none
  private

  public :: check_tiling
  public :: check_tile_bounds
contains
  ! Checking compatibility of
  subroutine check_tiling () ! dimensions of the grid and
    use error_handling_mod, only: error_log
    use param, only: nsub_e, nsub_x
    implicit none                        ! partitioning parameters:
    integer(kind=4) tile                   ! logic of the code requires

    do tile=0,NSUB_X*NSUB_E-1            ! all the tiles to be at
      call check_tile_bounds (tile) ! least two point wide.
    enddo                                ! Setting NSUB_X and NSUB_E
    call error_log%abort_check()        ! incorrectly may result in
  end subroutine check_tiling                                  ! smaller size.

  subroutine check_tile_bounds (tile)

    use param, only: &
    &     ieast, iwest, jnorth, jsouth, lm, mm, nsub_e, nsub_x
    use dimensions, only: inode, jnode
    use error_handling_mod, only: error_log

    implicit none
    character(len=17) :: sr_name="check_tile_bounds"
    character(len=1024) :: error_info
    integer(kind=4) tile, isize,jsize
#include "compute_tile_bounds.h"

    isize=iend-istr+1                    ! NOTE: run terminates, if
    jsize=jend-jstr+1                    ! violation occurs here.

    if (isize<2) then
      write(error_info, *) &
      &          'NSUB_X =', NSUB_X,  'is incompatible with Lm =', Lm, &
      &       'i_X =', i_X,  '==> istr,iend =', istr,iend

      call error_log%raise_global( &
      &        context=sr_name,&
      &        info=error_info)

    endif
    if (jsize<2) then
      write(error_info, *) &
      &          'NSUB_E =', NSUB_E,  'is incompatible with Mm =', Mm, &
      &       'j_E =', j_E,  '==> jstr,jend =', jstr,jend
      call error_log%raise_global( &
      &        context=sr_name, &
      &        info=error_info)

    endif
  end subroutine check_tile_bounds


end module check_switches_mod
