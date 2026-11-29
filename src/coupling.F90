module coupling

#include "set_global_definitions.h"

  use param, only: lm, mm
  implicit none

! File "coupling":  Declare 2D arrays associated with coupling
!----- -------------  between barotropic and baroclinic modes.
! They are divided into two groups, the upper one (above !> sign)
! is 3D --> 2D forcing terms (including both direct and parametric
! forcing). They are computed by the 3D part and used as input by
! step2D. The lower group is what barotropic mode returns to 3D:
! these are fast-time-averaged barotropic variables.
!
  real(kind=8), allocatable, dimension(:,:) :: weight   ! (2, 2*ndtfast), allocated by set_weights

  real(kind=8),allocatable,dimension(:,:) :: rufrc
  real(kind=8),allocatable,dimension(:,:) :: rvfrc

  real(kind=8),allocatable,dimension(:,:) :: rhoA
  real(kind=8),allocatable,dimension(:,:) :: rhoS

  real(kind=8),allocatable,dimension(:,:) :: r_D

  real(kind=8),allocatable,dimension(:,:) :: Zt_avg1
  real(kind=8),allocatable,dimension(:,:) :: DU_avg1
  real(kind=8),allocatable,dimension(:,:) :: DV_avg1
  real(kind=8),allocatable,dimension(:,:) :: DU_avg2
  real(kind=8),allocatable,dimension(:,:) :: DV_avg2

  real(kind=8),allocatable,dimension(:,:) :: DU_avg_bak
  real(kind=8),allocatable,dimension(:,:) :: DV_avg_bak

contains

  !----------------------------------------------------------------
  subroutine init_arrays_coupling  ![
    use scalars, only: init
    implicit none

    allocate( rufrc(GLOBAL_2D_ARRAY) ) ; rufrc=init
    allocate( rvfrc(GLOBAL_2D_ARRAY) ) ; rvfrc=init
    allocate( rhoA(GLOBAL_2D_ARRAY) ) ; rhoA=init
    allocate( rhoS(GLOBAL_2D_ARRAY) ) ; rhoS=init
    allocate( r_D(GLOBAL_2D_ARRAY) ) ; r_D=init
    allocate( Zt_avg1(GLOBAL_2D_ARRAY) ) ; Zt_avg1=init
    allocate( DU_avg1(GLOBAL_2D_ARRAY) ) ; DU_avg1=init
    allocate( DV_avg1(GLOBAL_2D_ARRAY) ) ; DV_avg1=init
    allocate( DU_avg2(GLOBAL_2D_ARRAY) ) ; DU_avg2=0._8    ! avg2 need to be zero as used on RHS of set_huv1
    allocate( DV_avg2(GLOBAL_2D_ARRAY) ) ; DV_avg2=0._8    ! before being set in step2d.
    allocate( DU_avg_bak(GLOBAL_2D_ARRAY) ) ; DU_avg_bak=init
    allocate( DV_avg_bak(GLOBAL_2D_ARRAY) ) ; DV_avg_bak=init

  end subroutine init_arrays_coupling  !]

  !----------------------------------------------------------------

end module coupling
