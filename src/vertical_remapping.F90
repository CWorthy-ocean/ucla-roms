module vertical_remapping

  ! vertical remapping module
  ! --------------------

#include "set_global_definitions.h"


  use dimensions, only: nz

  implicit none

  private

  public remap_src_to_grid

contains

! ----------------------------------------------------------------------
  subroutine remap_src_to_grid(N_src, H_src, t_src, N_tgt, H_tgt, t_tgt, monotone)

    ! Perform conservative remapping of a depth profile from the source grid to the
    ! target (current) grid using piecewise parabolic reconstruction.
    !
    ! With monotone (default .false.), the parabolas are limited (limit_parabolas), so
    ! that the target values stay within the range of the source column (times the
    ! ratio of the two columns' depths, if these differ): no new extrema, and no
    ! negative values from a non-negative column.

    implicit none

    integer(kind=4), intent(in)                 :: N_src
    real(kind=8), dimension(N_src), intent(in)  :: H_src
    real(kind=8), dimension(N_src), intent(in)  :: t_src
    integer(kind=4), intent(in)                 :: N_tgt
    real(kind=8), dimension(N_tgt), intent(in)  :: H_tgt
    real(kind=8), dimension(N_tgt), intent(out) :: t_tgt
    logical, intent(in), optional               :: monotone

    ! local
    logical :: limited
    real(kind=8), dimension(N_src) :: edge_bot, edge_top   ! limited values at each cell's two interfaces
    real(kind=8) :: depth_ratio
    real(kind=8) :: one_third
    integer(kind=4) :: k,k_new,trc,idx
    real(kind=8), dimension(N_src+1) :: interface_values
    real(kind=8) :: total_depth_src, total_depth_tgt
    real(kind=8), dimension(N_src) :: a0, a1, a2
    real(kind=8), dimension(N_src+1) :: z_orig_interfaces
    real(kind=8), dimension(N_src) :: H_orig
    real(kind=8) :: H_src_tot

    integer(kind=4) :: curr_src_index
    integer(kind=4), dimension(N_tgt) :: tgt_index_start
    integer(kind=4), dimension(N_tgt) :: tgt_index_end

    ! Keep track of how far up we are in the water column
    real(kind=8) :: curr_tgt_height, curr_src_height

    ! Keep track of where in each H_orig cell the interfaces of H_tgt are
    real(kind=8), dimension(N_tgt) :: tgt_frac_start
    real(kind=8), dimension(N_tgt) :: tgt_frac_end

    ! This holds the integrated_values
    real(kind=8), dimension(N_tgt) :: definite_integral

    ! Temporary array to hold the remapped fluxes
    real(kind=8), dimension(N_tgt) :: t_tmp

    ! Scalars to hold the tracer mass in each cell
    real(kind=8) :: total_t_src
    real(kind=8) :: total_t_tgt
    real(kind=8) :: total_t_diff
    real(kind=8) :: cellwise_mass_frac


    tgt_frac_start(:) = 0.0_8
    tgt_frac_end(:)   = 0.0_8

    definite_integral(:) = 0.0_8
    t_tmp(:) = 0.0_8
    t_tgt(:) = 0.0_8

    limited = .false.
    if (present(monotone)) limited = monotone
    one_third = 0.3333333333_8                 ! ten digits: the correction below makes up for the rest
    if (limited) one_third = 1.0_8/3.0_8

    call calc_interface_values(N_src, H_src, t_src, interface_values)

    ! Compare total depths and expand/contract current grid to match original depth
    total_depth_src = 0
    total_depth_tgt = 0
    do k=1,N_tgt
      total_depth_tgt = total_depth_tgt + H_tgt(k)
    enddo

    do k=1,N_src
      total_depth_src = total_depth_src + H_src(k)
    enddo

    total_t_src = 0.0_8
    do k=1,N_src
      a0(k) = interface_values(k)
      a1(k) = 6*t_src(k) - 4*interface_values(k) - 2*interface_values(k+1)
      a2(k) = 3*(interface_values(k) + interface_values(k+1) - 2*t_src(k))
      total_t_src = total_t_src + t_src(k)*H_src(k)
    enddo

    if (limited) then
      call limit_parabolas(N_src, t_src, interface_values, edge_bot, edge_top)
      do k=1,N_src
        a0(k) = edge_bot(k)
        a1(k) = 6*t_src(k) - 4*edge_bot(k) - 2*edge_top(k)
        a2(k) = 3*(edge_bot(k) + edge_top(k) - 2*t_src(k))
      enddo
    endif

    ! These are vector copies of the source and target column.
    do k = 1,N_src
      H_orig(k) = H_src(k)
    enddo

    ! Match the thicknesses of the source and target columns
    do k = 1,N_src
      H_orig(k) = H_orig(k) * (total_depth_tgt / total_depth_src)
    enddo
    !! The division and multiplication in the above step may not make the total column thicknesses
    !! match exactly, so one more really small correction will be added to the top layer.
    H_src_tot = 0
    do k = 1,N_src
      H_src_tot = H_src_tot + H_orig(k)
    enddo
    H_orig(N_src) = H_orig(N_src) + total_depth_tgt - H_src_tot

    !! Also keep track of the original interface depths.
    z_orig_interfaces(1) = 0
    do k = 1,N_src
      z_orig_interfaces(k+1) = z_orig_interfaces(k) + H_orig(k)
    enddo

    ! Keep track of how far up we are in the water column
    tgt_index_start = 1
    tgt_index_end = 1
    curr_tgt_height = H_tgt(1)
    curr_src_height = H_orig(1)
    curr_src_index = 1

    ! Sort the source and target cell heights so we know how to perform the integration
    do k_new = 1,N_tgt-1

      do while (curr_tgt_height > curr_src_height)
        curr_src_index = curr_src_index + 1
        curr_src_height = curr_src_height + H_orig(curr_src_index)
      enddo

      tgt_index_end(k_new) = curr_src_index
      tgt_index_start(k_new+1) = curr_src_index

      tgt_frac_end(k_new) = (curr_tgt_height - z_orig_interfaces(curr_src_index)) / H_orig(curr_src_index)
      tgt_frac_start(k_new+1) = tgt_frac_end(k_new)

      curr_tgt_height = curr_tgt_height + H_tgt(k_new+1)

    enddo

    ! Remap by integrating the piecewise parabolas from the source grid
    tgt_index_end(N_tgt) = N_src
    tgt_frac_end(N_tgt)  = 1

    total_t_tgt = 0
    do k = 1,N_tgt

      do idx = tgt_index_start(k),tgt_index_end(k)

        if (tgt_index_start(k) == tgt_index_end(k)) then
          definite_integral(k) = integrate(a0(idx), a1(idx), a2(idx), tgt_frac_start(k), tgt_frac_end(k), one_third)*H_src(idx)
        elseif ((idx == tgt_index_start(k)) .and. (idx < tgt_index_end(k))) then
          definite_integral(k) = integrate(a0(idx), a1(idx), a2(idx), tgt_frac_start(k), 1.0_8, one_third)*H_src(idx)
        elseif ((idx < tgt_index_end(k)) .and. (idx > tgt_index_start(k))) then
          definite_integral(k) = definite_integral(k) + integrate(a0(idx), a1(idx), a2(idx), 0.0_8, 1.0_8, one_third)*H_src(idx)
        else
          definite_integral(k) = definite_integral(k) +&
          &integrate(a0(idx), a1(idx), a2(idx), 0.0_8, tgt_frac_end(k), one_third)*H_src(idx)
        endif

      enddo
      t_tmp(k) = definite_integral(k) / H_tgt(k)
      total_t_tgt = total_t_tgt + t_tmp(k)*H_tgt(k)
    enddo

    if (limited) then
      ! The limited parabolas keep the cell means, so the remapping conserves the
      ! column to round-off without a correction. Only round-off is cut off here.
      depth_ratio = total_depth_src / total_depth_tgt
      do k = 1,N_tgt
        t_tgt(k) = min(max(t_tmp(k), minval(t_src)*depth_ratio), maxval(t_src)*depth_ratio)
      enddo
      return
    endif

    ! Correction to ensure exact tracer conservation in the remapping
    ! We distribute the correction over the entire column, where the cellwise amount
    ! depends on how much of the column mass the cell contains
    total_t_diff = total_t_tgt - total_t_src

    if (total_t_tgt /= 0.0_8) then
      do k = 1,N_tgt
        cellwise_mass_frac = t_tmp(k) / total_t_tgt
        t_tgt(k) = t_tmp(k) - total_t_diff*cellwise_mass_frac
      enddo
    endif

  end subroutine remap_src_to_grid
! ----------------------------------------------------------------------
  subroutine limit_parabolas(N_src, arr, int_vals, edge_bot, edge_top)

    ! Limit the interface values of each cell so that its parabola is monotone and
    ! stays between the means of the cells around it, with the cell's mean unchanged
    ! (Colella and Woodward 1984, Eq. 1.10; White and Adcroft 2008). The extrapolated
    ! values at the bottom and the surface are kept within the range of the column.

    implicit none

    integer(kind=4), intent(in) :: N_src
    real(kind=8), dimension(N_src), intent(in)    :: arr
    real(kind=8), dimension(N_src+1), intent(in)  :: int_vals
    real(kind=8), dimension(N_src), intent(out)   :: edge_bot, edge_top

    integer(kind=4) :: k
    real(kind=8) :: slope, curv

    do k = 1,N_src
      if (k > 1) then
        edge_bot(k) = min(max(int_vals(k), min(arr(k-1),arr(k))), max(arr(k-1),arr(k)))
      else
        edge_bot(k) = min(max(int_vals(k), minval(arr)), maxval(arr))
      endif
      if (k < N_src) then
        edge_top(k) = min(max(int_vals(k+1), min(arr(k),arr(k+1))), max(arr(k),arr(k+1)))
      else
        edge_top(k) = min(max(int_vals(k+1), minval(arr)), maxval(arr))
      endif

      slope = edge_top(k) - edge_bot(k)
      curv  = 6*(arr(k) - 0.5_8*(edge_bot(k) + edge_top(k)))
      if ((edge_top(k) - arr(k))*(arr(k) - edge_bot(k)) <= 0.0_8) then
        edge_bot(k) = arr(k)                       ! extremum: constant in the cell
        edge_top(k) = arr(k)
      elseif (slope*curv > slope**2) then          ! overshoot near the bottom interface
        edge_bot(k) = 3*arr(k) - 2*edge_top(k)
      elseif (slope*curv < -slope**2) then         ! overshoot near the top interface
        edge_top(k) = 3*arr(k) - 2*edge_bot(k)
      endif
    enddo

  end subroutine limit_parabolas
! ----------------------------------------------------------------------
  real(kind=8) function integrate(a0, a1, a2, z0, z1, one_third) ![
    ! Definite integration of a parabola

    implicit none

    real(kind=8) :: a0, a1, a2, z0, z1, one_third

    integrate = a0 * (z1 - z0) + 0.5_8*a1*(z1**2 - z0**2) +&
    &one_third*a2*(z1**3 - z0**3)

  end function integrate !]
! ----------------------------------------------------------------------
  subroutine calc_interface_values(N_src, H, arr, int_vals)  ![

    ! Interpolate/extrapolate values from cell centers to the cell interfaces

    implicit none

    integer(kind=4), intent(in) :: N_src
    real(kind=8), dimension(N_src), intent(in)    :: H
    real(kind=8), dimension(N_src), intent(in)    :: arr
    real(kind=8), dimension(N_src+1), intent(out) :: int_vals

    real(kind=8), dimension(0:3) :: B
    real(kind=8), dimension(0:3,0:3) :: M
    real(kind=8) :: h_b
    real(kind=8) :: h_t
    real(kind=8) :: iH
    real(kind=8) :: Ts_bot
    real(kind=8) :: Ts_top

    integer(kind=4) :: k, kk, kkp, kkp1, trc
    integer(kind=4) :: ord = 3

    !!                  Get tracer values at layer interfaces                !!
    !!  Calculated with Implicit Fourth-order scheme using Thomas algorithm  !!
    !!                   (White and Adcroft, 2008, Eq. 46)                   !!

    !! Bottom boundary extrapolation
    !! Calculated using a polynomial of order "ord" over the bottom (ord+1) cells

    h_b = 0
    h_t = H(1)
    iH  = 1.0_8 / (h_t - h_b)

    do k = 0,ord
      do kk = 0,ord
        kkp1 = kk+1
        M(k,kk) = (1.0_8 / kkp1) * iH * (h_t**(kkp1) - h_b**(kkp1))
      enddo

      h_b = h_b + H(k+1)
      h_t = h_t + H(k+2)
      iH = 1.0_8/(h_t - h_b)
      B(k) = arr(k+1)
    enddo

    Ts_bot = gauss(M,B,ord)

    !! Top boundary extrapolation
    h_b = 0
    h_t = H(N_src)
    iH = 1.0_8 / (h_t - h_b)
    do k = 0,ord
      do kk = 0,ord
        kkp1 = kk+1
        M(k,kk) = (1.0_8 / kkp1) * iH * (h_t**kkp1 - h_b**kkp1)
      enddo

      h_b = h_b + H(N_src-k)
      h_t = h_t + H(N_src-1-k)
      iH = 1.0_8 / (h_t - h_b)
      B(k) = arr(N_src-k)
    enddo

    Ts_top = gauss(M,B,ord)
    !!!!!!!!!!!!!!!!!!!!!!

    call thomas_PPM(N_src, Ts_bot, Ts_top, arr, H, int_vals)

  end subroutine calc_interface_values  !]
! ----------------------------------------------------------------------
  real(kind=8) function gauss(M, b, ord) ![

    !! This routine uses Gaussian Elimination to reduce the matrix M to row-echelon form (lower triangular).
    !! It only returns the first element of the solution vector.

    implicit none

    real(kind=8), dimension(0:3,0:3), intent(inout) :: M
    real(kind=8), dimension(0:3), intent(inout) :: b
    integer(kind=4), intent(in) :: ord
    real(kind=8) :: ratio
    integer(kind=4) :: i,j,k

    !! Starting from the last row, we're going to work upwards to
    !! make M a lower triangular matrix
    do i = ord,1,-1
      !! Iterate over all rows above i
      do j = 0,(i-1)
        ratio = M(j,i) / M(i,i)

        !! Iterate over all columns up to i.
        !! This operation basically is multiplying the ith row by "ratio" and adding it to the jth row
        do k = 0,i
          M(j,k) = M(j,k) - ratio*M(i,k)
        enddo
        b(j) = b(j) - ratio*b(i)
      enddo
    enddo

    gauss = (b(0) / M(0,0))

  end function gauss !]
! ----------------------------------------------------------------------
  subroutine thomas_PPM(N_src, Ts_bot, Ts_top, arr, H, int_vals)  ![

    ! Extremely efficient tridiagonal matrix solver for cases where we
    ! have a diagonally dominant input matrix

    implicit none

    integer(kind=4), intent(in) :: N_src
    real(kind=8), intent(in) :: Ts_bot
    real(kind=8), intent(in) :: Ts_top
    real(kind=8), dimension(N_src),   intent(in)  :: arr
    real(kind=8), dimension(N_src),   intent(in)  :: H
    real(kind=8), dimension(N_src+1), intent(out) :: int_vals

    integer(kind=4) :: n,t,k
    real(kind=8), dimension(N_src+1) :: a, b, c, d, cp, dp, x
    real(kind=8) :: h0, h1, alpha, beta, d1, d2

    n = N_src+1

    ! Solution for top and bottom boundaries
    b(1) = 1.0_8
    b(n) = 1.0_8
    d(1) = Ts_bot
    d(n) = Ts_top
    a(n) = 0
    c(1) = 0

    ! Fill interior of tridiagonal matrix
    do k=2,(n-1)
      h0 = H(k-1)
      h1 = H(k)

      alpha = (h1**2) / ((h0 + h1)**2)
      beta  = (h0**2) / ((h0 + h1)**2)
      d1 = 2*(h1**2)*(h1**2 + 2*h0**2 + 3*h0*h1) / ((h0+h1)**4)
      d2 = 2*(h0**2)*(h0**2 + 2*h1**2 + 3*h0*h1) / ((h0+h1)**4)

      a(k) = alpha
      b(k) = 1.0_8
      c(k) = beta

      d(k) = d1*arr(k-1) + d2*arr(k)
    enddo

    ! Solve using Thomas algorithm
    cp(1) = c(1) / b(1)
    dp(1) = d(1) / b(1)

    do k = 2,(n-1)
      cp(k) = c(k) / (b(k) - a(k)*cp(k-1))
      dp(k) = (d(k) - a(k)*dp(k-1)) / (b(k) - a(k)*cp(k-1))
    enddo
    dp(n) = (d(n) - a(n)*dp(n-1)) / (b(n) - a(n)*cp(n-1))

    int_vals(n) = d(n)
    do k = (n-1),1,-1
      int_vals(k) = dp(k) - cp(k)*int_vals(k+1)
    enddo

  end subroutine thomas_PPM !]
!-------------------------------------------------------------------

end module vertical_remapping
