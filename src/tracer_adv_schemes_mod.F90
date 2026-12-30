module tracer_adv_schemes_mod

  ! HSIMT and MPDATA tracer advection for the tracers that tracer_adv_mod
  ! assigns to them (scheme /= SCHEME_DEFAULT). Both are forward-in-time
  ! schemes with Courant-number terms, so the corrector evaluates them from
  ! the concentration at n, t(:,:,:,nstp,itrc), with the corrector transports
  ! FlxU, FlxV (time n+1/2) and the explicit vertical flux We. The implicit
  ! part Wi of the vertical transport is left to the implicit vertical solve
  ! in step3d_t, as for every other tracer. Fluxes are returned in tile arrays
  ! (fx3, fe3, fc3 of tracer_adv_mod) that step3d_t then limits (optional) and
  ! applies; nothing here changes the tracer itself.
  !
  ! Adapted from Rutgers ROMS (MIT License, (c) ROMS group),
  ! ROMS/Nonlinear/step3d_t.F and mpdata_adiff.F:
  !   HSIMT: Wu and Zhu (2010) Ocean Modelling 33, 33-51; third-order spatial
  !     interpolation at the middle time level with a TVD limiter (monotone,
  !     it trims extrema). Horizontal and vertical.
  !   MPDATA: Smolarkiewicz (1983, 1984), 3-D with the cross terms and the
  !     third-order terms of the antidiffusive velocities (Rutgers
  !     MPDATA_HOT), and Smolarkiewicz and Grabowski (1990) beta-ratio flux
  !     limiter as in Rutgers mpdata_adiff, applied to every antidiffusive pass.
  !     Positive definite, more diffusive than the default scheme, and about
  !     twice its cost.
  !
  ! Differences from Rutgers, all forced by the ucla-roms time stepping:
  !   * Rutgers feeds the schemes with t(:,:,:,3,:), the half-step predictor
  !     (a first-order upstream half step for these tracers, see its
  !     pre_step3d.F). Here the predictor of ucla-roms is the C4 half step,
  !     not suited as input of a forward-in-time scheme, and its result is
  !     left unused by these tracers: fluxes come from t(nstp).
  !   * Courant numbers and the intermediate MPDATA concentration use the
  !     thickness Hz_exp = Hz(n) - dt*pm*pn*(div(FlxU,FlxV) + d(We)/dk), the
  !     thickness left by the explicit transport only (hzx). The thickness
  !     Hz of step3d_t is that of n+1 and also contains the Wi divergence,
  !     which these schemes do not advect. Hz(n) is not stored at the
  !     corrector; with the continuity relation used by pre_step3d (the
  !     transports FlxU, FlxV, We, Wi take Hz(n) to Hz(n+1)) it follows that
  !     Hz_exp = Hz + dt*pm*pn*(Wi(k) - Wi(k-1)), which is what is computed.
  !   * Rutgers adds Wi to the vertical Courant number of the antidiffusive
  !     velocities (OMEGA_IMPLICIT): not here, Wi is not part of the
  !     intermediate field.
  !   * MPDATA does a first-order upstream step, the antidiffusive pass(es)
  !     and sums the fluxes; Rutgers advances Ta and t in sequence. The
  !     resulting update of the content is the same. Passes after the first
  !     use the previous pass's limited antidiffusive velocities as the
  !     pseudo-velocity (Rutgers has one pass).
  !   * Rutgers sets the intermediate field outside open boundaries to its
  !     interior neighbour; here the ghost cell of t(nstp) (what t3dbc left
  !     there) is used, as the first-order upstream flux of the default
  !     scheme, and the antidiffusive flux through domain-edge faces is zero.
  !   * Land cells have Ta = 0; in the Tmin of the beta ratio they are skipped
  !     explicitly (Rutgers multiplies by a large number, which works only if
  !     land values are not zero).
  !   * HSIMT: 1/Ka in the vertical is guarded like the horizontal one.
  !
  ! Courant numbers. The flux-form update is
  !   Hz*t(n+1) = Hz*t(n) - dt*pm*pn*(F(i+1) - F(i) + ...),
  ! so for a flux F = FlxU*t the Courant number at a u face is
  !   cu = FlxU*dt*pm_u*pn_u/Hz_u,  pm_u = (pm(i-1)+pm(i))/2, likewise pn_u, and
  !   1/Hz_u = (1/Hz(i-1)+1/Hz(i))/2 with Hz = hzx; for v faces the same with
  !   FlxV; vertically cw = We*dt*pm*pn/(z_r(k+1)-z_r(k)).
  !
  ! Halo exchanges per step: HSIMT none (t(nstp) and the transports are
  ! valid on entry in a halo of 2; hzx uses Wi, valid there as well).
  ! MPDATA: one exchange of the intermediate field per tracer (width 2,
  ! with corners) and, with mpdata_iters > 1, per tracer and pass, one of
  ! the intermediate field and one of the three antidiffusive velocities.
  ! Scratch is tile sized and allocated once.
  !
  ! mpdata_plain: the antidiffusive velocity without the third-order terms,
  ! X/(1-|A|) (Rutgers mpdata_adiff without MPDATA_HOT; X is the
  ! second-order velocity with the cross terms of Smolarkiewicz 1984), and
  ! without the beta-ratio limiter: positive definite, not monotone, cheaper.

#include "set_global_definitions.h"
  use dimensions, only: nx, ny, nz, inode, jnode
  use param, only: np_xi, np_eta
  use grid, only: pm, pn, rmask, umask, vmask, dm_u, dn_u, dm_v, dn_v, dm_r, dn_r
  use ocean_vars, only: FlxU, FlxV, We, Wi, Hz, z_r
  use scalars, only: dt, nstp, nnew
  use tracers, only: t
  use roms_mpi, only: exchange_xxx
  use open_boundary_mod, only: ew_periodic, ns_periodic   ! in WESTERN_EDGE etc.
  use tracer_adv_mod, only: any_hsimt, any_mpdata, mpdata_iters, mpdata_plain, scheme,&
  &posdef_limit, fx3, fe3, fc3, rlim, posdef_ratio, exchange_posdef_ratio,&
  &posdef_tally, LIM_ADV, SCHEME_MPDATA, SCHEME_HSIMT
  use tracer_adv_mod, only: mono_limit, fxl, fel, fcl, mono_c0, rmp, rmm, mono_mx, mono_mn,&
  &mono_nlim, mono_nviol, mono_nlow, mono_vmax, mono_nneg, mono_cor, mono_anti,&
  &mono_do_check, fc3u   ! TEST ONLY
  use tracer_adv_mod, only: mono_act, mono_nlevA   ! TEST ONLY (slab form)
  use advection, only: t_vadv_cor, t_vadv_reset_cache
  use mixing, only: u3fade_u, u3fade_v                          ! TEST ONLY (slab form)
  use tracer_adv_mod, only: mono_where_faded, slab_now          ! TEST ONLY (slab form)

  implicit none
  private

  public :: init_tracer_adv_schemes, prepare_schemes_step
  public :: hsimt_hflux, upstream_hflux, apply_split_corrector
  public :: mono_save_content   ! TEST ONLY
  public :: mono_slab_prepare_step, mono_slab_vflux, mono_slab_ratio, mono_slab_exchange,&
  &mono_slab_apply, mono_slab_next_level, sw_fup, sw_fdn, tile_act, mono_slab_swept   ! TEST ONLY

  real(kind=8), parameter :: eps1 = 1.d-12         ! HSIMT (Rutgers eps1)
  real(kind=8), parameter :: cc1 = 0.25d0          ! HSIMT limiter coefficients
  real(kind=8), parameter :: cc2 = 0.5d0
  real(kind=8), parameter :: cc3 = 1.d0/12.d0
  real(kind=8), parameter :: eps = 1.d-18          ! MPDATA (Rutgers mpdata_adiff)
  real(kind=8), parameter :: eps2 = 1.d-10
  real(kind=8), parameter :: large = 1.d20

  ! Domain edges (never true across a periodic seam) and the cell range with
  ! valid data: halo of 2, or the first ghost cell at a domain edge.
  logical :: wedge = .false., eedge = .false., sedge = .false., nedge = .false.
  integer(kind=4) :: ib0, ib1, jb0, jb1

  ! Thickness left by the explicit transport and its inverse (all schemes)
  real(kind=8), allocatable :: hzx(:,:,:), ohz(:,:,:)
  ! MPDATA: physical Courant numbers; intermediate field; its vertical
  ! gradient; vertical-gradient terms of the u and v
  ! faces of one level; two sets of antidiffusive (pseudo-)velocities; beta
  ! ratios; antidiffusive fluxes
  real(kind=8), allocatable :: cu0(:,:,:), cv0(:,:,:), cw0(:,:,:)
  real(kind=8), allocatable :: tas(:,:,:), gz(:,:,:), czu(:,:), czv(:,:)
  ! 0 on water, huge on land: added to a neighbour's value in the minimum of
  ! the beta ratio, so that land neighbours drop out of it
  real(kind=8), allocatable :: landbig(:,:)
  real(kind=8), allocatable :: ua(:,:,:), va(:,:,:), wa(:,:,:)
  real(kind=8), allocatable :: ub(:,:,:), vb(:,:,:), wb(:,:,:)
  real(kind=8), allocatable :: bup(:,:,:), bdn(:,:,:)
  real(kind=8), allocatable :: fxa(:,:,:), fea(:,:,:), fca(:,:,:)
  ! TEST ONLY (slab form of the monotone limiter): 2-D work slabs and level flags
  real(kind=8), allocatable :: sw_flx(:,:), sw_ax(:,:), sw_fle(:,:), sw_ae(:,:)
  real(kind=8), allocatable :: sw_fdn(:,:), sw_fup(:,:)
  ! positive and negative parts of the antidiffusive fluxes, faded-cell mask
  ! (precomputed so the ratio loop carries no computed value between i)
  real(kind=8), allocatable :: sw_axp(:,:), sw_axn(:,:), sw_aep(:,:), sw_aen(:,:), sw_fad(:,:)
  logical, allocatable :: lev_act(:), lev_lim(:), lev_rlt(:), rdirty(:)
  logical :: tile_act = .true.

contains

!------------------------------------------------------------------------------
  subroutine apply_split_corrector(itrc, istr, iend, jstr, jend, FC)
    ! Corrector of a split-flux tracer, called by step3d_t after the
    ! tracer's horizontal fluxes (in fx3, fe3) and its sources so far (in
    ! t(nnew)): vertical fluxes into fc3 (MPDATA also corrects fx3, fe3), the
    ! optional limiter and the three flux divergences applied to t(nnew). FC
    ! is step3d_t's row scratch.
    integer(kind=4), intent(in) :: itrc, istr, iend, jstr, jend
    real(kind=8), intent(inout) :: FC(istr-2:iend+2,0:nz)
    integer(kind=4) :: i, j, k
    ! limited vertical fluxes through the faces below and above level k
    real(kind=8) :: fdn(istr:iend,jstr:jend), fup(istr:iend,jstr:jend)

    if (scheme(itrc) == SCHEME_MPDATA) then
      ! Donor-cell step and intermediate field, its halo, then the
      ! antidiffusive passes
      call mpdata_donor(itrc, tas, fx3, fe3, fc3)
      call exchange_xxx(tas)
      call mpdata_passes(itrc, tas, fx3, fe3, fc3)
    else
      ! Vertical fluxes of the HSIMT and default-scheme tracers
      call t_vadv_reset_cache
      do j = jstr, jend
        if (scheme(itrc) == SCHEME_HSIMT) then
          call hsimt_vflux(FC, istr, iend, j, itrc)
        else
          call t_vadv_cor(FC, istr, iend, j, itrc)
        endif
        do k = 0, nz
          do i = istr, iend
            fc3(i,j,k) = FC(i,k)
          enddo
        enddo
      enddo
    endif

    ! TEST ONLY: monotone limiter; leaves the limited fluxes in fx3, fe3,
    ! fc3, applied by the plain branch below. For a tracer with both limiters
    ! it replaces the positivity limiter on these fluxes (see tracer_adv_mod).
    if (mono_limit(itrc)) then
      if (allocated(fc3u)) fc3u = fc3     ! unlimited vertical flux (diag_trc)
      call mono_limit_fluxes(itrc)
    endif

    ! Flux divergences. A limited face flux is the flux times the R of its
    ! donor cell (the flux sign decides the donor), with R from posdef_ratio
    ! and its halo exchanged; top and bottom faces are zero and not limited.
    ! The diagnostic posdef_report only reads R; it returns at once when off.
    ! (merge with plain operands keeps the loops vectorizable; the products
    ! are those of scaling each flux first.)
    if (posdef_limit(itrc) .and. .not. mono_limit(itrc)) then
      call posdef_ratio(t(:,:,:,nnew,itrc))
      call posdef_tally(itrc, LIM_ADV)
      call exchange_posdef_ratio
      do j = jstr, jend
        do i = istr, iend
          fdn(i,j) = fc3(i,j,0)
        enddo
      enddo
      do k = 1, nz
        if (k < nz) then
          do j = jstr, jend
            do i = istr, iend
              fup(i,j) = fc3(i,j,k)*merge(rlim(i,j,k), rlim(i,j,k+1), fc3(i,j,k) > 0._8)
            enddo
          enddo
        else
          do j = jstr, jend
            do i = istr, iend
              fup(i,j) = fc3(i,j,nz)
            enddo
          enddo
        endif
        do j = jstr, jend
          do i = istr, iend
            t(i,j,k,nnew,itrc) = t(i,j,k,nnew,itrc) - dt*pm(i,j)*pn(i,j)*(&
            &fx3(i+1,j,k)*merge(rlim(i,j,k), rlim(i+1,j,k), fx3(i+1,j,k) > 0._8)&
            &-fx3(i,j,k)*merge(rlim(i-1,j,k), rlim(i,j,k), fx3(i,j,k) > 0._8)&
            &+fe3(i,j+1,k)*merge(rlim(i,j,k), rlim(i,j+1,k), fe3(i,j+1,k) > 0._8)&
            &-fe3(i,j,k)*merge(rlim(i,j-1,k), rlim(i,j,k), fe3(i,j,k) > 0._8)&
            &+fup(i,j)-fdn(i,j))
            fdn(i,j) = fup(i,j)
          enddo
        enddo
      enddo
    else
      do k = 1, nz
        do j = jstr, jend
          do i = istr, iend
            t(i,j,k,nnew,itrc) = t(i,j,k,nnew,itrc) - dt*pm(i,j)*pn(i,j)*(&
            &fx3(i+1,j,k)-fx3(i,j,k)+fe3(i,j+1,k)-fe3(i,j,k)+fc3(i,j,k)-fc3(i,j,k-1))
          enddo
        enddo
      enddo
    endif

  end subroutine apply_split_corrector

!------------------------------------------------------------------------------
  subroutine mono_save_content(itrc)
    ! TEST ONLY: keep the content Hz(n)*t(n) that t(nnew) holds at entry of
    ! step3d_t (pre_step3d), before the isoneutral diffusion and the sources
    ! are added, for the upwind update of the monotone limiter.
    integer(kind=4), intent(in) :: itrc
    integer(kind=4) :: i, j, k
    do k = 1, nz
      do j = 1, ny
        do i = 1, nx
          mono_c0(i,j,k) = t(i,j,k,nnew,itrc)
        enddo
      enddo
    enddo
  end subroutine mono_save_content

!------------------------------------------------------------------------------
  subroutine mono_limit_fluxes(itrc)
    ! TEST ONLY. Monotone flux-corrected transport (Zalesak 1979, as WRF
    ! advect_scalar_mono) of the corrector advective fluxes in fx3, fe3, fc3
    ! (C4 horizontal of t(nrhs), explicit vertical with We). Low order:
    ! first-order upwind of t(nstp) with the same transports; its update is
    !   tL = (C0 - dt*pm*pn*div(F_L))/Hz_x,  Hz_x = Hz + dt*pm*pn*(Wi(k)-Wi(k-1)),
    ! C0 = Hz(n)*t(n) (mono_c0), Hz_x the thickness left by the explicit
    ! transport (the implicit Wi part is solved later, upwind, in step3d_t).
    ! Bounds: min/max of t(nstp) over the cell, its 4 horizontal and 2 vertical
    ! wet neighbours, and tL itself. The antidiffusive fluxes A = F - F_L are
    ! scaled by min(R+ of the receiving cell, R- of the donor cell), R from the
    ! bound room Q and the summed in/out antidiffusive content P. Faces on land
    ! (umask/vmask 0, including the river faces) and the top and bottom faces
    ! keep their flux (A = 0). Ghost cells outside the domain have R = 1.
    ! Exactly conservative: each face carries one flux. Leaves the limited
    ! fluxes in fx3, fe3, fc3; nothing here changes t.
    integer(kind=4), intent(in) :: itrc
    integer(kind=4) :: i, j, k
    real(kind=8) :: cff, hzx, tl, tmx, tmn, pin, pout, c, tf, tol
    real(kind=8), parameter :: margin = 1._8 - 1.e-12_8   ! rounding headroom on R

    ! Low-order fluxes; fx3, fe3, fc3 become the antidiffusive fluxes
    do k = 1, nz
      do j = 1, ny
        do i = 1, nx+1
          if (umask(i,j) /= 0._8) then
            fxl(i,j,k) = max(FlxU(i,j,k),0._8)*t(i-1,j,k,nstp,itrc)&
            &+ min(FlxU(i,j,k),0._8)*t(i,j,k,nstp,itrc)
          else
            fxl(i,j,k) = fx3(i,j,k)
          endif
          fx3(i,j,k) = fx3(i,j,k) - fxl(i,j,k)
        enddo
      enddo
      do j = 1, ny+1
        do i = 1, nx
          if (vmask(i,j) /= 0._8) then
            fel(i,j,k) = max(FlxV(i,j,k),0._8)*t(i,j-1,k,nstp,itrc)&
            &+ min(FlxV(i,j,k),0._8)*t(i,j,k,nstp,itrc)
          else
            fel(i,j,k) = fe3(i,j,k)
          endif
          fe3(i,j,k) = fe3(i,j,k) - fel(i,j,k)
        enddo
      enddo
    enddo
    do k = 0, nz
      do j = 1, ny
        do i = 1, nx
          if (k == 0 .or. k == nz) then
            fcl(i,j,k) = fc3(i,j,k)
          else
            fcl(i,j,k) = max(We(i,j,k),0._8)*t(i,j,k,nstp,itrc)&
            &+ min(We(i,j,k),0._8)*t(i,j,k+1,nstp,itrc)
          endif
          fc3(i,j,k) = fc3(i,j,k) - fcl(i,j,k)
        enddo
      enddo
    enddo

    ! Bounds and the ratios R+ (rmp), R- (rmm)
    do k = 1, nz
      do j = 1, ny
        do i = 1, nx
          if (rmask(i,j) == 0._8) then
            rmp(i,j,k) = 1._8; rmm(i,j,k) = 1._8
            mono_mx(i,j,k) = 0._8; mono_mn(i,j,k) = 0._8
            cycle
          endif
          cff = dt*pm(i,j)*pn(i,j)
          hzx = Hz(i,j,k) + cff*(Wi(i,j,k)-Wi(i,j,k-1))
          tl = (mono_c0(i,j,k) - cff*(fxl(i+1,j,k)-fxl(i,j,k)+fel(i,j+1,k)-fel(i,j,k)&
          &+fcl(i,j,k)-fcl(i,j,k-1)))/hzx
          tmx = t(i,j,k,nstp,itrc); tmn = tmx
          if (rmask(i-1,j) /= 0._8) then
            tmx = max(tmx, t(i-1,j,k,nstp,itrc)); tmn = min(tmn, t(i-1,j,k,nstp,itrc))
          endif
          if (rmask(i+1,j) /= 0._8) then
            tmx = max(tmx, t(i+1,j,k,nstp,itrc)); tmn = min(tmn, t(i+1,j,k,nstp,itrc))
          endif
          if (rmask(i,j-1) /= 0._8) then
            tmx = max(tmx, t(i,j-1,k,nstp,itrc)); tmn = min(tmn, t(i,j-1,k,nstp,itrc))
          endif
          if (rmask(i,j+1) /= 0._8) then
            tmx = max(tmx, t(i,j+1,k,nstp,itrc)); tmn = min(tmn, t(i,j+1,k,nstp,itrc))
          endif
          if (k > 1) then
            tmx = max(tmx, t(i,j,k-1,nstp,itrc)); tmn = min(tmn, t(i,j,k-1,nstp,itrc))
          endif
          if (k < nz) then
            tmx = max(tmx, t(i,j,k+1,nstp,itrc)); tmn = min(tmn, t(i,j,k+1,nstp,itrc))
          endif
          tol = 1.e-12_8*max(abs(tmx), abs(tmn), 1._8)
          if (mono_do_check) then
            if (tl > tmx+tol .or. tl < tmn-tol) mono_nlow(itrc) = mono_nlow(itrc) + 1
          endif
          tmx = max(tmx, tl); tmn = min(tmn, tl)
          mono_mx(i,j,k) = tmx; mono_mn(i,j,k) = tmn
          pin = cff*( max(fx3(i,j,k),0._8) - min(fx3(i+1,j,k),0._8)&
          &+ max(fe3(i,j,k),0._8) - min(fe3(i,j+1,k),0._8)&
          &+ max(fc3(i,j,k-1),0._8) - min(fc3(i,j,k),0._8) )
          pout = cff*( max(fx3(i+1,j,k),0._8) - min(fx3(i,j,k),0._8)&
          &+ max(fe3(i,j+1,k),0._8) - min(fe3(i,j,k),0._8)&
          &+ max(fc3(i,j,k),0._8) - min(fc3(i,j,k-1),0._8) )
          rmp(i,j,k) = 1._8; rmm(i,j,k) = 1._8
          if (pin > (tmx-tl)*hzx) rmp(i,j,k) = max(0._8, (tmx-tl)*hzx/pin*margin)
          if (pout > (tl-tmn)*hzx) rmm(i,j,k) = max(0._8, (tl-tmn)*hzx/pout*margin)
          if (mono_do_check) then
            if (min(rmp(i,j,k), rmm(i,j,k)) < 1._8) mono_nlim(itrc) = mono_nlim(itrc) + 1
          endif
        enddo
      enddo
    enddo
    call exchange_xxx(rmp, rmm, exch_bf=1, do_corn=.false.)
    if (WESTERN_EDGE) then
      rmp(0,:,:) = 1._8; rmm(0,:,:) = 1._8
    endif
    if (EASTERN_EDGE) then
      rmp(nx+1,:,:) = 1._8; rmm(nx+1,:,:) = 1._8
    endif
    if (SOUTHERN_EDGE) then
      rmp(:,0,:) = 1._8; rmm(:,0,:) = 1._8
    endif
    if (NORTHERN_EDGE) then
      rmp(:,ny+1,:) = 1._8; rmm(:,ny+1,:) = 1._8
    endif

    ! Limited fluxes F_L + C*A; C = min(R+ receiver, R- donor), the sign of A
    ! deciding which cell receives
    do k = 1, nz
      do j = 1, ny
        do i = 1, nx+1
          if (fx3(i,j,k) > 0._8) then
            c = min(rmp(i,j,k), rmm(i-1,j,k))
          else
            c = min(rmp(i-1,j,k), rmm(i,j,k))
          endif
          if (mono_do_check .and. (i <= nx .or. EASTERN_EDGE)) then   ! each face once
            mono_cor(itrc) = mono_cor(itrc) + dt*abs((1._8-c)*fx3(i,j,k))
            mono_anti(itrc) = mono_anti(itrc) + dt*abs(fx3(i,j,k))
          endif
          fx3(i,j,k) = fxl(i,j,k) + c*fx3(i,j,k)
        enddo
      enddo
      do j = 1, ny+1
        do i = 1, nx
          if (fe3(i,j,k) > 0._8) then
            c = min(rmp(i,j,k), rmm(i,j-1,k))
          else
            c = min(rmp(i,j-1,k), rmm(i,j,k))
          endif
          if (mono_do_check .and. (j <= ny .or. NORTHERN_EDGE)) then
            mono_cor(itrc) = mono_cor(itrc) + dt*abs((1._8-c)*fe3(i,j,k))
            mono_anti(itrc) = mono_anti(itrc) + dt*abs(fe3(i,j,k))
          endif
          fe3(i,j,k) = fel(i,j,k) + c*fe3(i,j,k)
        enddo
      enddo
    enddo
    do k = 0, nz
      do j = 1, ny
        do i = 1, nx
          if (k == 0 .or. k == nz) then
            c = 1._8                    ! A = 0 there
          elseif (fc3(i,j,k) > 0._8) then
            c = min(rmp(i,j,k+1), rmm(i,j,k))
          else
            c = min(rmp(i,j,k), rmm(i,j,k+1))
          endif
          if (mono_do_check) then
            mono_cor(itrc) = mono_cor(itrc) + dt*abs((1._8-c)*fc3(i,j,k))
            mono_anti(itrc) = mono_anti(itrc) + dt*abs(fc3(i,j,k))
          endif
          fc3(i,j,k) = fcl(i,j,k) + c*fc3(i,j,k)
        enddo
      enddo
    enddo

    ! Check (TEST ONLY, checked steps only): the advective update with the
    ! limited fluxes must stay inside the bounds
    if (.not. mono_do_check) return
    do k = 1, nz
      do j = 1, ny
        do i = 1, nx
          if (rmask(i,j) == 0._8) cycle
          cff = dt*pm(i,j)*pn(i,j)
          hzx = Hz(i,j,k) + cff*(Wi(i,j,k)-Wi(i,j,k-1))
          tf = (mono_c0(i,j,k) - cff*(fx3(i+1,j,k)-fx3(i,j,k)+fe3(i,j+1,k)-fe3(i,j,k)&
          &+fc3(i,j,k)-fc3(i,j,k-1)))/hzx
          tol = 1.e-12_8*max(abs(mono_mx(i,j,k)), abs(mono_mn(i,j,k)), 1._8)
          c = max(tf-mono_mx(i,j,k), mono_mn(i,j,k)-tf)
          if (c > tol) then
            mono_nviol(itrc) = mono_nviol(itrc) + 1
            mono_vmax(itrc) = max(mono_vmax(itrc), c)
          endif
          if (tf < 0._8 .and. mono_mn(i,j,k) >= 0._8) mono_nneg(itrc) = mono_nneg(itrc) + 1
        enddo
      enddo
    enddo

  end subroutine mono_limit_fluxes

!------------------------------------------------------------------------------
  ! TEST ONLY (u3-fade-mono-slab-TEST): slab form of the monotone limiter on
  ! the u3 path (without adv_isoneutral). Same arithmetic as the split form
  ! (mono_limit_fluxes) but no stored horizontal or low-order fluxes.
  !
  ! Native corrector (step3d_t): per tracer, a k-loop over levels computes
  ! the horizontal fluxes of one level into 2-D FX(i,j), FE(i,j)
  ! (compute_horiz_tracer_fluxes.h) and applies them to t(nnew); after the
  ! sources, a j-row loop computes the explicit vertical fluxes of one row
  ! into FC(i,k) (compute_vert_tracer_fluxes.h), applies them, adds the
  ! surface fluxes and does the implicit vertical solve (Akt, Wi) of the row.
  ! FCT needs all 6 face fluxes of a cell for its ratios, so neither loop
  ! alone suffices. The slab form keeps the k-slab orientation of the
  ! horizontal fluxes (the flux code is used unchanged) and stores only:
  !   fc3  the explicit vertical high-order fluxes, one 3-D array written by
  !        a row pass (t_vadv_cor, the native code) before the k-sweeps;
  !   rmp, rmm  R+ and R- (halo 1), shared by all tracers.
  ! Sweep A (mono_slab_ratio), at the native k-loop's place, before the
  ! sources: per level, the flux include fills FX, FE; low-order upwind
  ! fluxes and the antidiffusive parts are formed in 2-D work arrays and the
  ! vertical ones at faces k-1, k from fc3 and t(nstp); R+ and R- of the
  ! level are stored. t(nnew) still holds Hz(n)*t(n) there, so no copy.
  ! Exchange of rmp, rmm (mono_slab_exchange), always, one per tracer.
  ! Sweep B (mono_slab_apply), after the sources, at the split corrector's
  ! place: per level, the include recomputes FX, FE (same statements, same
  ! values); the faces are scaled in place, the vertical face k is scaled
  ! into fup (face k-1 carried in fdn from the level below) and the cell
  ! update is the one statement of the split form. The row loop then skips
  ! the explicit vertical advection of the tracer and does the rest
  ! (surface fluxes, implicit solve with Wi) unchanged.
  ! The update statement and every flux value are the same expressions as in
  ! mono_limit_fluxes, so with MONO_WHERE_FADED 0 the result is that of
  ! 54bb9a56 except where the compiler contracts operations differently.
  ! MONO_WHERE_FADED 1: a cell is limited only if a face of it is faded
  ! (u3fade < 1); levels without such cells skip sweep A (R = 1 there), and
  ! a tracer whose tile and halo ring have no R < 1 this step takes the
  ! native single-sweep path (slab_now false), after the R exchange.
  ! Work arrays: six 2-D (nx+1)*(ny+1) slabs. Not used with adv_isoneutral,
  ! hsimt, mpdata or a positivity-only tracer (split form, unchanged).

  pure real(kind=8) function gt8(a, b)
    ! TEST ONLY (slab form): 0/1 mask, 1 if a > b, without a branch, so the
    ! loops that use it vectorise (b-a is +0 when a = b, so equal gives 0)
    real(kind=8), intent(in) :: a, b
    gt8 = 0.5_8*(1._8-sign(1._8, b-a))
  end function gt8

  subroutine mono_slab_prepare_step
    ! Once per step before the tracer loop: which levels of the tile have
    ! cells to limit (tracer independent; the fade factors are per step).
    ! On check steps, also counts the faded wet cells and active levels.
    integer(kind=4) :: i, j, k, nf, nw
    if (.not. allocated(sw_flx)) then
      allocate(sw_flx(1:nx+1,1:ny), sw_ax(1:nx+1,1:ny), sw_fle(1:nx,1:ny+1), sw_ae(1:nx,1:ny+1))
      allocate(sw_fdn(1:nx,1:ny), sw_fup(1:nx,1:ny))
      allocate(sw_axp(1:nx+1,1:ny), sw_axn(1:nx+1,1:ny), sw_aep(1:nx,1:ny+1), sw_aen(1:nx,1:ny+1))
      allocate(sw_fad(1:nx,1:ny))
      sw_axp = 0._8; sw_axn = 0._8; sw_aep = 0._8; sw_aen = 0._8; sw_fad = 1._8
      allocate(lev_act(nz), lev_lim(0:nz+1), lev_rlt(nz), rdirty(nz))
      sw_flx = 0._8; sw_ax = 0._8; sw_fle = 0._8; sw_ae = 0._8; sw_fdn = 0._8; sw_fup = 0._8
      lev_act = .true.; lev_lim = .false.; lev_rlt = .false.; rdirty = .false.
    endif
    if (.not. mono_where_faded) then
      lev_act = .true.; tile_act = .true.
      return
    endif
    do k = 1, nz
      nf = 0; nw = 0
      do j = 1, ny
        do i = 1, nx
          nw = nw + merge(1, 0, rmask(i,j) /= 0._8)
          nf = nf + merge(1, 0, rmask(i,j) /= 0._8 .and. min(u3fade_u(i,j,k), u3fade_u(i+1,j,k),&
          &u3fade_v(i,j,k), u3fade_v(i,j+1,k)) < 1._8)
        enddo
      enddo
      lev_act(k) = nf > 0
      if (mono_do_check) then
        mono_act(1) = mono_act(1) + nf; mono_act(2) = mono_act(2) + nw
        mono_act(3) = mono_act(3) + merge(1, 0, nf > 0); mono_act(4) = mono_act(4) + 1
      endif
    enddo
    tile_act = any(lev_act)
  end subroutine mono_slab_prepare_step

  logical function mono_slab_swept(itrc)
    ! Sweep A runs for the tracer: the tile has faded cells, or the tracer
    ! has the positivity limiter (positivity-only ratios in unfaded cells)
    integer(kind=4), intent(in) :: itrc
    mono_slab_swept = tile_act .or. posdef_limit(itrc)
  end function mono_slab_swept

  subroutine mono_slab_vflux(itrc, istr, iend, jstr, jend, FC)
    ! Explicit vertical high-order fluxes of the tracer into fc3 (the native
    ! t_vadv_cor per row), as the split corrector does
    integer(kind=4), intent(in) :: itrc, istr, iend, jstr, jend
    real(kind=8), intent(inout) :: FC(istr-2:iend+2,0:nz)
    integer(kind=4) :: i, j, k
    call t_vadv_reset_cache
    do j = jstr, jend
      call t_vadv_cor(FC, istr, iend, j, itrc)
      do k = 0, nz
        do i = istr, iend
          fc3(i,j,k) = FC(i,k)
        enddo
      enddo
    enddo
    call t_vadv_reset_cache
  end subroutine mono_slab_vflux

  subroutine mono_slab_lowh(k, itrc, FX, FE)
    ! Low-order horizontal fluxes of level k and the antidiffusive parts
    ! (as in mono_limit_fluxes: land and river faces keep their flux, A = 0).
    ! Selections are written as products with 0/1 masks (m = merge(1,0,..)
    ! of constants): x*1 + y*0 = x exactly for finite x, y, so the values are
    ! those of the branches, and the loops vectorise (gfortran keeps MERGE of
    ! computed values as branches under its default -ftrapping-math).
    integer(kind=4), intent(in) :: k, itrc
    real(kind=8), intent(in) :: FX(-1:nx+2,-1:ny+2), FE(-1:nx+2,-1:ny+2)
    integer(kind=4) :: i, j
    real(kind=8) :: up, f1, mp, mn, mu
    do j = 1, ny
      do i = 1, nx+1
        f1 = FlxU(i,j,k)
        mp = gt8(f1,0._8); mn = gt8(0._8,f1)
        up = (f1*mp)*t(i-1,j,k,nstp,itrc) + (f1*mn)*t(i,j,k,nstp,itrc)
        mu = umask(i,j)
        sw_flx(i,j) = up*mu + FX(i,j)*(1._8-mu)
        sw_ax(i,j) = FX(i,j) - sw_flx(i,j)
        sw_axp(i,j) = sw_ax(i,j)*gt8(sw_ax(i,j),0._8); sw_axn(i,j) = sw_ax(i,j)*gt8(0._8,sw_ax(i,j))
      enddo
    enddo
    do j = 1, ny+1
      do i = 1, nx
        f1 = FlxV(i,j,k)
        mp = gt8(f1,0._8); mn = gt8(0._8,f1)
        up = (f1*mp)*t(i,j-1,k,nstp,itrc) + (f1*mn)*t(i,j,k,nstp,itrc)
        mu = vmask(i,j)
        sw_fle(i,j) = up*mu + FE(i,j)*(1._8-mu)
        sw_ae(i,j) = FE(i,j) - sw_fle(i,j)
        sw_aep(i,j) = sw_ae(i,j)*gt8(sw_ae(i,j),0._8); sw_aen(i,j) = sw_ae(i,j)*gt8(0._8,sw_ae(i,j))
      enddo
    enddo
  end subroutine mono_slab_lowh

  subroutine mono_slab_ratio(k, itrc, FX, FE)
    ! Sweep A at level k: R+ (rmp) and R- (rmm) of the level's cells.
    ! Limited cells (faded, or all with MONO_WHERE_FADED 0): monotone bounds.
    ! Unfaded cells of a tracer with the positivity limiter: R+ = 1 and R-
    ! from the lower bound 0 (positivity only, on the antidiffusive fluxes;
    ! the upwind value is >= 0 for a non-negative field). Other cells: 1.
    ! Inlined, with merge for every test, so the i-loop vectorises.
    integer(kind=4), intent(in) :: k, itrc
    real(kind=8), intent(in) :: FX(-1:nx+2,-1:ny+2), FE(-1:nx+2,-1:ny+2)
    integer(kind=4) :: i, j, kd, ku, nlim, nlow
    real(kind=8) :: cff, hzx, tl, tmx, tmn, pin, pout, fldn, adn, flup, aup, qp, qm, rp, rm, tol
    real(kind=8) :: tc, tw, te, ts, tn, tb, tu, vd, vu, rp0, rm0
    real(kind=8) :: k1, kn, kgt1, kltn, m, w1, axp, axm, aep, aem, wf, pdm, fadm, limm, posm
    real(kind=8), parameter :: margin = 1._8 - 1.e-12_8
    real(kind=8), parameter :: tiny8 = 1.e-200_8   ! q/tiny8 stays finite (mask products)
    logical :: pd, msk, fad, lim, pos

    if (k == 1) lev_rlt = .false.
    pd = posdef_limit(itrc) .and. mono_where_faded
    if (.not. (lev_act(k) .or. pd)) then   ! MONO_WHERE_FADED: nothing to limit here
      if (rdirty(k)) then
        rmp(1:nx,1:ny,k) = 1._8; rmm(1:nx,1:ny,k) = 1._8
        rdirty(k) = .false.
      endif
      return
    endif
    if (mono_do_check) mono_nlevA(itrc) = mono_nlevA(itrc) + 1
    call mono_slab_lowh(k, itrc, FX, FE)
    kd = max(k-1,1); ku = min(k+1,nz)
    nlim = 0; nlow = 0
    wf = merge(0._8, 1._8, mono_where_faded); pdm = merge(1._8, 0._8, pd)
    k1 = merge(1._8, 0._8, k == 1); kn = merge(1._8, 0._8, k == nz)
    kgt1 = merge(1._8, 0._8, k > 1); kltn = merge(1._8, 0._8, k < nz)
    ! sw_fad = 1 if a face of the cell is faded (or every cell without MONO_WHERE_FADED)
    do j = 1, ny
      do i = 1, nx
        sw_fad(i,j) = 1._8 - (1._8-wf)*(1._8-gt8(1._8,u3fade_u(i,j,k)))*(1._8-gt8(1._8,u3fade_u(i+1,j,k)))&
        &*(1._8-gt8(1._8,u3fade_v(i,j,k)))*(1._8-gt8(1._8,u3fade_v(i,j+1,k)))
      enddo
    enddo
    do j = 1, ny
      do i = 1, nx
        fadm = sw_fad(i,j)
        limm = rmask(i,j)*fadm
        posm = rmask(i,j)*(1._8-fadm)*pdm
        lim = limm > 0.5_8
        tc = t(i,j,k,nstp,itrc)
        tw = t(i-1,j,k,nstp,itrc); te = t(i+1,j,k,nstp,itrc)
        ts = t(i,j-1,k,nstp,itrc); tn = t(i,j+1,k,nstp,itrc)
        tb = t(i,j,kd,nstp,itrc);  tu = t(i,j,ku,nstp,itrc)
        w1 = We(i,j,k-1)
        vd = (w1*gt8(w1,0._8))*tb + (w1*gt8(0._8,w1))*tc
        fldn = fc3(i,j,0)*k1 + vd*(1._8-k1)
        adn = fc3(i,j,k-1) - fldn
        w1 = We(i,j,k)
        vu = (w1*gt8(w1,0._8))*tc + (w1*gt8(0._8,w1))*tu
        flup = fc3(i,j,nz)*kn + vu*(1._8-kn)
        aup = fc3(i,j,k) - flup
        cff = dt*pm(i,j)*pn(i,j)
        hzx = Hz(i,j,k) + cff*(Wi(i,j,k)-Wi(i,j,k-1))
        tl = (t(i,j,k,nnew,itrc) - cff*(sw_flx(i+1,j)-sw_flx(i,j)+sw_fle(i,j+1)-sw_fle(i,j)&
        &+flup-fldn))/hzx
        tmx = tc; tmn = tc
        m = rmask(i-1,j)*gt8(tw,tmx); tmx = tw*m + tmx*(1._8-m)
        m = rmask(i-1,j)*gt8(tmn,tw); tmn = tw*m + tmn*(1._8-m)
        m = rmask(i+1,j)*gt8(te,tmx); tmx = te*m + tmx*(1._8-m)
        m = rmask(i+1,j)*gt8(tmn,te); tmn = te*m + tmn*(1._8-m)
        m = rmask(i,j-1)*gt8(ts,tmx); tmx = ts*m + tmx*(1._8-m)
        m = rmask(i,j-1)*gt8(tmn,ts); tmn = ts*m + tmn*(1._8-m)
        m = rmask(i,j+1)*gt8(tn,tmx); tmx = tn*m + tmx*(1._8-m)
        m = rmask(i,j+1)*gt8(tmn,tn); tmn = tn*m + tmn*(1._8-m)
        m = kgt1*gt8(tb,tmx); tmx = tb*m + tmx*(1._8-m)
        m = kgt1*gt8(tmn,tb); tmn = tb*m + tmn*(1._8-m)
        m = kltn*gt8(tu,tmx); tmx = tu*m + tmx*(1._8-m)
        m = kltn*gt8(tmn,tu); tmn = tu*m + tmn*(1._8-m)
        tol = abs(tmx); w1 = abs(tmn)
        m = gt8(w1,tol); tol = w1*m + tol*(1._8-m)
        m = gt8(tol,1._8); tol = 1.e-12_8*(tol*m + (1._8-m))
        nlow = nlow + int(limm*(1._8-(1._8-gt8(tl,tmx+tol))*(1._8-gt8(tmn-tol,tl))))
        m = gt8(tl,tmx); tmx = tl*m + tmx*(1._8-m)
        m = gt8(tmn,tl); tmn = tl*m + tmn*(1._8-m)
        tmn = tmn*(1._8-posm)
        pin = cff*( sw_axp(i,j) - sw_axn(i+1,j)&
        &+ sw_aep(i,j) - sw_aen(i,j+1)&
        &+ adn*gt8(adn,0._8) - aup*gt8(0._8,aup) )
        pout = cff*( sw_axp(i+1,j) - sw_axn(i,j)&
        &+ sw_aep(i,j+1) - sw_aen(i,j)&
        &+ aup*gt8(aup,0._8) - adn*gt8(0._8,adn) )
        qp = (tmx-tl)*hzx
        qm = (tl-tmn)*hzx
        m = gt8(pin,tiny8); rp0 = qp/(pin*m + tiny8*(1._8-m))*margin
        rp0 = rp0*gt8(rp0,0._8)
        m = gt8(pout,tiny8); rm0 = qm/(pout*m + tiny8*(1._8-m))*margin
        rm0 = rm0*gt8(rm0,0._8)
        m = limm*gt8(pin,qp); rp = rp0*m + (1._8-m)
        m = (limm+posm)*gt8(pout,qm); rm = rm0*m + (1._8-m)
        rmp(i,j,k) = rp; rmm(i,j,k) = rm
        nlim = nlim + int(1._8-(1._8-gt8(1._8,rp))*(1._8-gt8(1._8,rm)))
      enddo
    enddo
    if (nlim > 0) lev_rlt(k) = .true.
    if (mono_do_check) then
      mono_nlim(itrc) = mono_nlim(itrc) + nlim
      mono_nlow(itrc) = mono_nlow(itrc) + nlow
    endif
    rdirty(k) = lev_rlt(k)
  end subroutine mono_slab_ratio

  subroutine mono_slab_exchange(itrc, istr, iend, jstr, jend, FC)
    ! R halo (every slab tracer, every step: the exchange is paired between
    ! neighbours), then which levels need scaling in sweep B: own R < 1 or R
    ! < 1 in the halo ring. MONO_WHERE_FADED 0: every level, always.
    integer(kind=4), intent(in) :: itrc, istr, iend, jstr, jend
    real(kind=8), intent(inout) :: FC(istr-2:iend+2,0:nz)
    integer(kind=4) :: i, j, k
    logical :: swept
    swept = mono_slab_swept(itrc)
    if (.not. swept) then          ! sweep A skipped: reset what earlier tracers left
      lev_rlt = .false.
      do k = 1, nz
        if (rdirty(k)) then
          rmp(1:nx,1:ny,k) = 1._8; rmm(1:nx,1:ny,k) = 1._8
          rdirty(k) = .false.
        endif
      enddo
    endif
    call exchange_xxx(rmp, rmm, exch_bf=1, do_corn=.false.)
    if (WESTERN_EDGE) then
      rmp(0,:,:) = 1._8; rmm(0,:,:) = 1._8
    endif
    if (EASTERN_EDGE) then
      rmp(nx+1,:,:) = 1._8; rmm(nx+1,:,:) = 1._8
    endif
    if (SOUTHERN_EDGE) then
      rmp(:,0,:) = 1._8; rmm(:,0,:) = 1._8
    endif
    if (NORTHERN_EDGE) then
      rmp(:,ny+1,:) = 1._8; rmm(:,ny+1,:) = 1._8
    endif
    lev_lim = .false.
    if (.not. mono_where_faded) then
      lev_lim(1:nz) = .true.
    else
      do k = 1, nz
        lev_lim(k) = lev_rlt(k)
        if (lev_lim(k)) cycle
        do j = 1, ny
          if (min(rmp(0,j,k), rmm(0,j,k), rmp(nx+1,j,k), rmm(nx+1,j,k)) < 1._8) lev_lim(k) = .true.
        enddo
        do i = 1, nx
          if (min(rmp(i,0,k), rmm(i,0,k), rmp(i,ny+1,k), rmm(i,ny+1,k)) < 1._8) lev_lim(k) = .true.
        enddo
      enddo
    endif
    slab_now(itrc) = any(lev_lim)
    ! fc3 is needed by sweep B; sweep A made it only if it ran
    if (slab_now(itrc) .and. .not. swept) call mono_slab_vflux(itrc, istr, iend, jstr, jend, FC)
  end subroutine mono_slab_exchange

  subroutine mono_slab_apply(k, itrc, FX, FE)
    ! Sweep B at level k: scale the faces (FX, FE in place, sw_fup for the
    ! vertical face k; sw_fdn holds face k-1) and update t(nnew); checks on
    ! check steps. FX, FE and sw_fup/sw_fdn are left limited for diag_trc.
    ! Inlined with merge so the face and update loops vectorise.
    integer(kind=4), intent(in) :: k, itrc
    real(kind=8), intent(inout) :: FX(-1:nx+2,-1:ny+2), FE(-1:nx+2,-1:ny+2)
    integer(kind=4) :: i, j, kd, ku, nviol, nneg
    real(kind=8) :: c, fl, a, cff, hzx, tl, tmx, tmn, tf, tol, fldn, flup, cor, anti, vmax, ex
    real(kind=8) :: c1, c2, tc, tu, vu, w1, m, kn
    logical :: scale, chk, fad, pd

    if (k == 1) then
      do j = 1, ny
        do i = 1, nx
          sw_fdn(i,j) = fc3(i,j,0)
        enddo
      enddo
    endif
    kd = max(k-1,1); ku = min(k+1,nz)
    kn = merge(1._8, 0._8, k == nz)
    scale = lev_lim(k-1) .or. lev_lim(k) .or. lev_lim(k+1)
    chk = mono_do_check .and. scale
    pd = posdef_limit(itrc) .and. mono_where_faded
    if (scale) then
      call mono_slab_lowh(k, itrc, FX, FE)
      if (mono_do_check) then     ! content removed and antidiffusive total (check steps)
        cor = 0._8; anti = 0._8
        do j = 1, ny
          do i = 1, nx+1
            if (i > nx .and. .not. EASTERN_EDGE) cycle   ! each face once
            a = sw_ax(i,j)
            c = merge(min(rmp(i,j,k), rmm(i-1,j,k)), min(rmp(i-1,j,k), rmm(i,j,k)), a > 0._8)
            cor = cor + dt*abs((1._8-c)*a); anti = anti + dt*abs(a)
          enddo
        enddo
        do j = 1, ny+1
          do i = 1, nx
            if (j > ny .and. .not. NORTHERN_EDGE) cycle
            a = sw_ae(i,j)
            c = merge(min(rmp(i,j,k), rmm(i,j-1,k)), min(rmp(i,j-1,k), rmm(i,j,k)), a > 0._8)
            cor = cor + dt*abs((1._8-c)*a); anti = anti + dt*abs(a)
          enddo
        enddo
        do j = 1, ny
          do i = 1, nx
            fl = merge(fc3(i,j,nz), max(We(i,j,k),0._8)*t(i,j,k,nstp,itrc)&
            &+ min(We(i,j,k),0._8)*t(i,j,ku,nstp,itrc), k == nz)
            a = fc3(i,j,k) - fl
            c = merge(1._8, merge(min(rmp(i,j,ku), rmm(i,j,k)), min(rmp(i,j,k), rmm(i,j,ku)),&
            &a > 0._8), k == nz)
            cor = cor + dt*abs((1._8-c)*a); anti = anti + dt*abs(a)
          enddo
        enddo
        mono_cor(itrc) = mono_cor(itrc) + cor
        mono_anti(itrc) = mono_anti(itrc) + anti
      endif
      do j = 1, ny
        do i = 1, nx+1
          a = sw_ax(i,j)
          c1 = merge(rmp(i,j,k), rmm(i-1,j,k), rmp(i,j,k) < rmm(i-1,j,k))
          c2 = merge(rmp(i-1,j,k), rmm(i,j,k), rmp(i-1,j,k) < rmm(i,j,k))
          c = merge(c1, c2, a > 0._8)
          FX(i,j) = sw_flx(i,j) + c*a
        enddo
      enddo
      do j = 1, ny+1
        do i = 1, nx
          a = sw_ae(i,j)
          c1 = merge(rmp(i,j,k), rmm(i,j-1,k), rmp(i,j,k) < rmm(i,j-1,k))
          c2 = merge(rmp(i,j-1,k), rmm(i,j,k), rmp(i,j-1,k) < rmm(i,j,k))
          c = merge(c1, c2, a > 0._8)
          FE(i,j) = sw_fle(i,j) + c*a
        enddo
      enddo
      do j = 1, ny
        do i = 1, nx
          tc = t(i,j,k,nstp,itrc); tu = t(i,j,ku,nstp,itrc)
          w1 = We(i,j,k)
          vu = (w1*gt8(w1,0._8))*tc + (w1*gt8(0._8,w1))*tu
          fl = fc3(i,j,nz)*kn + vu*(1._8-kn)
          a = fc3(i,j,k) - fl
          c1 = merge(rmp(i,j,ku), rmm(i,j,k), rmp(i,j,ku) < rmm(i,j,k))
          c2 = merge(rmp(i,j,k), rmm(i,j,ku), rmp(i,j,k) < rmm(i,j,ku))
          m = gt8(a,0._8)
          c = kn + (c1*m + c2*(1._8-m))*(1._8-kn)
          sw_fup(i,j) = fl + c*a
        enddo
      enddo
    else
      do j = 1, ny
        do i = 1, nx
          sw_fup(i,j) = fc3(i,j,k)
        enddo
      enddo
    endif
    if (chk) then        ! TEST ONLY: bounds after the limited update (check steps)
      nviol = 0; nneg = 0; vmax = 0._8
      do j = 1, ny
        do i = 1, nx
          if (rmask(i,j) == 0._8) cycle
          fad = (.not. mono_where_faded) .or. min(u3fade_u(i,j,k), u3fade_u(i+1,j,k),&
          &u3fade_v(i,j,k), u3fade_v(i,j+1,k)) < 1._8
          cff = dt*pm(i,j)*pn(i,j)
          hzx = Hz(i,j,k) + cff*(Wi(i,j,k)-Wi(i,j,k-1))
          tf = (t(i,j,k,nnew,itrc) - cff*(FX(i+1,j)-FX(i,j)+FE(i,j+1)-FE(i,j)&
          &+sw_fup(i,j)-sw_fdn(i,j)))/hzx
          if (.not. fad) then          ! positivity-only cell (or plain u3 without posdef)
            if (pd .and. tf < 0._8) nneg = nneg + 1
            cycle
          endif
          fldn = merge(fc3(i,j,0), max(We(i,j,k-1),0._8)*t(i,j,kd,nstp,itrc)&
          &+ min(We(i,j,k-1),0._8)*t(i,j,k,nstp,itrc), k == 1)
          flup = merge(fc3(i,j,nz), max(We(i,j,k),0._8)*t(i,j,k,nstp,itrc)&
          &+ min(We(i,j,k),0._8)*t(i,j,ku,nstp,itrc), k == nz)
          tl = (t(i,j,k,nnew,itrc) - cff*(sw_flx(i+1,j)-sw_flx(i,j)+sw_fle(i,j+1)-sw_fle(i,j)&
          &+flup-fldn))/hzx
          tmx = max(t(i,j,k,nstp,itrc), tl); tmn = min(t(i,j,k,nstp,itrc), tl)
          if (rmask(i-1,j) /= 0._8) then
            tmx = max(tmx, t(i-1,j,k,nstp,itrc)); tmn = min(tmn, t(i-1,j,k,nstp,itrc))
          endif
          if (rmask(i+1,j) /= 0._8) then
            tmx = max(tmx, t(i+1,j,k,nstp,itrc)); tmn = min(tmn, t(i+1,j,k,nstp,itrc))
          endif
          if (rmask(i,j-1) /= 0._8) then
            tmx = max(tmx, t(i,j-1,k,nstp,itrc)); tmn = min(tmn, t(i,j-1,k,nstp,itrc))
          endif
          if (rmask(i,j+1) /= 0._8) then
            tmx = max(tmx, t(i,j+1,k,nstp,itrc)); tmn = min(tmn, t(i,j+1,k,nstp,itrc))
          endif
          if (k > 1) then
            tmx = max(tmx, t(i,j,k-1,nstp,itrc)); tmn = min(tmn, t(i,j,k-1,nstp,itrc))
          endif
          if (k < nz) then
            tmx = max(tmx, t(i,j,k+1,nstp,itrc)); tmn = min(tmn, t(i,j,k+1,nstp,itrc))
          endif
          tol = 1.e-12_8*max(abs(tmx), abs(tmn), 1._8)
          ex = max(tf-tmx, tmn-tf)
          if (ex > tol) then
            nviol = nviol + 1
            vmax = max(vmax, ex)
          endif
          if (tf < 0._8 .and. tmn >= 0._8) nneg = nneg + 1
        enddo
      enddo
      mono_nviol(itrc) = mono_nviol(itrc) + nviol
      mono_nneg(itrc) = mono_nneg(itrc) + nneg
      mono_vmax(itrc) = max(mono_vmax(itrc), vmax)
    endif
    do j = 1, ny
      do i = 1, nx
        t(i,j,k,nnew,itrc) = t(i,j,k,nnew,itrc) - dt*pm(i,j)*pn(i,j)*(&
        &FX(i+1,j)-FX(i,j)+FE(i,j+1)-FE(i,j)+sw_fup(i,j)-sw_fdn(i,j))
      enddo
    enddo
  end subroutine mono_slab_apply

  subroutine mono_slab_next_level
    ! After the update of level k (and the diagnostics): face k becomes the
    ! lower face of level k+1
    sw_fdn = sw_fup
  end subroutine mono_slab_next_level

!------------------------------------------------------------------------------
  subroutine init_tracer_adv_schemes
    ! Allocate the tile scratch once. Runs after init_tracer_adv.
    if (.not. (any_hsimt .or. any_mpdata)) return

    wedge = WESTERN_EDGE
    eedge = EASTERN_EDGE
    sedge = SOUTHERN_EDGE
    nedge = NORTHERN_EDGE
    ib0 = merge(0, -1, wedge);  ib1 = merge(nx+1, nx+2, eedge)
    jb0 = merge(0, -1, sedge);  jb1 = merge(ny+1, ny+2, nedge)

    allocate(hzx(-1:nx+2,-1:ny+2,nz), ohz(-1:nx+2,-1:ny+2,nz))
    hzx = 1._8; ohz = 1._8
    if (any_mpdata) then
      allocate(cu0(-1:nx+2,-1:ny+2,nz), cv0(-1:nx+2,-1:ny+2,nz), cw0(-1:nx+2,-1:ny+2,0:nz))
      allocate(tas(-1:nx+2,-1:ny+2,nz))
      allocate(gz(-1:nx+2,-1:ny+2,nz), czu(-1:nx+2,-1:ny+2), czv(-1:nx+2,-1:ny+2))
      allocate(ua(-1:nx+2,-1:ny+2,nz), va(-1:nx+2,-1:ny+2,nz), wa(-1:nx+2,-1:ny+2,0:nz))
      allocate(fxa(-1:nx+2,-1:ny+2,nz), fea(-1:nx+2,-1:ny+2,nz), fca(-1:nx+2,-1:ny+2,0:nz))
      cu0 = 0._8; cv0 = 0._8; cw0 = 0._8; tas = 0._8; ua = 0._8; va = 0._8; wa = 0._8
      gz = 0._8; czu = 0._8; czv = 0._8
      fxa = 0._8; fea = 0._8; fca = 0._8      ! fca(:,:,0) and fca(:,:,nz) stay zero
      if (.not. mpdata_plain) then
        allocate(bup(-1:nx+2,-1:ny+2,nz), bdn(-1:nx+2,-1:ny+2,nz))
        bup = 0._8; bdn = 0._8
        allocate(landbig(-1:nx+2,-1:ny+2))   ! set in prepare_schemes_step
      endif
      if (mpdata_iters > 1) then
        allocate(ub(-1:nx+2,-1:ny+2,nz), vb(-1:nx+2,-1:ny+2,nz), wb(-1:nx+2,-1:ny+2,0:nz))
        ub = 0._8; vb = 0._8; wb = 0._8
      endif
    endif

  end subroutine init_tracer_adv_schemes

!------------------------------------------------------------------------------
  subroutine prepare_schemes_step
    ! Once per step before the tracer loop of step3d_t: the explicit-transport
    ! thickness hzx and, for MPDATA, the physical Courant numbers (see the
    ! module header for the formulas).
    integer(kind=4) :: i, j, k
    real(kind=8) :: wk

    do k = 1, nz
      do j = jb0, jb1
        do i = ib0, ib1
          hzx(i,j,k) = Hz(i,j,k) + dt*pm(i,j)*pn(i,j)*(Wi(i,j,k)-Wi(i,j,k-1))
          ohz(i,j,k) = 1._8/hzx(i,j,k)
        enddo
      enddo
    enddo
    if (.not. any_mpdata) return
    if (.not. mpdata_plain) then
      do j = jb0, jb1
        do i = ib0, ib1
          landbig(i,j) = merge(0._8, huge(1._8), rmask(i,j) /= 0._8)
        enddo
      enddo
    endif

    do k = 1, nz
      do j = jb0, jb1
        do i = ib0+1, ib1
          cu0(i,j,k) = FlxU(i,j,k)*dt*0.125_8*(pm(i-1,j)+pm(i,j))*(pn(i-1,j)+pn(i,j))&
          &*(ohz(i-1,j,k)+ohz(i,j,k))
        enddo
      enddo
      do j = jb0+1, jb1
        do i = ib0, ib1
          cv0(i,j,k) = FlxV(i,j,k)*dt*0.125_8*(pn(i,j-1)+pn(i,j))*(pm(i,j-1)+pm(i,j))&
          &*(ohz(i,j-1,k)+ohz(i,j,k))
        enddo
      enddo
    enddo
    do j = jb0, jb1
      do i = ib0, ib1
        cw0(i,j,0) = 0._8
        cw0(i,j,nz) = 0._8
      enddo
    enddo
    do k = 1, nz-1
      do j = jb0, jb1
        do i = ib0, ib1
          wk = 1._8/(z_r(i,j,k+1)-z_r(i,j,k))
          cw0(i,j,k) = We(i,j,k)*wk*pm(i,j)*pn(i,j)*dt
        enddo
      enddo
    enddo

  end subroutine prepare_schemes_step

!------------------------------------------------------------------------------
  subroutine upstream_hflux(k, itrc, FX, FE)
    ! First-order upstream horizontal fluxes of t(nstp) at level k (the
    ! MPDATA donor-cell step). Inflow faces at a domain edge carry the
    ! ghost-cell value, as with the default scheme.
    integer(kind=4), intent(in) :: k, itrc
    real(kind=8), intent(inout) :: FX(-1:nx+2,-1:ny+2), FE(-1:nx+2,-1:ny+2)
    integer(kind=4) :: i, j

    do j = 1, ny
      do i = 1, nx+1
        FX(i,j) = max(FlxU(i,j,k),0._8)*t(i-1,j,k,nstp,itrc) + min(FlxU(i,j,k),0._8)*t(i,j,k,nstp,itrc)
      enddo
    enddo
    do j = 1, ny+1
      do i = 1, nx
        FE(i,j) = max(FlxV(i,j,k),0._8)*t(i,j-1,k,nstp,itrc) + min(FlxV(i,j,k),0._8)*t(i,j,k,nstp,itrc)
      enddo
    enddo

  end subroutine upstream_hflux

!------------------------------------------------------------------------------
  subroutine hsimt_hflux(k, itrc, FX, FE)
    ! HSIMT horizontal fluxes of t(nstp) at level k (Rutgers step3d_t, Wu and
    ! Zhu 2010). Ka = 1 - |Courant|. At a domain edge the slope on the
    ! upwind side of an inflow face is zero, so inflow faces carry the
    ! ghost-cell value (first-order upwind), like the default scheme.
    integer(kind=4), intent(in) :: k, itrc
    real(kind=8), intent(inout) :: FX(-1:nx+2,-1:ny+2), FE(-1:nx+2,-1:ny+2)
    integer(kind=4) :: i, j, ilo, ihi, jlo, jhi, ii
    real(kind=8) :: gradX(-1:nx+2), KaX(-1:nx+2), oKaX(-1:nx+2)
    real(kind=8) :: gradE(1:nx,-1:ny+2), KaE(1:nx,-1:ny+2)
    real(kind=8) :: cff, cff1, r, rka, a1, b1, beta, sw, oKa

    ilo = merge(1, 0, wedge);  ihi = merge(nx+1, nx+2, eedge)
    do j = 1, ny
      gradX = 0._8; KaX = 0._8
      do i = ilo, ihi
        cff1 = 0.125_8*(pm(i-1,j)+pm(i,j))*(pn(i-1,j)+pn(i,j))*dt*(ohz(i-1,j,k)+ohz(i,j,k))
        gradX(i) = (t(i,j,k,nstp,itrc)-t(i-1,j,k,nstp,itrc))*umask(i,j)
        KaX(i) = (1._8-abs(FlxU(i,j,k)*cff1))*umask(i,j)
      enddo
      do i = 1, nx+1
        if (KaX(i) <= eps1) then
          oKa = 0._8
        else
          oKa = 1._8/max(KaX(i),eps1)
        endif
        a1 =  cc1*KaX(i)+cc2-cc3*oKa
        b1 = -cc1*KaX(i)+cc2+cc3*oKa
        if (FlxU(i,j,k) >= 0._8) then
          if (abs(gradX(i)) <= eps1) then
            r = 0._8; rka = 0._8
          else
            r = gradX(i-1)/gradX(i)
            rka = KaX(i-1)*oKa
          endif
          beta = a1+b1*r
          ii = i-2
          if (wedge) ii = max(ii,0)
          cff = 0.5_8*max(0._8,min(2._8,2._8*r*rka,beta))*gradX(i)*KaX(i)*rmask(ii,j)
          sw = t(i-1,j,k,nstp,itrc)+cff
        else
          if (abs(gradX(i)) <= eps1) then
            r = 0._8; rka = 0._8
          else
            r = gradX(i+1)/gradX(i)
            rka = KaX(i+1)*oKa
          endif
          beta = a1+b1*r
          ii = i+1
          if (eedge) ii = min(ii,nx+1)
          cff = 0.5_8*max(0._8,min(2._8,2._8*r*rka,beta))*gradX(i)*KaX(i)*rmask(ii,j)
          sw = t(i,j,k,nstp,itrc)-cff
        endif
        FX(i,j) = sw*FlxU(i,j,k)
      enddo
    enddo

    jlo = merge(1, 0, sedge);  jhi = merge(ny+1, ny+2, nedge)
    gradE = 0._8; KaE = 0._8
    do j = jlo, jhi
      do i = 1, nx
        cff1 = 0.125_8*(pn(i,j)+pn(i,j-1))*(pm(i,j)+pm(i,j-1))*dt*(ohz(i,j,k)+ohz(i,j-1,k))
        gradE(i,j) = (t(i,j,k,nstp,itrc)-t(i,j-1,k,nstp,itrc))*vmask(i,j)
        KaE(i,j) = (1._8-abs(FlxV(i,j,k)*cff1))*vmask(i,j)
      enddo
    enddo
    do j = 1, ny+1
      do i = 1, nx
        if (KaE(i,j) <= eps1) then
          oKa = 0._8
        else
          oKa = 1._8/max(KaE(i,j),eps1)
        endif
        a1 =  cc1*KaE(i,j)+cc2-cc3*oKa
        b1 = -cc1*KaE(i,j)+cc2+cc3*oKa
        if (FlxV(i,j,k) >= 0._8) then
          if (abs(gradE(i,j)) <= eps1) then
            r = 0._8; rka = 0._8
          else
            r = gradE(i,j-1)/gradE(i,j)
            rka = KaE(i,j-1)*oKa
          endif
          beta = a1+b1*r
          ii = j-2
          if (sedge) ii = max(ii,0)
          cff = 0.5_8*max(0._8,min(2._8,2._8*r*rka,beta))*gradE(i,j)*KaE(i,j)*rmask(i,ii)
          sw = t(i,j-1,k,nstp,itrc)+cff
        else
          if (abs(gradE(i,j)) <= eps1) then
            r = 0._8; rka = 0._8
          else
            r = gradE(i,j+1)/gradE(i,j)
            rka = KaE(i,j+1)*oKa
          endif
          beta = a1+b1*r
          ii = j+1
          if (nedge) ii = min(ii,ny+1)
          cff = 0.5_8*max(0._8,min(2._8,2._8*r*rka,beta))*gradE(i,j)*KaE(i,j)*rmask(i,ii)
          sw = t(i,j,k,nstp,itrc)-cff
        endif
        FE(i,j) = sw*FlxV(i,j,k)
      enddo
    enddo

  end subroutine hsimt_hflux

!------------------------------------------------------------------------------
  subroutine hsimt_vflux(Fz, istr, iend, j, itrc)
    ! HSIMT vertical flux of t(nstp) for row j from the explicit We
    ! (same interface as t_vadv_cor); Fz(:,0) = Fz(:,nz) = 0.
    integer(kind=4), intent(in)  :: istr, iend, j, itrc
    real(kind=8),    intent(out) :: Fz(istr-2:iend+2, 0:nz)
    integer(kind=4) :: i, k
    real(kind=8) :: KaZ(0:nz), oKaZ(0:nz), gradZ(0:nz)
    real(kind=8) :: cff, cff1, r, rka, a1, b1, beta, sw

    do i = istr, iend
      KaZ(0) = 0._8; oKaZ(0) = 0._8; gradZ(0) = 0._8
      do k = 1, nz-1
        cff = pm(i,j)*pn(i,j)*dt
        KaZ(k) = 1._8-abs(cff*We(i,j,k)/(z_r(i,j,k+1)-z_r(i,j,k)))
        if (KaZ(k) <= eps1) then
          oKaZ(k) = 0._8
        else
          oKaZ(k) = 1._8/KaZ(k)
        endif
        gradZ(k) = t(i,j,k+1,nstp,itrc)-t(i,j,k,nstp,itrc)
      enddo
      KaZ(nz) = 0._8; oKaZ(nz) = 0._8; gradZ(nz) = 0._8

      do k = 1, nz-1
        cff1 = We(i,j,k)
        if (k == 1 .and. cff1 >= 0._8) then
          Fz(i,k) = cff1*t(i,j,k,nstp,itrc)
        elseif (k == nz-1 .and. cff1 < 0._8) then
          Fz(i,k) = cff1*t(i,j,k+1,nstp,itrc)
        else
          a1 =  cc1*KaZ(k)+cc2-cc3*oKaZ(k)
          b1 = -cc1*KaZ(k)+cc2+cc3*oKaZ(k)
          if (cff1 >= 0._8) then
            if (abs(gradZ(k)) <= eps1) then
              r = 0._8; rka = 0._8
            else
              r = gradZ(k-1)/gradZ(k)
              rka = KaZ(k-1)*oKaZ(k)
            endif
            beta = a1+b1*r
            cff = 0.5_8*max(0._8,min(2._8,2._8*r*rka,beta))*gradZ(k)*KaZ(k)
            sw = t(i,j,k,nstp,itrc)+cff
          else
            if (abs(gradZ(k)) <= eps1) then
              r = 0._8; rka = 0._8
            else
              r = gradZ(k+1)/gradZ(k)
              rka = KaZ(k+1)*oKaZ(k)
            endif
            beta = a1+b1*r
            cff = 0.5_8*max(0._8,min(2._8,2._8*r*rka,beta))*gradZ(k)*KaZ(k)
            sw = t(i,j,k+1,nstp,itrc)-cff
          endif
          Fz(i,k) = cff1*sw
        endif
      enddo
      Fz(i,0) = 0._8
      Fz(i,nz) = 0._8
    enddo

  end subroutine hsimt_vflux

!------------------------------------------------------------------------------
  subroutine mpdata_donor(itrc, ta, fx, fe, fc)
    ! On entry fx, fe hold the first-order upstream horizontal fluxes of
    ! t(nstp) (including river faces; see step3d_t). Adds the vertical
    ! upstream flux into fc and forms the intermediate concentration Ta
    ! (donor-cell step, content t(nnew) over hzx) in the interior and the
    ! domain-edge ghost cells; the caller exchanges the halo.
    integer(kind=4), intent(in) :: itrc
    real(kind=8), intent(out)   :: ta(-1:nx+2,-1:ny+2,nz)
    real(kind=8), intent(inout) :: fx(1:nx+1,1:ny,nz), fe(1:nx,1:ny+1,nz), fc(1:nx,1:ny,0:nz)
    integer(kind=4) :: i, j, k

    ! Vertical upstream flux of the explicit transport
    do k = 1, nz-1
      do j = 1, ny
        do i = 1, nx
          fc(i,j,k) = max(We(i,j,k),0._8)*t(i,j,k,nstp,itrc) + min(We(i,j,k),0._8)*t(i,j,k+1,nstp,itrc)
        enddo
      enddo
    enddo
    fc(:,:,0) = 0._8
    fc(:,:,nz) = 0._8

    ! Intermediate (donor-cell) concentration
    do k = 1, nz
      do j = 1, ny
        do i = 1, nx
          ta(i,j,k) = rmask(i,j)*(t(i,j,k,nnew,itrc) - dt*pm(i,j)*pn(i,j)*(&
          &fx(i+1,j,k)-fx(i,j,k)+fe(i,j+1,k)-fe(i,j,k)+fc(i,j,k)-fc(i,j,k-1)))/hzx(i,j,k)
        enddo
      enddo
    enddo
    ! Ghost cells at domain edges: what t3dbc left in t(nstp); corners average
    call set_edge_ghosts(itrc, ta)

  end subroutine mpdata_donor

!------------------------------------------------------------------------------
  subroutine mpdata_passes(itrc, ta, fx, fe, fc)
    ! With Ta valid in the halo (exchanged by the caller), adds the
    ! antidiffusive flux of mpdata_iters passes to fx, fe, fc, so that on
    ! return they are the total MPDATA fluxes.
    integer(kind=4), intent(in) :: itrc
    real(kind=8), intent(inout) :: ta(-1:nx+2,-1:ny+2,nz)
    real(kind=8), intent(inout) :: fx(1:nx+1,1:ny,nz), fe(1:nx,1:ny+1,nz), fc(1:nx,1:ny,0:nz)
    integer(kind=4) :: i, j, k, ipass
    real(kind=8) :: cff

    do ipass = 1, mpdata_iters
      if (ipass == 1) then
        call adiff_velocities(itrc, ta, cu0, cv0, cw0, ua, va, wa)
        call adiff_fluxes(ta, ua, va, wa)
      elseif (mod(ipass,2) == 0) then
        call adiff_velocities(itrc, ta, ua, va, wa, ub, vb, wb)
        call adiff_fluxes(ta, ub, vb, wb)
      else
        call adiff_velocities(itrc, ta, ub, vb, wb, ua, va, wa)
        call adiff_fluxes(ta, ua, va, wa)
      endif
      do k = 1, nz
        do j = 1, ny
          do i = 1, nx+1
            fx(i,j,k) = fx(i,j,k) + fxa(i,j,k)
          enddo
        enddo
        do j = 1, ny+1
          do i = 1, nx
            fe(i,j,k) = fe(i,j,k) + fea(i,j,k)
          enddo
        enddo
      enddo
      do k = 1, nz-1
        do j = 1, ny
          do i = 1, nx
            fc(i,j,k) = fc(i,j,k) + fca(i,j,k)
          enddo
        enddo
      enddo
      if (ipass < mpdata_iters) then
        ! Next pass: advance Ta by this pass's antidiffusive fluxes, then make
        ! Ta and the pseudo-velocities valid in the halo
        do k = 1, nz
          do j = 1, ny
            do i = 1, nx
              cff = dt*pm(i,j)*pn(i,j)
              ta(i,j,k) = ta(i,j,k) - cff*(fxa(i+1,j,k)-fxa(i,j,k)+fea(i,j+1,k)-fea(i,j,k)&
              &+fca(i,j,k)-fca(i,j,k-1))/hzx(i,j,k)
            enddo
          enddo
        enddo
        call exchange_xxx(ta)
        if (mod(ipass,2) == 1) then
          call exchange_xxx(ua, va, wa)
        else
          call exchange_xxx(ub, vb, wb)
        endif
      endif
    enddo

  end subroutine mpdata_passes

!------------------------------------------------------------------------------
  subroutine set_edge_ghosts(itrc, ta)
    integer(kind=4), intent(in) :: itrc
    real(kind=8), intent(inout) :: ta(-1:nx+2,-1:ny+2,nz)
    integer(kind=4) :: i, j, k
    if (wedge) then
      do k = 1, nz
        do j = 1, ny
          ta(0,j,k) = rmask(0,j)*t(0,j,k,nstp,itrc)
        enddo
      enddo
    endif
    if (eedge) then
      do k = 1, nz
        do j = 1, ny
          ta(nx+1,j,k) = rmask(nx+1,j)*t(nx+1,j,k,nstp,itrc)
        enddo
      enddo
    endif
    if (sedge) then
      do k = 1, nz
        do i = 1, nx
          ta(i,0,k) = rmask(i,0)*t(i,0,k,nstp,itrc)
        enddo
      enddo
    endif
    if (nedge) then
      do k = 1, nz
        do i = 1, nx
          ta(i,ny+1,k) = rmask(i,ny+1)*t(i,ny+1,k,nstp,itrc)
        enddo
      enddo
    endif
    if (wedge .and. sedge) ta(0,0,:) = 0.5_8*(ta(1,0,:)+ta(0,1,:))
    if (eedge .and. sedge) ta(nx+1,0,:) = 0.5_8*(ta(nx,0,:)+ta(nx+1,1,:))
    if (wedge .and. nedge) ta(0,ny+1,:) = 0.5_8*(ta(1,ny+1,:)+ta(0,ny,:))
    if (eedge .and. nedge) ta(nx+1,ny+1,:) = 0.5_8*(ta(nx,ny+1,:)+ta(nx+1,ny,:))
  end subroutine set_edge_ghosts

!------------------------------------------------------------------------------
  subroutine adiff_velocities(itrc, ta, cu, cv, cw, uo, vo, wo)
    ! Nondimensional antidiffusive velocities (uo, vo, wo: Courant-number
    ! units like cu, cv, cw) of the current Ta, from the pseudo-velocity
    ! cu, cv, cw (the physical Courant numbers on the first pass): Rutgers
    ! mpdata_adiff, third-order power series with cross terms, limited by the
    ! pseudo-velocity, then by the beta ratios of Smolarkiewicz and
    ! Grabowski (1990); with mpdata_plain X/(1-|A|) (Rutgers without
    ! MPDATA_HOT), limited by the pseudo-velocity only. Faces on the domain
    ! edge get zero. A face gets a velocity only if Ta is positive on both
    ! sides and differs across it. The loops evaluate every face and select
    ! the result with merge (no branches) so that they vectorize; the
    ! arithmetic of a face is that of Rutgers.
    integer(kind=4), intent(in) :: itrc
    real(kind=8), intent(in)  :: ta(-1:nx+2,-1:ny+2,nz)
    real(kind=8), intent(in)  :: cu(-1:nx+2,-1:ny+2,nz), cv(-1:nx+2,-1:ny+2,nz), cw(-1:nx+2,-1:ny+2,0:nz)
    real(kind=8), intent(out) :: uo(-1:nx+2,-1:ny+2,nz), vo(-1:nx+2,-1:ny+2,nz), wo(-1:nx+2,-1:ny+2,0:nz)
    integer(kind=4) :: i, j, k, ufl, ufh, vfl, vfh
    real(kind=8) :: X, Y, Z, cff1, cff2, den
    ! third-order terms (mpdata_hot.h)
    real(kind=8) :: hA, hB, hC, hX, hY, hZ, AA, BB, CC, AB, AC, XX, YY, ZZ, XY, XZ
    real(kind=8) :: sig_alfa, sig_beta, sig_gama, sig_a, sig_b, sig_c, sig_d, sig_e, sig_f
    ! One row of face terms: A, B, C (Ta differences over the sum), the
    ! Courant numbers Um, Vm, Wm at the face, 1 if the face is active else 0,
    ! and the velocity of an active face. (gfortran vectorizes merge only
    ! with plain operands, hence the separate selection loops.)
    real(kind=8), dimension(-1:nx+2) :: rA, rB, rC, rU, rV, rW, okm, vel
    real(kind=8), dimension(-1:nx+2) :: tmx, tmn, c1, c2

    ufl = merge(2, ib0+1, wedge);   ufh = merge(nx, ib1, eedge)
    vfl = merge(2, jb0+1, sedge);   vfh = merge(ny, jb1, nedge)

    uo = 0._8; vo = 0._8; wo = 0._8

    ! Vertical gradient of Ta at the w faces (for the C term of u and v faces)
    do k = 1, nz-1
      do j = jb0, jb1
        do i = ib0, ib1
          gz(i,j,k) = (ta(i,j,k+1)-ta(i,j,k))/(z_r(i,j,k+1)-z_r(i,j,k))
        enddo
      enddo
    enddo

    ! ---- U faces, rows jb0+1..jb1-1
    do k = 1, nz
      call face_zgrad(k, ufl, ufh, jb0+1, jb1-1, 1, 0, czu)
      do j = jb0+1, jb1-1
        do i = ufl, ufh
          okm(i) = merge(1._8, 0._8, min(ta(i-1,j,k),ta(i,j,k)) > 0._8)&
          &*merge(1._8, 0._8, abs(ta(i-1,j,k)-ta(i,j,k)) > eps2)
          den = ta(i-1,j,k)+ta(i,j,k)+eps
          rA(i) = (ta(i,j,k)-ta(i-1,j,k))/den
          rB(i) = 0.03125_8*((ta(i,j+1,k)-ta(i,j,k))*(pn(i,j)+pn(i,j+1))*vmask(i,j+1)&
          &+(ta(i,j,k)-ta(i,j-1,k))*(pn(i,j-1)+pn(i,j))*vmask(i,j)&
          &+(ta(i-1,j+1,k)-ta(i-1,j,k))*(pn(i-1,j)+pn(i-1,j+1))*vmask(i-1,j+1)&
          &+(ta(i-1,j,k)-ta(i-1,j-1,k))*(pn(i-1,j-1)+pn(i-1,j))*vmask(i-1,j))
          rB(i) = rB(i)*(dn_v(i,j)+dn_v(i,j+1)+dn_v(i-1,j)+dn_v(i-1,j+1))/den
          rC(i) = czu(i,j)/den
          rU(i) = cu(i,j,k)
          rV(i) = 0.25_8*(cv(i-1,j,k)+cv(i-1,j+1,k)+cv(i,j,k)+cv(i,j+1,k))
          rW(i) = 0.25_8*(cw(i-1,j,k-1)+cw(i-1,j,k)+cw(i,j,k-1)+cw(i,j,k))
        enddo
        if (mpdata_plain) then
          do i = ufl, ufh
            X = (abs(rU(i))-rU(i)*rU(i))*rA(i)-rB(i)*rU(i)*rV(i)-rC(i)*rU(i)*rW(i)
            cff1 = (1._8/(1._8-abs(rA(i))+eps))*X
            vel(i) = min(abs(cff1),abs(rU(i)))*sign(1._8,cff1)*umask(i,j)
          enddo
        else
          do i = ufl, ufh
            X = (abs(rU(i))-rU(i)*rU(i))*rA(i)-rB(i)*rU(i)*rV(i)-rC(i)*rU(i)*rW(i)
            Y = (abs(rV(i))-rV(i)*rV(i))*rB(i)-rA(i)*rU(i)*rV(i)-rC(i)*rV(i)*rW(i)
            Z = (abs(rW(i))-rW(i)*rW(i))*rC(i)-rA(i)*rU(i)*rW(i)-rB(i)*rV(i)*rW(i)
            hA = rA(i); hB = rB(i); hC = rC(i); hX = X; hY = Y; hZ = Z
#  undef MPDATA_HOT_VFACE
#  include "mpdata_hot.h"
            vel(i) = min(abs(cff1),abs(rU(i)))*sign(1._8,cff1)*umask(i,j)
          enddo
        endif
        do i = ufl, ufh
          uo(i,j,k) = merge(vel(i), 0._8, okm(i) > 0._8)
        enddo
      enddo
    enddo

    ! ---- V faces, columns ib0+1..ib1-1
    do k = 1, nz
      call face_zgrad(k, ib0+1, ib1-1, vfl, vfh, 0, 1, czv)
      do j = vfl, vfh
        do i = ib0+1, ib1-1
          okm(i) = merge(1._8, 0._8, min(ta(i,j-1,k),ta(i,j,k)) > 0._8)&
          &*merge(1._8, 0._8, abs(ta(i,j-1,k)-ta(i,j,k)) > eps2)
          den = ta(i,j-1,k)+ta(i,j,k)+eps
          rA(i) = 0.03125_8*((ta(i+1,j,k)-ta(i,j,k))*(pm(i+1,j)+pm(i,j))*umask(i+1,j)&
          &+(ta(i,j,k)-ta(i-1,j,k))*(pm(i-1,j)+pm(i,j))*umask(i,j)&
          &+(ta(i+1,j-1,k)-ta(i,j-1,k))*(pm(i+1,j-1)+pm(i,j-1))*umask(i+1,j-1)&
          &+(ta(i,j-1,k)-ta(i-1,j-1,k))*(pm(i-1,j-1)+pm(i,j-1))*umask(i,j-1))
          rA(i) = rA(i)*(dm_u(i,j)+dm_u(i+1,j)+dm_u(i,j-1)+dm_u(i+1,j-1))/den
          rB(i) = (ta(i,j,k)-ta(i,j-1,k))/den
          rC(i) = czv(i,j)/den
          rU(i) = 0.25_8*(cu(i+1,j,k)+cu(i+1,j-1,k)+cu(i,j,k)+cu(i,j-1,k))
          rV(i) = cv(i,j,k)
          rW(i) = 0.25_8*(cw(i,j-1,k-1)+cw(i,j-1,k)+cw(i,j,k-1)+cw(i,j,k))
        enddo
        if (mpdata_plain) then
          do i = ib0+1, ib1-1
            Y = (abs(rV(i))-rV(i)*rV(i))*rB(i)-rA(i)*rU(i)*rV(i)-rC(i)*rV(i)*rW(i)
            cff1 = (1._8/(1._8-abs(rB(i))+eps))*Y
            vel(i) = min(abs(cff1),abs(rV(i)))*sign(1._8,cff1)*vmask(i,j)
          enddo
        else
          do i = ib0+1, ib1-1
            X = (abs(rU(i))-rU(i)*rU(i))*rA(i)-rB(i)*rU(i)*rV(i)-rC(i)*rU(i)*rW(i)
            Y = (abs(rV(i))-rV(i)*rV(i))*rB(i)-rA(i)*rU(i)*rV(i)-rC(i)*rV(i)*rW(i)
            Z = (abs(rW(i))-rW(i)*rW(i))*rC(i)-rA(i)*rU(i)*rW(i)-rB(i)*rV(i)*rW(i)
            hA = rB(i); hB = rA(i); hC = rC(i); hX = Y; hY = X; hZ = Z
#  define MPDATA_HOT_VFACE
#  include "mpdata_hot.h"
#  undef MPDATA_HOT_VFACE
            vel(i) = min(abs(cff1),abs(rV(i)))*sign(1._8,cff1)*vmask(i,j)
          enddo
        endif
        do i = ib0+1, ib1-1
          vo(i,j,k) = merge(vel(i), 0._8, okm(i) > 0._8)
        enddo
      enddo
    enddo

    ! ---- W faces
    do k = 1, nz-1
      do j = jb0+1, jb1-1
        do i = ib0+1, ib1-1
          okm(i) = merge(1._8, 0._8, min(ta(i,j,k),ta(i,j,k+1)) > 0._8)&
          &*merge(1._8, 0._8, abs(ta(i,j,k)-ta(i,j,k+1)) > eps2)
          den = ta(i,j,k+1)+ta(i,j,k)+eps
          rC(i) = (ta(i,j,k+1)-ta(i,j,k))/den
          rA(i) = 0.0625_8*((ta(i+1,j,k+1)-ta(i,j,k+1))*(pm(i+1,j)+pm(i,j))*umask(i+1,j)&
          &+(ta(i,j,k+1)-ta(i-1,j,k+1))*(pm(i,j)+pm(i-1,j))*umask(i,j)&
          &+(ta(i+1,j,k)-ta(i,j,k))*(pm(i+1,j)+pm(i,j))*umask(i+1,j)&
          &+(ta(i,j,k)-ta(i-1,j,k))*(pm(i,j)+pm(i-1,j))*umask(i,j))
          rB(i) = 0.0625_8*((ta(i,j+1,k+1)-ta(i,j,k+1))*(pn(i,j+1)+pn(i,j))*vmask(i,j+1)&
          &+(ta(i,j,k+1)-ta(i,j-1,k+1))*(pn(i,j)+pn(i,j-1))*vmask(i,j)&
          &+(ta(i,j+1,k)-ta(i,j,k))*(pn(i,j+1)+pn(i,j))*vmask(i,j+1)&
          &+(ta(i,j,k)-ta(i,j-1,k))*(pn(i,j)+pn(i,j-1))*vmask(i,j))
          rA(i) = rA(i)*(dm_u(i+1,j)+dm_u(i,j))/den
          rB(i) = rB(i)*(dn_v(i,j+1)+dn_v(i,j))/den
          rU(i) = 0.25_8*(cu(i,j,k)+cu(i,j,k+1)+cu(i+1,j,k)+cu(i+1,j,k+1))
          rV(i) = 0.25_8*(cv(i,j,k)+cv(i,j,k+1)+cv(i,j+1,k)+cv(i,j+1,k+1))
          rW(i) = cw(i,j,k)
        enddo
        if (mpdata_plain) then
          do i = ib0+1, ib1-1
            Z = (abs(rW(i))-rW(i)*rW(i))*rC(i)-rA(i)*rU(i)*rW(i)-rB(i)*rV(i)*rW(i)
            cff1 = (1._8/(1._8-abs(rC(i))+eps))*Z
            vel(i) = min(abs(cff1),abs(rW(i)))*sign(1._8,cff1)*rmask(i,j)
          enddo
        else
          do i = ib0+1, ib1-1
            X = (abs(rU(i))-rU(i)*rU(i))*rA(i)-rB(i)*rU(i)*rV(i)-rC(i)*rU(i)*rW(i)
            Y = (abs(rV(i))-rV(i)*rV(i))*rB(i)-rA(i)*rU(i)*rV(i)-rC(i)*rV(i)*rW(i)
            Z = (abs(rW(i))-rW(i)*rW(i))*rC(i)-rA(i)*rU(i)*rW(i)-rB(i)*rV(i)*rW(i)
            hA = rC(i); hB = rB(i); hC = rA(i); hX = Z; hY = Y; hZ = X
#  include "mpdata_hot.h"
            vel(i) = min(abs(cff1),abs(rW(i)))*sign(1._8,cff1)*rmask(i,j)
          enddo
        endif
        do i = ib0+1, ib1-1
          wo(i,j,k) = merge(vel(i), 0._8, okm(i) > 0._8)
        enddo
      enddo
    enddo

    ! Zero antidiffusive velocity through domain-edge faces (rows and
    ! columns of the beta-ratio cells that touch them)
    if (wedge) uo(1,:,:) = 0._8
    if (eedge) uo(nx+1,:,:) = 0._8
    if (sedge) vo(:,1,:) = 0._8
    if (nedge) vo(:,ny+1,:) = 0._8

    if (mpdata_plain) return

    ! ---- Beta ratios (Smolarkiewicz and Grabowski 1990) on the cells. The
    ! local range covers Ta and t(nstp) of the cell and its six neighbours;
    ! land neighbours do not count towards the minimum (landbig lifts them
    ! out of it). Land cells get 2.
    do k = 1, nz
      do j = jb0+1, jb1-1
        do i = ib0+1, ib1-1
          tmx(i) = max(ta(i,j,k), t(i,j,k,nstp,itrc))
          tmn(i) = min(ta(i,j,k), t(i,j,k,nstp,itrc))
          tmx(i) = max(tmx(i), ta(i-1,j,k)*rmask(i-1,j), t(i-1,j,k,nstp,itrc)*rmask(i-1,j))
          tmn(i) = min(tmn(i), ta(i-1,j,k)+landbig(i-1,j),&
          &t(i-1,j,k,nstp,itrc)+landbig(i-1,j))
          tmx(i) = max(tmx(i), ta(i+1,j,k)*rmask(i+1,j), t(i+1,j,k,nstp,itrc)*rmask(i+1,j))
          tmn(i) = min(tmn(i), ta(i+1,j,k)+landbig(i+1,j),&
          &t(i+1,j,k,nstp,itrc)+landbig(i+1,j))
          tmx(i) = max(tmx(i), ta(i,j-1,k)*rmask(i,j-1), t(i,j-1,k,nstp,itrc)*rmask(i,j-1))
          tmn(i) = min(tmn(i), ta(i,j-1,k)+landbig(i,j-1),&
          &t(i,j-1,k,nstp,itrc)+landbig(i,j-1))
          tmx(i) = max(tmx(i), ta(i,j+1,k)*rmask(i,j+1), t(i,j+1,k,nstp,itrc)*rmask(i,j+1))
          tmn(i) = min(tmn(i), ta(i,j+1,k)+landbig(i,j+1),&
          &t(i,j+1,k,nstp,itrc)+landbig(i,j+1))
          c1(i) = ta(i-1,j,k)*max(0._8,uo(i,j,k)) - ta(i+1,j,k)*min(0._8,uo(i+1,j,k))&
          &+ ta(i,j-1,k)*max(0._8,vo(i,j,k)) - ta(i,j+1,k)*min(0._8,vo(i,j+1,k))
          c2(i) = ta(i,j,k)*(max(0._8,uo(i+1,j,k)) - min(0._8,uo(i,j,k))&
          &+ max(0._8,vo(i,j+1,k)) - min(0._8,vo(i,j,k)))
        enddo
        if (k > 1) then
          do i = ib0+1, ib1-1
            tmx(i) = max(tmx(i), ta(i,j,k-1)*rmask(i,j), t(i,j,k-1,nstp,itrc)*rmask(i,j))
            tmn(i) = min(tmn(i), ta(i,j,k-1)+landbig(i,j),&
            &t(i,j,k-1,nstp,itrc)+landbig(i,j))
            c1(i) = c1(i) + ta(i,j,k-1)*max(0._8,wo(i,j,k-1))
            c2(i) = c2(i) - ta(i,j,k)*min(0._8,wo(i,j,k-1))
          enddo
        endif
        if (k < nz) then
          do i = ib0+1, ib1-1
            tmx(i) = max(tmx(i), ta(i,j,k+1)*rmask(i,j), t(i,j,k+1,nstp,itrc)*rmask(i,j))
            tmn(i) = min(tmn(i), ta(i,j,k+1)+landbig(i,j),&
            &t(i,j,k+1,nstp,itrc)+landbig(i,j))
            c1(i) = c1(i) - ta(i,j,k+1)*min(0._8,wo(i,j,k))
            c2(i) = c2(i) + ta(i,j,k)*max(0._8,wo(i,j,k))
          enddo
        endif
        do i = ib0+1, ib1-1
          c1(i) = (tmx(i)-ta(i,j,k))/(c1(i)+eps)
          c2(i) = (ta(i,j,k)-tmn(i))/(c2(i)+eps)
        enddo
        do i = ib0+1, ib1-1
          bup(i,j,k) = merge(c1(i), 2._8, rmask(i,j) /= 0._8)
          bdn(i,j,k) = merge(c2(i), 2._8, rmask(i,j) /= 0._8)
        enddo
      enddo
    enddo

    ! ---- Monotone (limited) velocities
    do k = 1, nz
      do j = 1, ny
        do i = merge(2,1,wedge), merge(nx,nx+1,eedge)
          cff1 = min(bdn(i-1,j,k), bup(i,j,k), 1._8)
          cff2 = min(bup(i-1,j,k), bdn(i,j,k), 1._8)
          uo(i,j,k) = (cff1*max(0._8,uo(i,j,k)) + cff2*min(0._8,uo(i,j,k)))*umask(i,j)
        enddo
      enddo
      do j = merge(2,1,sedge), merge(ny,ny+1,nedge)
        do i = 1, nx
          cff1 = min(bdn(i,j-1,k), bup(i,j,k), 1._8)
          cff2 = min(bup(i,j-1,k), bdn(i,j,k), 1._8)
          vo(i,j,k) = (cff1*max(0._8,vo(i,j,k)) + cff2*min(0._8,vo(i,j,k)))*vmask(i,j)
        enddo
      enddo
    enddo
    do k = 1, nz-1
      do j = 1, ny
        do i = 1, nx
          cff1 = min(bdn(i,j,k), bup(i,j,k+1), 1._8)
          cff2 = min(bup(i,j,k), bdn(i,j,k+1), 1._8)
          wo(i,j,k) = (cff1*max(0._8,wo(i,j,k)) + cff2*min(0._8,wo(i,j,k)))*rmask(i,j)
        enddo
      enddo
    enddo

  contains

    subroutine face_zgrad(k, i0, i1, j0, j1, di, dj, cz)
      ! Vertical-gradient term C (before the division by the sum of Ta) at
      ! the faces of level k between columns (i-di,j-dj) and (i,j), as in
      ! Rutgers mpdata_adiff, from the w-face gradients gz
      integer(kind=4), intent(in) :: k, i0, i1, j0, j1, di, dj
      real(kind=8), intent(out) :: cz(-1:nx+2,-1:ny+2)
      integer(kind=4) :: i, j
      if (k == 1) then
        do j = j0, j1
          do i = i0, i1
            cz(i,j) = 0.25_8*(gz(i,j,1)+gz(i-di,j-dj,1))&
            &*(z_r(i,j,2)-z_r(i,j,1)+z_r(i-di,j-dj,2)-z_r(i-di,j-dj,1))
          enddo
        enddo
      elseif (k == nz) then
        do j = j0, j1
          do i = i0, i1
            cz(i,j) = 0.25_8*(gz(i,j,nz-1)+gz(i-di,j-dj,nz-1))&
            &*(z_r(i,j,nz)-z_r(i,j,nz-1)+z_r(i-di,j-dj,nz)-z_r(i-di,j-dj,nz-1))
          enddo
        enddo
      else
        do j = j0, j1
          do i = i0, i1
            cz(i,j) = 0.0625_8*(gz(i,j,k)+gz(i,j,k-1)+gz(i-di,j-dj,k)+gz(i-di,j-dj,k-1))&
            &*(z_r(i,j,k+1)-z_r(i,j,k-1)+z_r(i-di,j-dj,k+1)-z_r(i-di,j-dj,k-1))
          enddo
        enddo
      endif
    end subroutine face_zgrad

  end subroutine adiff_velocities


!------------------------------------------------------------------------------
  subroutine adiff_fluxes(ta, uo, vo, wo)
    ! Dimensional antidiffusive fluxes (m3/s times tracer) of the current Ta
    ! into fxa, fea, fca: velocity = Courant number*(grid spacing)/dt, upwind
    ! Ta, face thickness from hzx. Only the faces used later are set; the
    ! top and bottom faces of fca stay zero from allocation.
    real(kind=8), intent(in) :: ta(-1:nx+2,-1:ny+2,nz)
    real(kind=8), intent(in) :: uo(-1:nx+2,-1:ny+2,nz), vo(-1:nx+2,-1:ny+2,nz), wo(-1:nx+2,-1:ny+2,0:nz)
    integer(kind=4) :: i, j, k
    real(kind=8) :: odt

    odt = 1._8/dt
    do k = 1, nz
      do j = 1, ny
        do i = 1, nx+1
          fxa(i,j,k) = (max(uo(i,j,k),0._8)*ta(i-1,j,k)+min(uo(i,j,k),0._8)*ta(i,j,k))&
          &*odt*dm_u(i,j)*0.5_8*(hzx(i,j,k)+hzx(i-1,j,k))*dn_u(i,j)
        enddo
      enddo
      do j = 1, ny+1
        do i = 1, nx
          fea(i,j,k) = (max(vo(i,j,k),0._8)*ta(i,j-1,k)+min(vo(i,j,k),0._8)*ta(i,j,k))&
          &*odt*dn_v(i,j)*0.5_8*(hzx(i,j,k)+hzx(i,j-1,k))*dm_v(i,j)
        enddo
      enddo
    enddo
    do k = 1, nz-1
      do j = 1, ny
        do i = 1, nx
          fca(i,j,k) = (max(wo(i,j,k),0._8)*ta(i,j,k)+min(wo(i,j,k),0._8)*ta(i,j,k+1))&
          &*odt*dm_r(i,j)*dn_r(i,j)*(z_r(i,j,k+1)-z_r(i,j,k))
        enddo
      enddo
    enddo

  end subroutine adiff_fluxes

end module tracer_adv_schemes_mod
