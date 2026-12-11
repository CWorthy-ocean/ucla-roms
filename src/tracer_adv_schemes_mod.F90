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
  ! MPDATA: one exchange of the intermediate fields per batch of split
  ! tracers (width 2, with corners; see tracer_adv_mod for the batches) and,
  ! with mpdata_iters > 1, per tracer and pass, one of the intermediate field
  ! and one of the three antidiffusive velocities. Scratch is tile sized and
  ! allocated once; the intermediate field has one slab per batch slot.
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
  &posdef_tally, accum_posdef_3d, LIM_ADV,&
  &split_slot, split_flush, batch_trc, nslot, SCHEME_MPDATA, SCHEME_HSIMT
  use advection, only: t_vadv_cor, t_vadv_reset_cache

  implicit none
  private

  public :: init_tracer_adv_schemes, prepare_schemes_step
  public :: hsimt_hflux, upstream_hflux, apply_split_corrector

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
  ! MPDATA: physical Courant numbers; intermediate field (one slab per batch
  ! slot); its vertical gradient; vertical-gradient terms of the u and v
  ! faces of one level; two sets of antidiffusive (pseudo-)velocities; beta
  ! ratios; antidiffusive fluxes
  real(kind=8), allocatable :: cu0(:,:,:), cv0(:,:,:), cw0(:,:,:)
  real(kind=8), allocatable :: tas(:,:,:,:), gz(:,:,:), czu(:,:), czv(:,:)
  ! 0 on water, huge on land: added to a neighbour's value in the minimum of
  ! the beta ratio, so that land neighbours drop out of it
  real(kind=8), allocatable :: landbig(:,:)
  real(kind=8), allocatable :: ua(:,:,:), va(:,:,:), wa(:,:,:)
  real(kind=8), allocatable :: ub(:,:,:), vb(:,:,:), wb(:,:,:)
  real(kind=8), allocatable :: bup(:,:,:), bdn(:,:,:)
  real(kind=8), allocatable :: fxa(:,:,:), fea(:,:,:), fca(:,:,:)

contains

!------------------------------------------------------------------------------
  subroutine apply_split_corrector(itrc, istr, iend, jstr, jend, FC)
    ! Corrector of a split-flux tracer, called by step3d_t after the
    ! tracer's horizontal fluxes (in slot split_slot(itrc) of fx3, fe3) and
    ! its sources so far (in t(nnew)). The tracer joins the current batch;
    ! the batch is finished (finish_batch) after its last tracer. Until then
    ! t(nnew) of the tracer is left alone. FC is step3d_t's row scratch.
    integer(kind=4), intent(in) :: itrc, istr, iend, jstr, jend
    real(kind=8), intent(inout) :: FC(istr-2:iend+2,0:nz)

    batch_trc(split_slot(itrc)) = itrc
    if (split_flush(itrc)) call finish_batch(split_slot(itrc), istr, iend, jstr, jend, FC)

  end subroutine apply_split_corrector

!------------------------------------------------------------------------------
  subroutine finish_batch(nb, istr, iend, jstr, jend, FC)
    ! For the nb tracers of the batch (slot m holds tracer batch_trc(m)):
    ! vertical fluxes into fc3 (MPDATA also corrects fx3, fe3), the optional
    ! limiter and the three flux divergences applied to t(nnew). Every tracer
    ! gets exactly the operations it would get alone; only the halo
    ! exchanges are shared by the batch, and the rows are the outer loop of
    ! the vertical fluxes so that the per-row factors of t_vadv_cor are
    ! computed once per row and batch.
    integer(kind=4), intent(in) :: nb, istr, iend, jstr, jend
    real(kind=8), intent(inout) :: FC(istr-2:iend+2,0:nz)
    integer(kind=4) :: m, itrc, i, j, k, nm, nl
    integer(kind=4) :: mlist(nb), llist(nb)
    ! limited vertical fluxes through the faces below and above level k
    real(kind=8) :: fdn(istr:iend,jstr:jend), fup(istr:iend,jstr:jend)

    nm = 0
    nl = 0
    do m = 1, nb
      if (scheme(batch_trc(m)) == SCHEME_MPDATA) then
        nm = nm + 1
        mlist(nm) = m
      endif
      if (posdef_limit(batch_trc(m))) then
        nl = nl + 1
        llist(nl) = m
      endif
    enddo

    ! Vertical fluxes of the HSIMT and default-scheme tracers
    if (nm < nb) then
      call t_vadv_reset_cache
      do j = jstr, jend
        do m = 1, nb
          itrc = batch_trc(m)
          if (scheme(itrc) == SCHEME_MPDATA) cycle
          if (scheme(itrc) == SCHEME_HSIMT) then
            call hsimt_vflux(FC, istr, iend, j, itrc)
          else
            call t_vadv_cor(FC, istr, iend, j, itrc)
          endif
          do k = 0, nz
            do i = istr, iend
              fc3(i,j,k,m) = FC(i,k)
            enddo
          enddo
        enddo
      enddo
    endif

    ! MPDATA: donor-cell step and intermediate fields, one exchange for the
    ! batch, then the antidiffusive passes
    if (nm > 0) then
      do i = 1, nm
        m = mlist(i)
        call mpdata_donor(batch_trc(m), tas(:,:,:,m), fx3(:,:,:,m), fe3(:,:,:,m), fc3(:,:,:,m))
      enddo
      call exchange_xxx(tas, mlist(1:nm))
      do i = 1, nm
        m = mlist(i)
        call mpdata_passes(batch_trc(m), tas(:,:,:,m), fx3(:,:,:,m), fe3(:,:,:,m), fc3(:,:,:,m))
      enddo
    endif

    ! Positivity-only limiter: R of each limited tracer, one exchange for
    ! the batch (the fluxes are scaled by R in the update below). The
    ! diagnostics (posdef_report, posdef_output_3d) only read R; they return
    ! at once when off.
    if (nl > 0) then
      do i = 1, nl
        m = llist(i)
        call posdef_ratio(m, t(:,:,:,nnew,batch_trc(m)))
        call posdef_tally(m, batch_trc(m), LIM_ADV)
      enddo
      call accum_posdef_3d(llist(1:nl), batch_trc(llist(1:nl)), t(:,:,:,nnew,:))
      call exchange_posdef_ratio(llist(1:nl))
    endif

    ! Flux divergences. A limited face flux is the flux times the R of its
    ! donor cell (the flux sign decides the donor); top and bottom faces are
    ! zero and not limited. (merge with plain operands keeps the loops
    ! vectorizable; the products are those of scaling each flux first.)
    do m = 1, nb
      itrc = batch_trc(m)
      if (posdef_limit(itrc)) then
        do j = jstr, jend
          do i = istr, iend
            fdn(i,j) = fc3(i,j,0,m)
          enddo
        enddo
        do k = 1, nz
          if (k < nz) then
            do j = jstr, jend
              do i = istr, iend
                fup(i,j) = fc3(i,j,k,m)*merge(rlim(i,j,k,m), rlim(i,j,k+1,m), fc3(i,j,k,m) > 0._8)
              enddo
            enddo
          else
            do j = jstr, jend
              do i = istr, iend
                fup(i,j) = fc3(i,j,nz,m)
              enddo
            enddo
          endif
          do j = jstr, jend
            do i = istr, iend
              t(i,j,k,nnew,itrc) = t(i,j,k,nnew,itrc) - dt*pm(i,j)*pn(i,j)*(&
              &fx3(i+1,j,k,m)*merge(rlim(i,j,k,m), rlim(i+1,j,k,m), fx3(i+1,j,k,m) > 0._8)&
              &-fx3(i,j,k,m)*merge(rlim(i-1,j,k,m), rlim(i,j,k,m), fx3(i,j,k,m) > 0._8)&
              &+fe3(i,j+1,k,m)*merge(rlim(i,j,k,m), rlim(i,j+1,k,m), fe3(i,j+1,k,m) > 0._8)&
              &-fe3(i,j,k,m)*merge(rlim(i,j-1,k,m), rlim(i,j,k,m), fe3(i,j,k,m) > 0._8)&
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
              &fx3(i+1,j,k,m)-fx3(i,j,k,m)+fe3(i,j+1,k,m)-fe3(i,j,k,m)+fc3(i,j,k,m)-fc3(i,j,k-1,m))
            enddo
          enddo
        enddo
      endif
    enddo

  end subroutine finish_batch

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
      allocate(tas(-1:nx+2,-1:ny+2,nz,nslot))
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
