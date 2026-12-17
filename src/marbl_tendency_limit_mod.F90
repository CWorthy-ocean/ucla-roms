module marbl_tendency_limit_mod

!-----------------------------------------------------------------------
!     MODULE: marbl_tendency_limit_mod
!
!     DESCRIPTION:
!     Positivity scaling of MARBL's interior tendencies (namelist key
!     marbl_tendency_limit in MARBL_BIOGEOCHEMISTRY_SETTINGS, read by
!     marbl_driver):
!     'none'   MARBL's tendencies are applied as computed (default)
!     'count'  as 'none', plus a daily count of the cells that MARBL's
!              tendencies would make negative (nothing is scaled)
!     'cell'   each cell's tendencies are scaled by that cell's own factor (as
!              PISCES does). MARBL sinks the particles a cell exports, and
!              remineralizes them below, within the same call, so the export a
!              scaled cell no longer makes is also taken out of the
!              remineralization below it (tl_cell_scale): C, N, P, Si, Fe and
!              alkalinity are conserved
!     Surface fluxes are never scaled, and MARBL's diagnostics are not adjusted.
!
!     marbl_driver calls tl_set_mode (namelist), tl_init (after MARBL's init:
!     every index is resolved there, so a missing tracer or diagnostic stops the
!     run at startup), tl_apply (each column, after MARBL's interior tendencies)
!     and tl_report (after each MARBL call; prints once a model day).
!-----------------------------------------------------------------------

#include "set_global_definitions.h"
#ifdef MARBL

  use marbl_interface   , only: marbl_interface_class
  use param             , only: mynode, ocean_grid_comm
  use error_handling_mod, only: error_log

  implicit none
  private

  character(len=24), parameter :: module_name = "marbl_tendency_limit_mod"

  integer(kind=4), parameter, public :: tl_none = 0, tl_count = 1, tl_cell = 2
  integer(kind=4), public, protected :: tl_mode = tl_none

  ! keep the limiting tracer just above zero
  real(kind=8), parameter :: margin = 1._8 - 1.e-12_8

  ! elements of the conservation check of 'cell': C, N, P, Si, Fe, and ALK* =
  ! ALK + NO3 - NH4 + 2 CaCO3, which MARBL's own sources and sinks keep
  integer(kind=4), parameter :: ne_cons = 6
  character(len=4), parameter :: ename(ne_cons) = ['C   ', 'N   ', 'P   ', 'Si  ', 'Fe  ', 'ALK*']
  ! particle pools followed by the export correction
  integer(kind=4), parameter :: np_pool = 6 ! POC, POP, CaCO3, CaCO3_ALT_CO2, SiO2, P_iron
  integer(kind=4), parameter :: max_w = 64

  ! MARBL tracer and diagnostic indices, resolved once by tl_init
  type tl_index_t
    integer(kind=4) :: nt = 0       ! number of MARBL tracers
    integer(kind=4) :: m_skip = 0   ! tracer never scaled for (Fe with use_constant_Fe), else 0
    ! the element totals: nw triples of MARBL tracer index (it), element (ie)
    ! and weight (w); elements checked (have)
    integer(kind=4) :: nw = 0, it(max_w) = 0, ie(max_w) = 0
    real(kind=8) :: w(max_w) = 0._8
    logical :: have(ne_cons) = .false.
    ! diagnostics of the cells' own sources and sinks of the elements
    integer(kind=4) :: id_nfix = 0, id_denit = 0, id_seddenit = 0, id_dust = 0, id_fesed = 0
    ! particle fluxes into each cell, their remineralization, burial (the pools, then PON),
    ! production (the pools but P_iron)
    integer(kind=4) :: id_flux(np_pool) = 0, id_remin(np_pool,2) = 0, id_sed(np_pool+1) = 0,&
    &id_prod(np_pool-1) = 0
    ! remineralization products
    integer(kind=4) :: it_dic = 0, it_dic_alt = 0, it_alk = 0, it_alk_alt = 0, it_docr = 0,&
    &it_nh4 = 0, it_donr = 0, it_po4 = 0, it_dopr = 0, it_sio3 = 0, it_fe = 0, it_o2 = 0
  end type tl_index_t

  ! counts and sums over a report period (the report sums them over all ranks)
  type tl_stats_t
    ! cells where tracer m limited the factor, would go negative, arrived
    ! non-positive and MARBL lowers it further
    integer(kind=8), allocatable :: nlim(:), nneg(:), nin(:)
    ! scaled columns and cells, columns seen, tracer-cells still negative after
    ! the scaling ('cell'), tracer-cells passing a correction down ('cell')
    integer(kind=8) :: ncol = 0, ncell = 0, ncols_seen = 0, nneg_corr = 0, npass = 0
    real(kind=8) :: fmin = 1._8
    ! 'cell': export taken out below scaled cells (mol C, N, P, Si); the bottom
    ! cells' remineralization of the particles arriving from above, kept
    ! unscaled (mol C); POC no longer buried (mol C); POC taken out above the
    ! bottom cell (mol C)
    real(kind=8) :: xmol(4) = 0._8, bmol = 0._8, burmol = 0._8, wcmol = 0._8
    ! 'cell': largest relative conservation error of a column total, per element
    real(kind=8) :: cons(ne_cons) = 0._8
  contains
    procedure :: reset => stats_reset
    procedure :: reduce => stats_reduce
  end type tl_stats_t

  type(tl_index_t) :: ix
  type(tl_stats_t) :: st
  integer(kind=4) :: ncalls = 0, ncalls_rep = 0

  public :: tl_set_mode, tl_init, tl_apply, tl_report

contains

  subroutine tl_set_mode(name, ok)
    ! the mode of the namelist value name; ok is .false. for an unknown value
    character(len=*), intent(in) :: name
    logical, intent(out) :: ok
    ok = .true.
    select case (trim(name))
    case ('none')
      tl_mode = tl_none
    case ('count')
      tl_mode = tl_count
    case ('cell')
      tl_mode = tl_cell
    case default
      ok = .false.
    end select
  end subroutine tl_set_mode

  subroutine tl_init(mi, use_constant_Fe)
    ! after MARBL's init: allocate the counters and, for 'cell', resolve every
    ! tracer and diagnostic index the scaling uses (stops if one is missing)
    use marbl_settings_mod, only: autotroph_cnt, autotroph_settings, zooplankton_cnt,&
    &zooplankton_settings, Q, Qfe_zoo, ciso_on
    use marbl_pft_mod, only: Qp_zoo
    type(marbl_interface_class), intent(in) :: mi
    logical, intent(in) :: use_constant_Fe
    character(len=24), parameter :: sname(np_pool+1) = [character(len=24) :: 'pocToSed', 'popToSed',&
    &'calcToSed', 'calcToSed_ALT_CO2', 'bsiToSed', 'pfeToSed', 'ponToSed']
    character(len=24), parameter :: fname(np_pool) = [character(len=24) :: 'POC_FLUX_IN', 'POP_FLUX_IN',&
    &'CaCO3_FLUX_IN', 'CaCO3_ALT_CO2_FLUX_IN', 'SiO2_FLUX_IN', 'P_iron_FLUX_IN']
    character(len=24), parameter :: rname(np_pool,2) = reshape([character(len=24) ::&
    &'POC_REMIN_DIC', 'POP_REMIN_PO4', 'CaCO3_REMIN', 'CaCO3_ALT_CO2_REMIN', 'SiO2_REMIN', 'P_iron_REMIN',&
    &'POC_REMIN_DOCr', 'POP_REMIN_DOPr', '', '', '', ''], [np_pool,2])
    character(len=24), parameter :: pname(np_pool-1) = [character(len=24) :: 'POC_PROD', 'POP_PROD',&
    &'CaCO3_PROD', 'CaCO3_ALT_CO2_PROD', 'SiO2_PROD']
    character(len=32) :: sn
    integer(kind=4) :: n, ip

    if (tl_mode == tl_none) return
    ix%nt = size(mi%tracer_metadata)
    allocate(st%nlim(ix%nt), st%nneg(ix%nt), st%nin(ix%nt))
    call st%reset()
    if (use_constant_Fe) ix%m_skip = tracer_index(mi, 'Fe', .false.)
    if (tl_mode /= tl_cell) return

    if (ciso_on) then
      call error_log%raise_global(context=module_name//'/tl_init',&
      &info="marbl_tendency_limit = 'cell' does not support MARBL's carbon isotope tracers"//&
      &" (ciso_on = .true. in the MARBL settings file): they would be scaled without the export correction")
      return
    end if

    ! the weight of each tracer in each element
    call add(1, 'DIC', 1._8); call add(1, 'DOC', 1._8); call add(1, 'DOCr', 1._8)
    call add(2, 'NO3', 1._8); call add(2, 'NH4', 1._8); call add(2, 'DON', 1._8); call add(2, 'DONr', 1._8)
    call add(3, 'PO4', 1._8); call add(3, 'DOP', 1._8); call add(3, 'DOPr', 1._8)
    call add(4, 'SiO3', 1._8); call add(5, 'Fe', 1._8)
    call add(6, 'ALK', 1._8); call add(6, 'NO3', 1._8); call add(6, 'NH4', -1._8)
    do n=1,zooplankton_cnt
      sn = trim(zooplankton_settings(n)%sname)//'C'
      call add(1, sn, 1._8); call add(2, sn, Q); call add(3, sn, Qp_zoo); call add(5, sn, Qfe_zoo)
    end do
    do n=1,autotroph_cnt
      sn = autotroph_settings(n)%sname
      call add(1, trim(sn)//'C', 1._8); call add(2, trim(sn)//'C', Q)
      call add(3, trim(sn)//'P', 1._8); call add(4, trim(sn)//'Si', 1._8)
      call add(5, trim(sn)//'Fe', 1._8)
      call add(1, trim(sn)//'CaCO3', 1._8); call add(6, trim(sn)//'CaCO3', 2._8)
    end do
    ! an element is checked only if its main dissolved tracer is in the run
    ix%have = [tracer_index(mi, 'DIC', .false.) > 0, tracer_index(mi, 'NO3', .false.) > 0,&
    &tracer_index(mi, 'PO4', .false.) > 0, tracer_index(mi, 'SiO3', .false.) > 0,&
    &tracer_index(mi, 'Fe', .false.) > 0 .and. .not. use_constant_Fe, tracer_index(mi, 'ALK', .false.) > 0]

    ix%id_nfix = diag_index(mi, 'Nfix'); ix%id_denit = diag_index(mi, 'DENITRIF')
    ix%id_seddenit = diag_index(mi, 'SedDenitrif'); ix%id_dust = diag_index(mi, 'dust_REMIN')
    ix%id_fesed = diag_index(mi, 'FESEDFLUX')
    do ip=1,np_pool
      ix%id_flux(ip) = diag_index(mi, fname(ip))
      ix%id_remin(ip,1) = diag_index(mi, rname(ip,1))
      if (len_trim(rname(ip,2)) > 0) ix%id_remin(ip,2) = diag_index(mi, rname(ip,2))
    end do
    do ip=1,np_pool+1
      ix%id_sed(ip) = diag_index(mi, sname(ip))
    end do
    do ip=1,np_pool-1
      ix%id_prod(ip) = diag_index(mi, pname(ip))
    end do
    ix%it_dic = tracer_index(mi, 'DIC'); ix%it_dic_alt = tracer_index(mi, 'DIC_ALT_CO2')
    ix%it_alk = tracer_index(mi, 'ALK'); ix%it_alk_alt = tracer_index(mi, 'ALK_ALT_CO2')
    ix%it_docr = tracer_index(mi, 'DOCr'); ix%it_nh4 = tracer_index(mi, 'NH4')
    ix%it_donr = tracer_index(mi, 'DONr'); ix%it_po4 = tracer_index(mi, 'PO4')
    ix%it_dopr = tracer_index(mi, 'DOPr'); ix%it_sio3 = tracer_index(mi, 'SiO3')
    ix%it_fe = tracer_index(mi, 'Fe'); ix%it_o2 = tracer_index(mi, 'O2')

  contains

    subroutine add(iel, name, wt)
      ! tracer name counts wt times in element iel (skipped if not in the run)
      integer(kind=4), intent(in) :: iel
      character(len=*), intent(in) :: name
      real(kind=8), intent(in) :: wt
      integer(kind=4) :: m
      m = tracer_index(mi, name, .false.)
      if (m == 0) return
      if (ix%nw == max_w) then
        call error_log%raise_global(context=module_name//'/tl_init',&
        &info='too many tracers in the marbl_tendency_limit conservation check')
        return
      end if
      ix%nw = ix%nw + 1
      ix%it(ix%nw) = m; ix%ie(ix%nw) = iel; ix%w(ix%nw) = wt
    end subroutine add
  end subroutine tl_init

  subroutine tl_apply(mi, dtm, area)
!-----------------------------------------------------------------------
!     Positivity scaling of the interior tendencies MARBL just computed for
!     one column, before they are applied (dtm: MARBL step, s; area: the
!     column's area, m2). For each cell, f = min over tracers of
!     c / (-tend*dtm), taken over the tracers with c > 0 that the full
!     tendency would make negative (c is the state MARBL saw: after transport
!     and the surface fluxes), clipped to [0,1]. 'count' only counts; 'cell'
!     scales each cell's tendencies by its own f (tl_cell_scale, which also
!     takes the particle export the scaled cells no longer make out of the
!     remineralization below them) and checks the column's element totals.
!     Tracers that arrive non-positive (from transport) are not used for f and
!     keep their tendency. With use_constant_Fe, Fe is skipped (it is reset
!     after the step). MARBL's diagnostics are not scaled.
!-----------------------------------------------------------------------
    type(marbl_interface_class), intent(inout) :: mi
    real(kind=8), intent(in) :: dtm, area
    real(kind=8) :: c, d, fk, fcol, e0(size(mi%interior_tendencies,2),ne_cons),&
    &e1(size(mi%interior_tendencies,2),ne_cons), a0s(ne_cons),&
    &src(size(mi%interior_tendencies,2),ne_cons), fcell(size(mi%interior_tendencies,2)),&
    &bur(ne_cons), err, rel
    integer(kind=4) :: k, m, mlim, nlev

    nlev = size(mi%interior_tendencies, 2)
    st%ncols_seen = st%ncols_seen + 1
    fcol = 1._8
    do k=1,nlev
      fk = 1._8; mlim = 0
      do m=1,ix%nt
        if (m == ix%m_skip) cycle
        c = mi%tracers(m,k)
        d = mi%interior_tendencies(m,k)*dtm
        if (c + d >= 0._8) cycle
        if (c > 0._8) then
          st%nneg(m) = st%nneg(m) + 1
          if (margin*c/(-d) < fk) then
            fk = margin*c/(-d); mlim = m
          end if
        else if (d < 0._8) then
          st%nin(m) = st%nin(m) + 1
        end if
      end do
      if (mlim > 0) then
        st%nlim(mlim) = st%nlim(mlim) + 1
        st%ncell = st%ncell + 1
      end if
      fcol = min(fcol, fk)
    end do
    if (fcol < 1._8) st%ncol = st%ncol + 1
    st%fmin = min(st%fmin, fcol)

    if (tl_mode == tl_cell .and. fcol < 1._8) then
      call element_tendencies(mi, nlev, e0, a0s, src)
      call tl_cell_scale(mi, nlev, dtm, area, bur, fcell)
      call element_tendencies(mi, nlev, e1)
      do m=1,ne_cons ! the column keeps the burial no longer made
        if (a0s(m) <= 0._8) cycle
        err = sum((e1(1:nlev,m) - e0(1:nlev,m) + (1._8 - fcell(1:nlev))*src(1:nlev,m))*&
        &mi%domain%delta_z(1:nlev)) - bur(m)
        rel = abs(err)/a0s(m)
        st%cons(m) = max(st%cons(m), rel)
      end do
    end if
  end subroutine tl_apply

  subroutine element_tendencies(mi, nlev, e, absum, sterm)
    ! each cell's tendency of the elements' totals (ename) and, optionally,
    ! the column sum of their absolute tendencies (Hz-weighted) and the cells'
    ! own sources and sinks of the elements (N: N fixation less water-column
    ! and sediment denitrification; Fe: dust dissolution and the sediment Fe
    ! flux), as in MARBL's Jint_*tot conservation diagnostics
    use marbl_settings_mod, only: dust_to_Fe
    type(marbl_interface_class), intent(in) :: mi
    integer(kind=4), intent(in) :: nlev
    real(kind=8), intent(out) :: e(:,:)
    real(kind=8), intent(out), optional :: absum(ne_cons), sterm(:,:)
    real(kind=8) :: dz(nlev)
    integer(kind=4) :: n

    dz = mi%domain%delta_z(1:nlev)
    e = 0._8
    associate (T => mi%interior_tendencies, D => mi%interior_tendency_diags%diags)
      do n=1,ix%nw
        e(1:nlev,ix%ie(n)) = e(1:nlev,ix%ie(n)) + ix%w(n)*T(ix%it(n),1:nlev)
      end do
      if (present(absum)) then
        absum = 0._8
        do n=1,ix%nw
          absum(ix%ie(n)) = absum(ix%ie(n)) + sum(abs(ix%w(n)*T(ix%it(n),1:nlev))*dz)
        end do
        where (.not. ix%have) absum = 0._8
      end if
      if (present(sterm)) then
        sterm = 0._8
        sterm(1:nlev,2) = D(ix%id_nfix)%field_3d(1:nlev,1) - D(ix%id_denit)%field_3d(1:nlev,1)
        ! sediment denitrification: MARBL applies it to the bottom cell
        sterm(nlev,2) = sterm(nlev,2) - D(ix%id_seddenit)%field_2d(1)/dz(nlev)
        sterm(1:nlev,5) = D(ix%id_dust)%field_3d(1:nlev,1)*dust_to_Fe + D(ix%id_fesed)%field_3d(1:nlev,1)/dz
      end if
    end associate
  end subroutine element_tendencies

  subroutine tl_cell_scale(mi, nlev, dtm, area, bur, fcell)
!-----------------------------------------------------------------------
!     'cell' scaling that keeps the column's C, N, P, Si and Fe. MARBL sinks
!     the particles (POC, POP, CaCO3, SiO2, P_iron) a cell exports and
!     remineralizes them in the cells below within the same call, so scaling
!     cell k's tendencies by f(k) scales its export too, but not the
!     remineralization of that export below. For each pool, cell k's net
!     export is X = flux_in(k+1) - flux_in(k) (MARBL's *_FLUX_IN diagnostics),
!     and (1-f(k))*X is followed down the column as the flux it would have
!     been: each cell below gives up the share of it that MARBL remineralizes
!     of the flux arriving there, and the bottom cell the share it
!     remineralizes (in the water and as sediment return) of what reaches it;
!     the rest would have been buried, so it simply is not (the column keeps
!     it). In a cell above the bottom, MARBL's remin also holds the
!     remineralization of the cell's own production, about half of which a
!     thin cell remineralizes, so the share is r = remin*dz/(flux_in +
!     prod*dz/2), in [0,1], with each pool's own production (MARBL's *_PROD;
!     MARBL itself remineralizes POC_PROD less its ballast part, which
!     changes r by under 1%). P_iron's remin is tied to POC's, not to its own
!     flux: its share is remin*dz/flux_in times POC's ratio of the two
!     estimates in that cell. The bottom cell's share is its average burial
!     fraction, not the marginal one, so it takes out a little too much there
!     (and books too little as not buried). The
!     reductions go to the products as MARBL splits them: POC to DIC (and
!     DIC_ALT_CO2) and DOCr, its nitrogen (Q*POC) to NH4 and DONr, POP to PO4
!     and DOPr, CaCO3 to DIC and 2x ALK, SiO2 to SiO3, P_iron to Fe; ALK
!     follows NH4, and O2 gets back the oxic consumption of the DIC part.
!     The correction only moves down, so the cells are done from the top:
!     cell k's correction from the cells above is known before its own
!     factor is chosen, and f(k) keeps c + (f*tend + correction)*dt >= 0.
!     If a cell still cannot absorb its correction (c + correction*dt < 0 at
!     f = 0, or below c for a cell that arrived <= 0), the part it cannot
!     absorb is passed to the cell below, per tracer; the bottom cell keeps
!     what is left. The totals are exact (to roundoff) against the unscaled
!     tendencies plus the burial no longer made (bur, per area, for the
!     elements C, N, P, Si, Fe and ALK* of ename).
!     The N of POC follows POC's split. Denitrification is not adjusted.
!     The bottom cell has no cells below it. It remineralizes, in the water
!     and as MARBL's sediment return, what arrives from above less what is
!     buried (MARBL's *ToSed diagnostics), so scaling it would lose
!     (1-f)*(flux_in - burial) from the column. That remineralization is
!     kept unscaled, split into products as above: the bottom cell's
!     tendency is f*(tend - R) + R + correction, and f is chosen with R
!     counted like the correction. R's O2 and ALK use the same split as the
!     correction, so they are approximate (sediment remineralization in
!     MARBL is partly anoxic); C, N, P, Si and Fe are exact.
!     fcell returns each cell's factor.
!-----------------------------------------------------------------------
    use marbl_settings_mod, only: Q, dust_to_Fe
    type(marbl_interface_class), intent(inout) :: mi
    integer(kind=4), intent(in) :: nlev
    real(kind=8), intent(in) :: dtm, area
    real(kind=8), intent(out) :: bur(ne_cons), fcell(nlev)
    real(kind=8) :: xr, r, sh, flo, carry(ix%nt)
    real(kind=8) :: dremin(nlev,np_pool), fx(nlev,np_pool), rm(nlev,np_pool), dz(nlev)
    real(kind=8) :: pr(nlev,np_pool-1), rw(nlev,np_pool), den, rup
    real(kind=8) :: corr(ix%nt), rb(ix%nt), dbot(np_pool), dnbot, sed(np_pool+1)
    real(kind=8) :: x, c, a, b, fk
    integer(kind=4) :: ip, k, l, m

    dz = mi%domain%delta_z(1:nlev)
    associate (D => mi%interior_tendency_diags%diags)
      do ip=1,np_pool
        fx(:,ip) = D(ix%id_flux(ip))%field_3d(1:nlev,1)
        rm(:,ip) = D(ix%id_remin(ip,1))%field_3d(1:nlev,1)
        if (ix%id_remin(ip,2) > 0) rm(:,ip) = rm(:,ip) + D(ix%id_remin(ip,2))%field_3d(1:nlev,1)
      end do
      do ip=1,np_pool-1
        pr(:,ip) = D(ix%id_prod(ip))%field_3d(1:nlev,1)
      end do
      ! MARBL's P_iron_REMIN also holds the Fe released by dust dissolution and the
      ! sediment Fe flux; only the remineralization of sinking P_iron is wanted here
      rm(:,6) = rm(:,6) - D(ix%id_dust)%field_3d(1:nlev,1)*dust_to_Fe - D(ix%id_fesed)%field_3d(1:nlev,1)/dz
      ! bottom cell: remineralization rate of what arrives from above, less burial
      do ip=1,np_pool+1
        sed(ip) = D(ix%id_sed(ip))%field_2d(1)
      end do
    end associate
    ! share of the flux arriving at a cell above the bottom that MARBL remineralizes there
    rw = 1._8
    do l=1,nlev-1
      do ip=1,np_pool-1
        den = fx(l,ip) + 0.5_8*max(0._8, pr(l,ip))*dz(l) ! net production can be negative
        if (den > 0._8) rw(l,ip) = min(1._8, max(0._8, rm(l,ip)*dz(l)/den))
      end do
      if (fx(l,6) > 0._8) rw(l,6) = min(1._8, max(0._8, rm(l,6)*dz(l)/fx(l,6)))
      rup = 1._8 ! POC's share without its own production
      if (fx(l,1) > 0._8) rup = min(1._8, max(0._8, rm(l,1)*dz(l)/fx(l,1)))
      if (rup > 0._8) rw(l,6) = min(1._8, rw(l,6)*rw(l,1)/rup)
    end do
    dremin = 0._8
    dbot = (fx(nlev,:) - sed(1:np_pool))/dz(nlev)
    dnbot = (Q*fx(nlev,1) - sed(np_pool+1))/dz(nlev)
    bur = 0._8; carry = 0._8; fcell = 1._8

    associate (T => mi%interior_tendencies, C0 => mi%tracers)
      do k=1,nlev
        ! correction from the scaled cells above
        corr = 0._8
        if (any(dremin(k,:) /= 0._8)) call remin_products(dremin(k,:), Q*dremin(k,1), C0(ix%it_o2,k), corr)
        ! what the cell above could not absorb
        corr = corr - carry/dz(k); carry = 0._8
        ! the bottom cell's remineralization of what arrives from above, kept unscaled
        rb = 0._8
        if (k == nlev) call remin_products(dbot, dnbot, C0(ix%it_o2,k), rb)
        ! this cell's factor, given the correction
        fk = 1._8
        do m=1,ix%nt
          if (m == ix%m_skip) cycle
          c = C0(m,k); a = (T(m,k) - rb(m))*dtm; b = (corr(m) + rb(m))*dtm
          if (c <= 0._8 .or. a >= 0._8 .or. c + a + b >= 0._8) cycle
          fk = min(fk, max(0._8, margin*(c + b)/(-a)))
        end do
        if (fk < 1._8) then
          T(:,k) = fk*(T(:,k) - rb) + rb + corr
        else
          T(:,k) = T(:,k) + corr
        end if
        ! the part of the correction this cell cannot absorb goes to the cell below
        if (k < nlev) then
          do m=1,ix%nt
            if (corr(m) >= 0._8) cycle
            flo = min(C0(m,k), 0._8)
            if (C0(m,k) + T(m,k)*dtm >= flo) cycle
            sh = min(-corr(m), (flo - C0(m,k))/dtm - T(m,k))
            T(m,k) = T(m,k) + sh
            carry(m) = carry(m) + sh*dz(k)
            st%npass = st%npass + 1
          end do
        end if
        do m=1,ix%nt
          if (C0(m,k) > 0._8 .and. C0(m,k) + T(m,k)*dtm < 0._8) st%nneg_corr = st%nneg_corr + 1
        end do
        st%fmin = min(st%fmin, fk)
        fcell(k) = fk
        if (fk >= 1._8) cycle
        if (k == nlev) then
          st%bmol = st%bmol + (1._8 - fk)*(dbot(1) + dbot(3))*dz(nlev)*area*dtm*1.e-3_8
          cycle
        end if
        ! the export this cell no longer makes comes out of the remineralization below
        do ip=1,np_pool
          x = (1._8 - fk)*(fx(k+1,ip) - fx(k,ip))
          if (x == 0._8) cycle
          xr = x
          do l=k+1,nlev-1 ! cells above the bottom: MARBL's remineralized fraction of the flux in
            r = rw(l,ip)
            dremin(l,ip) = dremin(l,ip) - xr*r/dz(l)
            if (ip == 1) st%wcmol = st%wcmol + xr*r*area*dtm*1.e-3_8
            xr = xr*(1._8 - r)
            if (xr == 0._8) exit
          end do
          if (xr /= 0._8) then ! the bottom cell: remineralized share of what arrives; the rest is not buried
            r = 1._8
            if (fx(nlev,ip) > 0._8) r = min(1._8, max(0._8, dbot(ip)*dz(nlev)/fx(nlev,ip)))
            dremin(nlev,ip) = dremin(nlev,ip) - xr*r/dz(nlev)
            xr = xr*(1._8 - r)
            select case (ip) ! the element content of the burial no longer made
            case (1)
              bur(1) = bur(1) + xr; bur(2) = bur(2) + Q*xr
            case (2)
              bur(3) = bur(3) + xr
            case (3)
              bur(1) = bur(1) + xr; bur(6) = bur(6) + 2._8*xr
            case (5)
              bur(4) = bur(4) + xr
            case (6)
              bur(5) = bur(5) + xr
            end select
            if (ip == 1) st%burmol = st%burmol + xr*area*dtm*1.e-3_8
          end if
          select case (ip)
          case (1)
            st%xmol(1) = st%xmol(1) + x*area*dtm*1.e-3_8
            st%xmol(2) = st%xmol(2) + Q*x*area*dtm*1.e-3_8
          case (2)
            st%xmol(3) = st%xmol(3) + x*area*dtm*1.e-3_8
          case (5)
            st%xmol(4) = st%xmol(4) + x*area*dtm*1.e-3_8
          end select
        end do
      end do
    end associate
  end subroutine tl_cell_scale

  subroutine remin_products(d, dn, o2, v)
    ! tracer tendencies from remineralizing the pools at rates d (POC, POP,
    ! CaCO3, CaCO3_ALT_CO2, SiO2, P_iron) and organic N at rate dn, split
    ! into products as MARBL does
    use marbl_settings_mod, only: POCremin_refract, PONremin_refract, POPremin_refract,&
    &parm_Remin_D_C_O2, parm_o2_min, parm_o2_min_delta
    real(kind=8), intent(in) :: d(np_pool), dn, o2
    real(kind=8), intent(out) :: v(:)
    real(kind=8) :: ramp
    v = 0._8
    v(ix%it_dic)     = (1._8-POCremin_refract)*d(1) + d(3)
    v(ix%it_dic_alt) = (1._8-POCremin_refract)*d(1) + d(4)
    v(ix%it_docr)    = POCremin_refract*d(1)
    v(ix%it_nh4)     = (1._8-PONremin_refract)*dn
    v(ix%it_donr)    = PONremin_refract*dn
    v(ix%it_alk)     = (1._8-PONremin_refract)*dn + 2._8*d(3)
    v(ix%it_alk_alt) = (1._8-PONremin_refract)*dn + 2._8*d(4)
    v(ix%it_po4)     = (1._8-POPremin_refract)*d(2)
    v(ix%it_dopr)    = POPremin_refract*d(2)
    v(ix%it_sio3)    = d(5)
    v(ix%it_fe)      = d(6)
    ramp = min(max((o2 - parm_o2_min)/parm_o2_min_delta, 0._8), 1._8)
    v(ix%it_o2)      = -ramp*(1._8-POCremin_refract)*d(1)/parm_Remin_D_C_O2
  end subroutine remin_products

  subroutine tl_report(mi, dtm, last_call)
!-----------------------------------------------------------------------
!     After each MARBL call: once a model day of MARBL calls, and after the
!     run's last one (last_call), sum the counts over all ranks, print them
!     (master) and reset them. Collective: every rank calls
!     marbldrv_column_physics the same number of times per step. The export,
!     burial and pass-down lines of 'cell' are printed only with
!     code_check_mode (TIME_STEPPING).
!-----------------------------------------------------------------------
    use scalars, only: code_check_mode
    type(marbl_interface_class), intent(in) :: mi
    real(kind=8), intent(in) :: dtm
    logical, intent(in) :: last_call
    integer(kind=4) :: m, nt, ncalls_day
    character(len=4096) :: line
    character(len=64) :: item

    if (tl_mode == tl_none) return
    ncalls = ncalls + 1
    ncalls_day = max(1, nint(86400._8/dtm))
    if (mod(ncalls, ncalls_day) /= 0 .and. .not. last_call) return

    call st%reduce()
    nt = ix%nt
    if (mynode == 0) then
      write(*,'(1x,A,A,I0,A,I0,A,I0,A,I0,A,ES10.3)') 'MARBL tendency limit (', trim(mode_name())//') last ',&
      &ncalls - ncalls_rep, ' calls: scaled columns ', st%ncol, ' of ', st%ncols_seen,&
      &', cells ', st%ncell, ', min factor ', st%fmin
      line = '   limiting [would go negative] {arrived <=0}:'
      do m=1,nt
        if (st%nlim(m) + st%nneg(m) + st%nin(m) == 0) cycle
        write(item,'(1x,A,1x,I0,A,I0,A,I0,A)') trim(mi%tracer_metadata(m)%short_name),&
        &st%nlim(m), ' [', st%nneg(m), '] {', st%nin(m), '}'
        line = trim(line)//trim(item)
      end do
      write(*,'(A)') trim(line)
      if (tl_mode == tl_cell) then
        line = '   conservation, largest relative error of a column total:'
        do m=1,ne_cons
          write(item,'(1x,A,1x,ES10.3)') trim(ename(m)), st%cons(m)
          line = trim(line)//trim(item)
        end do
        write(*,'(A)') trim(line)
      end if
      if (tl_mode == tl_cell .and. code_check_mode) then
        write(*,'(A,4ES11.3)') '   export taken out below scaled cells (mol C, N, P, Si):', st%xmol
        write(*,'(A,I0)') '   tracer-cells negative after the MARBL update (before mixing): ', st%nneg_corr
        write(*,'(A,ES11.3)') '   bottom-cell remineralization of arriving particles kept unscaled (mol C):', st%bmol
        write(*,'(A,ES11.3,A,I0)') '   export correction: POC no longer buried (mol C):', st%burmol,&
        &'; tracer-cells passing a correction down: ', st%npass
        write(*,'(A,ES11.3)') '   export correction: POC taken out above the bottom cell (mol C):', st%wcmol
      end if
    end if
    call st%reset()
    ncalls_rep = ncalls
  end subroutine tl_report

  character(len=8) function mode_name()
    select case (tl_mode)
    case (tl_count)
      mode_name = 'count'
    case (tl_cell)
      mode_name = 'cell'
    case default
      mode_name = 'none'
    end select
  end function mode_name

  subroutine stats_reset(this)
    class(tl_stats_t), intent(inout) :: this
    this%nlim = 0; this%nneg = 0; this%nin = 0
    this%ncol = 0; this%ncell = 0; this%ncols_seen = 0; this%nneg_corr = 0; this%npass = 0
    this%fmin = 1._8; this%xmol = 0._8; this%bmol = 0._8; this%burmol = 0._8; this%wcmol = 0._8
    this%cons = 0._8
  end subroutine stats_reset

  subroutine stats_reduce(this)
    ! sums (counts, mol), maxima (conservation errors) and the minimum factor
    ! over all ranks, in three collectives
#ifdef MPI
    use mpi_f08, only: mpi_allreduce, mpi_integer8, mpi_double_precision,&
    &mpi_sum, mpi_max, mpi_in_place
#endif
    class(tl_stats_t), intent(inout) :: this
    integer(kind=8) :: ibuf(3*size(this%nlim)+5)
    real(kind=8) :: sbuf(7), xbuf(ne_cons+1)
    integer(kind=4) :: n, ierr

    n = size(this%nlim)
    ibuf = [this%nlim, this%nneg, this%nin, this%ncol, this%ncell, this%ncols_seen, this%nneg_corr, this%npass]
    sbuf = [this%xmol, this%bmol, this%burmol, this%wcmol]
    xbuf = [this%cons, -this%fmin]
#ifdef MPI
    call mpi_allreduce(mpi_in_place, ibuf, size(ibuf), mpi_integer8, mpi_sum, ocean_grid_comm, ierr)
    call mpi_allreduce(mpi_in_place, sbuf, size(sbuf), mpi_double_precision, mpi_sum, ocean_grid_comm, ierr)
    call mpi_allreduce(mpi_in_place, xbuf, size(xbuf), mpi_double_precision, mpi_max, ocean_grid_comm, ierr)
#endif
    this%nlim = ibuf(1:n); this%nneg = ibuf(n+1:2*n); this%nin = ibuf(2*n+1:3*n)
    this%ncol = ibuf(3*n+1); this%ncell = ibuf(3*n+2); this%ncols_seen = ibuf(3*n+3)
    this%nneg_corr = ibuf(3*n+4); this%npass = ibuf(3*n+5)
    this%xmol = sbuf(1:4); this%bmol = sbuf(5); this%burmol = sbuf(6); this%wcmol = sbuf(7)
    this%cons = xbuf(1:ne_cons); this%fmin = -xbuf(ne_cons+1)
  end subroutine stats_reduce

  integer(kind=4) function tracer_index(mi, name, required)
    ! MARBL tracer index of a name; if it is missing, 0 with required = .false.,
    ! otherwise the run stops
    type(marbl_interface_class), intent(in) :: mi
    character(len=*), intent(in) :: name
    logical, intent(in), optional :: required
    integer(kind=4) :: n
    logical :: req
    tracer_index = 0
    do n=1,size(mi%tracer_metadata)
      if (trim(mi%tracer_metadata(n)%short_name) == trim(name)) then
        tracer_index = n; return
      end if
    end do
    req = .true.
    if (present(required)) req = required
    if (req) call error_log%raise_global(context=module_name//'/tl_init',&
    &info="marbl_tendency_limit = 'cell' needs MARBL's tracer "//trim(name)//", which is not there")
  end function tracer_index

  integer(kind=4) function diag_index(mi, name)
    ! MARBL interior diagnostic index of a name; the run stops if it is missing
    type(marbl_interface_class), intent(in) :: mi
    character(len=*), intent(in) :: name
    integer(kind=4) :: n
    do n=1,size(mi%interior_tendency_diags%diags)
      if (trim(mi%interior_tendency_diags%diags(n)%short_name) == trim(name)) then
        diag_index = n; return
      end if
    end do
    call error_log%raise_global(context=module_name//'/tl_init',&
    &info="marbl_tendency_limit = 'cell' needs MARBL's diagnostic "//trim(name)//", which is not there")
    diag_index = 1
  end function diag_index

#endif /* MARBL */
end module marbl_tendency_limit_mod
