module offline_substep_mod

  ! Local sub-steps of the offline tracer step (OFFLINE_SETTINGS offline_substeps), a
  ! correctness prototype.
  !
  ! In a zone of fast columns the tracers advance N times with dt/N while the cells outside
  ! the zone hold; the faces between the zone and the outside carry the flux summed over the
  ! sub-steps, which the ordinary step then applies to the outside cells. The inner pass
  ! reruns the ordinary predictor (pre_step3d) and corrector (step3d_t) over the whole tile
  ! N times and keeps only the zone: it is not a speed-up. The transports (FlxU, FlxV, total W)
  ! are the corrector's and stay fixed; the layer thickness moves linearly from Hz(n) to
  ! Hz(n+1), so each sub-step is 1/N of the step's own volume budget and a uniform tracer
  ! stays uniform.
  !
  ! Per step, from roms_step_offline (offline_step_mod), after the corrector's omega:
  !   substep_zone         the zone, its edge faces and N, once; every hook reads them
  !   substep_inner        N sub-steps; the step's own state is saved before and restored after
  !   (the ordinary step3d_t, which calls offline_sub_edge_flux on the edge faces)
  !   substep_outer_finish the zone cells take the end value of the sub-steps
  ! offline_sub_edge_flux is called by step3d_t after its horizontal fluxes are final and
  ! before the offline budget. This module does not use step3d_t (which uses it): the two
  ! stages are passed to substep_inner as arguments.
  !
  ! Constants: a column is fast above Courant number 0.9; the zone is the fast columns grown
  ! by 2 cells (8-neighbour, twice); N = ceil(cmax/0.8), at least 2 and at most
  ! offline_substep_nmax (offline_settings_mod).
  !
  ! The edge-face list assumes one tile per rank (NSUB_X = NSUB_E = 1, as the build sets them).
  ! hz_n is allocated at the first step; the saved tracer slots (tsv, tend), hz_np1 and the W copies
  ! at the first step with a zone, and all are kept (tsv and tend again when the number of stepped tracers changes): three
  ! slots plus one of every stepped tracer, and eight 3-D work arrays (hz_n, hz_np1, six of We, Wi), per rank.

#include "set_global_definitions.h"

  use param, only: nz, lm, mm, nt, mynode, ocean_grid_comm, np_xi, np_eta, iSW_corn, jSW_corn
  use dimensions, only: nx, ny, inode, jnode
  use open_boundary_mod, only: ew_periodic, ns_periodic, obc_west, obc_east, obc_south, obc_north
  implicit none
  private

  public :: substep_zone, substep_inner, substep_outer_finish, offline_sub_edge_flux, substep_save_hz_n
  public :: in_inner_pass

  real(kind=8),    parameter :: c_fast = 0.9_8     ! a column is fast above this Courant number
  real(kind=8),    parameter :: c_sub  = 0.8_8     ! the Courant number a sub-step aims at
  integer(kind=4), parameter :: ngrow  = 2         ! the zone is grown by this many cells

  ! what offline_sub_edge_flux does: nothing (no zone this step), accumulate (inner pass) or apply (outer pass)
  integer(kind=4), parameter :: PH_NONE = 0, PH_INNER = 1, PH_OUTER = 2
  integer(kind=4) :: phase = PH_NONE

  logical         :: fast_logged = .false.      ! the line on the fast columns left out has been printed once
  integer(kind=4) :: nsub = 0                   ! N of this step
  real(kind=8), allocatable :: zone(:,:)        ! 1 in the zone (with halo), 0 outside
  real(kind=8), allocatable :: zraw(:,:)        ! 1 in a fast column, 0 elsewhere
  real(kind=8), allocatable :: ccol(:,:)        ! column outflow Courant number at dt (interior)
  real(kind=8), allocatable :: rexcl(:,:)       ! 1 on a wet cell next to a river face (never in the zone)

  ! edge faces: u-faces (i,j) between cells (i-1,j) and (i,j), v-faces between (i,j-1) and (i,j), one of the
  ! two in the zone, both wet; esum_* hold the flux summed over the sub-steps times dt/N, per level and tracer
  integer(kind=4) :: neu = 0, nev = 0
  integer(kind=4), allocatable :: eu_i(:), eu_j(:), ev_i(:), ev_j(:)
  real(kind=8),    allocatable :: esum_u(:,:,:), esum_v(:,:,:)

  ! thickness at n (saved by the driver) and n+1, the step's own We, Wi, the two splits for dt/N
  real(kind=8), allocatable :: hz_n(:,:,:), hz_np1(:,:,:)
  real(kind=8), allocatable :: we_s(:,:,:), wi_s(:,:,:), we_p(:,:,:), wi_p(:,:,:), we_c(:,:,:), wi_c(:,:,:)
  ! the three tracer slots of the stepped tracers at entry, and the zone's value at the end of the sub-steps
  real(kind=8), allocatable :: tsv(:,:,:,:,:), tend(:,:,:,:)

  ! run-scoped scalars of the step, swapped for the inner pass
  real(kind=8)    :: dt_s
  integer(kind=4) :: fws_s, nrhs_s, nnew_s

  abstract interface
    subroutine pre_stage_i(tile)
      integer(kind=4) tile
    end subroutine pre_stage_i
    subroutine cor_stage_i(tile, tstep)
      integer(kind=4) tile
      integer(kind=4), intent(in) :: tstep
    end subroutine cor_stage_i
  end interface

  character(len=19) :: module_name = "offline_substep_mod"

contains

  !----------------------------------------------------------------------
  logical function in_inner_pass()  ![
    ! The sub-steps are running: the budget accumulation of the ordinary step is off (offline_diag_mod)
    in_inner_pass = (phase == PH_INNER)
  end function in_inner_pass  !]

  !----------------------------------------------------------------------
  subroutine substep_save_hz_n  ![
    ! Keep the thickness at n, which the predictor used: called by the driver before the geometry
    ! becomes Hz(n+1).
    use ocean_vars, only: hz
    implicit none

    if (.not. allocated(hz_n)) allocate( hz_n(GLOBAL_2D_ARRAY,nz) )
    hz_n(:,:,:) = hz(:,:,:)
  end subroutine substep_save_hz_n  !]

  !----------------------------------------------------------------------
  logical function near_open(i, j)  ![
    ! Within 2 cells of an open boundary, at the physical edges of the domain only.
    implicit none
    integer(kind=4), intent(in) :: i, j

    near_open = (WESTERN_EDGE  .and. obc_west  .and. i <= 2)    .or.&
    &           (EASTERN_EDGE  .and. obc_east  .and. i >= nx-1)  .or.&
    &           (SOUTHERN_EDGE .and. obc_south .and. j <= 2)     .or.&
    &           (NORTHERN_EDGE .and. obc_north .and. j >= ny-1)
  end function near_open  !]

  !----------------------------------------------------------------------
  subroutine substep_zone  ![
    ! The zone of fast columns, its edge faces and N, from the transports and thickness of the
    ! corrector (Hz = Hz(n+1), FlxU, FlxV as offline_flx left them). Sets phase = PH_NONE when
    ! no rank has a zone column, which leaves the ordinary step untouched.
    use mpi_f08, only: mpi_allreduce, mpi_in_place, mpi_sum, mpi_max, mpi_integer, mpi_double_precision
    use error_handling_mod, only: error_log
    use grid, only: pm, pn, rmask
    use ocean_vars, only: hz, flxu, flxv
    use roms_mpi, only: exchange_xxx
    use scalars, only: dt, iic, ntstart, ntimes, ninfo
    use offline_settings_mod, only: offline_substep_n, offline_substep_box, offline_substep_nmax
    implicit none
    integer(kind=4) :: i, j, k, ii, jj, ierr, nzone
    real(kind=8)    :: c, cc, cmax
    logical         :: in_box, grown
    integer(kind=4) :: nfast, counts(2), ng
    logical         :: log_step
    real(kind=8)    :: cfast, cmaxes(2)
    character(len=16) :: ctext, ntext

    if (.not. allocated(zone)) then
      allocate( zone(GLOBAL_2D_ARRAY), zraw(GLOBAL_2D_ARRAY), ccol(GLOBAL_2D_ARRAY), rexcl(GLOBAL_2D_ARRAY) )
      call mark_river_cells
    endif
    zone = 0._8 ; zraw = 0._8 ; ccol = 0._8
    nfast = 0 ; cfast = 0._8
    phase = PH_NONE ; nsub = 0

    ! fast columns: the largest outflow Courant number over the levels, at dt
    do j=1,ny
      do i=1,nx
        if (rmask(i,j) < 0.5_8) cycle
        c = 0._8
        do k=1,nz
          cc = dt*pm(i,j)*pn(i,j)*( max(FlxU(i+1,j,k),0._8) - min(FlxU(i,j,k),0._8)&
          &                        +max(FlxV(i,j+1,k),0._8) - min(FlxV(i,j,k),0._8) )/Hz(i,j,k)
          c = max(c, cc)
        enddo
        ccol(i,j) = c
        in_box = .false.
        if (any(offline_substep_box /= 0)) then
          in_box = iSW_corn+i >= offline_substep_box(1) .and. iSW_corn+i <= offline_substep_box(2) .and.&
          &        jSW_corn+j >= offline_substep_box(3) .and. jSW_corn+j <= offline_substep_box(4)
        endif
        if (c > c_fast .and. (near_open(i,j) .or. rexcl(i,j) > 0.5_8)) then   ! fast, but never in the zone
          nfast = nfast + 1 ; cfast = max(cfast, c)
        endif
        if ((c > c_fast .or. in_box) .and. .not. near_open(i,j) .and. rexcl(i,j) < 0.5_8) zraw(i,j) = 1._8
      enddo
    enddo
    call exchange_xxx(zraw)

    ! grow by ngrow cells (8-neighbour, repeated: the square of side 2*ngrow+1), same exclusions
    do j=1,ny
      do i=1,nx
        if (rmask(i,j) < 0.5_8 .or. near_open(i,j) .or. rexcl(i,j) > 0.5_8) cycle
        grown = .false.
        do jj=j-ngrow,j+ngrow
          do ii=i-ngrow,i+ngrow
            if (zraw(ii,jj) > 0.5_8) grown = .true.
          enddo
        enddo
        if (grown) zone(i,j) = 1._8
      enddo
    enddo
    call exchange_xxx(zone)

    ! global column count and the largest Courant number in the zone
    nzone = 0 ; cmax = 0._8
    do j=1,ny
      do i=1,nx
        if (zone(i,j) > 0.5_8) then
          nzone = nzone + 1
          cmax = max(cmax, ccol(i,j))
        endif
      enddo
    enddo
    counts = (/ nzone, nfast /) ; cmaxes = (/ cmax, cfast /)
    call mpi_allreduce(mpi_in_place, counts, 2, mpi_integer, mpi_sum, ocean_grid_comm, ierr)
    call mpi_allreduce(mpi_in_place, cmaxes, 2, mpi_double_precision, mpi_max, ocean_grid_comm, ierr)
    nzone = counts(1) ; nfast = counts(2) ; cmax = cmaxes(1) ; cfast = cmaxes(2)
    ng = iic - ntstart + 1
    log_step = mod(ng,max(ninfo,1)) == 0 .or. ng == ntimes
    ! the fast columns left out: on the zone line's cadence, and the first time it happens
    if (nfast > 0 .and. mynode == 0 .and. (log_step .or. .not. fast_logged)) &
    &  write(*,'(1x,A,I0,1x,I0,A,F0.3)') 'OFFLINE substeps: step ', iic, nfast,&
    &  ' fast columns left out (open-boundary band or river), max Courant ', cfast
    if (nfast > 0) fast_logged = .true.

    if (nzone > 0) then
      if (offline_substep_n > 0) then
        nsub = offline_substep_n
      elseif (cmax/c_sub <= real(offline_substep_nmax,8)) then
        nsub = max(2, ceiling(cmax/c_sub))
      else   ! also a NaN or huge Courant number, whose ceiling would overflow the integer
        nsub = offline_substep_nmax + 1    ! not read: abort_check below stops the run
        write(ctext,'(ES10.3)') cmax ; write(ntext,'(I0)') offline_substep_nmax
        call error_log%raise_global(context=trim(module_name)//"/substep_zone",&
        &info="offline_substeps: the fastest column (outflow Courant number "//trim(adjustl(ctext))//&
        &") needs more than "//trim(ntext)//" sub-steps: lower dt")
      endif
      call error_log%abort_check()
    endif

    if (mynode == 0) then
      if (log_step) &
      &  write(*,'(1x,A,I0,A,I0,A,I0,A,F0.3)') 'OFFLINE substeps: step ', iic, ' N ', nsub, ' zone columns ', nzone,&
      &  ' zone max Courant ', cmax
    endif

    if (nzone == 0) return
    phase = PH_OUTER     ! set to PH_INNER by substep_inner; the edge sums exist from here
    call build_edge_faces
    if (allocated(esum_u)) deallocate(esum_u)
    if (allocated(esum_v)) deallocate(esum_v)
    allocate( esum_u(nz,nt,max(neu,1)), esum_v(nz,nt,max(nev,1)) )
    esum_u = 0._8 ; esum_v = 0._8
  end subroutine substep_zone  !]

  !----------------------------------------------------------------------
  subroutine mark_river_cells  ![
    ! The wet cells on either side of a river face (the lists calc_river_flux built when the river
    ! locations were read, before the first step) stay out of the zone, so a river face keeps the
    ! ordinary step's single flux and its budget term.
    use grid, only: rmask
    use river_frc, only: river_source, nriv_u, nriv_v, riv_u_i, riv_u_j, riv_v_i, riv_v_j
    implicit none
    integer(kind=4) :: f

    rexcl = 0._8
    if (.not. river_source) return
    do f=1,nriv_u
      call mark(riv_u_i(f)-1, riv_u_j(f))
      call mark(riv_u_i(f),   riv_u_j(f))
    enddo
    do f=1,nriv_v
      call mark(riv_v_i(f), riv_v_j(f)-1)
      call mark(riv_v_i(f), riv_v_j(f))
    enddo
  contains
    subroutine mark(i, j)
      integer(kind=4), intent(in) :: i, j
      if (i < -1 .or. i > nx+2 .or. j < -1 .or. j > ny+2) return
      if (rmask(i,j) > 0.5_8) rexcl(i,j) = 1._8
    end subroutine mark
  end subroutine mark_river_cells  !]

  !----------------------------------------------------------------------
  subroutine build_edge_faces  ![
    ! u-faces and v-faces between a zone cell and a non-zone wet cell over the face ranges that step3d_t forms
    ! FX (i = 1..nx+1, j = 1..ny) and FE (i = 1..nx, j = 1..ny+1) on; the faces on the domain edge have no cell
    ! beyond them.
    use grid, only: rmask
    implicit none
    integer(kind=4) :: i, j, ipass, nu, nv

    do ipass=1,2          ! pass 1 counts, pass 2 fills
      nu = 0 ; nv = 0
      do j=1,ny
        do i=1,nx+1
          if (i == 1 .and. WESTERN_EDGE) cycle
          if (i == nx+1 .and. EASTERN_EDGE) cycle
          if (rmask(i-1,j) < 0.5_8 .or. rmask(i,j) < 0.5_8) cycle
          if ((zone(i-1,j) > 0.5_8) .eqv. (zone(i,j) > 0.5_8)) cycle
          nu = nu + 1
          if (ipass == 2) then
            eu_i(nu) = i ; eu_j(nu) = j
          endif
        enddo
      enddo
      do j=1,ny+1
        do i=1,nx
          if (j == 1 .and. SOUTHERN_EDGE) cycle
          if (j == ny+1 .and. NORTHERN_EDGE) cycle
          if (rmask(i,j-1) < 0.5_8 .or. rmask(i,j) < 0.5_8) cycle
          if ((zone(i,j-1) > 0.5_8) .eqv. (zone(i,j) > 0.5_8)) cycle
          nv = nv + 1
          if (ipass == 2) then
            ev_i(nv) = i ; ev_j(nv) = j
          endif
        enddo
      enddo
      if (ipass == 1) then
        neu = nu ; nev = nv
        if (allocated(eu_i)) deallocate(eu_i, eu_j, ev_i, ev_j)
        allocate( eu_i(max(neu,1)), eu_j(max(neu,1)), ev_i(max(nev,1)), ev_j(max(nev,1)) )
      endif
    enddo
  end subroutine build_edge_faces  !]

  !----------------------------------------------------------------------
  subroutine save_state  ![
    ! The run-scoped state the inner pass swaps: dt, forw_start, nrhs, nnew, Hz, We, Wi and the
    ! tracer slots. restore_state puts it back.
    use ocean_vars, only: hz, we, wi
    use scalars, only: dt, forw_start, nrhs, nnew
    use tracers, only: t, itrc_step, n_step
    implicit none
    integer(kind=4) :: ii, itrc

    dt_s = dt ; fws_s = forw_start ; nrhs_s = nrhs ; nnew_s = nnew
    if (.not. allocated(hz_np1)) then
      allocate( hz_np1(GLOBAL_2D_ARRAY,nz) )
      allocate( we_s(GLOBAL_2D_ARRAY,0:nz), wi_s(GLOBAL_2D_ARRAY,0:nz) )
      allocate( we_p(GLOBAL_2D_ARRAY,0:nz), wi_p(GLOBAL_2D_ARRAY,0:nz) )
      allocate( we_c(GLOBAL_2D_ARRAY,0:nz), wi_c(GLOBAL_2D_ARRAY,0:nz) )
    endif
    hz_np1(:,:,:) = hz(:,:,:)
    we_s(:,:,:) = we(:,:,:) ; wi_s(:,:,:) = wi(:,:,:)
    ! n_step grows when update_skipped_tracers starts a tracer: size the saved slots to it
    if (allocated(tsv)) then
      if (size(tsv,5) /= n_step) deallocate( tsv, tend )
    endif
    if (.not. allocated(tsv)) allocate( tsv(GLOBAL_2D_ARRAY,nz,3,n_step), tend(GLOBAL_2D_ARRAY,nz,n_step) )
    do ii=1,n_step
      itrc = itrc_step(ii)
      tsv(:,:,:,:,ii) = t(:,:,:,:,itrc)
    enddo
  end subroutine save_state  !]

  !----------------------------------------------------------------------
  subroutine restore_state  ![
    ! Put back the state of save_state, and set the zone cells of slot 3 (the predictor's value at
    ! n+1/2 that the ordinary corrector reads) to the mean of T(n) and the end value of the sub-steps.
    use ocean_vars, only: hz, we, wi
    use scalars, only: dt, forw_start, nrhs, nnew, nstp
    use tracers, only: t, itrc_step, n_step
    implicit none
    integer(kind=4) :: ii, itrc, k, i, j

    dt = dt_s ; forw_start = fws_s ; nrhs = nrhs_s ; nnew = nnew_s
    hz(:,:,:) = hz_np1(:,:,:)
    we(:,:,:) = we_s(:,:,:) ; wi(:,:,:) = wi_s(:,:,:)
    do ii=1,n_step
      itrc = itrc_step(ii)
      t(:,:,:,:,itrc) = tsv(:,:,:,:,ii)
      do k=1,nz
        do j=-1,ny+2
          do i=-1,nx+2
            if (zone(i,j) > 0.5_8) t(i,j,k,3,itrc) = 0.5_8*( tsv(i,j,k,nstp,ii) + tend(i,j,k,ii) )
          enddo
        enddo
      enddo
    enddo
  end subroutine restore_state  !]

  !----------------------------------------------------------------------
  subroutine substep_inner(pre_stage, cor_stage)  ![
    ! N sub-steps of the zone with dt/N: each is a predictor in first-step form
    ! on Hz_m, then a corrector on Hz_{m+1} with nrhs = 3, nnew = 3 - nstp. Outside the zone, slot nstp keeps
    ! T(n), the predictor's input, and slot 3 holds the step's own n+1/2 value, which the corrector's edge
    ! faces read. The zone's new values become slot nstp for the next sub-step. The edge faces sum their
    ! flux in offline_sub_edge_flux. A no-op when the step has no zone.
    use ocean_vars, only: hz, we, wi
    use omega_mod, only: omega
    use scalars, only: dt, iic, forw_start, nrhs, nnew, nstp, diff_on
    use tracers, only: t, itrc_step, n_step, exchange_tracers
    implicit none
    procedure(pre_stage_i) :: pre_stage
    procedure(cor_stage_i) :: cor_stage
    integer(kind=4) :: m, ii, itrc, k, i, j
    real(kind=8)    :: f0, f1

    if (phase == PH_NONE) return
    call save_state

    ! the explicit/implicit vertical split for dt/N, for the predictor (first-step form) and the
    ! corrector, on the corrector's transports and Hz(n+1): the total W is the step's, only the split changes
    dt = dt_s/nsub ; forw_start = iic
    nrhs = nstp
    call omega
    we_p(:,:,:) = we(:,:,:) ; wi_p(:,:,:) = wi(:,:,:)
    nrhs = 3
    call omega
    we_c(:,:,:) = we(:,:,:) ; wi_c(:,:,:) = wi(:,:,:)

    phase = PH_INNER
    do m=1,nsub
      f0 = real(m-1,8)/real(nsub,8)
      f1 = real(m,8)/real(nsub,8)

      ! predictor: Hz_m, the predictor's split; the cells outside the zone hold the step's own n+1/2 value
      ! (the outer corrector reads that at the edge faces)
      hz(:,:,:) = hz_n(:,:,:) + f0*( hz_np1(:,:,:) - hz_n(:,:,:) )
      we(:,:,:) = we_p(:,:,:) ; wi(:,:,:) = wi_p(:,:,:)
      nrhs = nstp ; nnew = 3
      call pre_stage(0)
      do ii=1,n_step
        itrc = itrc_step(ii)
        do k=1,nz
          do j=-1,ny+2
            do i=-1,nx+2
              if (zone(i,j) < 0.5_8) t(i,j,k,3,itrc) = tsv(i,j,k,3,ii)
            enddo
          enddo
        enddo
      enddo

      ! corrector: Hz_{m+1}, the corrector's split
      hz(:,:,:) = hz_n(:,:,:) + f1*( hz_np1(:,:,:) - hz_n(:,:,:) )
      we(:,:,:) = we_c(:,:,:) ; wi(:,:,:) = wi_c(:,:,:)
      nrhs = 3 ; nnew = 3-nstp
      call cor_stage(0, iic)
      if (diff_on) call exchange_tracers(nnew)    ! step3d_t leaves the exchange to t3dmix then

      ! the zone's new values become slot nstp; the cells outside keep T(n) there
      do ii=1,n_step
        itrc = itrc_step(ii)
        do k=1,nz
          do j=-1,ny+2
            do i=-1,nx+2
              if (zone(i,j) > 0.5_8) t(i,j,k,nstp,itrc) = t(i,j,k,nnew,itrc)
            enddo
          enddo
        enddo
      enddo
    enddo
    phase = PH_OUTER

    do ii=1,n_step
      tend(:,:,:,ii) = t(:,:,:,nstp,itrc_step(ii))
    enddo
    call restore_state
  end subroutine substep_inner  !]

  !----------------------------------------------------------------------
  subroutine substep_outer_finish  ![
    ! After the ordinary step3d_t: the zone cells take the end value of the sub-steps. No exchange follows: the
    ! loop covers the halo cells too (zone is exchanged), tend holds in them the neighbour's end value (the
    ! corrector of every sub-step exchanged t(nnew), by itself without diff_on, by the exchange in substep_inner
    ! with it), and the cells outside the zone got their halos from step3d_t (without diff_on) or get them from
    ! t3dmix (with it).
    use scalars, only: nnew
    use tracers, only: t, itrc_step, n_step
    implicit none
    integer(kind=4) :: ii, itrc, k, i, j

    if (phase == PH_NONE) return
    do ii=1,n_step
      itrc = itrc_step(ii)
      do k=1,nz
        do j=-1,ny+2
          do i=-1,nx+2
            if (zone(i,j) > 0.5_8) t(i,j,k,nnew,itrc) = tend(i,j,k,ii)
          enddo
        enddo
      enddo
    enddo
    phase = PH_NONE
  end subroutine substep_outer_finish  !]

  !----------------------------------------------------------------------
  subroutine offline_sub_edge_flux( itrc, k, istr,iend,jstr,jend, FX,FE )  ![
    ! Called by step3d_t for tracer itrc at level k, with FX, FE final (the corrector's horizontal fluxes).
    ! Inner pass: leave them as step3d_t formed them and add dt (= dt/N) times them to the sum of each edge face.
    ! Outer pass: replace them by sum/dt, so the outside cells receive what the zone gave up. No zone: nothing.
    use scalars, only: dt
    implicit none
    integer(kind=4), intent(in)    :: itrc, k, istr,iend,jstr,jend
    real(kind=8),    intent(inout) :: FX(istr-2:iend+2,jstr-2:jend+2)
    real(kind=8),    intent(inout) :: FE(istr-2:iend+2,jstr-2:jend+2)
    integer(kind=4) :: f, i, j

    if (phase == PH_NONE) return
    do f=1,neu
      i = eu_i(f) ; j = eu_j(f)
      if (i < istr .or. i > iend+1 .or. j < jstr .or. j > jend) cycle
      if (phase == PH_INNER) then
        esum_u(k,itrc,f) = esum_u(k,itrc,f) + dt*FX(i,j)
      else
        FX(i,j) = esum_u(k,itrc,f)/dt
      endif
    enddo
    do f=1,nev
      i = ev_i(f) ; j = ev_j(f)
      if (i < istr .or. i > iend .or. j < jstr .or. j > jend+1) cycle
      if (phase == PH_INNER) then
        esum_v(k,itrc,f) = esum_v(k,itrc,f) + dt*FE(i,j)
      else
        FE(i,j) = esum_v(k,itrc,f)/dt
      endif
    enddo
  end subroutine offline_sub_edge_flux  !]

end module offline_substep_mod
