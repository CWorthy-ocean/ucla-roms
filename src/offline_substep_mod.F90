module offline_substep_mod

  ! Local sub-steps of the offline tracer step (OFFLINE_SETTINGS offline_substeps).
  !
  ! In a zone of fast columns the tracers advance N times with dt/N while the cells outside
  ! the zone hold; the faces between the zone and the outside carry the flux summed over the
  ! sub-steps, which the ordinary step then applies to the outside cells.
  !
  ! Physics in time. Unless offline_read_step_fields is on, the transports, the layer thickness and the
  ! vertical diffusivity move across the sub-steps, as a plain dt/N run sees them:
  !   FlxU, FlxV  the corrector's F_c plus an offset linear in time, (t - 1/2)*d, where t in 0..1 is the
  !               time in the step (sub-step m: predictor t = (m-1)/N, corrector t = (m-1/2)/N) and d
  !               is F(n+1) - F(n) (substep_set_flx_np1; F(n) is kept by substep_save_flx_n, F(n+1) is
  !               offline_flx on Hz(n+1), u(n+1) and the barotropic flux of n+1). The corrector offsets
  !               average to zero over the sub-steps, so the edge faces pass on the step's transport.
  !   Hz          linear from Hz(n) to Hz(n+1), plus, in the zone, the surface the changing barotropic
  !               transport adds: the column depth gains q t (1 - t), q = dt pm pn div(sum_k d) / 2,
  !               spread over the layers in proportion to their thickness (as the s-coordinate does).
  !               Each corrector stage's thickness change then equals its transport divergence, so a
  !               uniform tracer stays uniform; the term is zero at both ends of the step.
  !   Akt (AKs)   linear from AKs at n (kept by substep_save_ak_n) to AKs at n+1, taken at the end
  !               of the sub-step, as a plain dt/N run uses AKs at the end of each of its steps.
  !   We, Wi      recomputed at each stage of each sub-step (omega_box, on the box) from that stage's
  !               FlxU, FlxV and Hz, with the stage's dt/N.
  ! With offline_read_step_fields the saved per-step fields have no n+1 value, so the transports and
  ! AKs stay frozen at the step's (the corrector's FlxU, FlxV and AKs at n+1); W is still recomputed
  ! per stage on the current Hz. Hz alone moves.
  !
  ! The inner pass runs on each rank's box around the zone only: the ordinary predictor and
  ! corrector (pre_step3d_box, step3d_t_box) over the box, the state saved, set and restored
  ! over a region around it, and halo exchanges only between ranks whose shared edge the zone
  ! crosses. A rank without zone cells does no sub-step work (and no collective call).
  !
  ! Per step, from roms_step_offline (offline_step_mod):
  !   substep_save_hz_n, substep_save_ak_n, substep_save_flx_n   the step's n values, before they change
  !   (after the corrector's omega:)
  !   substep_zone         the zone, its edge faces, N and this rank's box and region, once
  !   substep_set_flx_np1  zone steps: the transport change over the step (the driver put F(n+1) in FlxU, FlxV)
  !   substep_inner        N sub-steps; the step's own state is saved before and restored after
  !   (the ordinary step3d_t, which calls offline_sub_edge_flux on the edge faces)
  !   substep_outer_finish the zone cells take the end value of the sub-steps
  ! offline_sub_edge_flux is called by step3d_t after its horizontal fluxes are final and
  ! before the offline budget. This module does not use pre_step3d_mod or step3d_t_mod (which
  ! use it): the two stages are passed to substep_inner as arguments.
  !
  ! The box and the region, per rank (substep_regions):
  !   B (the box)  the bounding box of the interior cells that are in the zone or next to a zone
  !                cell (4 neighbours, halo cells included). The box calls compute B only.
  !   R (region)   the bounding box of B and of the zone cells of the whole array (halo
  !                included), grown by 2 cells and cut to the array. Everything the inner pass
  !                writes is in R: the box calls' cells and their stencil, the holds, the copies,
  !                the exchanged zone cells. R is saved before the sub-steps and restored after.
  ! The edge tests (WESTERN_EDGE, ...) test the rank, not the box: in a box call on a rank at the
  ! domain edge, with a box that does not reach the edge, they act on the box's outer cells and
  ! faces (the u3 slope at the box face, the open-boundary upwind term, t3dbc's writes one cell
  ! out, the Hz_bak range). B's one-cell margin keeps those cells and faces out of the zone and
  ! off the edge faces: a zone cell on B's rim would make its outer neighbour part of B.
  !
  ! The zone: a column is fast above the Courant number offline_substep_courant (default 0.3;
  ! offline_settings_mod); the zone is the fast columns grown by 2 cells (8-neighbour, twice);
  ! N = ceil(cmax/0.8), at least 2 and at most offline_substep_nmax (offline_settings_mod).
  !
  ! The edge-face list and the box assume one tile per rank (NSUB_X = NSUB_E = 1, as the build
  ! sets them). Storage: full arrays hz_n, ak_n, flx_n_u, flx_n_v (from the first step on; the last
  ! three only when the physics varies), and over R only: the stepped tracers' three slots and their end
  ! values, hz_np1, the step's We, Wi, FlxU, FlxV and AKs (saved and restored), and the transport change
  ! du_sub, dv_sub with qbt, grown when R leaves their bounds or the number of stepped tracers changes.

#include "set_global_definitions.h"

  use param, only: nz, lm, mm, nt, mynode, ocean_grid_comm, np_xi, np_eta, iSW_corn, jSW_corn
  use dimensions, only: nx, ny, inode, jnode
  use open_boundary_mod, only: ew_periodic, ns_periodic, obc_west, obc_east, obc_south, obc_north
  use mpi_f08, only: MPI_Request
  implicit none
  private

  public :: substep_zone_start, substep_zone, substep_inner, substep_outer_finish, offline_sub_edge_flux, substep_save_hz_n
  public :: substep_save_ak_n, substep_save_flx_n, substep_set_flx_np1, substep_active
  public :: in_inner_pass

  real(kind=8),    parameter :: c_sub  = 0.8_8     ! the Courant number a sub-step aims at
  integer(kind=4), parameter :: ngrow  = 2         ! the zone is grown by this many cells
  ! the vector width (in reals) the box's columns are aligned to (substep_regions): 2 makes the box's zone
  ! cells bit-identical to a whole-tile call where the compiler vectorizes in pairs (gfortran on arm64, or
  ! on x86 without -march); with wider vectors (x86-64-v3, the x86 default) they differ by roundoff
  integer(kind=4), parameter :: simd_w = 2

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

  ! this rank's box B and region R (see the header); rank_zone: a zone cell in the array, rank_box: B not empty
  logical         :: rank_zone = .false., rank_box = .false.
  integer(kind=4) :: bi0, bi1, bj0, bj1, ri0, ri1, rj0, rj1

  ! the zone exchanges: per side (1 west, 2 east, 3 south, 4 north) whether this rank sends or receives,
  ! and the rectangles sent (from its interior strip, and with the halo columns for south and north) and
  ! received (into its halo strip): the strip cut to the span of its zone cells
  integer(kind=4), parameter :: XW = 1, XE = 2, XS = 3, XN = 4
  logical         :: xsend(4) = .false., xrecv(4) = .false.
  integer(kind=4) :: rs(4,4), rr(4,4)          ! (i0, i1, j0, j1) of the rectangle, per side
  type buffer_t
    real(kind=8), allocatable :: a(:)
  end type buffer_t
  type(buffer_t) :: sbuf(4), rbuf(4)
  ! the zone search's one global reduction per step, started by substep_zone_start and completed by
  ! substep_zone: a max over (the largest Courant number of the fast and forced columns, that of the
  ! fast columns left out, a zone flag); and this rank's count of fast columns left out
  type(MPI_Request)          :: zone_req
  real(kind=8), asynchronous :: zone_red(3)   ! the buffer of a non-blocking call (MPI-3)
  logical                    :: zone_started = .false.
  integer(kind=4)            :: nfast_loc = 0

  ! saved by the driver, full: thickness at n, AKs at n, the transports at n
  real(kind=8), allocatable :: hz_n(:,:,:), ak_n(:,:,:), flx_n_u(:,:,:), flx_n_v(:,:,:)
  ! over R: Hz(n+1); the step's own We, Wi, FlxU, FlxV (the corrector's) and AKs at n+1; the transport change
  ! over the step (du_sub, dv_sub) and, at zone cells, the depth term q of its barotropic part (qbt)
  real(kind=8), allocatable :: hz_np1(:,:,:), we_s(:,:,:), wi_s(:,:,:), fu_c(:,:,:), fv_c(:,:,:), ak_np1(:,:,:)
  real(kind=8), allocatable :: du_sub(:,:,:), dv_sub(:,:,:), qbt(:,:)
  logical :: flx_vary = .false.     ! this step's du_sub, dv_sub are set (substep_set_flx_np1 ran)
  ! over R: the three tracer slots of the stepped tracers at entry, and the zone's value at the end of the sub-steps
  real(kind=8), allocatable :: tsv(:,:,:,:,:), tend(:,:,:,:)
  ! the bounds the R-sized arrays are allocated with: they only grow (to the union of the regions so far); set when
  ! the arrays are first allocated, and read only while they are
  integer(kind=4) :: ai0, ai1, aj0, aj1

  ! run-scoped scalars of the step, swapped for the inner pass
  real(kind=8)    :: dt_s
  integer(kind=4) :: fws_s, nrhs_s, nnew_s

  abstract interface
    subroutine flx_i(fu, fv)       ! fills fu, fv with the transports at n+1 (and exchanges them)
      import :: nz, lm, mm
      real(kind=8) :: fu(GLOBAL_2D_ARRAY,nz), fv(GLOBAL_2D_ARRAY,nz)
    end subroutine flx_i
    subroutine pre_stage_i(istr, iend, jstr, jend)
      integer(kind=4), intent(in) :: istr, iend, jstr, jend
    end subroutine pre_stage_i
    subroutine cor_stage_i(istr, iend, jstr, jend, tstep)
      integer(kind=4), intent(in) :: istr, iend, jstr, jend
      integer(kind=4), intent(in) :: tstep
    end subroutine cor_stage_i
  end interface

  character(len=19) :: module_name = "offline_substep_mod"

contains

  !----------------------------------------------------------------------
  logical function in_inner_pass()  ![
    ! The sub-steps are running: the budget accumulation of the ordinary step is off (offline_diag_mod), and
    ! pre_step3d and step3d_t leave the halo exchange to substep_inner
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
  subroutine substep_save_ak_n  ![
    ! Keep AKs at n (Akt(:,:,:,iTandS) as it is before the driver reads AKs at n+1 into it), which the
    ! sub-steps interpolate from. Not needed with offline_read_step_fields (the physics stays frozen).
    use mixing, only: akt
    use tracers, only: iTandS
    use offline_settings_mod, only: offline_read_step_fields
    implicit none

    if (offline_read_step_fields) return
    if (.not. allocated(ak_n)) allocate( ak_n(GLOBAL_2D_ARRAY,0:nz) )
    ak_n(:,:,:) = akt(:,:,:,iTandS)
  end subroutine substep_save_ak_n  !]

  !----------------------------------------------------------------------
  subroutine substep_save_flx_n  ![
    ! Keep the transports at n (the predictor's FlxU, FlxV), which the sub-steps interpolate from.
    use ocean_vars, only: flxu, flxv
    use offline_settings_mod, only: offline_read_step_fields
    implicit none

    if (offline_read_step_fields) return
    if (.not. allocated(flx_n_u)) allocate( flx_n_u(GLOBAL_2D_ARRAY,nz), flx_n_v(GLOBAL_2D_ARRAY,nz) )
    flx_n_u(:,:,:) = flxu(:,:,:) ; flx_n_v(:,:,:) = flxv(:,:,:)
  end subroutine substep_save_flx_n  !]

  !----------------------------------------------------------------------
  logical function substep_active()  ![
    ! This step has a zone (after substep_zone).
    substep_active = (phase /= PH_NONE)
  end function substep_active  !]

  !----------------------------------------------------------------------
  subroutine substep_set_flx_np1( flx_np1 )  ![
    ! On a zone step (not with offline_read_step_fields): store over R the change of the transports over
    ! the step, d = F(n+1) - F(n) per face and level, and at each zone cell q = dt pm pn div(sum_k d) / 2,
    ! the depth the changing barotropic transport adds at mid-step (see the header). flx_np1 (the driver's)
    ! puts F(n+1), on Hz(n+1), into the full arrays that held F(n), once R's part of F(n) is kept. River
    ! faces have d of no meaning (F(n+1) lacks the river data) but border no zone cell (mark_river_cells
    ! keeps their cells out of the zone).
    use scalars, only: dt
    use grid, only: pm, pn
    implicit none
    procedure(flx_i) :: flx_np1
    integer(kind=4) :: i, j

    flx_vary = .true.
    if (phase == PH_NONE) return
    if (rank_zone) then
      call size_region_arrays
      du_sub(ri0:ri1,rj0:rj1,:) = 0._8 ; dv_sub(ri0:ri1,rj0:rj1,:) = 0._8 ; qbt(ri0:ri1,rj0:rj1) = 0._8
      du_sub(ri0+1:ri1,rj0:rj1,:) = flx_n_u(ri0+1:ri1,rj0:rj1,:)
      dv_sub(ri0:ri1,rj0+1:rj1,:) = flx_n_v(ri0:ri1,rj0+1:rj1,:)
    endif
    call flx_np1( flx_n_u, flx_n_v )      ! on every rank: it ends with a halo exchange
    if (.not. rank_zone) return
    du_sub(ri0+1:ri1,rj0:rj1,:) = flx_n_u(ri0+1:ri1,rj0:rj1,:) - du_sub(ri0+1:ri1,rj0:rj1,:)
    dv_sub(ri0:ri1,rj0+1:rj1,:) = flx_n_v(ri0:ri1,rj0+1:rj1,:) - dv_sub(ri0:ri1,rj0+1:rj1,:)
    do j=rj0+1,rj1-1
      do i=ri0+1,ri1-1
        if (zone(i,j) > 0.5_8) qbt(i,j) = 0.5_8*dt*pm(i,j)*pn(i,j)*( sum(du_sub(i+1,j,:)) - sum(du_sub(i,j,:))&
        &                                                          + sum(dv_sub(i,j+1,:)) - sum(dv_sub(i,j,:)) )
      enddo
    enddo
  end subroutine substep_set_flx_np1  !]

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
  subroutine substep_zone_start  ![
    ! The first part of the zone search, which the driver calls as soon as the corrector's FlxU, FlxV and
    ! Hz(n+1) are final (before omega): the Courant scan (the fast and forced columns, zraw) and the start of
    ! the step's one global reduction, completed by substep_zone, so that waiting for the other ranks
    ! overlaps omega and the diagnostics. The reduction needs only the scan: a zone exists where a fast
    ! or forced column does, and the zone's largest Courant number is that of its fast columns (the cells
    ! the growth adds are not fast); with a forced box, whose cells may be slow, the grown cells' bound,
    ! offline_substep_courant, enters it too (N is unchanged unless that is above 2*c_sub).
    use mpi_f08, only: MPI_Iallreduce, MPI_IN_PLACE, MPI_MAX, MPI_DOUBLE_PRECISION
    use grid, only: pm, pn, rmask
    use ocean_vars, only: hz, flxu, flxv
    use scalars, only: dt
    use offline_settings_mod, only: offline_substep_box, offline_substep_courant
    implicit none
    integer(kind=4) :: i, j, k, nfast, ierr
    real(kind=8)    :: c, cc, cfast, cfz
    logical         :: in_box

    if (.not. allocated(zone)) then
      allocate( zone(GLOBAL_2D_ARRAY), zraw(GLOBAL_2D_ARRAY), ccol(GLOBAL_2D_ARRAY), rexcl(GLOBAL_2D_ARRAY) )
      call mark_river_cells
    endif
    zone = 0._8 ; zraw = 0._8 ; ccol = 0._8
    nfast = 0 ; cfast = 0._8 ; cfz = 0._8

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
        if (c > offline_substep_courant .and. (near_open(i,j) .or. rexcl(i,j) > 0.5_8)) then   ! fast, but never in the zone
          nfast = nfast + 1 ; cfast = max(cfast, c)
        endif
        if ((c > offline_substep_courant .or. in_box) .and. .not. near_open(i,j) .and. rexcl(i,j) < 0.5_8) then
          zraw(i,j) = 1._8 ; cfz = max(cfz, c)
          if (in_box) cfz = max(cfz, offline_substep_courant)
        endif
      enddo
    enddo
    nfast_loc = nfast
    zone_red = (/ cfz, cfast, merge(1._8, 0._8, any(zraw(1:nx,1:ny) > 0.5_8)) /)
    call MPI_Iallreduce(MPI_IN_PLACE, zone_red, 3, MPI_DOUBLE_PRECISION, MPI_MAX, ocean_grid_comm, zone_req, ierr)
    zone_started = .true.
  end subroutine substep_zone_start  !]

  !----------------------------------------------------------------------
  subroutine substep_zone  ![
    ! The zone of fast columns, its edge faces and N, from the transports and thickness of the
    ! corrector (Hz = Hz(n+1), FlxU, FlxV as offline_flx left them). Sets phase = PH_NONE when
    ! no rank has a zone column, which leaves the ordinary step untouched.
    use mpi_f08, only: mpi_allreduce, mpi_wait, mpi_in_place, mpi_sum, mpi_max, mpi_integer, mpi_double_precision,&
    &                  mpi_status_ignore
    use error_handling_mod, only: error_log
    use grid, only: rmask
    use roms_mpi, only: exchange_xxx
    use scalars, only: iic, ntstart, ntimes, ninfo
    use offline_settings_mod, only: offline_substep_n, offline_substep_nmax
    implicit none
    integer(kind=4) :: i, j, ii, jj, ierr, nzone
    real(kind=8)    :: cmax
    logical         :: grown
    integer(kind=4) :: nfast, counts(2), ng
    logical         :: log_step, any_zone, need_counts
    real(kind=8)    :: cfast, cnext
    character(len=16) :: ctext, ntext

    if (.not. zone_started) call substep_zone_start   ! a caller that did not start it early
    zone_started = .false.
    phase = PH_NONE ; nsub = 0
    nfast = nfast_loc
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

    ! this rank's zone columns and their largest Courant number; then the reduction substep_zone_start
    ! began (whether any rank has a zone, the largest Courant number for N, that of the columns left out);
    ! the column counts and the zone's exact largest Courant number only where they are printed
    nzone = 0 ; cmax = 0._8
    do j=1,ny
      do i=1,nx
        if (zone(i,j) > 0.5_8) then
          nzone = nzone + 1
          cmax = max(cmax, ccol(i,j))
        endif
      enddo
    enddo
    call mpi_wait(zone_req, mpi_status_ignore, ierr)
    cnext = zone_red(1) ; cfast = zone_red(2) ; any_zone = zone_red(3) > 0.5_8
    ng = iic - ntstart + 1
    log_step = mod(ng,max(ninfo,1)) == 0 .or. ng == ntimes
    ! cfast > 0 on some rank is the same as nfast > 0 in total (a fast column left out has c > offline_substep_courant)
    need_counts = log_step .or. (cfast > 0._8 .and. .not. fast_logged)
    if (need_counts) then       ! every rank has the same log_step, cfast and fast_logged
      counts = (/ nzone, nfast /)
      call mpi_allreduce(mpi_in_place, counts, 2, mpi_integer, mpi_sum, ocean_grid_comm, ierr)
      nzone = counts(1) ; nfast = counts(2)
      call mpi_allreduce(mpi_in_place, cmax, 1, mpi_double_precision, mpi_max, ocean_grid_comm, ierr)
    endif
    ! the fast columns left out: on the zone line's cadence, and the first time it happens
    if (cfast > 0._8 .and. mynode == 0 .and. (log_step .or. .not. fast_logged)) &
    &  write(*,'(1x,A,I0,1x,I0,A,F0.3)') 'OFFLINE substeps: step ', iic, nfast,&
    &  ' fast columns left out (open-boundary band or river), max Courant ', cfast
    if (cfast > 0._8) fast_logged = .true.

    flx_vary = .false.
    if (any_zone) then
      if (offline_substep_n > 0) then
        nsub = offline_substep_n
      elseif (cnext/c_sub <= real(offline_substep_nmax,8)) then
        nsub = max(2, ceiling(cnext/c_sub))
      else   ! also a NaN or huge Courant number, whose ceiling would overflow the integer
        nsub = offline_substep_nmax + 1    ! not read: abort_check below stops the run
        write(ctext,'(ES10.3)') cnext ; write(ntext,'(I0)') offline_substep_nmax
        call error_log%raise_global(context=trim(module_name)//"/substep_zone",&
        &info="offline_substeps: the fastest column (outflow Courant number "//trim(adjustl(ctext))//&
        &") needs more than "//trim(ntext)//" sub-steps: lower dt")
        call error_log%abort_check()   ! every rank is here: cnext is the reduced value
      endif
    endif

    if (mynode == 0) then
      if (log_step) &
      &  write(*,'(1x,A,I0,A,I0,A,I0,A,F0.3)') 'OFFLINE substeps: step ', iic, ' N ', nsub, ' zone columns ', nzone,&
      &  ' zone max Courant ', cmax
    endif

    if (.not. any_zone) return
    phase = PH_OUTER     ! set to PH_INNER by substep_inner; the edge sums exist from here
    call build_edge_faces
    if (allocated(esum_u)) deallocate(esum_u)
    if (allocated(esum_v)) deallocate(esum_v)
    allocate( esum_u(nz,nt,max(neu,1)), esum_v(nz,nt,max(nev,1)) )
    esum_u = 0._8 ; esum_v = 0._8
    call substep_regions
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
  subroutine substep_regions  ![
    ! This rank's box B, region R and zone exchanges (see the header), from the exchanged zone (corners included).
    ! A side's sender and receiver decide from the same cells (the receiver's halo holds the sender's interior
    ! strip), so each side agrees on whether a message goes and on its rectangle.
    use roms_mpi, only: p_W, p_E, p_S, p_N
    implicit none
    integer(kind=4) :: i, j, zi0, zi1, zj0, zj1

    rank_zone = .false. ; rank_box = .false.
    zi0 = huge(1) ; zi1 = -huge(1) ; zj0 = huge(1) ; zj1 = -huge(1)
    do j=-1,ny+2
      do i=-1,nx+2
        if (zone(i,j) > 0.5_8) then
          rank_zone = .true.
          zi0 = min(zi0,i) ; zi1 = max(zi1,i) ; zj0 = min(zj0,j) ; zj1 = max(zj1,j)
        endif
      enddo
    enddo
    xsend = .false. ; xrecv = .false.
    if (.not. rank_zone) return

    bi0 = huge(1) ; bi1 = -huge(1) ; bj0 = huge(1) ; bj1 = -huge(1)
    do j=1,ny
      do i=1,nx
        if (zone(i,j) > 0.5_8 .or. zone(i-1,j) > 0.5_8 .or. zone(i+1,j) > 0.5_8 .or.&
        &   zone(i,j-1) > 0.5_8 .or. zone(i,j+1) > 0.5_8) then
          rank_box = .true.
          bi0 = min(bi0,i) ; bi1 = max(bi1,i) ; bj0 = min(bj0,j) ; bj1 = max(bj1,j)
        endif
      enddo
    enddo
    ! The compiler vectorizes the i loops from their first index, with a scalar remainder at the end, and a
    ! vector and a scalar a*b+c may round differently. Widened to the tile's alignment and with simd_w - 1
    ! cells to spare at each end, the box computes each zone cell as a whole-tile call does (in the same lane
    ! or in the same remainder at the tile's own end).
    if (rank_box) then
      bi0 = max(1, bi0-(simd_w-2)) ; bi0 = bi0 - mod(bi0-1, simd_w)
      bi1 = min(nx, bi1+(simd_w-2)) ; bi1 = bi1 + mod(nx-bi1, simd_w)
    endif
    ri0 = zi0 ; ri1 = zi1 ; rj0 = zj0 ; rj1 = zj1
    if (rank_box) then
      ri0 = min(ri0,bi0) ; ri1 = max(ri1,bi1) ; rj0 = min(rj0,bj0) ; rj1 = max(rj1,bj1)
    endif
    ri0 = max(ri0-2,-1) ; ri1 = min(ri1+2,nx+2) ; rj0 = max(rj0-2,-1) ; rj1 = min(rj1+2,ny+2)

    ! first stage, west and east: rows 1..ny; second stage, south and north: columns -1..nx+2 (the halo
    ! columns the first stage filled), which fills the corners
    if (p_W >= 0) then
      call strip(.true.,  1,    2,    1,    ny,   rs(:,XW), xsend(XW))
      call strip(.true., -1,    0,    1,    ny,   rr(:,XW), xrecv(XW))
    endif
    if (p_E >= 0) then
      call strip(.true.,  nx-1, nx,   1,    ny,   rs(:,XE), xsend(XE))
      call strip(.true.,  nx+1, nx+2, 1,    ny,   rr(:,XE), xrecv(XE))
    endif
    if (p_S >= 0) then
      call strip(.false., -1,   nx+2, 1,    2,    rs(:,XS), xsend(XS))
      call strip(.false., -1,   nx+2, -1,   0,    rr(:,XS), xrecv(XS))
    endif
    if (p_N >= 0) then
      call strip(.false., -1,   nx+2, ny-1, ny,   rs(:,XN), xsend(XN))
      call strip(.false., -1,   nx+2, ny+1, ny+2, rr(:,XN), xrecv(XN))
    endif
  contains
    subroutine strip(along_j, i0, i1, j0, j1, rect, found)
      ! the zone cells of (i0:i1, j0:j1): found, and the rectangle cut to their span along j (along_j) or i
      integer(kind=4), intent(in)  :: i0, i1, j0, j1
      logical,         intent(in)  :: along_j
      integer(kind=4), intent(out) :: rect(4)
      logical,         intent(out) :: found
      integer(kind=4) :: ii, jj, lo, hi

      lo = huge(1) ; hi = -huge(1)
      do jj=j0,j1
        do ii=i0,i1
          if (zone(ii,jj) > 0.5_8) then
            if (along_j) then
              lo = min(lo,jj) ; hi = max(hi,jj)
            else
              lo = min(lo,ii) ; hi = max(hi,ii)
            endif
          endif
        enddo
      enddo
      found = (lo <= hi)
      if (along_j) then
        rect = (/ i0, i1, lo, hi /)
      else
        rect = (/ lo, hi, j0, j1 /)
      endif
    end subroutine strip
  end subroutine substep_regions  !]

  !----------------------------------------------------------------------
  subroutine zone_exchange(slot)  ![
    ! The halo values of the zone cells, tracer slot `slot` of the stepped tracers, from the ranks that compute
    ! them: west and east first, then south and north (corners). Only the zone cells of a received rectangle
    ! are written. Point-to-point between the ranks whose shared edge the zone crosses; a rank without a
    ! message waits for nothing here.
    use mpi_f08, only: MPI_Request, MPI_Irecv, MPI_Isend, MPI_Waitall, MPI_STATUSES_IGNORE, MPI_DOUBLE_PRECISION
    use roms_mpi, only: p_W, p_E, p_S, p_N
    use tracers, only: t, itrc_step, n_step
    implicit none
    integer(kind=4), intent(in) :: slot
    integer(kind=4), parameter  :: tag0 = 9300
    ! the tag of a message is its direction of travel: to the west 1, east 2, south 3, north 4
    integer(kind=4), parameter  :: tag_send(4) = (/ 1, 2, 3, 4 /), tag_recv(4) = (/ 2, 1, 4, 3 /)
    type(MPI_Request) :: req(4)
    integer(kind=4) :: stage, side, s0, nreq, nbr(4), ierr, n, ii, itrc, k, i, j

    nbr = (/ p_W, p_E, p_S, p_N /)
    do stage=1,2
      s0 = 2*stage - 2          ! sides s0+1, s0+2
      nreq = 0
      do side=s0+1,s0+2
        if (.not. xrecv(side)) cycle
        n = (rr(2,side)-rr(1,side)+1)*(rr(4,side)-rr(3,side)+1)*nz*n_step
        call size_buffer(rbuf(side), n)
        nreq = nreq + 1
        call MPI_Irecv(rbuf(side)%a, n, MPI_DOUBLE_PRECISION, nbr(side), tag0+tag_recv(side), ocean_grid_comm,&
        &              req(nreq), ierr)
      enddo
      do side=s0+1,s0+2
        if (.not. xsend(side)) cycle
        n = (rs(2,side)-rs(1,side)+1)*(rs(4,side)-rs(3,side)+1)*nz*n_step
        call size_buffer(sbuf(side), n)
        n = 0
        do ii=1,n_step
          itrc = itrc_step(ii)
          do k=1,nz
            do j=rs(3,side),rs(4,side)
              do i=rs(1,side),rs(2,side)
                n = n + 1
                sbuf(side)%a(n) = t(i,j,k,slot,itrc)
              enddo
            enddo
          enddo
        enddo
        nreq = nreq + 1
        call MPI_Isend(sbuf(side)%a, n, MPI_DOUBLE_PRECISION, nbr(side), tag0+tag_send(side), ocean_grid_comm,&
        &              req(nreq), ierr)
      enddo
      if (nreq > 0) call MPI_Waitall(nreq, req(1:nreq), MPI_STATUSES_IGNORE, ierr)
      do side=s0+1,s0+2
        if (.not. xrecv(side)) cycle
        n = 0
        do ii=1,n_step
          itrc = itrc_step(ii)
          do k=1,nz
            do j=rr(3,side),rr(4,side)
              do i=rr(1,side),rr(2,side)
                n = n + 1
                if (zone(i,j) > 0.5_8) t(i,j,k,slot,itrc) = rbuf(side)%a(n)
              enddo
            enddo
          enddo
        enddo
      enddo
    enddo
  contains
    subroutine size_buffer(b, n)
      type(buffer_t), intent(inout) :: b
      integer(kind=4), intent(in)   :: n
      if (allocated(b%a)) then
        if (size(b%a) < n) deallocate(b%a)
      endif
      if (.not. allocated(b%a)) allocate( b%a(max(n,1)) )
    end subroutine size_buffer
  end subroutine zone_exchange  !]

  !----------------------------------------------------------------------
  subroutine size_region_arrays  ![
    ! The R-sized arrays, allocated over R and n_step, which grows when update_skipped_tracers starts a tracer.
    ! They are kept when R moves inside them, and grow to the union of the old bounds and R when it does not,
    ! so a zone that drifts does not reallocate them every step. Only R's part of them is used. Call it
    ! before the first use in a step, and not between two uses: growing loses the contents.
    use tracers, only: n_step
    implicit none

    if (allocated(tsv)) then
      if (ri0 < ai0 .or. ri1 > ai1 .or. rj0 < aj0 .or. rj1 > aj1 .or. size(tsv,5) /= n_step) then
        ai0 = min(ai0,ri0) ; ai1 = max(ai1,ri1) ; aj0 = min(aj0,rj0) ; aj1 = max(aj1,rj1)
        deallocate( tsv, tend, hz_np1, we_s, wi_s, fu_c, fv_c, ak_np1, du_sub, dv_sub, qbt )
      endif
    else
      ai0 = ri0 ; ai1 = ri1 ; aj0 = rj0 ; aj1 = rj1
    endif
    if (.not. allocated(tsv)) then
      allocate( tsv(ai0:ai1,aj0:aj1,nz,3,n_step), tend(ai0:ai1,aj0:aj1,nz,n_step), hz_np1(ai0:ai1,aj0:aj1,nz) )
      allocate( we_s(ai0:ai1,aj0:aj1,0:nz), wi_s(ai0:ai1,aj0:aj1,0:nz), ak_np1(ai0:ai1,aj0:aj1,0:nz) )
      allocate( fu_c(ai0:ai1,aj0:aj1,nz), fv_c(ai0:ai1,aj0:aj1,nz) )
      allocate( du_sub(ai0:ai1,aj0:aj1,nz), dv_sub(ai0:ai1,aj0:aj1,nz), qbt(ai0:ai1,aj0:aj1) )
      du_sub = 0._8 ; dv_sub = 0._8 ; qbt = 0._8
    endif
  end subroutine size_region_arrays  !]

  !----------------------------------------------------------------------
  subroutine save_state  ![
    ! The run-scoped state the inner pass swaps: dt, forw_start, nrhs, nnew (every rank), and over R Hz, the
    ! tracer slots, We, Wi, FlxU, FlxV and AKs (the sub-steps change them). restore_state puts it back.
    use ocean_vars, only: hz, we, wi, flxu, flxv
    use mixing, only: akt
    use scalars, only: dt, forw_start, nrhs, nnew
    use tracers, only: t, itrc_step, n_step, iTandS
    implicit none
    integer(kind=4) :: ii

    dt_s = dt ; fws_s = forw_start ; nrhs_s = nrhs ; nnew_s = nnew
    if (.not. rank_zone) return

    call size_region_arrays
    hz_np1(ri0:ri1,rj0:rj1,:) = hz(ri0:ri1,rj0:rj1,:)
    we_s(ri0:ri1,rj0:rj1,:) = we(ri0:ri1,rj0:rj1,:) ; wi_s(ri0:ri1,rj0:rj1,:) = wi(ri0:ri1,rj0:rj1,:)
    fu_c(ri0:ri1,rj0:rj1,:) = flxu(ri0:ri1,rj0:rj1,:) ; fv_c(ri0:ri1,rj0:rj1,:) = flxv(ri0:ri1,rj0:rj1,:)
    ak_np1(ri0:ri1,rj0:rj1,:) = akt(ri0:ri1,rj0:rj1,:,iTandS)
    do ii=1,n_step
      tsv(ri0:ri1,rj0:rj1,:,:,ii) = t(ri0:ri1,rj0:rj1,:,:,itrc_step(ii))
    enddo
  end subroutine save_state  !]

  !----------------------------------------------------------------------
  subroutine restore_state  ![
    ! Put back the state of save_state, and set the zone cells of slot 3 (the predictor's value at n+1/2 that
    ! the ordinary corrector reads) to the mean of T(n) and the end value of the sub-steps. Outside R the inner
    ! pass wrote nothing.
    use ocean_vars, only: hz, we, wi, flxu, flxv
    use mixing, only: akt
    use scalars, only: dt, forw_start, nrhs, nnew, nstp
    use tracers, only: t, itrc_step, n_step, iTandS
    implicit none
    integer(kind=4) :: ii, itrc, k, i, j

    dt = dt_s ; forw_start = fws_s ; nrhs = nrhs_s ; nnew = nnew_s
    if (.not. rank_zone) return
    hz(ri0:ri1,rj0:rj1,:) = hz_np1(ri0:ri1,rj0:rj1,:)
    we(ri0:ri1,rj0:rj1,:) = we_s(ri0:ri1,rj0:rj1,:) ; wi(ri0:ri1,rj0:rj1,:) = wi_s(ri0:ri1,rj0:rj1,:)
    flxu(ri0:ri1,rj0:rj1,:) = fu_c(ri0:ri1,rj0:rj1,:) ; flxv(ri0:ri1,rj0:rj1,:) = fv_c(ri0:ri1,rj0:rj1,:)
    akt(ri0:ri1,rj0:rj1,:,iTandS) = ak_np1(ri0:ri1,rj0:rj1,:)
    do ii=1,n_step
      itrc = itrc_step(ii)
      t(ri0:ri1,rj0:rj1,:,:,itrc) = tsv(ri0:ri1,rj0:rj1,:,:,ii)
      do k=1,nz
        do j=rj0,rj1
          do i=ri0,ri1
            if (zone(i,j) > 0.5_8) t(i,j,k,3,itrc) = 0.5_8*( tsv(i,j,k,nstp,ii) + tend(i,j,k,ii) )
          enddo
        enddo
      enddo
    enddo
  end subroutine restore_state  !]

  !----------------------------------------------------------------------
  subroutine substep_inner(pre_stage, cor_stage)  ![
    ! N sub-steps of the zone with dt/N: each is a predictor in first-step form on Hz at the start of the
    ! sub-step, then a corrector on Hz at its end with nrhs = 3, nnew = 3 - nstp, both over this rank's box,
    ! each with its own W (omega_box) and, unless the physics is frozen, its own transports and AKs (see the
    ! header). Outside the zone, slot nstp keeps T(n), the predictor's input, and slot 3 holds the step's own
    ! n+1/2 value, which the corrector's edge faces read. The zone's new values become slot nstp for the next
    ! sub-step. The edge faces sum their flux in offline_sub_edge_flux. A no-op when the step has no zone, and
    ! on a rank without zone cells.
    use ocean_vars, only: hz, flxu, flxv
    use mixing, only: akt
    use omega_mod, only: omega_box
    use scalars, only: dt, iic, forw_start, nrhs, nnew, nstp
    use tracers, only: t, itrc_step, n_step, iTandS
    use offline_settings_mod, only: offline_read_step_fields
    implicit none
    procedure(pre_stage_i) :: pre_stage
    procedure(cor_stage_i) :: cor_stage
    integer(kind=4) :: m, ii, itrc, k, i, j
    real(kind=8)    :: f0, fh, f1
    logical         :: ak_vary

    if (phase == PH_NONE) return
    call save_state

    dt = dt_s/nsub ; forw_start = iic
    ak_vary = .false.
    if (.not. offline_read_step_fields) ak_vary = allocated(ak_n)

    phase = PH_INNER
    if (rank_zone) then
      do m=1,nsub
        f0 = real(m-1,8)/real(nsub,8)
        fh = (real(m,8)-0.5_8)/real(nsub,8)
        f1 = real(m,8)/real(nsub,8)

        ! predictor: Hz_m, the transports at f0, AKs at f1, W of this stage; the cells outside the zone hold
        ! the step's own n+1/2 value (the outer corrector reads that at the edge faces)
        call set_hz(f0)
        call set_physics(f0, f1)
        nrhs = nstp ; nnew = 3
        if (rank_box) then
          call omega_box(bi0, bi1, bj0, bj1)
          call pre_stage(bi0, bi1, bj0, bj1)
        endif
        do ii=1,n_step
          itrc = itrc_step(ii)
          do k=1,nz
            do j=rj0,rj1
              do i=ri0,ri1
                if (zone(i,j) < 0.5_8) t(i,j,k,3,itrc) = tsv(i,j,k,3,ii)
              enddo
            enddo
          enddo
        enddo
        call zone_exchange(3)

        ! corrector: Hz_{m+1}, the transports at the middle of the sub-step, AKs at f1, W of this stage
        call set_hz(f1)
        call set_physics(fh, f1)
        nrhs = 3 ; nnew = 3-nstp
        if (rank_box) then
          call omega_box(bi0, bi1, bj0, bj1)
          call cor_stage(bi0, bi1, bj0, bj1, iic)
        endif
        call zone_exchange(nnew)

        ! the zone's new values become slot nstp; the cells outside keep T(n) there
        do ii=1,n_step
          itrc = itrc_step(ii)
          do k=1,nz
            do j=rj0,rj1
              do i=ri0,ri1
                if (zone(i,j) > 0.5_8) t(i,j,k,nstp,itrc) = t(i,j,k,nnew,itrc)
              enddo
            enddo
          enddo
        enddo
      enddo
      do ii=1,n_step
        tend(ri0:ri1,rj0:rj1,:,ii) = t(ri0:ri1,rj0:rj1,:,nstp,itrc_step(ii))
      enddo
    endif
    phase = PH_OUTER
    call restore_state
  contains
    subroutine set_hz(f)
      ! Hz over R at time fraction f of the step: linear from Hz(n) to Hz(n+1), and in the zone, when the
      ! transports vary, the column scaled to gain q f (1 - f) (exactly Hz(n), Hz(n+1) at f = 0, 1)
      real(kind=8), intent(in) :: f
      integer(kind=4) :: i, j
      real(kind=8)    :: g
      hz(ri0:ri1,rj0:rj1,:) = hz_n(ri0:ri1,rj0:rj1,:) + f*( hz_np1(ri0:ri1,rj0:rj1,:) - hz_n(ri0:ri1,rj0:rj1,:) )
      if (.not. flx_vary) return
      g = f*(1._8-f)
      do j=rj0,rj1
        do i=ri0,ri1
          if (qbt(i,j) /= 0._8) hz(i,j,:) = hz(i,j,:)*( 1._8 + qbt(i,j)*g/sum(hz(i,j,:)) )
        enddo
      enddo
    end subroutine set_hz

    subroutine set_physics(ft, fa)
      ! FlxU, FlxV over R at time fraction ft of the step (the corrector's plus (ft - 1/2) times the change),
      ! AKs over R at fraction fa. Frozen physics leaves them at the step's values.
      real(kind=8), intent(in) :: ft, fa
      if (flx_vary) then
        flxu(ri0:ri1,rj0:rj1,:) = fu_c(ri0:ri1,rj0:rj1,:) + (ft-0.5_8)*du_sub(ri0:ri1,rj0:rj1,:)
        flxv(ri0:ri1,rj0:rj1,:) = fv_c(ri0:ri1,rj0:rj1,:) + (ft-0.5_8)*dv_sub(ri0:ri1,rj0:rj1,:)
      endif
      if (ak_vary) then
        akt(ri0:ri1,rj0:rj1,:,iTandS) = ak_n(ri0:ri1,rj0:rj1,:) + fa*( ak_np1(ri0:ri1,rj0:rj1,:) - ak_n(ri0:ri1,rj0:rj1,:) )
      endif
    end subroutine set_physics
  end subroutine substep_inner  !]

  !----------------------------------------------------------------------
  subroutine substep_outer_finish  ![
    ! After the ordinary step3d_t: the zone cells take the end value of the sub-steps. No exchange follows: the
    ! loop covers the halo zone cells too, tend holds in them the neighbour's end value (every sub-step's
    ! corrector was followed by the zone exchange), and the cells outside the zone got their halos from
    ! step3d_t (without diff_on) or get them from t3dmix (with it).
    use scalars, only: nnew
    use tracers, only: t, itrc_step, n_step
    implicit none
    integer(kind=4) :: ii, itrc, k, i, j

    if (phase == PH_NONE) return
    if (rank_zone) then
      do ii=1,n_step
        itrc = itrc_step(ii)
        do k=1,nz
          do j=rj0,rj1
            do i=ri0,ri1
              if (zone(i,j) > 0.5_8) t(i,j,k,nnew,itrc) = tend(i,j,k,ii)
            enddo
          enddo
        enddo
      enddo
    endif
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
