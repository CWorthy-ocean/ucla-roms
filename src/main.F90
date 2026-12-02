program main              ! Open MP version of ROMS driver
#include "set_global_definitions.h"
  use add_git_hash_mod, only: git_hash, print_jobid
  use param, only: mynode, ocean_grid_comm, nsize, read_nml_param, mpi_masking
  use settings_record_mod, only: settings_record
  use nhmg, only: nhmg_clean
  use nhmg_settings_mod, only: nhmg_on
  use tracers, only: init_tracers
  use mpi_f08, only: mpi_wtime, mpi_comm_world
  use timers, only: tstart, tend, print_region_timers
  use roms_mpi, only: mpi_setup
  use init_scalars_mod, only: init_scalars
  use namelist_read_mod, only: read_namelists
#ifdef MARBL
  use marbl_driver, only: marbldrv_print_load
  use bgc_subcycle_mod, only: bgc_subcycle_diag
#endif
  use mpi_masking_mod, only: find_optimal_tiling
! Coarse-resolution forcing flags: only the flag of surf_frc_type matters.
  use bulk_frc, only: interp_bulk_frc
  use flux_frc, only: interp_flux_frc
  use surf_flux, only: bulk_frc_on, flux_frc_on
  use param, only: use_marbl
#ifdef MARBL
  use bgc_shared_vars, only: interp_bgc_frc
#endif
#ifdef PARALLEL_IO
  use pio_roms, only: pio_initialize, pio_myRank, pio_ntasks
#endif

  implicit none                                        ! with single parallel region using
  integer(kind=4) :: ierr                                      ! explicit barrier synchronization.
  logical :: coarse_frc
# ifdef MPI
!$ $$      real*8 tstart, tend
!$ integer level,req_lev

!**   call system('uname -nmr')

!$ req_lev=MPI_THREAD_MULTIPLE
!$ call MPI_Init_thread(req_lev, level, ierr)
!$ !!   write(*,*) 'MPI thread support levels =', req_lev,level
!$ ierr=0
  call MPI_Init(ierr)

  ocean_grid_comm=MPI_COMM_WORLD
  call MPI_Comm_size(ocean_grid_comm, nsize,  ierr)
  call MPI_Comm_rank(ocean_grid_comm, mynode, ierr)
#endif
  call read_namelists

  call print_jobid
  ! One rank prints the switch list: when every rank did, their copies could
  ! land in the middle of rank 0's start-up report
  call record_settings
  mpi_master_only write(*,'(/1x,2A)') 'Settings: ', settings_record

#ifdef MPI
!     Git hash
  mpi_master_only write(*,'(/1x,2A)') "Git hash: ", git_hash
  if (mpi_masking) then
    coarse_frc = (bulk_frc_on .and. interp_bulk_frc) .or. (flux_frc_on .and. interp_flux_frc)
#ifdef MARBL
    coarse_frc = coarse_frc .or. (use_marbl .and. interp_bgc_frc)
#endif
    call find_optimal_tiling(coarse_frc)
  endif
  call mpi_setup

#ifdef PARALLEL_IO
  pio_myRank = mynode
  pio_ntasks = nsize

  call pio_initialize
#endif

  tstart=MPI_Wtime()

# endif
  call init_scalars         ! Initialize global scalars,
  call init_tracers
!     $        call omp_set_dynamic(.false.)
!$ OMP PARALLEL                           ! fast-time averaging weights
  call roms_thread          ! for barotropic mode, and
!$ OMP END PARALLEL                       ! launch the model in OpenMP
  ! parallel regime.
  ! write nhmg statistics to fort.10
  if (nhmg_on) call nhmg_clean()
# ifdef MPI

  call MPI_Barrier(ocean_grid_comm, ierr)
  tend=MPI_Wtime()
  mpi_master_only write(*,*) 'MPI_run_time =', tend-tstart
  call print_region_timers(tend-tstart)
#ifdef MARBL
  if (use_marbl) call marbldrv_print_load(bgc_subcycle_diag > 0)
#endif
  call MPI_Finalize (ierr)
# endif

  stop

contains

  subroutine record_settings
    ! The settings that replaced the former cpp keys, in the order of their namelist
    ! groups, as in effect after the namelists were read (for example, the other LMD
    ! settings are .false. without lmd_mixing): the line ROMS prints at start-up and
    ! writes as the global attribute "settings" of its output files (settings_record_mod)
    use settings_record_mod, only: add_setting, add_build_option
    use param, only: salinity, nt_cdr_oae, nt_cdr_dor
    use dimensions, only: analytical_grid, spherical, curvgrid
    use roms_read_write, only: ana_initial
    use numerics_settings_mod, only: eos, uv_adv, uv_cor, adv_isoneutral,&
    &  upstream_ts_land_curv, parabolic_splines
    use scalars, only: ana_vmix_on, lmd_mixing, lmd_kpp, lmd_bkpp, lmd_nonlocal,&
    &  lmd_rimix, lmd_convec, use_boundary_sponge, sponge_profile, linear_drag
    use open_boundary_mod, only: ew_periodic, ns_periodic, obc_west, obc_east,&
    &  obc_south, obc_north, obc_m2_flather, obc_m2_specified, obc_m3_orlanski,&
    &  obc_t_orlanski, obc_rad_normal, obc_rad_npo, use_m3_boundary_data,&
    &  use_t_boundary_data
    use surf_flux, only: surf_frc_type, sflx_corr, qcorrection, cflx_corr
    use sponge_tune, only: apply_sponge_tune
    use diagnostics, only: diag_uv, diag_trc
    use cdr_frc, only: cdr_source
    use upscale_output, only: do_upscale
    use pio_roms, only: parallel_io
    use imex_igw, only: imex_on
#ifdef MARBL
    use bgc_forces, only: use_xco2air_forcing, use_nox_forcing, use_nhy_forcing
    use bgc_shared_vars, only: wrt_bgc_dia_his, wrt_bgc_dia_avg
#endif
    implicit none
    logical :: marbl_build, pio_build
    character(len=16) :: scheme

#ifdef MARBL
    marbl_build = .true.
#else
    marbl_build = .false.
#endif
#ifdef PARALLEL_IO
    pio_build = .true.
#else
    pio_build = .false.
#endif
    call add_build_option('MARBL', marbl_build)
    call add_build_option('PIO', pio_build)
    call add_setting('salinity', salinity)                          ! PARAM_SETTINGS
    call add_setting('mpi_masking', mpi_masking)
    call add_setting('nt_cdr_oae', nt_cdr_oae)
    call add_setting('nt_cdr_dor', nt_cdr_dor)
    call add_setting('use_marbl', use_marbl)                        ! MARBL_BIOGEOCHEMISTRY_SETTINGS
    call add_setting('parallel_io', parallel_io)                    ! PIO_SETTINGS
    call add_setting('ana_grid', analytical_grid)                   ! GRID_SETTINGS
    call add_setting('spherical', spherical)
    call add_setting('curvgrid', curvgrid)
    call add_setting('ana_initial', ana_initial)                    ! INITIAL_CONDITIONS
    call add_setting('eos', eos)                                    ! NUMERICS_SETTINGS
    call add_setting('uv_adv', uv_adv)
    call add_setting('uv_cor', uv_cor)
    call add_setting('adv_isoneutral', adv_isoneutral)
    call add_setting('upstream_ts_land_curv', upstream_ts_land_curv)
    call add_setting('parabolic_splines', parabolic_splines)
    call add_setting('ana_vmix', ana_vmix_on)                       ! VERTICAL_MIXING_SETTINGS
    call add_setting('lmd_mixing', lmd_mixing)
    call add_setting('lmd_kpp', lmd_kpp)
    call add_setting('lmd_bkpp', lmd_bkpp)
    call add_setting('lmd_nonlocal', lmd_nonlocal)
    call add_setting('lmd_rimix', lmd_rimix)
    call add_setting('lmd_convec', lmd_convec)
    call add_setting('ew_periodic', ew_periodic)                    ! PERIODIC_SETTINGS
    call add_setting('ns_periodic', ns_periodic)
    call add_setting('obc_west', obc_west)                          ! OPEN_BOUNDARY_SETTINGS
    call add_setting('obc_east', obc_east)
    call add_setting('obc_south', obc_south)
    call add_setting('obc_north', obc_north)
    scheme = 'gradient'
    if (obc_m2_flather) scheme = 'flather'
    if (obc_m2_specified) scheme = 'specified'
    call add_setting('obc_m2', scheme)
    scheme = 'gradient'
    if (obc_m3_orlanski) scheme = 'orlanski'
    call add_setting('obc_m3', scheme)
    scheme = 'gradient'
    if (obc_t_orlanski) scheme = 'orlanski'
    call add_setting('obc_t', scheme)
    scheme = 'oblique'
    if (obc_rad_normal) scheme = 'normal'
    if (obc_rad_npo) scheme = 'npo'
    call add_setting('obc_rad', scheme)
    call add_setting('use_m3_boundary_data', use_m3_boundary_data)
    call add_setting('use_t_boundary_data', use_t_boundary_data)
    call add_setting('surf_frc_type', surf_frc_type)                ! SURF_FRC_SETTINGS
    call add_setting('sflx_corr', sflx_corr)
    call add_setting('qcorrection', qcorrection)
    call add_setting('cflx_corr', cflx_corr)
    call add_setting('use_boundary_sponge', use_boundary_sponge)    ! V_SPONGE_SETTINGS
    call add_setting('sponge_profile', sponge_profile)
    call add_setting('apply_sponge_tune', apply_sponge_tune)        ! SPONGE_TUNE_SETTINGS
    call add_setting('linear_drag', linear_drag)                    ! BOTTOM_DRAG_SETTINGS
    call add_setting('diag_uv', diag_uv)                            ! DIAGNOSTICS_SETTINGS
    call add_setting('diag_trc', diag_trc)
    call add_setting('cdr_source', cdr_source)                      ! CDR_FRC_SETTINGS
    call add_setting('do_upscale', do_upscale)                      ! UPSCALE_SETTINGS
    call add_setting('nhmg', nhmg_on)                               ! NHMG_SETTINGS
    call add_setting('imex_igw', imex_on)                           ! IMEX_IGW_SETTINGS
#ifdef MARBL
    if (use_marbl) then   ! BGC_SETTINGS is read only with use_marbl
      call add_setting('use_xco2air_forcing', use_xco2air_forcing)  ! BGC_SETTINGS
      call add_setting('use_nox_forcing', use_nox_forcing)
      call add_setting('use_nhy_forcing', use_nhy_forcing)
      call add_setting('wrt_bgc_dia_his', wrt_bgc_dia_his)          ! the former MARBL_DIAGS
      call add_setting('wrt_bgc_dia_avg', wrt_bgc_dia_avg)
    endif
#endif
  end subroutine record_settings

  subroutine roms_thread
    use basic_output, only: wrt_his_ocean_vars
    use scalars, only: ntimes, iic, ntstart, diag_sync
    use timers, only: start_timers, stop_timers
    use error_handling_mod, only: error_log
    use roms_read_write, only: close_frc_read_files
    use zslice_output, only: close_zslice_file
    use extract_data, only: close_extract_files
    use upscale_output, only: wrt_upscale_final, do_upscale
#ifdef MARBL
    use cdr_gas_exch_output, only: wrt_cdr_gas_final, do_cdr_gas_exch_output
#endif
    implicit none


    call start_timers()
    call roms_init

    do iic=ntstart,ntstart+ntimes-1
      diag_sync=.false.
      call roms_step
      if (diag_sync .and. error_log%abort_requested) then
        exit ! break out of loop and wind down
      end if
    enddo

! This is where we might put a generic "final write" subroutine
    if (do_upscale) then
      call wrt_upscale_final
    endif
#ifdef MARBL
    if (do_cdr_gas_exch_output) call wrt_cdr_gas_final
#endif
    call close_frc_read_files
    call close_zslice_file      ! output files kept open between records
    call close_extract_files

    call stop_timers()
    return
  end subroutine roms_thread

  subroutine roms_init

    use nhmg, only: nhmg_matrices, nhmg_init, halo
    use ocean_vars, only: dzdeta, dzdxi, hz
    use diag_mod, only: diag
    use basic_output, only: wrt_his_ocean_vars
    use scalars, only:&
    &diag_sync, dt, iic, iif, knew, kstp,&
    &nnew, nrhs, nstp, numthreads, priv_count, sec2day,&
    &start_time, synchro_flag, tdays, time, proc
    use particles, only: init_particles, floats
    use upscale_output, only:  init_upscale, do_upscale
    use random_output, only:  init_random, do_random, wrt_random
#ifdef MARBL
    use cdr_output, only:  init_cdr_output, do_cdr_output
#endif
    use cdr_lite_output, only: init_cdr_lite_output, do_cdr_lite_output
#ifdef MARBL
    use cdr_gas_exch_output, only: init_cdr_gas_exch_output, do_cdr_gas_exch_output
#endif
    use frc_output, only: init_frc_output, wrt_frc
    use analytical, only: ana_init, ana_vmix
    use get_init_mod, only: get_init
    use grid_stiffness_mod, only: grid_stiffness
    use diagnostics, only: init_diagnostics, diag_uv, diag_trc
# ifdef MARBL
    use bgc_io, only: wrt_bgc
# endif
#ifdef MARBL
    use marbl_driver, only: marbldrv_impose_constant_fe_all
    use tracers, only: t
#endif
    use grid, only: get_grid, dm_r, dn_r
    use roms_read_write, only: nrrec, frc_time, inifile, ana_initial
    use bgc_subcycle_mod, only: bgcsub_init
    use sl_adv_mod, only: sl_adv_init
    use param, only:&
    &mynode, nsub_e, nsub_x, lm, mm,&
    &nz, np_eta, np_xi, padd_e, padd_x
    use sponge_tune, only: init_orlanski_tune, apply_sponge_tune
    use precheck, only: do_precheck
    use error_handling_mod, only: error_log
    use calc_pflx_mod, only: init_pflx
    use omega_mod, only: omega
    use rho_eos_mod, only: rho_eos
    use set_depth_mod, only: set_depth, set_HUV, set_HUV1
    use set_scoord_mod, only: set_scoord
    use set_nudgcof_mod, only: set_nudgcof
    use scalars, only: use_boundary_sponge, ana_vmix_on
    use setup_grid_mod, only: setup_grid1, setup_grid2

    implicit none

    integer(kind=4) trd, tile, my_first, my_last, range
    character(len=1024) :: error_info = ""
    character(len=9) :: sr_name ="roms_init"
!$  integer omp_get_thread_num, omp_get_num_threads

    numthreads=1 ; trd=0
!$  numthreads=omp_get_num_threads()
!$  trd=omp_get_thread_num()
    proc(2)=trd

    if (mod(NSUB_X*NSUB_E,numthreads) /= 0) then
!$    OMP MASTER
      write(error_info,*)&
      &'Wrong choice of numthreads =', numthreads,&
      &'while NSUB_X =', NSUB_X, 'NSUB_E =', NSUB_E,'.'
      call error_log%raise_global(&
      &info=error_info,&
      &context=sr_name)
!$    OMP END MASTER
!$    OMP BARRIER

    endif
    call error_log%abort_check()
    ! NOTE: This code is written
    iic=0  ; kstp=1 ; knew=1         ! under an assumption that all
    iif=1  ; nstp=1                  ! the scalar variables assigned
    nnew=1 ; nrhs=1                  ! on the left here are placed
    synchro_flag=.true.              ! into a THREADPRIVATE common
    diag_sync=.false.                ! block so each thread must
    priv_count=0                     ! assign them to same values.

    range=(NSUB_X*NSUB_E+numthreads-1)/numthreads
    my_first=trd*range
    my_last=min(my_first + range-1, NSUB_X*NSUB_E-1)
#define my_tile_range my_first,my_last

    do tile=my_first,my_last,+1
      call init_arrays(tile,my_first)  ! global arrays (most of them
    enddo                              ! are just set to to zero).
!$  OMP BARRIER

!$  OMP MASTER                           ! Setup vertical stretching
    call set_scoord                  ! functions for S-coordinate
!$  OMP END MASTER                       ! system
!$  OMP BARRIER

    call do_precheck
    call get_grid                  ! can be analytic or from netcdf


    if (diag_uv .or. diag_trc) call init_diagnostics

    if (nhmg_on) call nhmg_init(Lm,Mm,nz,NP_XI,NP_ETA)
    if (apply_sponge_tune) call init_orlanski_tune
    call init_pflx

!--#define CR
!R      write(*,*) '-11' MYID




    do tile=my_last,my_first,-1
      call setup_grid1(tile)         ! and their combinations.
    enddo
!$  OMP BARRIER
!R      write(*,*) '-10' MYID
    do tile=my_first,my_last,+1
      call setup_grid2(tile)
    enddo
!$  OMP BARRIER
!R      write(*,*) '-9' MYID

!R      write(*,*) ' -8' MYID

    do tile=my_last,my_first,-1      ! Create three-dimensional
      call set_depth(tile)           ! S-coordinate system, which
    enddo                            ! may be needed by ana_init.
!$  OMP BARRIER                          ! Here it is assumed that free
    do tile=my_first,my_last,+1
      call grid_stiffness(tile)      ! zeta=0). Also find and report
    enddo                            ! extremal values of topographic
!$  OMP BARRIER                          ! slope parameters "rx0", "rx1".
!R      write(*,*) ' -6' MYID


    if (ana_initial) then
      frc_time='1/2 fwd'          ! Set initial conditions for
      call set_forces             ! model prognostic variables,
      call ana_init               ! may require surface forcing
    end if
    ! either analytically or read (with ana_initial, only if a file is given)
    if (.not. ana_initial .or. len_trim(inifile) > 0) then

      call get_init(nrrec-1,2)
      call set_depth(0)
      call get_init(nrrec, 1)

    endif    !<-- .not. ana_initial .or. len_trim(inifile)>0

#ifdef MARBL
    ! use_constant_Fe (no-op otherwise): Fe at its constant value from the
    ! start, in every time level and halo point of this rank's arrays
    if (use_marbl) call marbldrv_impose_constant_fe_all(t)
#endif

    if (ana_vmix_on) call ana_vmix

    ! Set initial model clock: at this
    time=start_time             ! moment "start_time" (global scalar)
    ! is set by get_init or analytically
    ! copy it into threadprivate "time"
    frc_time='current'
    tdays = time*sec2day
    call set_forces

    call set_depth(0)
    call bgcsub_init          ! BGC subcycling (no-op unless bgc_physics_subcycle)
    call sl_adv_init          ! swept-volume advection (no-op unless sl_adv)

!----------------------------------------------------------------------
!  Set NHMG horizontal and vertical grids
!  then set matrices coefficients for the elliptic problem
!----------------------------------------------------------------------
    if (nhmg_on) then
      call nhmg_matrices(Lm,Mm,nz,halo,padd_X,padd_E,dzdxi,dzdeta,Hz,&
      &dm_r(0:Lm+1,0:Mm+1),&
      &dn_r(0:Lm+1,0:Mm+1)    )
    endif


!R      write(*,*)  ' -4' MYID
    do tile=my_last,my_first,-1
      call set_HUV
    enddo
!$  OMP BARRIER
!     R      write(*,*)  ' -3' MYID

    call omega

    call rho_eos(nrhs)
!R      write(*,*)  ' -2' MYID

    if (floats) then
      call init_particles
    endif

    ! we should have a grid and z_r by now

    if (use_boundary_sponge) call set_nudgcof(0)
    ! The optional argument refers to
    ! blowup if true, and initial if false.
! Come up with a better name!
    call wrt_his_ocean_vars(.false.)
#ifdef MARBL
    if (use_marbl) call wrt_bgc(.true.)
#endif
    if (do_random) call init_random
#ifdef MARBL
    if (do_cdr_output)  call init_cdr_output
#endif
    if (do_cdr_lite_output) call init_cdr_lite_output
#ifdef MARBL
    if (do_cdr_gas_exch_output) call init_cdr_gas_exch_output
#endif
    if (do_upscale) then
      call init_upscale
    endif
    if (wrt_frc) call init_frc_output

    mpi_master_only write(*,'(/1x,A/)')&
    &'main :: initialization complete, started time-stepping.'

    call diag  ! log file output of global norms
  end subroutine roms_init


!      *****    *********    ******   *******    *********
!    ***   ***  *  ***  *   **  ***   ***   ***  *  ***  *
!    ***           ***     **   ***   ***   ***     ***
!      *****       ***    ***   ***   ***   **      ***
!          ***     ***    *********   ******        ***
!    ***   ***     ***    ***   ***   ***  **       ***
!      *****       ***    ***   ***   ***   ***     ***


  subroutine roms_step
    use diag_mod, only: diag
    use extract_data, only:  do_extract_data, do_extract
    use scalars, only:&
    &dt, iic, iif, knew, kstp, nfast, nnew, nrhs,&
    &nstp, ntstart, sec2day, start_time, tdays, time

    use sponge_tune, only: adjust_orlanski, apply_sponge_tune
    use particles, only: do_particles, floats
    use surf_flux, only: wrt_sflux, do_sflx
    use random_output, only: wrt_random, do_random
#ifdef MARBL
    use marbl_driver, only: marbl_timestep_ratio, marbldrv_impose_constant_fe_all
    use tracers, only: t
#endif
#ifdef MARBL
    use cdr_output, only:  wrt_cdr, do_cdr_output
#endif
    use cdr_lite_output, only: wrt_cdr_lite, do_cdr_lite_output
#ifdef MARBL
    use cdr_gas_exch_output, only: wrt_cdr_gas, do_cdr_gas_exch_output
#endif
    use frc_output, only:  wrt_frc_output, wrt_frc
    use zslice_output, only: wrt_zslice, do_zslice
    use basic_output, only:&
    &calc_avg_ocean_vars, wrt_avg_ocean_vars,&
    &wrt_his_ocean_vars, wrt_rst_ocean_vars
    use boundary, only: set_bry_all
    use tides, only: set_tides, pot_tides, bry_tides
    use roms_read_write, only: frc_time, frc_restart_exact
    use omega_mod, only: omega
    use pre_step3d_mod, only: pre_step3d
    use prsgrd_mod, only: prsgrd
    use rho_eos_mod, only: rho_eos
    use set_depth_mod, only: set_huv, set_huv1
    use t3dmix_mod, only: t3dmix => t3dmix_s
# ifdef MARBL
    use bgc_io, only: wrt_bgc
#endif
    use upscale_output, only: wrt_upscale, do_upscale
    use implicit_fs_mod, only: fs_on, fs_step, fs_srcdiag, fs_src_diag, fs_bry_phase, fs_pot_phase
    use diagnostics, only: do_diagnostics, diag_uv, diag_trc
    use roms_read_write, only: frc_time
    use lmd_vmix_mod, only: lmd_vmix
    use scalars, only: lmd_mixing
    use step2d_mod, only: step2d
    use step3d_t_mod, only: step3d_t
    use bgc_subcycle_mod, only: bgc_physics_subcycle, bgcsub_accumulate, bgcsub_step
    use sl_adv_mod, only: sl_adv, sl_adv_weights, sl_ts_prep, sl_uv_carry_in, sl_cfallback, sl_filter
    use sl_adv_mod, only: sl_box_hook   ! box dump
    use sl_adv_mod, only: sl_ctr, sl_ctr_keep, sl_ctr_swap, sl_ctr_guard   ! sl_ctr = 11
    use step3d_uv_mod, only: step3d_uv1, step3d_uv2
    use visc3d_mod, only: visc3d => visc3d_s
    use scalars, only: visc_on, diff_on
    use timers, only: reg_tic, reg_toc,&
    &  rg_set_forces, rg_set_bry, rg_rho_eos, rg_huv_omega, rg_lmd_vmix,&
    &  rg_prsgrd, rg_pre_step3d, rg_huv1_omega, rg_uv1_visc, rg_step2d,&
    &  rg_uv2_omega, rg_step3d_t, rg_t3dmix, rg_avg_diag, rg_output
    use timers, only: rg_filter, rg_hkeep, rg_imex_p0, rg_imex_p1, rg_fd_keep, rg_bt_feed
    use imex_igw, only: imex_on, imex_begin_step, imex_shift_levels, imex_solver_enabled,&
    &  imex_mix_split, imex_solve_stage, imex_stage_corr
    use imex_igw, only: imex_corr_bt
    use imex_igw, only: imex_fd_keep, imex_bt_feed, imex_fd_back
    use tracers, only: exchange_tracers, nt_step
    implicit none
    integer(kind=4) :: nrhs_sv


! Increment time-step index and set model clock. Note that "time" set
! below corresponds to step "n" (denoted here as "nstp"), while counter
! "iic" corresponds to "n+1", so normally, assuming that time is
! counted from zero, the following relation holds: time=dt*(iic-1).
!  Within the step, the outputs and the diagnostic routine "diag" run at
! its end, after "time" has been advanced to n+1, so there normally
! time=dt*iic, and "iic" is the step written to "time_step" and printed
! by "diag".
! The snapshot outputs (history, restart, extracted data) write the
! fields of n+1 there, and the averages add them: the 2D fields at
! "knew" and the 3D fields at "nnew"; "nstp" still holds time n.

    time=start_time+dt*float(iic-ntstart) !<-- corresp. to "nstp"
    tdays=time*sec2day

    nstp=1+mod(iic-ntstart,2)
    nrhs=nstp ; nnew=3
    call reg_tic(rg_hkeep)
    if (imex_on) call imex_begin_step   ! IMEX weights of this step; n-1 stores on the first
    call reg_toc(rg_hkeep)
    call sl_box_hook(1)           ! box dump: u, v (nstp)

    ! Interpolate forcing data to model time n+1/2
    ! get_frc (both versions work with tdays, adding 0.5*dt)
    ! set_tides on the other hand work wit time, not adding 0.5*dt
    ! use time at n for surface forcing values

    frc_time='current'
    call reg_tic(rg_set_forces)
    call set_forces
    call reg_toc(rg_set_forces)

    ! use time at n+1/2 for boundary values
    ! we use these values at the end of pre_step, and during step2d

    frc_time = '1/2 fwd'
    tdays = time*sec2day
    call reg_tic(rg_set_bry)
    call set_bry_all

    if (bry_tides.or.pot_tides) call set_tides(0, pot_phase=fs_pot_phase)
    call reg_toc(rg_set_bry)

    ! currently, rho_eos works with t(nrhs), nrhs==nstp => time n.
    ! On every step but the first, this is the same state the previous
    ! step's closing rho_eos(nnew) evaluated (same t index, and z_r/Hz are
    ! unchanged since set_depth ran inside step2d), so skip the recompute.
    call reg_tic(rg_rho_eos)
    if (iic == ntstart) call rho_eos(nrhs)
    call reg_toc(rg_rho_eos)

    ! Computes horizontal fluxes, using nrhs => time n
    ! Hz is computed by set_depth
    call reg_tic(rg_huv_omega)
    call set_HUV

    ! Computes vertical flux omega, using Flxu,Flxv computed in set_HUV
    ! Here, omega corresponds to time n
    ! Should be already available from previous time-step
    call omega
    ! swept-volume advection: blend weights and hot faces from level n
    if (sl_adv) call sl_adv_weights
    call reg_toc(rg_huv_omega)

    if (lmd_mixing) then
      call reg_tic(rg_lmd_vmix)
      call lmd_vmix(nstp)
      call reg_toc(rg_lmd_vmix)
    endif

    ! nrhs points to u/v at time level n
    call reg_tic(rg_prsgrd)
    call prsgrd
    call reg_toc(rg_prsgrd)

    call reg_tic(rg_pre_step3d)
    call pre_step3d(0)  ! u is m/s here
    call reg_toc(rg_pre_step3d)
    call sl_box_hook(8)           ! box dump: the predictor's u, v, T, S (nnew = n+1/2)

    !! nnew ==n+1/2

    !! set_HUV1 is like set_HUV, but first removes the barotr/barocl mismatch
    !! set_HUV1 works with nnew, which here is time n+1/2
    ! It's using the Hz from time n though
    ! Look into this to understand what it does
    call reg_tic(rg_huv1_omega)
    call set_HUV1(0)

    nrhs=3 ; nnew=3-nstp   !!! WARNING

    !! nnew = n+1
    !! nrhs = n+1/2
    if (sl_adv) call sl_cfallback   ! swept-volume advection: near-degenerate cells with the corrector transport
    call sl_box_hook(9)             ! box dump: the predictor-stage transports and weights
    call omega
    call reg_toc(rg_huv1_omega)

    call reg_tic(rg_rho_eos)
    call rho_eos(nrhs)  !!! use the right time index
    call reg_toc(rg_rho_eos)
    call reg_tic(rg_set_forces)
    call set_forces   ! get for time n+1/2
    call reg_toc(rg_set_forces)
    if (lmd_mixing) then
      call reg_tic(rg_lmd_vmix)
      call lmd_vmix(nrhs)
      call reg_toc(rg_lmd_vmix)
    endif

    ! Boundary data for time n+1 (used by step2d and the 3D corrector).
    ! tdays is n+1/2 here, so '1/2 fwd' reads at n+1; 'forward' read at
    ! n+3/2. The boundary tidal harmonics are added to the 2D boundary
    ! arrays, which the split fast loop reads (u2dbc, v2dbc). That loop
    ! advances the barotropic mode from n to n+1 with these values held
    ! fixed, so they are evaluated at the centre of that interval, n+1/2;
    ! at n+1 the boundary-forced tide leads by about omega*dt/2. The
    ! potential is at n+1/2 as well, where prsgrd uses it (the implicit
    ! free surface moves it, see fs_pot_phase). With the implicit free surface
    ! (fs_on) the same arrays are read by the implicit step, whose boundary
    ! face takes data at n+alpha_f, so fs_on keeps the harmonics at n+1
    ! (fs_bry_phase = 1; with fs_nsub sub-steps, which hold these values,
    ! the mean of the sub-steps' end times, (fs_nsub+1)/(2 fs_nsub)).
    ! The non-tidal 2D boundary data (zeta/ubar/vbar_west, ...) the
    ! harmonics are added to stay at n+1: set_bry_all reads them together
    ! with the 3D boundary data the corrector applies at n+1, and at the
    ! daily to monthly resolution of boundary files the half step does
    ! not matter, while for a tide it is a phase error of omega*dt/2.
    tdays = (time+0.5_8*dt)*sec2day
    frc_time = '1/2 fwd'
    call reg_tic(rg_set_bry)
    call set_bry_all  ! get for time n+1
    if (bry_tides.or.pot_tides) then
      if (fs_on) then
        call set_tides(0, bry_phase=fs_bry_phase, pot_phase=fs_pot_phase)
      else
        call set_tides(0, bry_phase=0.5_8, pot_phase=fs_pot_phase)
      end if
    end if
    call reg_toc(rg_set_bry)

    ! All of this seems to happen with Hz's from time n
    ! Corrector step
    call reg_tic(rg_hkeep)
    if (sl_adv) call sl_uv_carry_in   ! swept-volume advection: the carried n-1 momentum increment into pg_nm1
    call reg_toc(rg_hkeep)
    call reg_tic(rg_prsgrd)
    call prsgrd
    call reg_toc(rg_prsgrd)
    call reg_tic(rg_uv1_visc)
    if (sl_adv) call sl_ts_prep   ! swept-volume advection: T, S increments, X's swept change
    if (sl_adv .and. sl_ctr /= 0) call sl_ctr_keep   ! keep the transports the solve reads
    call sl_box_hook(2)           ! box dump: the key's cz, Hz
    call step3d_uv1(0)  ! update u/v(nnew) with dt*ru/rv
    call sl_box_hook(10)          ! box dump: u, v (nnew) and ru, rv after step3d_uv1

    if (visc_on) call visc3d
    if (imex_on .and. imex_corr_bt == 3) then
      ! imex_corr_bt = 3, the two-way pass: pass 0, the corrector's solve
      ! as without the key, only for the depth integral of its implicit force (the feed, imex_bt_feed); its
      ! correction discarded (imex_fd_keep, imex_fd_back); then the barotropic step before the corrector's solve,
      ! which takes the feed (implicit_fs_mod's fs_feed_add), and pass 1, the solve with DU_avg2, DV_avg2
      ! in X. The hooks stand round pass 1 only. imex_corr_bt = 0: the else branch (the stock order)
      ! Timers: pass 0, pass 1, keep + back and the feed are rows of their own (nested)
      call reg_tic(rg_fd_keep)
      call imex_fd_keep                            ! u, v (nnew) and the statistics kept; pass 0
      call reg_toc(rg_fd_keep)
      call reg_tic(rg_imex_p0)
      call imex_solve_stage(imex_stage_corr)       ! pass 0
      call reg_toc(rg_imex_p0)
      call reg_tic(rg_bt_feed)
      call imex_bt_feed                            ! the feed, to the barotropic step
      call reg_toc(rg_bt_feed)
      call reg_tic(rg_fd_keep)
      call imex_fd_back                            ! u, v (nnew) put back; pass 1
      call reg_toc(rg_fd_keep)
      call reg_toc(rg_uv1_visc)
      call reg_tic(rg_step2d)
      kstp=knew
      knew=kstp+1
      if (knew > 4) knew=1
      call fs_step
      kstp=knew
      call reg_toc(rg_step2d)
      if (fs_srcdiag) call fs_src_diag
      call reg_tic(rg_uv1_visc)
      call sl_box_hook(3)                          ! box dump: keep u, v (nnew)
      call reg_tic(rg_imex_p1)
      call imex_solve_stage(imex_stage_corr)       ! pass 1
      call reg_toc(rg_imex_p1)
      call sl_box_hook(4)                          ! box dump: before, after, the correction
      call sl_box_hook(5)                          ! box dump: after the solve
      call reg_toc(rg_uv1_visc)
    else
    ! imex_mix_split = 2: the corrector's elliptic correction after visc3d, so
    ! that the implicit pressure and the corrector transport answer to the
    ! viscous increment (visc3d's split Laplacian of the explicit state);
    ! otherwise step3d_uv1 has made it (no-op when the solver is off)
    if (imex_on) then
      if (imex_mix_split == 2) then
        call sl_box_hook(3)                        ! box dump: keep u, v (nnew)
        call imex_solve_stage(imex_stage_corr)
        call sl_box_hook(4)                        ! box dump: before, after, the correction
        call sl_box_hook(5)                        ! box dump: after the solve
      end if
    end if
    call reg_toc(rg_uv1_visc)



! Solve the 2D equations for the barotropic mode.
!------ --- -- --------- --- --- ---------- -----
    call reg_tic(rg_step2d)
    if (fs_on) then
      ! implicit free surface (implicit_fs_mod.F90): one implicit step
      ! replaces the fast loop; kstp then points at the new level (diag)
      kstp=knew
      knew=kstp+1
      if (knew > 4) knew=1
      call fs_step
      kstp=knew
    else
    do iif=1,nfast

      kstp=knew
      knew=kstp+1
      if (knew > 4) knew=1

      call step2d

    enddo
    endif
    call reg_toc(rg_step2d)
    if (fs_srcdiag) call fs_src_diag   ! IMPLICIT_FS fs_verbose >= 2: FS_SRC line (both fs_mode values)
    end if                             ! imex_corr_bt
    ! step3d_uv2 re-computes FlxU,FlV but still for n+1/2
    call reg_tic(rg_uv2_omega)
    call step3d_uv2(0)

    if (sl_adv) then
      if (sl_ctr == 11) then
        call sl_ctr_guard            ! weights frozen at the first call's; only its sl_cmax guard
      else
        call sl_cfallback   ! swept-volume advection: near-degenerate cells with the transport T, S sweep
      end if
    end if
    call sl_box_hook(6)             ! box dump: weights, c2d, flags, transports
    call omega
    call reg_toc(rg_uv2_omega)

    call reg_tic(rg_step3d_t)
    if (bgc_physics_subcycle) call bgcsub_accumulate   ! window sums of the corrector transports
    if (sl_adv .and. sl_ctr /= 0) call sl_ctr_swap(1)   ! the kept transports in, dF, dW, SL_CTR line
    call step3d_t(0, tstep=iic)
    if (sl_adv .and. sl_ctr /= 0) call sl_ctr_swap(2)   ! the final transports back
    if (bgc_physics_subcycle) call bgcsub_step(iic)    ! BGC tracers: window update + MARBL
    call reg_toc(rg_step3d_t)
!GOOD
    if (diff_on) then
      call reg_tic(rg_t3dmix)
      nrhs_sv = nrhs
      if (imex_on .and. imex_solver_enabled) then
        if (imex_mix_split == 2) then
          ! mix t^n+1 (the state step3d_t left, open-boundary and wall ghost
          ! cells by t3dbc); with diff_on step3d_t leaves its MPI halo stale
          call exchange_tracers(nnew, nt_step)
          nrhs = nnew
        else
          nrhs = nstp                           ! mix t^n, not t^n+1/2
        end if
      end if
      call t3dmix
      nrhs = nrhs_sv
      call reg_toc(rg_t3dmix)
    endif

    ! After t3dmix, so the boundary rates hold this step's advective flux
    ! (stored by step3d_t) plus its horizontal mixing flux (added by t3dmix)
    if (do_upscale) call wrt_upscale

#ifdef MARBL
    ! use_constant_Fe (no-op otherwise): reset Fe after its last update of
    ! the step (t3dmix's fluxes come from the n+1/2 tracers, which transport
    ! moves slightly off the constant), in every time level and halo point,
    ! so the next step and this step's output see exactly constant_Fe_value
    if (use_marbl) call marbldrv_impose_constant_fe_all(t)
#endif


    ! The first step after an exact restart has made the initial forcing
    ! reads (see frc_restart_exact in roms_read_write); later first reads
    ! follow the normal rule, as in the continuous run.
    frc_restart_exact = .false.

    ! swept-volume advection, sl_filt = 1: grid-scale filter of u, v, T, S (nnew) across the step's hot
    ! faces (no-op otherwise). After the IMEX corrector, step3d_uv2 and the tracer corrector, which use the solve's
    ! u, v and transports; before rho_eos(nnew), so rho, the outputs and the next step see the filtered state
    call reg_tic(rg_filter)       ! the filter, a region of the step sum
    if (sl_adv) call sl_filter
    call reg_toc(rg_filter)
    call sl_box_hook(7)           ! box dump: u, v (nnew) after F
    ! at this point, u,v,w and tracers are up to n+1
    ! rho, omega, and fluxes are at n+1/2

    call reg_tic(rg_rho_eos)
    call rho_eos(nnew)
    call reg_toc(rg_rho_eos)
!     call lmd_vmix(nnew)


    time=start_time+dt*float(iic-ntstart) + dt !n+1
    tdays=time*sec2day

    call reg_tic(rg_avg_diag)
    call calc_avg_ocean_vars

!     Done with stepping, time for outputs

    call diag  ! log file output of global norms
    call reg_toc(rg_avg_diag)

    call reg_tic(rg_output)
    ! Before the outputs, so that a restart holds the coefficients that
    ! the next step uses and a restarted run continues exactly
    if (apply_sponge_tune)    call adjust_orlanski

    call wrt_his_ocean_vars
    call wrt_rst_ocean_vars
    call wrt_avg_ocean_vars
    if (do_extract) call do_extract_data

    if (floats)     call do_particles

    if (do_sflx) call wrt_sflux

    if (diag_uv.or.diag_trc) call do_diagnostics

    if (do_random) call wrt_random
#ifdef MARBL
    if (do_cdr_output)  call wrt_cdr
#endif
    if (do_cdr_lite_output) call wrt_cdr_lite
#ifdef MARBL
    if (do_cdr_gas_exch_output) call wrt_cdr_gas
#endif
    if (do_zslice) call wrt_zslice
    if (wrt_frc)    call wrt_frc_output

#ifdef MARBL
    if (use_marbl) call wrt_bgc
#endif
    call reg_toc(rg_output)
    call reg_tic(rg_hkeep)
    if (imex_on) call imex_shift_levels   ! IMEX stores: level n becomes n-1
    call reg_toc(rg_hkeep)

  end subroutine roms_step

end program main
