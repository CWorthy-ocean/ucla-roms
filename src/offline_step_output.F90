module offline_step_output

  ! Per-step fluxes and vertical diffusivities of the online run, for an exact
  ! offline replay of passive tracers (not with obc_t = 'orlanski', nor of the CDR_LITE gas exchange)
  ! (OFFLINE_SETTINGS offline_read_step_fields, offline_frc.F90).
  !
  ! The tracer step uses two sets of layer volume fluxes and salinity diffusivities:
  ! the predictor's (just before pre_step3d, time n) and the corrector's (just before
  ! step3d_t, the half-step fluxes after step3d_uv2 and omega). With wrt_offline_step
  ! the online run copies the predictor's before pre_step3d, and writes one record
  ! just before step3d_t with both sets, stamped with the start of the step (time n).
  ! An offline run that reads them takes the tracers' transport from the online run
  ! itself, whatever the cadence of the saved physics.
  !
  ! The record also holds the surface water flux P - E (swflx) of both stages (it is set at n for the
  ! predictor and at n+1/2 for the corrector), which the free-surface budget and omega use.
  !
  ! Off (the default): nothing is allocated, copied or written. On, the cost is three
  ! 3-D arrays and one 2-D array per rank, and six 3-D fields and two 2-D fields per step on disk.
  !
  ! Files: root_offstep.<date>[.<rank>].nc, a new file every nrpf_offline_step records
  ! and at the start of a run (so a restarted run starts a new file). No closing record.

#include "set_global_definitions.h"
  use namelist_open_mod, only: open_namelist_file
  use error_handling_mod, only: error_log
  use param, only: max_name_size, mynode, ocean_grid_comm, lm, mm   ! lm,mm: GLOBAL_2D_ARRAY bounds
  use dimensions, only: i0, i1, j0, j1, ds_xr, ds_yr, ds_zw, ds_zr, ds_xu, ds_yv
  use nc_read_write, only: nccreate, ncwrite, nc_set_record_nofill
  use roms_read_write, only: dn_tm, dn_xr, dn_xu, dn_yr, dn_yv, dn_zr, dn_zw, create_file, refdatestr
  use netcdf, only: nf90_double, nf90_noerr, nf90_write, nf90_put_att, nf90_global,&
  &nf90_open, nf90_close, nf90_redef, nf90_enddef
  use scalars, only: nz, dt, time, tdays, iic
  use ocean_vars, only: FlxU, FlxV
  use mixing, only: Akt
  use surf_flux, only: swflx
  use tracers, only: iTandS
  use pio_roms, only: pio_gtype
#ifdef PARALLEL_IO
  use pio_roms, only: pio_FileDesc, pio_open_or_abort
  use pio, only: PIO_closefile, PIO_write
#endif
  use mpi_f08, only: MPI_CHARACTER, MPI_Barrier, mpi_bcast

  implicit none
  private
  character(len=19) :: module_name = "offline_step_output"

  logical, public, protected :: wrt_offline_step = .false.
  ! Ten records a file, as the surface flux output: a record is six 3-D fields (about 1.8 GB at
  ! 962 x 642 x 60 points), so a file is about 18 GB there, which one can delete once it has been read.
  integer(kind=4), public, protected :: nrpf_offline_step = 10
  namelist /OFFLINE_STEP_OUTPUT_SETTINGS/ wrt_offline_step, nrpf_offline_step

  integer(kind=4) :: record = 0    ! set to nrpf_offline_step, to trigger the first file creation

  ! the predictor's fluxes and diffusivity, kept from before pre_step3d to before step3d_t
  ! (and the surface water flux P - E, swflx, which set_forces sets at n before the predictor and
  ! again at n+1/2 before the corrector: both are saved)
  real(kind=8), allocatable :: FlxU_pred(:,:,:), FlxV_pred(:,:,:), AKs_pred(:,:,:), swflx_pred(:,:)

  character(len=*), parameter :: tname = 'offstep_time'

  public :: read_nml_offline_step_output, init_offline_step_output
  public :: save_offline_step_pred, wrt_offline_step_output

contains

!----------------------------------------------------------------------
  subroutine read_nml_offline_step_output  ![
    ! Read the OFFLINE_STEP_OUTPUT_SETTINGS section; an absent group leaves the defaults (off)
    use, intrinsic :: iso_fortran_env, only: iostat_end
    implicit none
    integer(kind=4) :: namelist_unit, ios
    character(len=28) :: sr_name = "read_nml_offline_step_output"
    character(len=512) :: msg = ""

    call open_namelist_file(namelist_unit)
    rewind(namelist_unit)
    read (unit=namelist_unit, nml=OFFLINE_STEP_OUTPUT_SETTINGS, iostat=ios, iomsg=msg)
    close(namelist_unit)
    if (ios /= 0 .and. ios /= iostat_end) then
      call error_log%raise_global(context=module_name//'/'//sr_name,&
      &info='could not read the OFFLINE_STEP_OUTPUT_SETTINGS section of the namelist file: '//trim(msg))
      return
    endif
    if (wrt_offline_step .and. nrpf_offline_step < 1) then
      call error_log%raise_global(context=module_name//'/'//sr_name,&
      &info='OFFLINE_STEP_OUTPUT_SETTINGS: wrt_offline_step = .true. needs nrpf_offline_step >= 1')
    endif
    record = nrpf_offline_step

  end subroutine read_nml_offline_step_output  !]

!----------------------------------------------------------------------
  subroutine init_offline_step_output  ![
    ! Allocate the copies of the predictor's fields (only called with wrt_offline_step)
    implicit none
    allocate( FlxU_pred(GLOBAL_2D_ARRAY,nz) ) ; FlxU_pred = 0._8
    allocate( FlxV_pred(GLOBAL_2D_ARRAY,nz) ) ; FlxV_pred = 0._8
    allocate( AKs_pred (GLOBAL_2D_ARRAY,0:nz) ) ; AKs_pred = 0._8
    allocate( swflx_pred(GLOBAL_2D_ARRAY) ) ; swflx_pred = 0._8
  end subroutine init_offline_step_output  !]

!----------------------------------------------------------------------
  subroutine save_offline_step_pred  ![
    ! Just before pre_step3d: the predictor's fluxes, AKs and P - E
    implicit none
    FlxU_pred(:,:,:) = FlxU(:,:,:)
    FlxV_pred(:,:,:) = FlxV(:,:,:)
    AKs_pred (:,:,:) = Akt(:,:,:,iTandS)
    swflx_pred(:,:)  = swflx(:,:)
  end subroutine save_offline_step_pred  !]

!----------------------------------------------------------------------
  subroutine wrt_offline_step_output  ![
    ! Just before step3d_t: one record, the predictor's fields (saved) and the corrector's
    ! (FlxU, FlxV, Akt, swflx now), stamped with the start of the step (time is still at n).
    implicit none
    integer(kind=4) :: ierr, ncid, start(4)
    logical :: new_file
    character(len=max_name_size), save :: fname

    ncid = 0
    new_file = record == nrpf_offline_step
    if (new_file) then
      call create_offstep_file(fname)
      record = 0
    endif
    record = record + 1
    start = (/1,1,1,record/)

#ifdef PARALLEL_IO
    if (mynode == 0) then
      ierr = nf90_open(fname,nf90_write,ncid)
      call nc_set_record_nofill(ncid)
      call ncwrite(ncid,'ocean_time',(/time/),(/record/))
      call ncwrite(ncid,tname,(/time/),(/record/))
      ierr = nf90_close(ncid)
    endif
    call error_log%abort_check()
    call MPI_Barrier(ocean_grid_comm, ierr)
    call pio_open_or_abort(trim(fname), module_name//"/wrt_offline_step_output", PIO_write)

    pio_gtype = '3Duw'
    call ncwrite(ncid,'FlxU_pred',FlxU_pred( 1:i1,j0:j1,:),start,.true.)
    call ncwrite(ncid,'FlxU_corr',FlxU     ( 1:i1,j0:j1,:),start,.true.)
    pio_gtype = '3Dvw'
    call ncwrite(ncid,'FlxV_pred',FlxV_pred(i0:i1, 1:j1,:),start,.true.)
    call ncwrite(ncid,'FlxV_corr',FlxV     (i0:i1, 1:j1,:),start,.true.)
    pio_gtype = '3Dww'
    call ncwrite(ncid,'AKs_pred',AKs_pred(i0:i1,j0:j1,:),start,.true.)
    call ncwrite(ncid,'AKs_corr',Akt(i0:i1,j0:j1,:,iTandS),start,.true.)
    pio_gtype = '2Drw'
    call ncwrite(ncid,'swflx_pred',swflx_pred(i0:i1,j0:j1),(/1,1,record/),.true.)
    call ncwrite(ncid,'swflx_corr',swflx(i0:i1,j0:j1),(/1,1,record/),.true.)
    call PIO_closefile(pio_FileDesc)
#else
    ierr = nf90_open(fname,nf90_write,ncid)
    call ncwrite(ncid,'ocean_time',(/time/),(/record/))
    call ncwrite(ncid,tname,(/time/),(/record/))
    call ncwrite(ncid,'FlxU_pred',FlxU_pred( 1:i1,j0:j1,:),start)
    call ncwrite(ncid,'FlxV_pred',FlxV_pred(i0:i1, 1:j1,:),start)
    call ncwrite(ncid,'AKs_pred',AKs_pred(i0:i1,j0:j1,:),start)
    call ncwrite(ncid,'FlxU_corr',FlxU     ( 1:i1,j0:j1,:),start)
    call ncwrite(ncid,'FlxV_corr',FlxV     (i0:i1, 1:j1,:),start)
    call ncwrite(ncid,'AKs_corr',Akt(i0:i1,j0:j1,:,iTandS),start)
    call ncwrite(ncid,'swflx_pred',swflx_pred(i0:i1,j0:j1),(/1,1,record/))
    call ncwrite(ncid,'swflx_corr',swflx(i0:i1,j0:j1),(/1,1,record/))
    ierr = nf90_close(ncid)
#endif

    if (new_file .and. mynode == 0) then
      write(*,'(7x,A,I7,2A)') 'wrt_offline_step_output :: step', iic, ' created ', trim(fname)
    endif

  end subroutine wrt_offline_step_output  !]

!----------------------------------------------------------------------
  subroutine create_offstep_file(fname)  ![
    ! A new file with its variables (as create_frc_file: one file, made by rank 0, with PARALLEL_IO)
    implicit none
    character(len=max_name_size), intent(out) :: fname
    integer(kind=4) :: ncid, ierr

#ifdef PARALLEL_IO
    if (mynode == 0) then
      call create_file('_offstep',fname,nonode=.true.)
      ierr = nf90_open(fname,nf90_write,ncid)
      ierr = nf90_redef(ncid)
      if (ierr /= nf90_noerr) then
        call error_log%check_netcdf_status(netcdf_status=ierr,&
        &context=module_name//"/create_offstep_file", info="nf90_redef for file "//trim(fname))
      endif
      ierr = nccreate(ncid,'',(/dn_xr,dn_yr,dn_zr,dn_tm/),(/ds_xr,ds_yr,ds_zr,0/))
      call def_offstep_vars(ncid)
      ierr = nf90_enddef(ncid)
      if (ierr /= nf90_noerr) then
        call error_log%check_netcdf_status(netcdf_status=ierr,&
        &context=module_name//"/create_offstep_file", info="nf90_enddef for file "//trim(fname))
      endif
      ierr = nf90_close(ncid)
    endif
    call error_log%abort_check()
    call MPI_Bcast(fname,max_name_size,MPI_CHARACTER,0,ocean_grid_comm,ierr)
    call MPI_Barrier(ocean_grid_comm, ierr)
#else
    call create_file('_offstep',fname)
    ierr = nf90_open(fname,nf90_write,ncid)
    ierr = nf90_redef(ncid)
    ierr = nccreate(ncid,'',(/dn_xr,dn_yr,dn_zr,dn_tm/),(/ds_xr,ds_yr,ds_zr,0/))
    call def_offstep_vars(ncid)
    ierr = nf90_enddef(ncid)
    ierr = nf90_close(ncid)
#endif

  end subroutine create_offstep_file  !]

!----------------------------------------------------------------------
  subroutine def_offstep_vars(ncid)  ![
    ! The time variable, the global attribute dt (the replay checks it), the six 3-D fields,
    ! with the dimensions of the history's u, v and AKs, and the two 2-D P - E fields
    implicit none
    integer(kind=4), intent(in) :: ncid
    integer(kind=4) :: ierr, varid

    varid = nccreate(ncid,tname,(/dn_tm/),(/0/),nf90_double)
    ierr = nf90_put_att(ncid,varid,'long_name',refdatestr)
    ierr = nf90_put_att(ncid,varid,'units','second')
    ierr = nf90_put_att(ncid,nf90_global,'dt',dt)

    call def_field('FlxU_pred',(/dn_xu,dn_yr,dn_zr,dn_tm/),(/ds_xu,ds_yr,ds_zr,0/),'m3/s',&
    &'u-grid layer volume flux at the predictor (FlxU before pre_step3d)')
    call def_field('FlxV_pred',(/dn_xr,dn_yv,dn_zr,dn_tm/),(/ds_xr,ds_yv,ds_zr,0/),'m3/s',&
    &'v-grid layer volume flux at the predictor (FlxV before pre_step3d)')
    call def_field('AKs_pred',(/dn_xr,dn_yr,dn_zw,dn_tm/),(/ds_xr,ds_yr,ds_zw,0/),'meter2 second-1',&
    &'salinity vertical diffusion coefficient at the predictor (before pre_step3d)')
    call def_field('FlxU_corr',(/dn_xu,dn_yr,dn_zr,dn_tm/),(/ds_xu,ds_yr,ds_zr,0/),'m3/s',&
    &'u-grid layer volume flux at the corrector (FlxU before step3d_t)')
    call def_field('FlxV_corr',(/dn_xr,dn_yv,dn_zr,dn_tm/),(/ds_xr,ds_yv,ds_zr,0/),'m3/s',&
    &'v-grid layer volume flux at the corrector (FlxV before step3d_t)')
    call def_field('AKs_corr',(/dn_xr,dn_yr,dn_zw,dn_tm/),(/ds_xr,ds_yr,ds_zw,0/),'meter2 second-1',&
    &'salinity vertical diffusion coefficient at the corrector (before step3d_t)')

    varid = nccreate(ncid,'swflx_pred',(/dn_xr,dn_yr,dn_tm/),(/ds_xr,ds_yr,0/),nf90_double)
    ierr = nf90_put_att(ncid,varid,'long_name','Fresh water flux (P-E) at the predictor (swflx before pre_step3d)')
    ierr = nf90_put_att(ncid,varid,'units','m/s')
    varid = nccreate(ncid,'swflx_corr',(/dn_xr,dn_yr,dn_tm/),(/ds_xr,ds_yr,0/),nf90_double)
    ierr = nf90_put_att(ncid,varid,'long_name','Fresh water flux (P-E) at the corrector (swflx before step3d_t)')
    ierr = nf90_put_att(ncid,varid,'units','m/s')

  contains
    subroutine def_field(vn, dn, ds, units, lname)
      character(len=*), intent(in) :: vn, units, lname
      character(len=*), intent(in) :: dn(:)
      integer(kind=4),  intent(in) :: ds(:)
      varid = nccreate(ncid,vn,dn,ds,nf90_double)
      ierr = nf90_put_att(ncid,varid,'long_name',lname)
      ierr = nf90_put_att(ncid,varid,'units',units)
    end subroutine def_field
  end subroutine def_offstep_vars  !]

end module offline_step_output
