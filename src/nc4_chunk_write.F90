module nc4_chunk_write
  ! PROTOTYPE: write the gridded variables of an output file (restart,
  ! history, averages, BGC, CDR, ...) as compressed netCDF-4 (HDF5 deflate
  ! level 1 + byte shuffle) with a serial HDF5 library.
  !
  ! Rank 0 defines the file with plain netCDF-4 (nc4w_def_chunking declares,
  ! on each gridded float or double variable, chunks of one level x cy rows x
  ! the full xi width plus shuffle and deflate), and writes the small
  ! variables (time, scalars, 1-D) with netCDF as before. The model's values
  ! are double; a float variable gets them rounded to single precision as
  ! netCDF/PnetCDF converts them (values beyond the float range become the
  ! float fill value, PnetCDF's default erange-fill), so the file holds the
  ! values a CDF-5 file written through PIO holds. For each gridded record variable (nc4w_write, called
  ! from pio_ncwrite2/3 instead of PIO while nc4w_active):
  !   1. every rank sends its box to the writer ranks owning those rows
  !      (one MPI_Alltoallv; writers own contiguous ranges of whole chunks);
  !   2. each writer assembles its full-width chunks (edge chunks padded with
  !      the netCDF default fill), byte-shuffles them and compresses each
  !      with zlib compress2 (the stream HDF5's deflate filter writes);
  !   3. writers send the compressed chunks (sizes, then bytes) to rank 0,
  !      which extends the dataset along the record dimension and writes
  !      each chunk with H5Dwrite_chunk (filter mask 0: all filters applied).
  ! Rank 0 receives the compressed chunks of variable n at the start of the
  ! call for n+1 (the writers are then inside MPI, so their sends progress)
  ! and writes them to the file while the writers compress n+1.
  ! The file is never open in netCDF and HDF5 at once: the netCDF steps of a
  ! record close the file before nc4w_open opens it with HDF5, and
  ! nc4w_close closes it again.
#include "set_global_definitions.h"

#ifdef PARALLEL_IO
  use iso_c_binding
  use mpi_f08
  use param, only: ocean_grid_comm, mynode
  use error_handling_mod, only: error_log
  implicit none
  private

  public :: nc4w_setup, nc4w_def_chunking, nc4w_open, nc4w_write, nc4w_close
  logical, public :: nc4w_active = .false.

  integer(kind=4), parameter, public :: nc4w_cy3 = 256     ! rows per chunk, 3-D (per level)
  integer(kind=4), parameter, public :: nc4w_cy2 = 512     ! rows per chunk, 2-D
  integer(kind=4), parameter :: deflate_level = 1
  real(kind=8), parameter :: fillv = 9.9692099683868690e+36_8   ! NF90_FILL_DOUBLE
  real(kind=4), parameter :: fillf = 9.9692099683868690e+36_4   ! NF90_FILL_FLOAT
  real(kind=8), parameter :: fltmax = real(huge(1._4), 8)       ! X_FLOAT_MAX of netCDF/PnetCDF
  integer(kind=8), parameter :: piece = 1073741824_8      ! bytes per message (int32 counts)
  integer(c_int64_t), parameter :: H5P_DEFAULT = 0_c_int64_t
  integer(c_int), parameter :: H5F_ACC_RDWR = 1_c_int
  integer(c_int), parameter :: H5T_FLOAT = 1_c_int               ! H5T_class_t

  type(MPI_Comm) :: comm                           ! dup of ocean_grid_comm
  integer(kind=4) :: np = 0, nw = 0, wme = -1
  integer(kind=4), allocatable :: wrank(:)         ! writer ranks (in comm)
  integer(c_int64_t) :: fid = -1                   ! rank 0: the HDF5 file
  integer(kind=4) :: seq = 0

  type geom_t
    integer(kind=4) :: nd = 0, gx = 0, gy = 0, nl = 0, cy = 0, ncy = 0, irec = 0
    integer(kind=4) :: esize = 8                  ! bytes per value in the file: 8 double, 4 float
    integer(kind=8) :: nch = 0
  end type geom_t

  ! rank 0: the variable whose chunks are still to be received and written
  logical :: pend = .false.
  type(geom_t) :: pend_g
  integer(c_int64_t) :: pend_did = -1
  character(len=64) :: pend_name = ''
  logical :: pend_recvd = .false.                 ! its chunks are in pend_sz / pend_buf
  integer(kind=8), allocatable :: pend_sz(:)
  integer(kind=1), allocatable, target :: pend_buf(:)

  ! writers: the buffers of the sends in flight
  integer(kind=1), allocatable, target, asynchronous :: sbytes(:)
  integer(kind=8), allocatable, asynchronous :: ssizes(:)
  type(MPI_Request), allocatable :: sreq(:)
  integer(kind=4) :: nsreq = 0
  ! writers: the compressed chunks of the current variable (bytes, sizes)
  integer(kind=1), allocatable, target :: cbytes(:)
  integer(kind=8), allocatable :: csizes(:)
  integer(kind=8) :: ncbytes = 0

  ! timers and counters of the current file (seconds, bytes)
  real(kind=8) :: t_open = 0, t_sync = 0, t_pack = 0, t_a2a = 0, t_comp = 0, t_wait = 0, t_recv = 0, t_h5 = 0, t_tot0 = 0
  integer(kind=8) :: n_raw = 0, n_comp = 0
  integer(kind=4) :: n_var = 0

  interface
    integer(c_int) function H5open() bind(C, name='H5open')
      import :: c_int
    end function
    integer(c_int64_t) function H5Fopen(name, flags, fapl) bind(C, name='H5Fopen')
      import :: c_int64_t, c_int, c_char
      character(kind=c_char), dimension(*), intent(in) :: name
      integer(c_int), value :: flags
      integer(c_int64_t), value :: fapl
    end function
    integer(c_int) function H5Fclose(f) bind(C, name='H5Fclose')
      import :: c_int, c_int64_t
      integer(c_int64_t), value :: f
    end function
    integer(c_int64_t) function H5Dopen2(loc, name, dapl) bind(C, name='H5Dopen2')
      import :: c_int64_t, c_char
      integer(c_int64_t), value :: loc
      character(kind=c_char), dimension(*), intent(in) :: name
      integer(c_int64_t), value :: dapl
    end function
    integer(c_int) function H5Dclose(d) bind(C, name='H5Dclose')
      import :: c_int, c_int64_t
      integer(c_int64_t), value :: d
    end function
    integer(c_int64_t) function H5Dget_space(d) bind(C, name='H5Dget_space')
      import :: c_int64_t
      integer(c_int64_t), value :: d
    end function
    integer(c_int64_t) function H5Dget_type(d) bind(C, name='H5Dget_type')
      import :: c_int64_t
      integer(c_int64_t), value :: d
    end function
    integer(c_int64_t) function H5Dget_create_plist(d) bind(C, name='H5Dget_create_plist')
      import :: c_int64_t
      integer(c_int64_t), value :: d
    end function
    integer(c_int) function H5Sget_simple_extent_dims(s, dims, maxdims) bind(C, name='H5Sget_simple_extent_dims')
      import :: c_int, c_int64_t
      integer(c_int64_t), value :: s
      integer(c_int64_t), dimension(*) :: dims, maxdims
    end function
    integer(c_int) function H5Sclose(s) bind(C, name='H5Sclose')
      import :: c_int, c_int64_t
      integer(c_int64_t), value :: s
    end function
    integer(c_size_t) function H5Tget_size(t) bind(C, name='H5Tget_size')
      import :: c_size_t, c_int64_t
      integer(c_int64_t), value :: t
    end function
    integer(c_int) function H5Tget_class(t) bind(C, name='H5Tget_class')
      import :: c_int, c_int64_t
      integer(c_int64_t), value :: t
    end function
    integer(c_int) function H5Tclose(t) bind(C, name='H5Tclose')
      import :: c_int, c_int64_t
      integer(c_int64_t), value :: t
    end function
    integer(c_int) function H5Pget_chunk(p, maxnd, dims) bind(C, name='H5Pget_chunk')
      import :: c_int, c_int64_t
      integer(c_int64_t), value :: p
      integer(c_int), value :: maxnd
      integer(c_int64_t), dimension(*) :: dims
    end function
    integer(c_int) function H5Pclose(p) bind(C, name='H5Pclose')
      import :: c_int, c_int64_t
      integer(c_int64_t), value :: p
    end function
    integer(c_int) function H5Dset_extent(d, dims) bind(C, name='H5Dset_extent')
      import :: c_int, c_int64_t
      integer(c_int64_t), value :: d
      integer(c_int64_t), dimension(*), intent(in) :: dims
    end function
    integer(c_int) function H5Dwrite_chunk(d, dxpl, filters, offset, nbytes, buf) bind(C, name='H5Dwrite_chunk')
      import :: c_int, c_int64_t, c_int32_t, c_size_t, c_int8_t
      integer(c_int64_t), value :: d, dxpl
      integer(c_int32_t), value :: filters
      integer(c_int64_t), dimension(*), intent(in) :: offset
      integer(c_size_t), value :: nbytes
      integer(c_int8_t), dimension(*), intent(in) :: buf
    end function
    integer(c_int) function compress2(dest, destlen, src, srclen, level) bind(C, name='compress2')
      import :: c_int, c_long, c_int8_t
      integer(c_int8_t), dimension(*) :: dest
      integer(c_long) :: destlen
      integer(c_int8_t), dimension(*), intent(in) :: src
      integer(c_long), value :: srclen
      integer(c_int), value :: level
    end function
    integer(c_long) function compressBound(srclen) bind(C, name='compressBound')
      import :: c_long
      integer(c_long), value :: srclen
    end function
  end interface

contains

! ----------------------------------------------------------------------
  subroutine nc4w_setup(nper) ![
    ! Choose the writer ranks: up to nper per node, never world rank 0 (it
    ! writes the file) unless it is the only rank.
    implicit none
    integer(kind=4), intent(in) :: nper
    type(MPI_Comm) :: nodecomm
    integer(kind=4) :: lrank, lsize, ierr, i, n, has0, has0n, ne, idx, nsel, stride
    logical :: me
    logical, allocatable :: flags(:)

    call MPI_Comm_dup(ocean_grid_comm, comm, ierr)
    call MPI_Comm_size(comm, np, ierr)
    call MPI_Comm_split_type(comm, MPI_COMM_TYPE_SHARED, mynode, MPI_INFO_NULL, nodecomm, ierr)
    call MPI_Comm_rank(nodecomm, lrank, ierr)
    call MPI_Comm_size(nodecomm, lsize, ierr)
    has0 = merge(1, 0, mynode == 0)
    call MPI_Allreduce(has0, has0n, 1, MPI_INTEGER, MPI_MAX, nodecomm, ierr)
    call MPI_Comm_free(nodecomm, ierr)
    if (np == 1) then
      me = .true.
    else
      ne = lsize - has0n                   ! eligible ranks of my node (world rank 0 is local rank 0)
      idx = lrank - has0n                  ! my place among them (-1: rank 0)
      nsel = max(1, min(nper, ne))
      stride = max(1, ne / nsel)
      me = (idx >= 0 .and. mod(idx, stride) == 0 .and. idx / stride < nsel)
    endif
    allocate(flags(0:np-1))
    call MPI_Allgather(me, 1, MPI_LOGICAL, flags, 1, MPI_LOGICAL, comm, ierr)
    nw = count(flags)
    allocate(wrank(0:nw-1))
    n = 0
    do i = 0, np-1
      if (flags(i)) then
        wrank(n) = i
        if (i == mynode) wme = n
        n = n + 1
      endif
    enddo
    if (mynode == 0) write(*,'(1x,A,I0,A,I0,A)') 'nc4_chunk_write: ', nw, ' writer ranks (up to ',&
    &nper, ' per node) compress the netCDF-4 output chunks'

  end subroutine nc4w_setup !]
! ----------------------------------------------------------------------
  subroutine nc4w_def_chunking(ncid) ![
    ! Rank 0, in define mode of a new netCDF-4 file: give every gridded
    ! float or double record variable, dims (xi_*, eta_*, [s_*,] time), the
    ! chunks nc4w_write writes and shuffle + deflate.
    use netcdf
    implicit none
    integer(kind=4), intent(in) :: ncid
    integer(kind=4) :: nv, iv, nd, xtype, ierr, unlim, k, cy
    integer(kind=4) :: dimids(nf90_max_var_dims), dlen(nf90_max_var_dims), chunks(4)
    character(len=nf90_max_name) :: dname(nf90_max_var_dims), vname
    logical :: grid

    ierr = nf90_inquire(ncid, nVariables=nv, unlimitedDimId=unlim)
    do iv = 1, nv
      ierr = nf90_inquire_variable(ncid, iv, name=vname, xtype=xtype, ndims=nd, dimids=dimids)
      if (nd /= 3 .and. nd /= 4) cycle
      if ((xtype /= nf90_double .and. xtype /= nf90_float) .or. dimids(nd) /= unlim) cycle
      do k = 1, nd
        ierr = nf90_inquire_dimension(ncid, dimids(k), name=dname(k), len=dlen(k))
      enddo
      grid = (dname(1)(1:3) == 'xi_' .and. dname(2)(1:4) == 'eta_')
      if (nd == 4) grid = grid .and. dname(3)(1:2) == 's_'
      if (.not. grid) cycle
      if (nd == 4) then
        cy = min(nc4w_cy3, dlen(2))
        chunks = [dlen(1), cy, 1, 1]
      else
        cy = min(nc4w_cy2, dlen(2))
        chunks(1:3) = [dlen(1), cy, 1]
      endif
      ierr = nf90_def_var_chunking(ncid, iv, nf90_chunked, chunks(1:nd))
      if (ierr == nf90_noerr) ierr = nf90_def_var_deflate(ncid, iv, 1, 1, deflate_level)
      if (ierr /= nf90_noerr) then
        call error_log%check_netcdf_status(netcdf_status=ierr, context='nc4_chunk_write/nc4w_def_chunking',&
        &info='chunking/deflate of '//trim(vname))
      endif
    enddo

  end subroutine nc4w_def_chunking !]
! ----------------------------------------------------------------------
  subroutine nc4w_open(fname) ![
    ! All ranks: start writing the gridded variables of fname (closed in
    ! netCDF): rank 0 opens it with HDF5.
    implicit none
    character(len=*), intent(in) :: fname
    integer(kind=4) :: ok, ierr
    real(kind=8) :: t

    t_open = 0; t_sync = 0; t_pack = 0; t_a2a = 0; t_comp = 0; t_wait = 0; t_recv = 0; t_h5 = 0
    n_raw = 0; n_comp = 0; n_var = 0
    t_tot0 = MPI_Wtime()
    ok = 1
    if (mynode == 0) then
      t = MPI_Wtime()
      ierr = H5open()
      fid = H5Fopen(trim(fname)//c_null_char, H5F_ACC_RDWR, H5P_DEFAULT)
      if (fid < 0) then
        ok = 0
        call error_log%raise_from_rank(context='nc4_chunk_write/nc4w_open',&
        &info='HDF5 could not open '//trim(fname))
      endif
      t_open = t_open + MPI_Wtime() - t
    endif
    call error_log%abort_check()
    seq = 0
    pend = .false.
    nc4w_active = .true.

  end subroutine nc4w_open !]
! ----------------------------------------------------------------------
  subroutine nc4w_write(vname, nd, dlen, st, ct, a, n, irec) ![
    ! All ranks: write record irec of the gridded variable vname. My box is
    ! a(1:n) = the window st(1:nd) + ct(1:nd) - 1 of the global dims dlen
    ! (xi, eta[, level]), i fastest; 3-D boxes have all levels.
    implicit none
    character(len=*), intent(in) :: vname
    integer(kind=4), intent(in) :: nd, dlen(3), st(3), ct(3), irec
    integer(kind=8), intent(in) :: n
    real(kind=8), intent(in) :: a(n)

    type(geom_t) :: g
    integer(kind=4) :: ierr, ok(2), p, q, k, jc, j, jlo, jhi
    integer(kind=4), allocatable :: win(:,:), scnt(:), sdsp(:), rcnt(:), rdsp(:)
    integer(kind=8) :: c, c0, c1, nrow, pos, boff, ns, nr, nchq, chlen
    integer(c_int64_t) :: did
    real(kind=8) :: t
    real(kind=8), allocatable :: sbuf(:), rbuf(:)
    real(kind=8), allocatable, target :: band(:)

    seq = seq + 1
    g%nd = nd; g%gx = dlen(1); g%gy = dlen(2); g%irec = irec
    g%nl = 1
    if (nd == 3) g%nl = dlen(3)
    g%cy = min(merge(nc4w_cy3, nc4w_cy2, nd == 3), g%gy)
    g%ncy = (g%gy + g%cy - 1) / g%cy
    g%nch = int(g%nl, 8) * g%ncy
    chlen = int(g%cy, 8) * g%gx                      ! values per chunk

    ! rank 0: open and check the dataset, extend it to irec records; every
    ! rank learns its value size (ok(2))
    ok = [1, 8]
    if (mynode == 0) then
      t = MPI_Wtime()
      call open_dataset(vname, g, did, ok(1), ok(2))
      t_open = t_open + MPI_Wtime() - t
    endif
    t = MPI_Wtime()
    call MPI_Bcast(ok, 2, MPI_INTEGER, 0, comm, ierr)
    g%esize = ok(2)
    if (ok(1) /= 1) then
      call error_log%raise_global(context='nc4_chunk_write/nc4w_write', info='cannot write '//trim(vname)//&
      &' by direct chunk writes (see the HDF5 messages of rank 0)')
      call error_log%abort_check()
    endif

    ! rank 0: take in the compressed chunks of the previous variable
    if (mynode == 0 .and. wme < 0) then
      t_sync = t_sync + MPI_Wtime() - t
      call recv_pending()
      t = MPI_Wtime()
    endif

    ! 1. gather the rows of each chunk on its writer
    allocate(win(4, 0:np-1))
    call MPI_Allgather([st(1), ct(1), st(2), ct(2)], 4, MPI_INTEGER, win, 4, MPI_INTEGER, comm, ierr)
    t_sync = t_sync + MPI_Wtime() - t       ! waiting for the slowest rank (writers still compressing)
    t = MPI_Wtime()
    if (nd == 3 .and. n > 0 .and. (st(3) /= 1 .or. ct(3) /= g%nl)) then
      call error_log%raise_from_rank(context='nc4_chunk_write/nc4w_write', info='box without all levels: '//trim(vname))
    endif
    allocate(scnt(0:np-1), sdsp(0:np-1), rcnt(0:np-1), rdsp(0:np-1))
    scnt = 0; rcnt = 0
    do q = 0, nw-1
      call chunk_range(q, g, c0, c1)
      if (n > 0) scnt(wrank(q)) = int(ct(1) * rows_in(g, c0, c1, st(2), ct(2)))
    enddo
    if (wme >= 0) then
      call chunk_range(wme, g, c0, c1)
      do p = 0, np-1
        nrow = rows_in(g, c0, c1, win(3,p), win(4,p))
        if (win(2,p) * nrow >= huge(1_4)) call error_log%raise_from_rank(context='nc4_chunk_write/nc4w_write',&
        &info='a box part exceeds the int32 count of MPI_Alltoallv: '//trim(vname))
        rcnt(p) = int(win(2,p) * nrow)
      enddo
    endif
    sdsp(0) = 0; rdsp(0) = 0
    do p = 1, np-1
      sdsp(p) = sdsp(p-1) + scnt(p-1)
      rdsp(p) = rdsp(p-1) + rcnt(p-1)
    enddo
    if (sum(int(scnt, 8)) >= huge(1_4) .or. sum(int(rcnt, 8)) >= huge(1_4)) then
      call error_log%raise_from_rank(context='nc4_chunk_write/nc4w_write',&
      &info='a send or receive buffer exceeds the int32 displacements of MPI_Alltoallv: '//trim(vname))
    endif
    call error_log%abort_check()
    ns = sum(int(scnt, 8)); nr = sum(int(rcnt, 8))
    allocate(sbuf(max(ns, 1_8)), rbuf(max(nr, 1_8)))
    pos = 0
    if (n > 0) then
      do q = 0, nw-1
        call chunk_range(q, g, c0, c1)
        do c = c0, c1-1
          k = int(c / g%ncy); jc = int(mod(c, int(g%ncy, 8)))
          jlo = max(jc*g%cy, st(2)-1); jhi = min(jc*g%cy + g%cy, g%gy, st(2)-1+ct(2)) - 1
          do j = jlo, jhi
            boff = (int(k, 8) * ct(2) + (j - (st(2)-1))) * ct(1)
            sbuf(pos+1:pos+ct(1)) = a(boff+1:boff+ct(1))
            pos = pos + ct(1)
          enddo
        enddo
      enddo
    endif
    t_pack = t_pack + MPI_Wtime() - t
    t = MPI_Wtime()
    call MPI_Alltoallv(sbuf, scnt, sdsp, MPI_DOUBLE_PRECISION, rbuf, rcnt, rdsp, MPI_DOUBLE_PRECISION, comm, ierr)
    t_a2a = t_a2a + MPI_Wtime() - t
    deallocate(sbuf)

    if (wme >= 0) then
      t = MPI_Wtime()
      call chunk_range(wme, g, c0, c1)
      nchq = c1 - c0
      allocate(band(max(nchq * chlen, 1_8)))
      band = fillv
      pos = 0
      do p = 0, np-1
        if (rcnt(p) == 0) cycle
        do c = c0, c1-1
          k = int(c / g%ncy); jc = int(mod(c, int(g%ncy, 8)))
          jlo = max(jc*g%cy, win(3,p)-1); jhi = min(jc*g%cy + g%cy, g%gy, win(3,p)-1+win(4,p)) - 1
          do j = jlo, jhi
            boff = ((c - c0) * g%cy + (j - jc*g%cy)) * g%gx + (win(1,p) - 1)
            band(boff+1:boff+win(2,p)) = rbuf(pos+1:pos+win(2,p))
            pos = pos + win(2,p)
          enddo
        enddo
      enddo
      t_pack = t_pack + MPI_Wtime() - t
      deallocate(rbuf)

      ! 2. shuffle and compress my chunks
      t = MPI_Wtime()
      call compress_chunks(band, nchq, chlen, g%esize)
      t_comp = t_comp + MPI_Wtime() - t
      n_raw = n_raw + nchq * chlen * g%esize
      deallocate(band)
    endif

    ! 3. rank 0 writes the previous variable while the writers compress this
    !    one; the writers send theirs (rank 0 receives it in the next call)
    if (mynode == 0) then
      call write_pending()
      pend = .true.; pend_recvd = .false.; pend_g = g; pend_did = did; pend_name = vname
      if (wme >= 0) then                      ! the only rank: write now
        call recv_pending()
        call write_pending()
      endif
    elseif (wme >= 0) then
      t = MPI_Wtime()
      call post_sends(nchq)
      t_wait = t_wait + MPI_Wtime() - t
    endif
    n_var = n_var + 1

  end subroutine nc4w_write !]
! ----------------------------------------------------------------------
  subroutine nc4w_close ![
    ! All ranks: finish the writes; rank 0 closes the HDF5 file. Prints the
    ! times (rank 0's open/receive/write, the writers' maximum pack/compress).
    implicit none
    integer(kind=4) :: ierr, ok
    real(kind=8) :: t, tw(5), twmax(5), tt
    integer(kind=8) :: nb(2), nbs(2)

    ok = 1
    if (mynode == 0) then
      call recv_pending()
      call write_pending()
      t = MPI_Wtime()
      if (H5Fclose(fid) < 0) then
        ok = 0
        call error_log%raise_from_rank(context='nc4_chunk_write/nc4w_close', info='H5Fclose failed')
      endif
      fid = -1
      t_h5 = t_h5 + MPI_Wtime() - t
    elseif (wme >= 0) then
      t = MPI_Wtime()
      if (nsreq > 0) call MPI_Waitall(nsreq, sreq(1:nsreq), MPI_STATUSES_IGNORE, ierr)
      nsreq = 0
      if (allocated(sbytes)) deallocate(sbytes)
      if (allocated(ssizes)) deallocate(ssizes)
      t_wait = t_wait + MPI_Wtime() - t
    endif
    nc4w_active = .false.
    call error_log%abort_check()
    tt = MPI_Wtime() - t_tot0
    tw = [t_pack, t_a2a, t_comp, t_wait, t_sync]
    call MPI_Reduce(tw, twmax, 5, MPI_DOUBLE_PRECISION, MPI_MAX, 0, comm, ierr)
    nb = [n_raw, n_comp]
    call MPI_Reduce(nb, nbs, 2, MPI_INTEGER8, MPI_SUM, 0, comm, ierr)
    if (mynode == 0) then
      write(*,'(1x,A,I0,A,F8.2,A,F8.2,A,F8.3)') 'nc4_chunk_write: ', n_var, ' variables, raw ',&
      &nbs(1)/1.e6_8, ' MB, compressed ', nbs(2)/1.e6_8, ' MB, ratio ', real(nbs(1),8)/max(nbs(2),1_8)
      write(*,'(1x,A,9(A,F8.3))') 'nc4_chunk_write [s]:', ' total ', tt, ' | max over ranks: pack ', twmax(1),&
      &' alltoallv ', twmax(2), ' compress ', twmax(3), ' send-wait ', twmax(4), ' sync-wait ', twmax(5),&
      &' | rank 0: h5 open/extend ', t_open,&
      &' recv ', t_recv, ' H5Dwrite_chunk+close ', t_h5
    endif

  end subroutine nc4w_close !]
! ----------------------------------------------------------------------
  subroutine chunk_range(q, g, c0, c1) ![
    ! chunks c0 .. c1-1 (c = level*ncy + row chunk, 0-based) of writer q
    implicit none
    integer(kind=4), intent(in) :: q
    type(geom_t), intent(in) :: g
    integer(kind=8), intent(out) :: c0, c1
    c0 = (int(q, 8) * g%nch) / nw
    c1 = (int(q + 1, 8) * g%nch) / nw
  end subroutine chunk_range !]
! ----------------------------------------------------------------------
  integer(kind=8) function rows_in(g, c0, c1, js, nj) result(nr)
    ! rows (level, j) of chunks c0 .. c1-1 whose j (1-based) is in js .. js+nj-1
    implicit none
    type(geom_t), intent(in) :: g
    integer(kind=8), intent(in) :: c0, c1
    integer(kind=4), intent(in) :: js, nj
    integer(kind=8) :: c
    integer(kind=4) :: jc, jlo, jhi
    nr = 0
    if (nj <= 0) return
    do c = c0, c1-1
      jc = int(mod(c, int(g%ncy, 8)))
      jlo = max(jc*g%cy, js-1); jhi = min(jc*g%cy + g%cy, g%gy, js-1+nj) - 1
      if (jhi >= jlo) nr = nr + jhi - jlo + 1
    enddo
  end function rows_in
! ----------------------------------------------------------------------
  subroutine compress_chunks(band, nchq, chlen, esize) ![
    ! Writer: shuffle and deflate each chunk of band into the send buffers
    ! (cbytes / csizes, kept until post_sends hands them to MPI). esize 4:
    ! the values are first rounded to float as netCDF/PnetCDF does (to the
    ! float fill value beyond the float range).
    implicit none
    real(kind=8), intent(in), target :: band(:)
    integer(kind=8), intent(in) :: nchq, chlen
    integer(kind=4), intent(in) :: esize
    integer(kind=8) :: ic, e, pos, nbytes
    integer(c_long) :: bound, dlen
    integer(kind=1), pointer :: src(:,:)
    integer(kind=1), allocatable :: shuf(:,:)
    real(kind=4), allocatable, target :: f4(:)
    real(kind=8) :: x
    integer(c_int) :: rc

    nbytes = chlen * esize
    bound = compressBound(int(nbytes, c_long))
    if (allocated(cbytes)) deallocate(cbytes)
    if (allocated(csizes)) deallocate(csizes)
    allocate(cbytes(max(nchq * bound, 1_8)), csizes(max(nchq, 1_8)))
    allocate(shuf(chlen, esize))
    if (esize == 4) allocate(f4(chlen))
    pos = 0
    do ic = 0, nchq-1
      if (esize == 4) then
        do e = 1, chlen
          x = band(ic*chlen + e)
          if (x > fltmax .or. x < -fltmax) then
            f4(e) = fillf
          else
            f4(e) = real(x, 4)
          endif
        enddo
        call c_f_pointer(c_loc(f4(1)), src, [4_8, chlen])
      else
        call c_f_pointer(c_loc(band(ic*chlen + 1)), src, [8_8, chlen])
      endif
      do e = 1, chlen                           ! byte shuffle: byte b of every value together
        shuf(e, 1:esize) = src(1:esize, e)
      enddo
      dlen = bound
      rc = compress2(cbytes(pos+1:), dlen, shuf, int(nbytes, c_long), int(deflate_level, c_int))
      if (rc /= 0) call error_log%raise_from_rank(context='nc4_chunk_write/compress_chunks', info='compress2 failed')
      csizes(ic+1) = dlen
      pos = pos + dlen
    enddo
    ncbytes = pos
    n_comp = n_comp + pos

  end subroutine compress_chunks !]
! ----------------------------------------------------------------------
  subroutine post_sends(nchq) ![
    ! Writer: wait for the sends of the previous variable, then send this
    ! variable's chunk sizes and bytes (in pieces of at most 1 GiB) to rank 0
    implicit none
    integer(kind=8), intent(in) :: nchq
    integer(kind=4) :: ierr, npc, ip
    integer(kind=8) :: off, len

    if (nsreq > 0) call MPI_Waitall(nsreq, sreq(1:nsreq), MPI_STATUSES_IGNORE, ierr)
    nsreq = 0
    if (nchq == 0) return
    if (allocated(sbytes)) deallocate(sbytes)
    if (allocated(ssizes)) deallocate(ssizes)
    call move_alloc(cbytes, sbytes)
    call move_alloc(csizes, ssizes)
    npc = int((ncbytes + piece - 1) / piece)
    if (allocated(sreq)) then
      if (size(sreq) < npc + 1) deallocate(sreq)
    endif
    if (.not. allocated(sreq)) allocate(sreq(npc + 1))
    call MPI_Isend(ssizes, int(nchq), MPI_INTEGER8, 0, 1, comm, sreq(1), ierr)
    nsreq = 1
    do ip = 1, npc
      off = (ip - 1) * piece
      len = min(piece, ncbytes - off)
      call MPI_Isend(sbytes(off+1:off+len), int(len), MPI_BYTE, 0, 2, comm, sreq(ip+1), ierr)
      nsreq = nsreq + 1
    enddo

  end subroutine post_sends !]
! ----------------------------------------------------------------------
  subroutine recv_pending ![
    ! Rank 0: receive the compressed chunks of the pending variable from every
    ! writer (sizes first, then the bytes of all writers at once)
    implicit none
    integer(kind=4) :: q, ierr, npc, ip, nr
    integer(kind=8) :: c0, c1, tot, off, len, base
    type(MPI_Request), allocatable :: rq(:)
    real(kind=8) :: t

    if (.not. pend .or. pend_recvd) return
    t = MPI_Wtime()
    associate (g => pend_g)
      allocate(pend_sz(max(g%nch, 1_8)))
      if (wrank(0) == mynode) then              ! the only rank: its own buffers
        pend_sz(1:g%nch) = csizes(1:g%nch)
        call move_alloc(cbytes, pend_buf)
      else
        do q = 0, nw-1
          call chunk_range(q, g, c0, c1)
          if (c1 > c0) call MPI_Recv(pend_sz(c0+1:c1), int(c1-c0), MPI_INTEGER8, wrank(q), 1, comm,&
          &                          MPI_STATUS_IGNORE, ierr)
        enddo
        tot = sum(pend_sz(1:g%nch))
        allocate(pend_buf(max(tot, 1_8)), rq(nw * (tot / piece + 2)))
        nr = 0
        base = 0
        do q = 0, nw-1
          call chunk_range(q, g, c0, c1)
          if (c1 == c0) cycle
          tot = sum(pend_sz(c0+1:c1))
          npc = int((tot + piece - 1) / piece)
          do ip = 1, npc
            off = (ip - 1) * piece
            len = min(piece, tot - off)
            nr = nr + 1
            call MPI_Irecv(pend_buf(base+off+1:base+off+len), int(len), MPI_BYTE, wrank(q), 2, comm, rq(nr), ierr)
          enddo
          base = base + tot
        enddo
        call MPI_Waitall(nr, rq(1:nr), MPI_STATUSES_IGNORE, ierr)
      endif
    end associate
    pend_recvd = .true.
    t_recv = t_recv + MPI_Wtime() - t

  end subroutine recv_pending !]
! ----------------------------------------------------------------------
  subroutine write_pending ![
    ! Rank 0: write the received chunks of the pending variable with
    ! H5Dwrite_chunk and close its dataset
    implicit none
    integer(kind=4) :: k, jc, ierr
    integer(kind=8) :: c, pos
    integer(c_int64_t) :: offs(4)
    real(kind=8) :: t

    if (.not. pend) return
    if (.not. pend_recvd) call recv_pending()
    t = MPI_Wtime()
    associate (g => pend_g)
      pos = 0
      do c = 0, g%nch-1
        k = int(c / g%ncy); jc = int(mod(c, int(g%ncy, 8)))
        if (g%nd == 3) then
          offs = [int(g%irec - 1, c_int64_t), int(k, c_int64_t), int(jc, c_int64_t) * g%cy, 0_c_int64_t]
        else
          offs(1:3) = [int(g%irec - 1, c_int64_t), int(jc, c_int64_t) * g%cy, 0_c_int64_t]
        endif
        if (H5Dwrite_chunk(pend_did, H5P_DEFAULT, 0_c_int32_t, offs, int(pend_sz(c+1), c_size_t),&
        &                  pend_buf(pos+1:)) < 0) then
          call error_log%raise_from_rank(context='nc4_chunk_write/write_pending', info='H5Dwrite_chunk failed for '//&
          &trim(pend_name))
          exit
        endif
        pos = pos + pend_sz(c+1)
      enddo
    end associate
    ierr = H5Dclose(pend_did)
    deallocate(pend_sz, pend_buf)
    pend = .false.; pend_recvd = .false.
    t_h5 = t_h5 + MPI_Wtime() - t

  end subroutine write_pending !]
! ----------------------------------------------------------------------
  subroutine open_dataset(vname, g, did, ok, esize) ![
    ! Rank 0: open vname, check its dims, chunks and type (float or double:
    ! esize 4 or 8) against g, and extend it to g%irec records
    implicit none
    character(len=*), intent(in) :: vname
    type(geom_t), intent(in) :: g
    integer(c_int64_t), intent(out) :: did
    integer(kind=4), intent(out) :: ok, esize
    integer(c_int64_t) :: sid, tid, pid, dims(4), maxd(4), cdims(4), want(4), wantc(4)
    integer(c_int) :: nd, ncd, rc
    integer(kind=4) :: r

    ok = 0
    esize = 8
    r = g%nd + 1
    did = H5Dopen2(fid, trim(vname)//c_null_char, H5P_DEFAULT)
    if (did < 0) return
    sid = H5Dget_space(did)
    nd = H5Sget_simple_extent_dims(sid, dims, maxd)
    rc = H5Sclose(sid)
    tid = H5Dget_type(did)
    pid = H5Dget_create_plist(did)
    ncd = H5Pget_chunk(pid, 4_c_int, cdims)
    rc = H5Pclose(pid)
    if (g%nd == 3) then
      want(2:4) = [g%nl, g%gy, g%gx]; wantc(1:4) = [1, 1, g%cy, g%gx]
    else
      want(2:3) = [g%gy, g%gx];       wantc(1:3) = [1, g%cy, g%gx]
    endif
    esize = int(H5Tget_size(tid), 4)
    if (nd /= r .or. ncd /= r .or. H5Tget_class(tid) /= H5T_FLOAT .or. (esize /= 4 .and. esize /= 8)) then
      write(*,*) 'nc4_chunk_write: unexpected rank/type of ', trim(vname), nd, ncd
    elseif (any(dims(2:r) /= want(2:r)) .or. any(cdims(1:r) /= wantc(1:r))) then
      write(*,*) 'nc4_chunk_write: unexpected dims/chunks of ', trim(vname), dims(1:r), cdims(1:r)
    else
      ok = 1
    endif
    rc = H5Tclose(tid)
    if (ok == 1 .and. dims(1) < g%irec) then
      dims(1) = g%irec
      if (H5Dset_extent(did, dims) < 0) ok = 0
    endif

  end subroutine open_dataset !]

#else
  implicit none
#endif /* PARALLEL_IO */
end module nc4_chunk_write
