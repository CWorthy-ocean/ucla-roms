
      ! INFO:  ![
      !
      !  Tool to join output files of particle tracking module.
      !
      !  Initial tool development - Devin Dollery & Jereon Molemaker - 2022 March
      !
      !  The program is called 'particle_join'. It gets most of its variables
      !  and subroutines from the particle_join_mod module. It uses some
      !  utility joining routines from the ncjoin_mod module.
      !
      !  METHOD:
      !  - PART 1: Confirm all input files are correct and related to each other (same as ncjoin)
      !  - PART 2: Verify all variables and dimensions in input files (same as ncjoin)
      !  - PART 3: Create list of unique particles:
      !              for A) each sub-domain, and B) entire global domain
      !              by reading and parsing all input partitioned files.
      !              (Due to exchanges between sub-domains there will be some repeated particles in
      !               adjacent sub-domains. Don't double count in global unique list.)
      !  - PART 4: Create joined output file with known number of global unique particles.
      !              Use a fixed (not unlimited) time dimension, since the time records can be written
      !              out of order. E.g. Particle moving westward, recs 1 & 2 in node1, recs 3 & 4 in
      !              node0. But node0 will be written first.
      !              Also, fixed time-dimension is better for parallel writes, if we do that in future.
      !  - PART 5: Write particles one sub-domain at a time:
      !              Read in sub-domain data.
      !              Transfer all (non-ordered) particle input data into particle sorted output array.
      !              Write one particle at a time for continuous timesteps (since particle may not
      !              exist in sub-domain for all timesteps due to movement).
      !
      !  - PART 6: Compress file?
      !
      !  CONSIDERATIONS:
      !
      !    Joining particles requires many small writes to the output file.
      !    Compression for small writes is very inefficient, since the chunk
      !    of data needs to be uncompressed each time it is written to.
      !    Hence, don't use compression, rather compress all at the end if desired.
      !
      !    Assumption is that individual writes to file are far worse than extra parsing of data.
      !    We realized writing with compression is way too slow.
      !    This means we can't have a max_number multiple sized file and rely on compression.
      !    Rather, we will first parse all sub-domains and create a list of unique particle numbers,
      !    sorted for quicker searching.
      !    Then can create output file with exact total number of particles.
      !    Write all particles.
      !    Compress all at very end if even desired.
      !
      ! MISC:
      !
      !    large number of particle tags represented as real's requires double precision
      !    real's to capture enough signficant figures. This is done by the 'mpc' program,
      !    probably better to do this by a compiler directive in future.
      !
      ! Long term fixes:
      !  - ....
      !]

![ CPP DEFS:
! Note: these cppdefs work for both module particle_join_mod and program
!       particle_join, because they are in the same file. Also, make
!       sure these are consistent with the cppdefs set in ncjoin_mod.
! Document program execution time:
#define TIMING
! Verbose terminal output:
c--#define VERBOSE
!]

      module particle_join_mod

      use ncjoin_mod
      use mpi
      use netcdf
      implicit none

      ! PARTICLES:
      integer :: p, glob_n_ptags, cnt_rec, rec_str
      integer :: npart                                               ! buffer size of the particle array in the read in node
      integer :: ivar_time, ivar_part                                ! catalog indices of 'ocean_time' and 'particles'
      integer :: pdim                                                ! dimension id of the particle buffer ('npart')
      integer :: out_ptag, out_part                                  ! ids of 'ptag' and 'particles' in the joined file
      real    :: no_rec_val = -1.0e-20

      integer,allocatable,dimension(:)  :: loc_n_ptags               ! local number of unique particles
      real,allocatable,dimension(:,:,:) :: p_in                      ! particles read in from 1 node. May change to one timestep
      real,allocatable,dimension(:,:,:) :: p_out                     ! output one particle at a time, but all records, for fewer writes
      real,allocatable,dimension(:)     :: glob_ptags                ! list of all unique ptags globally
      logical(kind=1),allocatable,dimension(:,:) :: written          ! (tag, record) written: a second write is an error

      ! use a derived type for sub-domain arrays with list of unique particle tags.
      ! this way you don't have to allocate a 2D array big enough to capture sub-domain
      ! list of longest array rather only allocate array large enough for each sub-domain.
      type arrays_1d
        real,allocatable,dimension(:) :: arr
      end type arrays_1d
      type(arrays_1d), allocatable :: loc_ptags(:)

      contains

! ---------------------------------------------------------------------
      subroutine particle_check_args  ![
      ! ensure reasonable number of arguements used,
      ! if not give usage instructions.
      implicit none

      if(nargs < 1) then                                               ! no file names
        write(*,'(/1x,A//10x,A)') 'Correct usage of particle_join:',
     &    'particle_join      sample_part.00000.*.nc'
        write(*,'(1x,A/10x,A/)') 'or',
     &    'particle_join  -d  sample_part.00000.*.nc'
        write (*,'(/1x,A//1x,A/1x,A/)')
     &    'where -d deletes the partial files.',
     &    'This tool joins partial files of particle tracking',
     &    'result files created by a ROMS simulation.'

        stop 1
      endif

      end subroutine particle_check_args  !]

! ----------------------------------------------------------------------
      subroutine particle_find_vars  ![
      ! find 'ocean_time' and 'particles' in the catalog, and check that
      ! every partial file holds particles(time, seven, npart) (netCDF
      ! order) with as many records as the first file.
      implicit none

      ! local
      integer :: nd, pdims(maxdims)

      ivar_time=0; ivar_part=0
      do i=1,nvars
        lvar=lenstr(vname(i))
        if (vname(i)(1:lvar) == 'ocean_time') ivar_time=i
        if (vname(i)(1:lvar) == 'particles')  ivar_part=i
      enddo
      if (ivar_time==0 .or. ivar_part==0) then
        write(*,'(/8x,2A/)') '### ERROR: the files have no ',
     &    '''ocean_time'' or no ''particles'' variable.'
        mayday=.true.; return
      endif

      i=ivar_time                                          ! read_write_non_partitioned_var copies it
      ierr=nf90_inquire_variable(ncid(0), vid(i,0), xtype=vartype(i),
     &                           ndims=vdims(i), dimids=dimids(:,i))
      if (ierr /= nf90_noerr .or. vdims(i) /= 1) then
        nd=0
      else
        nd=dimids(1,i)
      endif
      if (nd /= unlimdimid) then
        lncn=lenstr(ncname(0))
        write(*,'(/8x,3A/)') '### ERROR: ''ocean_time'' in ''',
     &    ncname(0)(1:lncn), ''' is not a time series.'
        mayday=.true.; return
      endif

      tsize=dimsize(unlimdimid,0)                          ! records (the joined file has a fixed time dimension)
      do node=0,nnodes-1
        lncn=lenstr(ncname(node))
        ierr=nf90_inquire_variable(ncid(node), vid(ivar_part,node),
     &                             ndims=nd, dimids=pdims)
        if (ierr /= nf90_noerr) nd=0
        if (nd == 3) then
          if (node == 0) pdim=pdims(1)                     ! the particle buffer dimension
          if (pdims(1) /= pdim) nd=0
          if (pdims(3) /= unlimdimid) nd=0
          if (dimsize(pdims(2),node) /= 7) nd=0
        endif
        if (nd /= 3) then
          write(*,'(/8x,3A/8x,A/)') '### ERROR: ''', ncname(node)(1:lncn),
     &      ''' has no variable particles(time, seven, npart)',
     &      'like the first file of the set.'
          mayday=.true.; return
        endif
        if (dimsize(unlimdimid,node) /= tsize) then
          write(*,'(/8x,3A,I0,A/8x,A,I0,A/)') '### ERROR: ''',
     &      ncname(node)(1:lncn), ''' has ', dimsize(unlimdimid,node),
     &      ' records,', 'the first file of the set ', tsize, '.'
          mayday=.true.; return
        endif
      enddo

      end subroutine particle_find_vars  !]

! ----------------------------------------------------------------------
      subroutine particle_list_unique_particles  ![
      ! create sub-domain list and global list of unique particles,
      ! can then create joined file with this.
      !
      ! read in entire particle array for sub-domain, collect the tags
      ! of every record, sort them and drop repeats: the local list of
      ! the sub-domain, kept for particle_write. A particle that visits
      ! several sub-domains is in several local lists; the global list is
      ! all local lists together, sorted, without repeats.
      implicit none

      ! local
      integer                       :: cnt_p, n
      real,dimension(:),allocatable :: tmp_ptags

      if (allocated(loc_ptags))   deallocate(loc_ptags)    ! from the previous set of files
      if (allocated(loc_n_ptags)) deallocate(loc_n_ptags)
      if (allocated(glob_ptags))  deallocate(glob_ptags)
      allocate(   loc_ptags(0:nnodes-1) )                  ! list of local (sub-domain) unique particles
      allocate( loc_n_ptags(0:nnodes-1) )                  ! local number of unique particles

      i=ivar_part
      do node=0,nnodes-1                                   ! loop over all input sub-domains

        if(my_rank==0) write(*,'(16x,A,I4)')
     &    'Pre-processing of particles in node =', node

        npart = dimsize(pdim,node)                         ! buffer size: rows past the particles of a record
        if (allocated(p_in)) deallocate(p_in)              ! hold the fill value
        allocate( p_in(npart,7,tsize) )

        ierr=nf90_get_var(ncid(node), vid(i,node), p_in )  ! read in full array (may want to do per t-step for memory efficiency in future):
        if (ierr /= nf90_noerr) then
          lncn=lenstr(ncname(node))
          write(*,'(/8x,3A/8x,A/)') '### ERROR: cannot read ',
     &      '''particles'' from ''', ncname(node)(1:lncn)//'''.',
     &      nf90_strerror(ierr)
          mayday=.true.; return
        endif

        ! TAGS OF ALL RECORDS (a sub-domain can see more particles over
        ! the records than its buffer holds at once):
        if (allocated(tmp_ptags)) deallocate(tmp_ptags)
        allocate( tmp_ptags( npart*tsize ) )
        cnt_p=0
        do rec=1,tsize
          do p=1,npart
            if (p_in(p,1,rec) < 1.0e30) then               ! valid tag (tag indx=1) < less than fill value
              cnt_p=cnt_p+1
              tmp_ptags(cnt_p) = p_in(p,1,rec)
            else
              exit                                         ! extent of particles for this record
            endif
          enddo    ! nparts
        enddo      ! recs
        call sort_unique( tmp_ptags, cnt_p )

        loc_n_ptags(node)=cnt_p                            ! store number of unique tags for sub-domain
        allocate( loc_ptags(node)%arr( cnt_p ) )
        loc_ptags(node)%arr = tmp_ptags(1:cnt_p)           ! store list of unique tags for sub-domain
      enddo        ! <- nodes

      n=sum(loc_n_ptags)                                   ! ALL LOCAL LISTS -> GLOBAL LIST:
      if (allocated(tmp_ptags)) deallocate(tmp_ptags)
      allocate( tmp_ptags(n) )
      n=0
      do node=0,nnodes-1
        tmp_ptags(n+1:n+loc_n_ptags(node)) = loc_ptags(node)%arr
        n=n+loc_n_ptags(node)
      enddo
      call sort_unique( tmp_ptags, n )
      glob_n_ptags=n
      allocate( glob_ptags( glob_n_ptags ) )               ! exact size
      glob_ptags=tmp_ptags(1:glob_n_ptags)
      deallocate(tmp_ptags)
      if(my_rank==0) write(*,'(16x,A,I0)')                ! 0 (all particles left the domain):
     &    'Number of particles = ', glob_n_ptags           ! 'tag' is then an empty unlimited dimension

      end subroutine particle_list_unique_particles  !]

! ----------------------------------------------------------------------
      subroutine particle_create_joined_file  ![
      ! create joined particle file
      ! input files the particle outputs not in order,
      ! output file dimensions therefore different,
      ! hence hard-coding of output file dimensions here
      implicit none

      ! local
      integer                      :: ia, nat
      character(len=nf90_max_name) :: attname

      call create_joined_empty_file
      if(mayday) return

      call copy_global_attributes
      if(mayday) return

      ierr=nf90_def_dim (nctarg, 'six',  6,           dimid(1))      ! define dimensions:
      if (ierr == nf90_noerr)
     &  ierr=nf90_def_dim (nctarg, 'tag', glob_n_ptags, dimid(2))
      if (ierr == nf90_noerr)                                        ! normally time is unlimited dimension (size=0 here),
     &  ierr=nf90_def_dim (nctarg, 'time', tsize,       dimid(3))    ! but we will write out of sequence so need known time dimension size
                                                                     ! dimsize(unlimdimid,0) = time recs
      ! Define variables & atts:
      if (ierr == nf90_noerr)
     &  ierr=nf90_def_var (nctarg, 'ocean_time', NF90_DOUBLE, dimid(3),
     &                     varid(ivar_time),                         ! read_write_non_partitioned_var writes varid(i)
     &                     deflate_level=deflate_level, shuffle=shuffle)
      if (ierr == nf90_noerr)
     &  ierr=nf90_def_var (nctarg, 'ptag',       NF90_DOUBLE, dimid(2),
     &                     out_ptag,
     &                     deflate_level=deflate_level, shuffle=shuffle)
      if (ierr == nf90_noerr)
     &  ierr=nf90_def_var (nctarg, 'particles',  NF90_DOUBLE, dimid(1:3),
     &                     out_part,
     &                     deflate_level=deflate_level, shuffle=shuffle)

      nat=0                                                          ! attributes: those of ocean_time, and long names
      if (ierr == nf90_noerr)
     &  ierr=nf90_inquire_variable(ncid(0), vid(ivar_time,0), natts=nat)
      do ia=1,nat
        if (ierr == nf90_noerr)
     &    ierr=nf90_inq_attname(ncid(0), vid(ivar_time,0), ia, attname)
        if (ierr == nf90_noerr)
     &    ierr=nf90_copy_att(ncid(0), vid(ivar_time,0), trim(attname),
     &                       nctarg, varid(ivar_time))
      enddo
      if (ierr == nf90_noerr)
     &  ierr=nf90_put_att(nctarg, out_ptag, 'long_name', 'particle tag')
      if (ierr == nf90_noerr)
     &  ierr=nf90_put_att(nctarg, out_part, 'long_name', 'x/y/z/u/v/w')
      if (ierr == nf90_noerr)                                        ! records without the particle: readers
     &  ierr=nf90_put_att(nctarg, out_part, '_FillValue',            ! such as xarray mask them
     &                    nf90_fill_double)

      if (ierr == nf90_noerr) ierr=nf90_enddef (nctarg)              ! leave definition mode
      if (ierr /= nf90_noerr) then
        write(*,'(/8x,3A/8x,A/)') '### ERROR: cannot define ',
     &    'the joined file ''', nctargname(1:ltrg)//'''.',
     &    nf90_strerror(ierr)
        mayday=.true.; return
      endif

# ifdef VERBOSE
      if(my_rank==0) write(*,'(/1x,A)') 'Leaving definition mode.'
# endif

#ifdef TIMING
      nclk=3-nclk
      call system_clock (iclk(nclk), clk_rate,clk_max)
      inc_clk=iclk(nclk)-iclk(3-nclk)
      net_fcrt_clk=net_fcrt_clk+inc_clk                              ! timing for file creation
#endif

      end subroutine particle_create_joined_file  !]

! ----------------------------------------------------------------------
      subroutine particle_write  ![
      ! write all particles from sub-domain into global output file
      !
      ![per sub-domain, populate p_out array which is sorted by all unique particles in sub-domain.
      ! next, write one particle by writing continuous time-records where possible (as particle
      ! can move in and out of domains).
      ! once all tags complete, move on to next sub-domain. !]
      implicit none

      ! local
      integer :: indx, low_indx
                                                           ! each (tag, record) may be written once: a
      if (allocated(written)) deallocate(written)          ! particle in two places in a record would
      allocate( written(glob_n_ptags,tsize) )              ! otherwise leave the last one written
      written=.false.
                                                           ! write all  particle tags in one go:
      ierr=nf90_put_var(nctarg, out_ptag, glob_ptags )
      if (ierr /= nf90_noerr) then
        write(*,'(/8x,A/8x,A/)') '### ERROR: cannot write ''ptag''.',
     &    nf90_strerror(ierr)
        mayday=.true.; return
      endif

      i=ivar_part
      do node=0,nnodes-1                                   ! loop over all input sub-domains

# ifdef TIMING
        nclk=3-nclk
        call system_clock (iclk(nclk), clk_rate,clk_max)
        inc_clk=iclk(nclk)-iclk(3-nclk)
        net_gray_clk=net_gray_clk+inc_clk
# endif

        if(my_rank==0) write(*,'(16x,A,I4)')
     &    'Assembly of particles in node =', node

        npart = dimsize(pdim,node)                         ! buffer size of particle array
        if (allocated(p_out)) deallocate(p_out)
        allocate( p_out(6,loc_n_ptags(node),tsize) )       ! don't need tag each time, hence 1-6 not 1-7 dim size
        p_out = no_rec_val                                 ! catch value for non-continuous times (could improve this)
        if (allocated(p_in))  deallocate(p_in)             ! array for read in particles. might not be big enough
        allocate( p_in(npart,7,tsize) )                    ! for next node, reallocate rather

        ! POPULATE OUTPUT ARRAY for all read in particles:
        ! might want to do for one tag at a time so that not continually looking up indx in array?
        ierr=nf90_get_var(ncid(node), vid(i,node), p_in )
        if (ierr /= nf90_noerr) then
          lncn=lenstr(ncname(node))
          write(*,'(/8x,3A/8x,A/)') '### ERROR: cannot read ',
     &      '''particles'' from ''', ncname(node)(1:lncn)//'''.',
     &      nf90_strerror(ierr)
          mayday=.true.; return
        endif

        do rec=1,tsize
          do p=1,npart
            if (p_in(p,1,rec) < 1.0e30) then               ! valid tag (indx 1) < less than fill value +E36
                                                           ! need to find local index to populate local array p_out array
              ! here p_in tags not sorted so must serch from low_bound=1
              ! motivation to sort p_in online in roms rather!
              call lookup_index( loc_ptags(node)%arr, p_in(p,1,rec), loc_n_ptags(node), indx )
              if (indx == 0) then
                call particle_tag_error( p_in(p,1,rec), 0, 'particles of' )
                return
              endif
              if (p_out(1,indx,rec) /= no_rec_val) then     ! twice in this file's record
                call particle_tag_error( p_in(p,1,rec), rec, '' )
                return
              endif
              p_out(:,indx,rec) = p_in(p,2:7,rec)          ! store new particle tag in list of known particles
            else
              exit                                         ! extent of particles for this record
            endif
          enddo    ! nparts
        enddo      ! recs
!        print *, 'p_out=',p_out

# ifdef TIMING
        net_read_size=net_read_size+size
        nclk=3-nclk
        call system_clock (iclk(nclk),clk_rate,clk_max)
        inc_clk=iclk(nclk)-iclk(3-nclk)
        net_read_clk=net_read_clk+inc_clk
# endif

        start_out=1                                        ! set default of 1
        count_out=1                                        ! set default of 1
        count_out(1)=6                                     ! always 1:6 in size

        ! WRITE ONE PARTICLE AT A TIME:
        low_indx=1                                         ! set low bound of index lookup
        do p=1,loc_n_ptags(node)                           ! find particles index in global array
          call lookup_index( glob_ptags, loc_ptags(node)%arr(p), glob_n_ptags, indx, low_indx )
          if (indx == 0) then
            call particle_tag_error( loc_ptags(node)%arr(p), 0, 'all particles, from' )
            return
          endif
          start_out(2)=indx

          cnt_rec=0
          do rec=1,tsize                                   ! write continuous timsteps (possible not all timesteps not contained in sub-domain)
            if (p_out(1,p,rec) /= no_rec_val) then         ! no record value set everywhere in array originally
                if (written(indx,rec)) then                ! another file has it in this record too
                  call particle_tag_error( loc_ptags(node)%arr(p), rec, '' )
                  return
                endif
                written(indx,rec)=.true.
                if (cnt_rec==0) rec_str=rec
                cnt_rec=cnt_rec+1
            endif

            ! write previous records when found a no_rec_val, or if reached end of array
            if (cnt_rec>0 .and. (p_out(1,p,rec) == no_rec_val .or. rec==tsize) ) then
              start_out(3) = rec_str
              count_out(3) = cnt_rec                       ! continous timestep count
              ierr=nf90_put_var(nctarg, out_part, p_out(:,p,rec_str:rec_str+cnt_rec-1),  ! consider array order to prevent local copy?
     &                          start_out(1:3), count_out(1:3))
              if (ierr /= nf90_noerr) then
                write(*,'(/8x,2A/8x,A/)') '### ERROR: cannot write ',
     &            '''particles''.', nf90_strerror(ierr)
                mayday=.true.; return
              endif
              cnt_rec=0                    ! reset count
            endif
          enddo    ! <-- rec

        enddo      ! <-- p

#ifdef TIMING
        net_wrt_size=net_wrt_size+size
        nclk=3-nclk
        call system_clock(iclk(nclk), clk_rate,clk_max)
        inc_clk=iclk(nclk)-iclk(3-nclk)
        net_wrt_clk=net_wrt_clk+inc_clk
#endif

      enddo  !<-- nodes

      end subroutine particle_write  !]

! ----------------------------------------------------------------------
      subroutine particle_tag_error( ptag, prec, list )  ![
      ! stop the set on a tag that particle_write cannot place: prec > 0,
      ! the tag is in two places in record prec (in the file of 'node', and
      ! again in it or in a file before it); prec = 0, the tag is not in
      ! 'list' (cannot happen)
      implicit none

      ! inputs
      real,             intent(in) :: ptag
      integer,          intent(in) :: prec
      character(len=*), intent(in) :: list

      lncn=lenstr(ncname(node))
      if (prec > 0) then
        write(*,'(/8x,A,I0,A,I0,3A/8x,A/)') '### ERROR: particle ',
     &    nint(ptag,kind=8), ' is in two places in record ', prec,
     &    ' of the set (one is in ''', ncname(node)(1:lncn), '''):',
     &    'the tags are not unique.'
      else
        write(*,'(/8x,A,I0,4A/)') '### ERROR: particle ',
     &    nint(ptag,kind=8), ' is not in the list of ', list, ' ''',
     &    ncname(node)(1:lncn)//'''.'
      endif
      mayday=.true.

      end subroutine particle_tag_error  !]

! ----------------------------------------------------------------------
      subroutine sort_unique( A, n )  ![
      ! sort A(1:n) in increasing order (heapsort) and drop repeated
      ! values: n becomes the number of distinct values.
      implicit none

      ! inputs
      real,dimension(:), intent(inout) :: A
      integer,           intent(inout) :: n

      ! local
      integer :: l, k
      real    :: val

      do l=n/2,1,-1                      ! build the heap
        call sift_down( A, l, n )
      enddo
      do l=n,2,-1                        ! move the largest to the end
        val=A(1); A(1)=A(l); A(l)=val
        call sift_down( A, 1, l-1 )
      enddo

      if (n > 1) then                    ! drop repeats
        k=1
        do l=2,n
          if (A(l) /= A(k)) then
            k=k+1
            A(k)=A(l)
          endif
        enddo
        n=k
      endif

      end subroutine sort_unique  !]

! ---------------------------------------------------------------------
      subroutine sift_down( A, first, last )  ![
      ! move A(first) down the heap A(first:last) to its place
      implicit none

      ! inputs
      real,dimension(:), intent(inout) :: A
      integer,           intent(in)    :: first, last

      ! local
      integer :: root, child
      real    :: val

      root=first
      do while (2*root <= last)
        child=2*root
        if (child < last) then           ! (nested: .and. does not short-circuit)
          if (A(child+1) > A(child)) child=child+1
        endif
        if (A(root) < A(child)) then
          val=A(root); A(root)=A(child); A(child)=val
          root=child
        else
          exit
        endif
      enddo

      end subroutine sift_down  !]

! ---------------------------------------------------------------------
      subroutine lookup_index( A, val, asize, indx, low_indx )  ![
      ! find corresponding index in ordered list
      ! bisectional search, looks in middle of known range each iteration.
      ! indx=0: not found (cannot happen, as the lists are made from the
      ! same files; the callers stop the set).
      implicit none

      ! inputs
      real, dimension(:), intent(in)    :: A
      real              , intent(in)    :: val
      integer           , intent(in)    :: asize
      integer           , intent(out)   :: indx
      integer,optional  , intent(inout) :: low_indx

      ! local
      integer :: low, imid, high

      low=1
      if (present(low_indx)) low=low_indx                  ! looking up from order list to ordered list then
      high=asize                                           ! previously found index is clearly the new lower bound
      indx=0
      do while (low <= high)
        imid=(low+high)/2                                  ! integer division - will round down
        if     (val > A(imid)) then
          low  = imid+1                                    ! index must be larger
        elseif (val < A(imid)) then
          high = imid-1
        else
          indx=imid
          exit
        endif
      enddo
      if (indx > 0) then
        if (present(low_indx)) low_indx=indx+1
      endif

      end subroutine lookup_index  !]
! ---------------------------------------------------------------------

      end module particle_join_mod

! ---------------------------------------------------------------------

      program particle_join

      use ncjoin_mod
      use particle_join_mod

      implicit none

      deflate_level=0                  ! leave as is - no compression and no shuffle.
      shuffle=.false.                  ! just needed for compatibility with shared ncjoin_mod routines.

      call init_timing_and_vars
      arg=0                            ! set to 0 for serial version as arguments of program start at 1, unlike ncjoin_mpi.

      my_rank=0                        ! allows easy use of ncjoin_mpi routines, even though serial program

      call particle_check_args         ! NEW

      do while (arg .lt. nargs)

      nnodes=-1                        ! DevinD repeated to get 'goto' outside of master only region, as called by all procs. ! used to be 11 marker here
      mayday=.false.                   ! reset mayday flag
      no_set_left=.false.

      if(my_rank==0) then              ! leave here incase make mpi version MPI MASTER ONLY: PRE-PROCESSING. i.e. check input files, creating output file, etc.
                                       ! Extract a set of files which cover the whole physical grid.

        write(*,'(/1x,A/)') 'Pre-processing input files...'

        ! NEW: believe this is legal. Partition still exists in particle file. Some redundant allocation perhaps.
        call check_partial_file_set    ! PART 1: CHECK ALL INPUT PARTIAL FILES ARE CORRECT
        if (mayday) goto 23            ! Using goto the break from if(my_rank==0)
                                       ! Only other idea I can think of is using select case (my_rank) case (0) ... as I can use exit with this but not for if.


      ![ PART 2: VERIFY ALL VARIABLES & DIMENSIONS:

#ifdef TIMING
        nclk=3-nclk
        call system_clock (iclk(nclk), clk_rate,clk_max)
        inc_clk=iclk(nclk)-iclk(3-nclk)
        net_gray_clk=net_gray_clk+inc_clk
#endif
        do node=0,nnodes-1
          lncn=lenstr(ncname(node))

          if (ncid(node).eq.-1) ierr=nf90_open(ncname(node),nf90_nowrite, ncid(node))

          if (ierr .eq. nf90_noerr) then

            call check_ndims_nvars_natts(node)                       ! NEW: not sure if should bother using this. Have so few dims in file...
            if (mayday) goto 23

            call create_catalog_of_var_names_IDs_ranks(node)
            if (mayday) goto 23

                                                                     ! NEW: don't need to do this anymore, might want to do it though for efficiency later.
                                                                     !      might not like loads of files open...
!            if (node.gt.0) then                                     ! close all the files, except for node=0.
!              ierr=nf_close(ncid(node))                             ! since master only, need to close files to open collectively later.
!              ncid(node)=-1                                         ! keep node=0 open as still using below.
!            endif

          else
            write(*,'(/1x,A,1x,3A/14x,A)')    '### ERROR: Cannot ',
     &                 'open netCDF file ''', ncname(node)(1:lncn),
     &                                    '''.', nf90_strerror(ierr)
            mayday=.true.; goto 23
          endif
        enddo  !<-- node=0,nnodes-1

        call finish_var_catalog                                      ! inventory complete: size tables to nvars

#ifdef VERBOSE
        if(my_rank==0) then
          write(*,'(/1x,A,I3)') 'Inventory of variables: nvars =',nvars
          do i=1,nvars
            lvar=lenstr(vname(i))
            write(*,'(4I4,2x,3A)') i, vid(i,vnode(i)), vnode(i),
     &                   vdims(i), '''', vname(i)(1:lvar), ''''
          enddo
          write(*,*) '...............................'
        endif
#endif

        call particle_find_vars
        if (mayday) goto 23

      !] END PART 2 (verify all dimensions and variables)

        call particle_list_unique_particles                          ! PART 3:
        if (mayday) goto 23

        ! NEW: need to move to after parsing of all files for number of particles
        call particle_create_joined_file                             ! PART 4:

        if (mayday) goto 23

  23    if(my_rank==0) write(*,'(/1x,A/)')
     &                          'End of master proc pre-processing.'

      endif ! <- if(my_rank==0) END OF MASTER ONLY PRE-PROCESSING

      if (mayday) goto 97

        if(my_rank==0) write(*,'(16x,A)')                             ! WRITE OCEAN_TIME:
     &    'Assembly of ocean_time'
        node=0; i=ivar_time
        do rec=1, tsize
          call read_write_non_partitioned_var                         ! write ocean_time from 1 node only
          if (mayday) goto 97
        enddo

        call particle_write                                           ! PART 5:
        if (mayday) goto 97

        clean_set=.true.
        goto 98
  97    clean_set=.false.  ! most errors arrive here
        if (.not.no_set_left) nfailed=nfailed+1

  98    call close_file_set                                           ! a failed close counts the set failed
        if (clean_set) njoined=njoined+1

      enddo !<- do while (arg .lt. nargs)

      call display_timing_summary

      if (nfailed .gt. 0) then
        write(*,'(/1x,A,1x,I0,1x,A/)') '### ERROR:',
     &          nfailed, 'set(s) of partial files were not joined.'
        stop 1
      elseif (njoined .eq. 0) then     ! every file ignored
        write(*,'(/1x,2A/)') '### ERROR: no set of partial files ',
     &                                              'was found.'
        stop 1
      endif

      end program particle_join
