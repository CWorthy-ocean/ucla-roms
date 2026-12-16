      ! Tracer conservation test (test_tracer_advection.py): the CDR box of
! cdr_box_ana_init.h, plus passive tracers that are 1 or 0 in a 3-D
! checkerboard of 4 x 4 cells by 3 levels, so every scheme meets sharp fronts
! next to empty cells. Global cell indices from inode, jnode: the box's tiles
! must be equal (1 x 1 or 2 x 2).
      integer :: i,j,k,itrc,ig,jg

      forw_start=ntstart

      do j= 1,ny
        do i= 1,nx
          zeta(i,j,1)=0.
          ubar(i,j,1)=0.
          vbar(i,j,1)=0.
        enddo
      enddo
      do k=1,nz
        do j= 1,ny
          do i= 1,nx
            u(i,j,k,1)=0.
            u(i,j,k,2)=0.
            v(i,j,k,1)=0.
            v(i,j,k,2)=0.
          enddo
        enddo
      enddo
      do k=1,nz
        do j= 0,ny+1
          do i= 0,nx+1
            t(i,j,k,1,itemp)=4.+10.*exp(z_r(i,j,k)/50.)
            if (salinity) t(i,j,k,1,isalt)=35.
            t(i,j,k,2,itemp)=t(i,j,k,1,itemp)
            if (salinity) t(i,j,k,2,isalt)=t(i,j,k,1,isalt)
          enddo
        enddo
      enddo
      do itrc=3,size(t,5)
        do k=1,nz
          do j= 0,ny+1
            do i= 0,nx+1
              ig=inode*nx+i+64
              jg=jnode*ny+j+64
              t(i,j,k,1,itrc)=dble(mod(ig/4+jg/4+(k-1)/3+itrc, 2))
              t(i,j,k,2,itrc)=t(i,j,k,1,itrc)
            enddo
          enddo
        enddo
      enddo
