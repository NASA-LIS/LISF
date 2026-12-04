!-----------------------BEGIN NOTICE -- DO NOT EDIT-----------------------
! NASA Goddard Space Flight Center
! Land Information System Framework (LISF)
! Version 7.8
!
! Copyright (c) 2026 United States Government as represented by the
! Administrator of the National Aeronautics and Space Administration.
! All Rights Reserved.
!-------------------------END NOTICE -- DO NOT EDIT-----------------------
module HYMAP3_vectorLISMapMod
  !ag(23Nov2026) Map an arbitrary 1D river network to LIS runoff grid cells.
  ! Input river positions are reach/catchment CENTROIDS. No assumption
  ! that a river element arose from a rectangular raster is made.
  ! The nearest LIS grid-cell CENTER is found on the sphere using a
  ! 3D k-d tree (chord distance and great-circle distance have the same
  ! nearest neighbor). Tree construction is O(Ngrid log Ngrid) on average;
  ! each query is typically O(log Ngrid), including across the dateline.
  !
  ! Important: this maps RUNOFF RATE at the nearest LIS cell. It does
  ! not perform an area-conservative distribution or apportion upstream
  ! catchment runoff; the routing input area remains a separate concern.
  implicit none
  private
  public :: HYMAP3_vector_nearest_LIS, HYMAP3_vector_knearest
  public :: HYMAP3_vector_map_LIS_owners
  real(kind=8), parameter :: pi=3.1415926535897932384626433832795d0
  real(kind=8), parameter :: earth_radius_km=6371.0088d0
contains
  subroutine HYMAP3_vector_nearest_LIS(lis_lon,lis_lat,vec_lon,vec_lat, &
       nearest,distance_km,ierr,message,active,max_distance_km)
    real, intent(in) :: lis_lon(:),lis_lat(:),vec_lon(:),vec_lat(:)
    integer, intent(out) :: nearest(:),ierr
    real, intent(out) :: distance_km(:)
    character(*), intent(out) :: message
    logical, intent(in), optional :: active(:)
    real, intent(in), optional :: max_distance_km
    real(kind=8), allocatable :: xyz(:,:)
    integer, allocatable :: ids(:)
    integer :: i,n,nvalid,best
    real(kind=8) :: query(3),best2,threshold,chord
    ierr=0
    message='OK'
    nearest=0
    distance_km=-1.
    n=size(lis_lon)
    if(n<1.or.size(lis_lat)/=n.or.size(nearest)/=size(vec_lon).or. &
         size(distance_km)/=size(vec_lon).or.size(vec_lat)/=size(vec_lon))then
       ierr=1
       message='Invalid input/output array dimensions'
       return
    endif
    if(present(active))then
       if(size(active)/=n)then
          ierr=2
          message='Invalid LIS active-cell mask length'
          return
       endif
    endif
    if(present(max_distance_km))then
       if(max_distance_km<=0.)then
          ierr=3
          message='Maximum mapping distance must be positive'
          return
       endif
    endif
    allocate(xyz(3,n),ids(n))
    nvalid=0
    do i=1,n
       if(present(active))then
          if(.not.active(i))cycle
       endif
       if(.not.valid_pos(lis_lon(i),lis_lat(i)))cycle
       nvalid=nvalid+1
       ids(nvalid)=i
       call lonlat_xyz(lis_lon(i),lis_lat(i),xyz(:,i))
    enddo
    if(nvalid==0)then
       ierr=4
       message='No valid LIS grid cells for centroid lookup'
       return
    endif
    call build_tree(ids,1,nvalid,0,xyz)
    if(present(max_distance_km))then
       threshold=dble(max_distance_km)
    else
       threshold=huge(1.d0)
    endif
    do i=1,size(vec_lon)
       if(.not.valid_pos(vec_lon(i),vec_lat(i)))then
          ierr=5
          write(message,'(a,i0)') &
               'Invalid vector longitude/latitude at element ',i
          return
       endif
       call lonlat_xyz(vec_lon(i),vec_lat(i),query)
       best=0
       best2=huge(1.d0)
       call search_tree(ids,1,nvalid,0,xyz,query,best,best2)
       if(best==0)then
          ierr=6
          message='Internal nearest-neighbor search failure'
          return
       endif
       ! Chord-to-arc conversion is numerically safe at 0 and 180 degrees.
       chord=sqrt(max(0.d0,best2))
       distance_km(i)=real(2.d0*earth_radius_km* &
            asin(min(1.d0,chord*0.5d0)))
       nearest(i)=best
       if(dble(distance_km(i))>threshold)then
          ierr=7
          write(message,'(a,i0,a,f12.3,a)') &
               'Vector ',i,' is ',distance_km(i), &
               ' km from the nearest LIS cell'
          return
       endif
    enddo
  end subroutine HYMAP3_vector_nearest_LIS

  !ag(23Nov2026) Convert LIS cell IDs from the nearest-neighbor map
  ! into grid indices and LIS MPI ranks. Several vector elements may
  ! correctly map to one LIS cell: preserve each occurrence as a rate
  ! sample; never deduplicate the associated river-element IDs.
  subroutine HYMAP3_vector_map_LIS_owners(nx,ny,nearest,xstart,xend, &
       ystart,yend,gx,gy,source,ierr,message)
    integer, intent(in) :: nx,ny,nearest(:)
    integer, intent(in) :: xstart(:),xend(:),ystart(:),yend(:)
    integer, intent(out) :: gx(:),gy(:),source(:),ierr
    character(*), intent(out) :: message
    integer :: i,j,p,ix,iy,np,nmatch
    ierr=0
    message='OK'
    source=-1
    gx=0
    gy=0
    np=size(xstart)
    if(nx<1.or.ny<1.or.np<1.or.size(xend)/=np.or. &
         size(ystart)/=np.or.size(yend)/=np.or. &
         size(gx)/=size(nearest).or.size(gy)/=size(nearest).or. &
         size(source)/=size(nearest))then
       ierr=1
       message='Invalid map or LIS processor-bound dimensions'
       return
    endif
    do p=1,np
       if(xstart(p)<1.or.xend(p)>nx.or.ystart(p)<1.or.yend(p)>ny.or. &
            xstart(p)>xend(p).or.ystart(p)>yend(p))then
          ierr=2
          message='Invalid LIS processor interior bounds'
          return
       endif
    enddo
    do i=1,size(nearest)
       j=nearest(i)
       if(j<1.or.j>nx*ny)then
          ierr=3
          message='Nearest LIS index outside domain'
          return
       endif
       ix=mod(j-1,nx)+1
       iy=(j-1)/nx+1
       gx(i)=ix
       gy(i)=iy
       nmatch=0
       do p=1,np
          if(ix>=xstart(p).and.ix<=xend(p).and. &
               iy>=ystart(p).and.iy<=yend(p))then
             source(i)=p-1
             nmatch=nmatch+1
          endif
       enddo
       if(nmatch/=1)then
          ierr=4
          write(message,'(a,i0,a,i0)') &
               'Vector ',i,' has invalid LIS processor ownership count ',nmatch
          return
       endif
    enddo
  end subroutine HYMAP3_vector_map_LIS_owners

  logical function valid_pos(lon,lat)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    real, intent(in) :: lon,lat
    valid_pos=ieee_is_finite(lon).and.ieee_is_finite(lat)
    if(valid_pos)valid_pos=abs(lon)<=720..and.abs(lat)<=90.
  end function valid_pos

  subroutine lonlat_xyz(lon,lat,v)
    real, intent(in) :: lon,lat
    real(kind=8), intent(out) :: v(3)
    real(kind=8) :: a,b
    a=modulo(dble(lon),360.d0)*pi/180.d0
    b=dble(lat)*pi/180.d0
    v(1)=cos(b)*cos(a)
    v(2)=cos(b)*sin(a)
    v(3)=sin(b)
  end subroutine lonlat_xyz

  logical function before(a,b,axis,xyz)
    integer, intent(in) :: a,b,axis
    real(kind=8), intent(in) :: xyz(:,:)
    before=xyz(axis,a)<xyz(axis,b)
    if(xyz(axis,a)==xyz(axis,b))before=a<b
  end function before

  recursive subroutine build_tree(ids,l,r,depth,xyz)
    integer, intent(inout) :: ids(:)
    integer, intent(in) :: l,r,depth
    real(kind=8), intent(in) :: xyz(:,:)
    integer :: mid,axis
    if(l>r)return
    mid=l+(r-l)/2
    axis=mod(depth,3)+1
    call nth_element(ids,l,r,mid,axis,xyz)
    call build_tree(ids,l,mid-1,depth+1,xyz)
    call build_tree(ids,mid+1,r,depth+1,xyz)
  end subroutine build_tree

  subroutine nth_element(ids,l,r,k,axis,xyz)
    integer, intent(inout) :: ids(:)
    integer, intent(in) :: l,r,k,axis
    real(kind=8), intent(in) :: xyz(:,:)
    integer :: lo,hi,i,j,pivot,tmp
    lo=l
    hi=r
    do while(lo<hi)
       pivot=ids(lo+(hi-lo)/2)
       i=lo
       j=hi
       do
          do while(before(ids(i),pivot,axis,xyz))
             i=i+1
          enddo
          do while(before(pivot,ids(j),axis,xyz))
             j=j-1
          enddo
          if(i>j)exit
          tmp=ids(i);ids(i)=ids(j);ids(j)=tmp
          i=i+1
          j=j-1
          if(i>j)exit
       enddo
       if(k<=j)then
          hi=j
       else if(k>=i)then
          lo=i
       else
          exit
       endif
    enddo
  end subroutine nth_element

  recursive subroutine search_tree(ids,l,r,depth,xyz,q,best,best2)
    integer, intent(in) :: ids(:),l,r,depth
    real(kind=8), intent(in) :: xyz(:,:),q(3)
    integer, intent(inout) :: best
    real(kind=8), intent(inout) :: best2
    integer :: m,j,axis
    real(kind=8) :: delta,d2
    if(l>r)return
    m=l+(r-l)/2
    j=ids(m)
    axis=mod(depth,3)+1
    d2=sum((xyz(:,j)-q)**2)
    if(d2<best2.or.(d2==best2.and.(best==0.or.j<best)))then
       best2=d2
       best=j
    endif
    delta=q(axis)-xyz(axis,j)
    if(delta<0.d0)then
       call search_tree(ids,l,m-1,depth+1,xyz,q,best,best2)
       if(delta*delta<=best2) &
            call search_tree(ids,m+1,r,depth+1,xyz,q,best,best2)
    else
       call search_tree(ids,m+1,r,depth+1,xyz,q,best,best2)
       if(delta*delta<=best2) &
            call search_tree(ids,l,m-1,depth+1,xyz,q,best,best2)
    endif
  end subroutine search_tree

  !ag(23Nov2026) K nearest vector centroids to every LIS cell.
  ! Reuse the 3D spherical KD tree of the original nearest-neighbor reader.
  ! Distances returned as squared unit-sphere chords, allowing exact sorting.
  ! Valid cells/vectors can be masked by the caller (e.g., positive target
  ! area).
  subroutine HYMAP3_vector_knearest(vec_lon,vec_lat,lis_lon,lis_lat, &
       closest,chord2,ierr,message,active_vec,active_lis)
    real, intent(in) :: vec_lon(:),vec_lat(:),lis_lon(:),lis_lat(:)
    integer, intent(out) :: closest(:,:),ierr
    real(kind=8), intent(out) :: chord2(:,:)
    character(*), intent(out) :: message
    logical, intent(in), optional :: active_vec(:),active_lis(:)
    integer, allocatable :: ids(:)
    real(kind=8), allocatable :: xyz(:,:)
    real(kind=8) :: q(3)
    integer :: n,k,nvalid,i,nfound
    ierr=0
    message='OK'
    closest=0
    chord2=huge(1.d0)
    n=size(vec_lon)
    k=size(closest,1)
    if(n<1.or.k<1.or.size(vec_lat)/=n.or. &
         size(closest,2)/=size(lis_lon).or. &
         any(shape(chord2)/=shape(closest)).or. &
         size(lis_lat)/=size(lis_lon))then
       ierr=1
       message='Invalid dimensions for K-nearest centroid lookup'
       return
    endif
    if(present(active_vec))then
       if(size(active_vec)/=n)then
          ierr=2
          message='Wrong vector active-mask length'
          return
       endif
    endif
    if(present(active_lis))then
       if(size(active_lis)/=size(lis_lon))then
          ierr=3
          message='Wrong LIS active-mask length'
          return
       endif
    endif
    allocate(ids(n),xyz(3,n))
    nvalid=0
    do i=1,n
       if(present(active_vec))then
          if(.not.active_vec(i))cycle
       endif
       if(.not.valid_pos(vec_lon(i),vec_lat(i)))then
          ierr=4
          write(message,'(a,i0)')'Invalid active vector centroid ',i
          return
       endif
       nvalid=nvalid+1
       ids(nvalid)=i
       call lonlat_xyz(vec_lon(i),vec_lat(i),xyz(:,i))
    enddo
    if(nvalid<k)then
       ierr=5
       message='K exceeds number of eligible vector centroids'
       return
    endif
    call build_tree(ids,1,nvalid,0,xyz)
    do i=1,size(lis_lon)
       if(present(active_lis))then
          if(.not.active_lis(i))cycle
       endif
       if(.not.valid_pos(lis_lon(i),lis_lat(i)))then
          ierr=6
          write(message,'(a,i0)')'Invalid active LIS centroid ',i
          return
       endif
       call lonlat_xyz(lis_lon(i),lis_lat(i),q)
       nfound=0
       call search_tree_k(ids,1,nvalid,0,xyz,q,closest(:,i), &
            chord2(:,i),nfound)
       if(nfound/=k)then
          ierr=7
          message='K-nearest search did not find all eligible centroids'
          return
       endif
    enddo
  end subroutine HYMAP3_vector_knearest

  recursive subroutine search_tree_k(ids,l,r,depth,xyz,q,nearest,d2list,nfound)
    integer, intent(in) :: ids(:),l,r,depth
    real(kind=8), intent(in) :: xyz(:,:),q(3)
    integer, intent(inout) :: nearest(:),nfound
    real(kind=8), intent(inout) :: d2list(:)
    integer :: m,j,axis
    real(kind=8) :: delta,d2,threshold
    if(l>r)return
    m=l+(r-l)/2
    j=ids(m)
    axis=mod(depth,3)+1
    d2=sum((xyz(:,j)-q)**2)
    call add_nearest(j,d2,nearest,d2list,nfound)
    delta=q(axis)-xyz(axis,j)
    if(delta<0.d0)then
       call search_tree_k(ids,l,m-1,depth+1,xyz,q,nearest,d2list,nfound)
       threshold=huge(1.d0)
       if(nfound==size(nearest))threshold=d2list(size(nearest))
       if(delta*delta<=threshold) &
            call search_tree_k(ids,m+1,r,depth+1,xyz,q,nearest,d2list,nfound)
    else
       call search_tree_k(ids,m+1,r,depth+1,xyz,q,nearest,d2list,nfound)
       threshold=huge(1.d0)
       if(nfound==size(nearest))threshold=d2list(size(nearest))
       if(delta*delta<=threshold) &
            call search_tree_k(ids,l,m-1,depth+1,xyz,q,nearest,d2list,nfound)
    endif
  end subroutine search_tree_k

  subroutine add_nearest(id,d2,nearest,d2list,nfound)
    integer, intent(in) :: id
    real(kind=8), intent(in) :: d2
    integer, intent(inout) :: nearest(:),nfound
    real(kind=8), intent(inout) :: d2list(:)
    integer :: k,j,pos,ncur
    k=size(nearest)
    pos=nfound+1
    do j=1,nfound
       if(d2<d2list(j).or.(d2==d2list(j).and.id<nearest(j)))then
          pos=j
          exit
       endif
    enddo
    if(pos>k)return
    ncur=min(k,nfound+1)
    do j=ncur,pos+1,-1
       nearest(j)=nearest(j-1)
       d2list(j)=d2list(j-1)
    enddo
    nearest(pos)=id
    d2list(pos)=d2
    nfound=ncur
  end subroutine add_nearest

end module HYMAP3_vectorLISMapMod
