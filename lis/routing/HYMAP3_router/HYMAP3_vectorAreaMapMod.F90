!-----------------------BEGIN NOTICE -- DO NOT EDIT-----------------------
! NASA Goddard Space Flight Center
! Land Information System Framework (LISF)
! Version 7.8
!
! Copyright (c) 2026 United States Government as represented by the
! Administrator of the National Aeronautics and Space Administration.
! All Rights Reserved.
!-------------------------END NOTICE -- DO NOT EDIT-----------------------
module HYMAP3_vectorAreaMapMod
  !ag(23Nov2026) Sparse, area-constrained LIS runoff redistribution to
  ! arbitrary HyMAP vector reaches. This is an APPROXIMATE spatial
  ! allocation based on proximity: it does NOT delineate true catchments.
  ! Each LIS cell can supply several reaches, but the SUM of the areas
  ! taken from a LIS cell never exceeds that cell's eligible land area.
  ! Each reach's area must be fully satisfied or initialization fails.
  ! The 1-nearest legacy mode remains in HYMAP3_vectorInitMapMod.
  !
  ! n_candidate controls the maximum number of nearby reaches competing
  ! for each LIS cell. Increase it when one or more reach areas cannot
  ! be filled. The algorithm sorts candidate cell/reach pairs by spherical
  ! distance and greedily allocates remaining area. A solution may fail
  ! even if an alternative matching exists; failure is always explicit.
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use HYMAP3_vectorLISMapMod, only: HYMAP3_vector_knearest
  use HYMAP3_vectorConnMod, only: HYMAP3_vector_check_global
  implicit none
  private
  public :: HYMAP3_vector_area_map_dec,HYMAP3_vector_local_drainage_area
  public :: HYMAP3_vector_allocate_area,HYMAP3_vector_verify_area
  public :: HYMAP3_vector_weighted_local_rates,HYMAP3_vector_model_runoff_rate

  type :: HYMAP3_vector_area_map_dec
     ! CSR: edges for reach i are row_start(i):row_start(i+1)-1.
     integer, allocatable :: row_start(:),lis_id(:),reach_id(:)
     real(kind=8), allocatable :: area_m2(:),target_area_m2(:)
     real(kind=8), allocatable :: lis_assigned_m2(:)
     integer :: rescue_links=0
     real(kind=8) :: max_link_distance_km=0.d0
  end type HYMAP3_vector_area_map_dec
contains
  subroutine HYMAP3_vector_local_drainage_area(uparea,next,localarea,ierr, &
       message)
    !ag(23Nov2026) For a tree-like, single-downstream river graph, subtract
    ! immediate upstream cumulative areas from the downstream cumulative
    ! area. The subtraction must NEVER be applied to cyclic/double-counted
    ! upstream basins or multi-downstream distributaries without review.
    real(kind=8), intent(in) :: uparea(:)
    integer, intent(in) :: next(:)
    real(kind=8), intent(out) :: localarea(:)
    integer, intent(out) :: ierr
    character(*), intent(out) :: message
    integer :: i,n,j
    real(kind=8) :: tol
    ierr=0
    message='OK'
    n=size(uparea)
    if(n<1.or.size(next)/=n.or.size(localarea)/=n)then
       ierr=1
       message='Invalid drainage-area or connectivity dimensions'
       return
    endif
    call HYMAP3_vector_check_global(next,ierr,message)
    if(ierr/=0)return
    if(any(.not.ieee_is_finite(uparea)).or.any(uparea<0.d0))then
       ierr=2
       message='Nonfinite or negative upstream drainage area'
       return
    endif
    localarea=uparea
    do i=1,n
       j=next(i)
       if(j>0)localarea(j)=localarea(j)-uparea(i)
    enddo
    do i=1,n
       tol=1.d-8*max(1.d0,uparea(i))
       if(localarea(i)<-tol)then
          ierr=3
          write(message,'(a,i0)') &
               'Inconsistent cumulative upstream areas near reach ',i
          return
       endif
       localarea(i)=max(0.d0,localarea(i))
    enddo
  end subroutine HYMAP3_vector_local_drainage_area

  subroutine HYMAP3_vector_allocate_area(lis_lon,lis_lat,lis_area_m2, &
       vec_lon,vec_lat,local_area_m2,n_candidate,map,ierr,message,lis_active, &
       max_distance_km)
    real, intent(in) :: lis_lon(:),lis_lat(:),vec_lon(:),vec_lat(:)
    real(kind=8), intent(in) :: lis_area_m2(:),local_area_m2(:)
    integer, intent(in) :: n_candidate
    type(HYMAP3_vector_area_map_dec), intent(out) :: map
    integer, intent(out) :: ierr
    character(*), intent(out) :: message
    logical, intent(in), optional :: lis_active(:)
    real(kind=8), intent(in), optional :: max_distance_km
    integer, allocatable :: eligible(:),closest(:,:),eid(:),rid(:), &
         counts(:),cursor(:)
    real(kind=8), allocatable :: d2(:,:),remaining_cell(:), &
         remaining_reach(:), &
         accepted_area(:),dist(:),lis_xyz(:,:),reach_xyz(:,:)
    logical, allocatable :: use_reach(:)
    real, allocatable :: query_lon(:),query_lat(:)
    integer :: nl,nr,nv,n,k,ne,i,j,e,naccepted,cell,reach,invalid,best
    real(kind=8) :: best2,d2tmp,arc,rr,angle,theta
    real(kind=8) :: available,total_needed,take,tol
    ierr=0
    message='OK'
    nl=size(lis_lon)
    nr=size(vec_lon)
    if(nl<1.or.nr<1.or.size(lis_lat)/=nl.or.size(lis_area_m2)/=nl.or. &
         size(vec_lat)/=nr.or.size(local_area_m2)/=nr.or.n_candidate<1)then
       ierr=1
       message='Invalid LIS/vector dimensions or candidate count'
       return
    endif
    if(present(max_distance_km))then
       if(.not.ieee_is_finite(max_distance_km).or.max_distance_km<=0.d0)then
          ierr=8
          message='Maximum allowed mapping distance must be positive ' // &
               'and finite'
          return
       endif
    endif
    if(present(lis_active))then
       if(size(lis_active)/=nl)then
          ierr=2
          message='Invalid LIS active mask dimensions'
          return
       endif
    endif
    if(any(.not.ieee_is_finite(lis_area_m2)).or. &
         any(.not.ieee_is_finite(local_area_m2)).or. &
         any(lis_area_m2<0.d0).or.any(local_area_m2<0.d0))then
       ierr=3
       message='Area targets and LIS areas must be finite and nonnegative'
       return
    endif
    allocate(use_reach(nr),remaining_reach(nr),remaining_cell(nl))
    use_reach=local_area_m2>0.d0
    nv=count(use_reach)
    remaining_reach=local_area_m2
    remaining_cell=0.d0
    allocate(map%target_area_m2(nr),map%lis_assigned_m2(nl))
    map%target_area_m2=local_area_m2
    map%lis_assigned_m2=0.d0
    if(nv==0)then
       allocate(map%row_start(nr+1),map%lis_id(0),map%reach_id(0), &
            map%area_m2(0))
       map%row_start=1
       return
    endif
    n=0
    do i=1,nl
       if(lis_area_m2(i)<=0.d0)cycle
       if(present(lis_active))then
          if(.not.lis_active(i))cycle
       endif
       n=n+1
       remaining_cell(i)=lis_area_m2(i)
    enddo
    available=sum(remaining_cell)
    total_needed=sum(local_area_m2)
    tol=1.d-9*max(1.d0,total_needed)
    if(total_needed>available+tol)then
       ierr=4
       write(message,'(a,es13.5,a,es13.5)') &
            'Local catchment target area exceeds eligible LIS area: ', &
            total_needed,' > ',available
       return
    endif
    if(n==0)then
       ierr=5
       message='No active LIS cells with positive area'
       return
    endif
    k=min(n_candidate,nv)
    if(n>huge(n)/k)then
       ierr=6
       message='Too many candidate LIS-to-vector links for default integer'
       return
    endif
    allocate(eligible(n),query_lon(n),query_lat(n))
    j=0
    do i=1,nl
       if(remaining_cell(i)<=0.d0)cycle
       j=j+1
       eligible(j)=i
       query_lon(j)=lis_lon(i)
       query_lat(j)=lis_lat(i)
    enddo
    allocate(closest(k,n),d2(k,n))
    call HYMAP3_vector_knearest(vec_lon,vec_lat,query_lon,query_lat, &
         closest,d2,ierr,message,active_vec=use_reach)
    if(ierr/=0)return
    ne=n*k
    allocate(eid(ne),rid(ne),dist(ne))
    e=0
    do j=1,n
       do i=1,k
          e=e+1
          eid(e)=eligible(j)
          rid(e)=closest(i,j)
          dist(e)=d2(i,j)
       enddo
    enddo
    ! Sort candidates by increasing spherical distance (then LIS/reach IDs).
    call sort_candidates(eid,rid,dist)
    allocate(accepted_area(ne),counts(nr),cursor(nr))
    counts=0
    naccepted=0
    do e=1,ne
       cell=eid(e)
       reach=rid(e)
       if(remaining_cell(cell)<=0.d0.or.remaining_reach(reach)<=0.d0)cycle
       arc=2.d0*6371.0088d0*asin(min(1.d0,sqrt(dist(e))*0.5d0))
       if(present(max_distance_km))then
          if(arc>max_distance_km)cycle
       endif
       take=min(remaining_cell(cell),remaining_reach(reach))
       if(take<=0.d0)cycle
       remaining_cell(cell)=max(0.d0,remaining_cell(cell)-take)
       remaining_reach(reach)=max(0.d0,remaining_reach(reach)-take)
       naccepted=naccepted+1
       eid(naccepted)=cell
       rid(naccepted)=reach
       accepted_area(naccepted)=take
       counts(reach)=counts(reach)+1
       map%lis_assigned_m2(cell)=map%lis_assigned_m2(cell)+take
       map%max_link_distance_km=max(map%max_link_distance_km,arc)
    enddo

    !ag(23Nov2026) A sparse local-neighbor graph can leave area unmet
    ! even when enough LIS area exists elsewhere. Use remaining LIS-cell
    ! capacity to fill the unresolved reach areas; this step may select
    ! more distant cells, so retain and report the MAX distance used.
    ! An optional max_distance_km prevents overly distant allocations.
    ! This does not imply actual watershed delineation.
    if(any(remaining_reach>0.d0))then
       allocate(lis_xyz(3,nl),reach_xyz(3,nr))
       rr=acos(-1.d0)/180.d0
       do i=1,nl
          if(remaining_cell(i)<=0.d0)cycle
          theta=dble(lis_lat(i))*rr
          angle=dble(lis_lon(i))*rr
          lis_xyz(:,i)=(/cos(theta)*cos(angle),cos(theta)*sin(angle), &
               sin(theta)/)
       enddo
       do i=1,nr
          if(remaining_reach(i)<=0.d0)cycle
          theta=dble(vec_lat(i))*rr
          angle=dble(vec_lon(i))*rr
          reach_xyz(:,i)=(/cos(theta)*cos(angle),cos(theta)*sin(angle), &
               sin(theta)/)
       enddo
       do reach=1,nr
          do while(remaining_reach(reach)>max(1.d-6,1.d-8* &
               local_area_m2(reach)))
             best=0
             best2=huge(1.d0)
             do cell=1,nl
                if(remaining_cell(cell)<=0.d0)cycle
                d2tmp=sum((lis_xyz(:,cell)-reach_xyz(:,reach))**2)
                if(d2tmp<best2.or.(d2tmp==best2.and.cell<best))then
                   best=cell
                   best2=d2tmp
                endif
             enddo
             if(best==0)exit
             arc=2.d0*6371.0088d0*asin(min(1.d0,sqrt(best2)*0.5d0))
             if(present(max_distance_km))then
                if(arc>max_distance_km)exit
             endif
             take=min(remaining_cell(best),remaining_reach(reach))
             if(take<=0.d0)exit
             if(naccepted==size(eid))call grow_links(eid,rid,accepted_area)
             naccepted=naccepted+1
             eid(naccepted)=best
             rid(naccepted)=reach
             accepted_area(naccepted)=take
             counts(reach)=counts(reach)+1
             remaining_cell(best)=max(0.d0,remaining_cell(best)-take)
             remaining_reach(reach)=max(0.d0,remaining_reach(reach)-take)
             map%lis_assigned_m2(best)=map%lis_assigned_m2(best)+take
             map%rescue_links=map%rescue_links+1
             map%max_link_distance_km=max(map%max_link_distance_km,arc)
          enddo
       enddo
    endif
    ! Reject unresolved coverage rather than silently borrowing runoff
    ! from areas that were never allocated to the reach.
    invalid=0
    do i=1,nr
       if(remaining_reach(i)>max(1.d-6,1.d-8*local_area_m2(i)))then
          invalid=invalid+1
       endif
    enddo
    if(invalid>0)then
       ierr=7
       write(message,'(a,i0,a,es12.4,a)') &
            'Could not satisfy ',invalid,' reach areas; missing ', &
            sum(remaining_reach),' m2. Increase n_candidate or review areas.'
       return
    endif
    allocate(map%row_start(nr+1))
    map%row_start(1)=1
    do i=1,nr
       map%row_start(i+1)=map%row_start(i)+counts(i)
    enddo
    allocate(map%lis_id(naccepted),map%reach_id(naccepted), &
         map%area_m2(naccepted))
    cursor=map%row_start(1:nr)
    do i=1,naccepted
       reach=rid(i)
       j=cursor(reach)
       map%lis_id(j)=eid(i)
       map%reach_id(j)=reach
       map%area_m2(j)=accepted_area(i)
       cursor(reach)=j+1
    enddo
    call HYMAP3_vector_verify_area(map,lis_area_m2,ierr,message)
  end subroutine HYMAP3_vector_allocate_area

  subroutine HYMAP3_vector_verify_area(map,lis_area_m2,ierr,message)
    type(HYMAP3_vector_area_map_dec), intent(in) :: map
    real(kind=8), intent(in) :: lis_area_m2(:)
    integer, intent(out) :: ierr
    character(*), intent(out) :: message
    integer :: nr,nl,i,e,j
    real(kind=8), allocatable :: sum_reach(:),sum_lis(:)
    ierr=0
    message='OK'
    nr=size(map%target_area_m2)
    nl=size(lis_area_m2)
    if(size(map%row_start)/=nr+1.or.size(map%lis_assigned_m2)/=nl.or. &
         size(map%lis_id)/=size(map%area_m2).or. &
         size(map%reach_id)/=size(map%area_m2))then
       ierr=1
       message='Invalid area-map arrays'
       return
    endif
    if(map%row_start(1)/=1.or.map%row_start(nr+1)/=size(map%area_m2)+1)then
       ierr=2
       message='Invalid CSR offsets'
       return
    endif
    allocate(sum_reach(nr),sum_lis(nl))
    sum_reach=0.d0
    sum_lis=0.d0
    do i=1,nr
       if(map%row_start(i)>map%row_start(i+1))then
          ierr=3
          message='Invalid CSR offset order'
          return
       endif
       do e=map%row_start(i),map%row_start(i+1)-1
          j=map%lis_id(e)
          if(j<1.or.j>nl.or.map%reach_id(e)/=i)then
             ierr=4
             message='Out of range LIS/reach edge index'
             return
          endif
          if(.not.ieee_is_finite(map%area_m2(e)).or.map%area_m2(e)<=0.d0)then
             ierr=5
             message='Invalid area contribution'
             return
          endif
          sum_reach(i)=sum_reach(i)+map%area_m2(e)
          sum_lis(j)=sum_lis(j)+map%area_m2(e)
       enddo
    enddo
    do i=1,nr
       if(abs(sum_reach(i)-map%target_area_m2(i))> &
            max(1.d-5,1.d-8*map%target_area_m2(i)))then
          ierr=6
          write(message,'(a,i0)') &
               'Allocated area differs from target at reach ',i
          return
       endif
    enddo
    do i=1,nl
       if(sum_lis(i)>lis_area_m2(i)+max(1.d-5,1.d-9*lis_area_m2(i)))then
          ierr=7
          write(message,'(a,i0)')'LIS cell area allocated more than once at ',i
          return
       endif
       if(abs(sum_lis(i)-map%lis_assigned_m2(i))> &
            max(1.d-5,1.d-9*lis_area_m2(i)))then
          ierr=8
          message='LIS cell area metadata inconsistent'
          return
       endif
    enddo
  end subroutine HYMAP3_vector_verify_area

  subroutine HYMAP3_vector_weighted_local_rates(map,owner,rank,edge_rates, &
       mean_rate,flow_m3s,ierr,message)
    !ag(23Nov2026) edge_rates contains only the mapped edges owned
    ! by the local HyMAP rank in GLOBAL EDGE ORDER, as returned by the
    ! existing HYMAP3_catchment_unpack_vector. Rates are mm/s.
    ! In existing HYMAP3_model_core, flow [m3/s] = rate [mm/s]*grarea/1000.
    ! The returned MEAN rate is averaged over the local catchment area.
    ! To feed the existing model without altering its floodplain-area
    ! parameter, use HYMAP3_vector_model_runoff_rate below.
    type(HYMAP3_vector_area_map_dec), intent(in) :: map
    integer, intent(in) :: owner(:),rank
    real, intent(in) :: edge_rates(:,:)
    real, intent(out) :: mean_rate(:,:)
    real(kind=8), intent(out) :: flow_m3s(:,:)
    integer, intent(out) :: ierr
    character(*), intent(out) :: message
    integer, allocatable :: local_index(:)
    real(kind=8), allocatable :: rate_sum(:,:)
    integer :: nr,ne,nlocal,e,i,ix,f,idx
    ierr=0
    message='OK'
    nr=size(map%target_area_m2)
    ne=size(map%area_m2)
    nlocal=count(owner==rank)
    if(size(owner)/=nr)then
       ierr=1
       message='Invalid reach ownership array length'
       return
    endif
    if(any(map%reach_id<1).or.any(map%reach_id>nr))then
       ierr=2
       message='Invalid reach IDs in edge mapping'
       return
    endif
    if(any(.not.ieee_is_finite(edge_rates)))then
       ierr=3
       message='Nonfinite LIS runoff in area mapping'
       return
    endif
    if(size(edge_rates,2)/=count(owner(map%reach_id)==rank).or. &
         size(mean_rate,1)/=size(edge_rates,1).or. &
         size(flow_m3s,1)/=size(edge_rates,1).or. &
         size(mean_rate,2)/=nlocal.or.size(flow_m3s,2)/=nlocal)then
       ierr=1
       message='Incompatible edge/reach mapping arrays'
       return
    endif
    allocate(local_index(nr))
    local_index=0
    nlocal=0
    do i=1,nr
       if(owner(i)/=rank)cycle
       nlocal=nlocal+1
       local_index(i)=nlocal
    enddo
    allocate(rate_sum(size(edge_rates,1),nlocal))
    rate_sum=0.d0
    idx=0
    do e=1,ne
       i=map%reach_id(e)
       if(owner(i)/=rank)cycle
       idx=idx+1
       ix=local_index(i)
       do f=1,size(edge_rates,1)
          rate_sum(f,ix)=rate_sum(f,ix)+ &
               dble(edge_rates(f,idx))*map%area_m2(e)
       enddo
    enddo
    flow_m3s=rate_sum/1000.d0
    mean_rate=0.
    do i=1,nr
       ix=local_index(i)
       if(ix==0)cycle
       if(map%target_area_m2(i)>0.d0)then
          mean_rate(:,ix)=real(rate_sum(:,ix)/map%target_area_m2(i))
       endif
    enddo
  end subroutine HYMAP3_vector_weighted_local_rates

  subroutine HYMAP3_vector_model_runoff_rate(map,owner,rank,edge_rates, &
       model_grarea_m2,equivalent_rate,flow_m3s,ierr,message)
    !ag(23Nov2026) Do NOT replace HYMAP3's grarea with local catchment area:
    ! grarea is also used in floodplain geometry, evaporation and storage
    ! calculations. Instead supply an equivalent runoff rate [mm/s]:
    !   rate_model = (sum_j rate_LIS(j)*area_ij) / grarea_HYMAP(i)
    ! so the unchanged routing core computes the correct lateral flow
    ! when it multiplies by grarea_HYMAP/1000.
    type(HYMAP3_vector_area_map_dec), intent(in) :: map
    integer, intent(in) :: owner(:),rank
    real, intent(in) :: edge_rates(:,:)
    real(kind=8), intent(in) :: model_grarea_m2(:)
    real, intent(out) :: equivalent_rate(:,:)
    real(kind=8), intent(out) :: flow_m3s(:,:)
    integer, intent(out) :: ierr
    character(*), intent(out) :: message
    real, allocatable :: mean_rate(:,:)
    integer :: i
    ierr=0
    message='OK'
    if(size(model_grarea_m2)/=size(equivalent_rate,2).or. &
         size(equivalent_rate,1)/=size(edge_rates,1).or. &
         size(flow_m3s,1)/=size(edge_rates,1).or. &
         size(flow_m3s,2)/=size(equivalent_rate,2))then
       ierr=1
       message='Invalid model geometry or runoff forcing dimensions'
       return
    endif
    if(any(.not.ieee_is_finite(model_grarea_m2)).or. &
         any(model_grarea_m2<=0.d0))then
       ierr=2
       message='Model grarea must be finite and positive for every local reach'
       return
    endif
    allocate(mean_rate(size(edge_rates,1),size(equivalent_rate,2)))
    call HYMAP3_vector_weighted_local_rates(map,owner,rank,edge_rates, &
         mean_rate,flow_m3s,ierr,message)
    if(ierr/=0)return
    do i=1,size(equivalent_rate,2)
       equivalent_rate(:,i)=real(flow_m3s(:,i)*1000.d0/model_grarea_m2(i))
    enddo
  end subroutine HYMAP3_vector_model_runoff_rate

  subroutine grow_links(lis_id,vec_id,area)
    use LIS_logMod, only: LIS_logunit, LIS_endrun
    integer, allocatable, intent(inout) :: lis_id(:),vec_id(:)
    real(kind=8), allocatable, intent(inout) :: area(:)
    integer, allocatable :: new_lis(:),new_vec(:)
    real(kind=8), allocatable :: new_area(:)
    integer :: n,nn
    n=size(lis_id)
    if(n>huge(n)/2) then
       write(LIS_logunit, *) &
            '[ERR] Area map link storage exceeds integer limit'
       call LIS_endrun()
    end if
    nn=max(2,n*2)
    allocate(new_lis(nn),new_vec(nn),new_area(nn))
    new_lis(1:n)=lis_id
    new_vec(1:n)=vec_id
    new_area(1:n)=area
    call move_alloc(new_lis,lis_id)
    call move_alloc(new_vec,vec_id)
    call move_alloc(new_area,area)
  end subroutine grow_links

  ! Sorting candidates by chord distance, then LIS index, then reach.
  logical function greater(dist_a,lis_a,vec_a,dist_b,lis_b,vec_b)
    real(kind=8), intent(in) :: dist_a,dist_b
    integer, intent(in) :: lis_a,vec_a,lis_b,vec_b
    greater=dist_a>dist_b
    if(dist_a==dist_b)then
       greater=lis_a>lis_b
       if(lis_a==lis_b)greater=vec_a>vec_b
    endif
  end function greater

  subroutine sort_candidates(lis_id,vec_id,d2)
    integer, intent(inout) :: lis_id(:),vec_id(:)
    real(kind=8), intent(inout) :: d2(:)
    integer :: n,i,last
    n=size(lis_id)
    ! Heapify in O(N).
    do i=n/2,1,-1
       call sift_down(i,n)
    enddo
    do last=n,2,-1
       call swap_entries(1,last)
       call sift_down(1,last-1)
    enddo
  contains
    subroutine swap_entries(a,b)
      integer, intent(in) :: a,b
      integer :: t
      real(kind=8) :: td
      t=lis_id(a);lis_id(a)=lis_id(b);lis_id(b)=t
      t=vec_id(a);vec_id(a)=vec_id(b);vec_id(b)=t
      td=d2(a);d2(a)=d2(b);d2(b)=td
    end subroutine swap_entries
    subroutine sift_down(root,last_item)
      integer, intent(in) :: root,last_item
      integer :: p,c
      p=root
      do while(p<=last_item/2)
         c=2*p
         if(c<last_item)then
            if(greater(d2(c+1),lis_id(c+1),vec_id(c+1), &
                 d2(c),lis_id(c),vec_id(c)))c=c+1
         endif
         if(.not.greater(d2(c),lis_id(c),vec_id(c), &
              d2(p),lis_id(p),vec_id(p)))exit
         call swap_entries(p,c)
         p=c
      enddo
    end subroutine sift_down
  end subroutine sort_candidates
end module HYMAP3_vectorAreaMapMod
