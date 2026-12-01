!-----------------------BEGIN NOTICE -- DO NOT EDIT-----------------------
! NASA Goddard Space Flight Center
! Land Information System Framework (LISF)
! Version 7.8
!
! Copyright (c) 2026 United States Government as represented by the
! Administrator of the National Aeronautics and Space Administration.
! All Rights Reserved.
!-------------------------END NOTICE -- DO NOT EDIT-----------------------
module HYMAP3_vectorConnMod
  !ag(23Nov2026) Read legacy processor-local connectivity into permanent
  ! global element IDs. Processor assignments in the INPUT file are used
  ! only to decode the old connectivity; the current catchment partitioner
  ! remains responsible for assigning new MPI ranks.
  implicit none
  private
  public :: HYMAP3_vector_legacy_to_global,HYMAP3_vector_check_global
contains
  subroutine HYMAP3_vector_legacy_to_global(local_id,proc_id,next_local, &
       next_proc,delta,offset,next_global,ierr,message)
    integer, intent(in) :: local_id(:),proc_id(:),next_local(:),next_proc(:)
    integer, intent(in) :: delta(:),offset(:)
    integer, intent(out) :: next_global(:),ierr
    character(*), intent(out) :: message
    integer :: n,np,i,p,j,k
    logical, allocatable :: seen(:)
    ierr=0
    message='OK'
    n=size(local_id)
    np=size(delta)
    next_global=0
    if(n<1.or.np<1.or.size(proc_id)/=n.or.size(next_local)/=n.or. &
         size(next_proc)/=n.or.size(next_global)/=n.or.size(offset)/=np)then
       ierr=1
       message='Inconsistent legacy-vector connectivity dimensions'
       return
    endif
    if(offset(1)/=0.or.any(delta<0).or.sum(delta)/=n)then
       ierr=2
       message='Invalid legacy processor block sizes or offsets'
       return
    endif
    do p=2,np
       if(offset(p)/=offset(p-1)+delta(p-1))then
          ierr=3
          message='Noncontiguous legacy processor block offsets'
          return
       endif
    enddo
    allocate(seen(n))
    seen=.false.
    do i=1,n
       p=proc_id(i)
       if(p<1.or.p>np)then
          ierr=4
          message='Invalid processor ID in input vector'
          return
       endif
       if(local_id(i)<1.or.local_id(i)>delta(p))then
          ierr=5
          message='Invalid processor-local element ID'
          return
       endif
       j=offset(p)+local_id(i)
       if(j<1.or.j>n)then
          ierr=6
          message='Invalid converted global element ID'
          return
       endif
       if(seen(j))then
          ierr=7
          message='Duplicate global element ID'
          return
       endif
       seen(j)=.true.
    enddo
    if(.not.all(seen))then
       ierr=8
       message='Missing global element IDs'
       return
    endif
    do i=1,n
       p=proc_id(i)
       j=offset(p)+local_id(i)
       k=next_local(i)
       if(k==0.or.k==-9.or.k==-9999)then
          next_global(j)=0
          cycle
       endif
       p=next_proc(i)
       if(p<1.or.p>np)then
          ierr=9
          message='Invalid downstream processor ID'
          return
       endif
       if(k<1.or.k>delta(p))then
          ierr=10
          message='Invalid downstream processor-local element ID'
          return
       endif
       next_global(j)=offset(p)+k
       if(next_global(j)==j)then
          ierr=11
          message='Self-connected river element in input vector'
          return
       endif
    enddo
    call HYMAP3_vector_check_global(next_global,ierr,message)
  end subroutine HYMAP3_vector_legacy_to_global

  subroutine HYMAP3_vector_check_global(next_global,ierr,message)
    integer, intent(in) :: next_global(:)
    integer, intent(out) :: ierr
    character(*), intent(out) :: message
    integer, allocatable :: indegree(:),queue(:)
    integer :: n,i,j,start,finish,visited
    ierr=0
    message='OK'
    n=size(next_global)
    if(n<1)then
       ierr=12
       message='Empty global river network'
       return
    endif
    allocate(indegree(n),queue(n))
    indegree=0
    do i=1,n
       j=next_global(i)
       if(j==0)cycle
       if(j<0.or.j>n)then
          ierr=13
          message='Global downstream index outside network'
          return
       endif
       if(j==i)then
          ierr=14
          message='Self-connected river element'
          return
       endif
       indegree(j)=indegree(j)+1
    enddo
    start=1
    finish=0
    do i=1,n
       if(indegree(i)==0)then
          finish=finish+1
          queue(finish)=i
       endif
    enddo
    visited=0
    do while(start<=finish)
       i=queue(start)
       start=start+1
       visited=visited+1
       j=next_global(i)
       if(j<=0)cycle
       indegree(j)=indegree(j)-1
       if(indegree(j)==0)then
          finish=finish+1
          queue(finish)=j
       endif
    enddo
    if(visited/=n)then
       ierr=15
       message='River network contains directed cycles'
    endif
  end subroutine HYMAP3_vector_check_global
end module HYMAP3_vectorConnMod
