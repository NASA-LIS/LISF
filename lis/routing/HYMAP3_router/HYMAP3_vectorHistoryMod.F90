!-----------------------BEGIN NOTICE -- DO NOT EDIT-----------------------
! NASA Goddard Space Flight Center
! Land Information System Framework (LISF)
! Version 7.8
!
! Copyright (c) 2026 United States Government as represented by the
! Administrator of the National Aeronautics and Space Administration.
! All Rights Reserved.
!-------------------------END NOTICE -- DO NOT EDIT-----------------------
module HYMAP3_vectorHistoryMod
  !ag(23Nov2026) Preserve LIS routing HISTORY metadata and the same
  ! per-timestep statistics, but write river variables directly in vector
  ! global-ID order. No intermediate rectangular tile/grid reconstruction.
  use LIS_coreMod
  use LIS_logMod
  use LIS_histDataMod
  use LIS_mpiMod
  use HYMAP3_routingMod, only: HYMAP3_routing_struc,HYMAP3_gather_tiles
  !ag(23Nov2026) Native vector I/O uses LIS NetCDF-Fortran directly.
  ! Do not gate this module on USE_NETCDF3/4: Discover may not
  ! define those macros when compiling newly added source files.
  use netcdf
  implicit none
  private
  public :: HYMAP3_vector_diagnose,HYMAP3_vector_write_history
  !ag(23Nov2026) LIS history's arrays are sized by rectangular land tiles.
  ! Store native river history in separate arrays sized by local 1D
  ! elements. Metadata, selected names and output timing remain LIS-owned.
  type HYMAP3_vector_history_field
     real, allocatable :: modelOutput(:,:,:),minimum(:,:),maximum(:,:)
     integer, allocatable :: count(:,:)
     integer :: diagFlag=0
  end type
  type HYMAP3_vector_history_nest
     type(HYMAP3_vector_history_field),allocatable :: fields(:)
  end type
  type(HYMAP3_vector_history_nest),allocatable,target,save :: native_hist(:)
contains
  subroutine HYMAP3_vector_prepare_field(n,index,e)
    integer,intent(in) :: n,index
    type(LIS_metadataEntry),intent(in) :: e
    integer :: nl
    if(.not.allocated(native_hist))allocate(native_hist(size(LIS_histData)))
    if(.not.allocated(native_hist(n)%fields))then
       allocate(native_hist(n)%fields( &
            size(LIS_histData(n)%ptr_into_routing_list)))
    endif
    if(index<1.or.index>size(native_hist(n)%fields))then
       write(LIS_logunit,*) &
            '[ERR] Invalid native river history metadata index ',index
       call LIS_endrun()
    endif
    associate(f=>native_hist(n)%fields(index))
      if(.not.allocated(f%modelOutput))then
         nl=HYMAP3_routing_struc(n)%nseqall
         allocate(f%modelOutput(2,nl,e%vlevels),f%count(nl,e%vlevels), &
              f%minimum(nl,e%vlevels),f%maximum(nl,e%vlevels))
         f%modelOutput=0.
         f%count=0
         f%minimum=huge(1.)
         f%maximum=-huge(1.)
         f%diagFlag=0
      endif
    end associate
  end subroutine HYMAP3_vector_prepare_field

  subroutine HYMAP3_vector_diagnose(n,t,index,value,vlevel,unit,direction)
    integer, intent(in) :: n,t,index,vlevel
    real, intent(in) :: value
    character(*), intent(in) :: unit,direction
    type(LIS_metadataEntry),pointer :: e
    integer :: i
    logical :: found_units,found_dir
    real :: v
    if(HYMAP3_routing_struc(n)%vecflag/=1)then
       call LIS_diagnoseRoutingOutputVar(n,t,index,value=value, &
            vlevel=vlevel,unit=unit,direction=direction)
       return
    endif
    if(index==-9999)return
    if(index<1.or.index>size(LIS_histData(n)%ptr_into_routing_list))then
       write(LIS_logunit,*) '[ERR] Invalid native river diagnostic index',index
       call LIS_endrun()
    endif
    e=>LIS_histData(n)%ptr_into_routing_list(index)%dataEntryPtr
    if(.not.associated(e))then
       write(LIS_logunit,*) '[ERR] Missing native river history metadata'
       call LIS_endrun()
    endif
    if(t<1.or.t>HYMAP3_routing_struc(n)%nseqall.or. &
         vlevel<1.or.vlevel>e%vlevels)then
       write(LIS_logunit,*) &
            '[ERR] Invalid native river history element or level',t,vlevel
       call LIS_endrun()
    endif
    ! Preserve LIS unit/direction checks; the direction can be inverted
    ! if it is supported by the attributes table, as for the grid writer.
    found_units=.false.;found_dir=.false.
    do i=1,e%nunits
       if(trim(e%unittypes(i))==trim(unit))found_units=.true.
    enddo
    do i=1,e%ndirs
       if(trim(e%dirtypes(i))==trim(direction))found_dir=.true.
    enddo
    if(.not.found_units.or..not.found_dir)then
       write(LIS_logunit,*) &
            '[ERR] Unsupported units/direction for vector history ', &
            trim(e%short_name)
       call LIS_endrun()
    endif
    if(trim(e%units)/=trim(unit))then
       write(LIS_logunit,*) &
            '[ERR] Vector history requires output units equal to ' // &
            'diagnosed units for ', &
            trim(e%short_name)
       call LIS_endrun()
    endif
    call HYMAP3_vector_prepare_field(n,index,e)
    associate(f=>native_hist(n)%fields(index))
      if(value/=LIS_rc%udef)then
         v=value
         if(trim(direction)/=trim(e%dir))v=-v
         select case(e%timeAvgOpt)
         case(0)
            f%modelOutput(1,t,vlevel)=v
            f%count(t,vlevel)=1
         case(1,3)
            f%modelOutput(1,t,vlevel)=f%modelOutput(1,t,vlevel)+v
            !$OMP ATOMIC UPDATE
            f%count(t,vlevel)=f%count(t,vlevel)+1
         case(2)
            f%modelOutput(1,t,vlevel)=f%modelOutput(1,t,vlevel)+v
            f%modelOutput(2,t,vlevel)=v
            !$OMP ATOMIC UPDATE
            f%count(t,vlevel)=f%count(t,vlevel)+1
         case default
            write(LIS_logunit,*) &
                 '[ERR] Invalid native river history aggregation',e%timeAvgOpt
            call LIS_endrun()
         end select
         if(e%minMaxOpt/=0)then
            f%minimum(t,vlevel)=min(f%minimum(t,vlevel),v)
            f%maximum(t,vlevel)=max(f%maximum(t,vlevel),v)
         endif
      endif
      f%diagFlag=1
    end associate
  end subroutine HYMAP3_vector_diagnose

  subroutine HYMAP3_vector_write_history(n,filename)
    integer, intent(in) :: n
    character(*), intent(in) :: filename
    type(LIS_metadataEntry), pointer :: e
    type(HYMAP3_vector_history_field),pointer :: f
    integer :: nc,dim,dim_time,ng,v_id,v_lon,v_lat,v_area,v_next,v_time,st,vid
    integer :: i,cat,seen,seen_global,ierr
    real, allocatable :: local(:),global(:)
    character(150) :: name
    character(80) :: when
    if(HYMAP3_routing_struc(n)%vecflag/=1)then
       write(LIS_logunit,*) '[ERR] 1D history requires native vector domain'
       call LIS_endrun()
    endif
    if(LIS_rc%nensem(n)/=1)then
       write(LIS_logunit,*) &
            '[ERR] Native vector history ensemble is not supported'
       call LIS_endrun()
    endif
    ng=LIS_rc%glbnroutinggrid(n)
    if(ng/=HYMAP3_routing_struc(n)%vector_global_count)then
       write(LIS_logunit,*) '[ERR] Native vector history global count mismatch'
       call LIS_endrun()
    endif
    if(trim(LIS_rc%wout)/='netcdf')then
       write(LIS_logunit,*) &
            '[ERR] Native vector history requires LIS output format netcdf'
       call LIS_endrun()
    endif
    !ag(23Nov2026) Diagnostics are independent of LIS rectangular tile
    ! arrays. Verify selected fields exist collectively across MPI ranks.
    e=>LIS_histData(n)%head_routing_list
    do while(associated(e))
       if(e%selectOpt==1)then
          call HYMAP3_vector_prepare_field(n,e%index,e)
          seen=native_hist(n)%fields(e%index)%diagFlag
#if (defined SPMD)
          call MPI_ALLREDUCE(seen,seen_global,1,MPI_INTEGER,MPI_SUM, &
               LIS_mpi_comm,ierr)
#else
          seen_global=seen
#endif
          if(seen_global==0)then
             write(LIS_logunit,*) &
                  '[ERR] Native vector history variable not diagnosed: ', &
                  trim(e%short_name)
             call LIS_endrun()
          endif
       endif
       e=>e%next
    enddo
    if(LIS_masterproc)then
#if (defined USE_NETCDF4)
       st=nf90_create(trim(filename),NF90_NETCDF4, nc)
#else
       st=nf90_create(trim(filename),NF90_CLOBBER,nc)
#endif
       call check(st,'create vector history')
       call check(nf90_def_dim(nc,'domain_size',ng,dim), &
            'vector history domain_size')
       call check(nf90_def_dim(nc,'time',1,dim_time), &
            'vector history time dimension')
       call check(nf90_def_var(nc,'river_id',NF90_INT,(/dim/),v_id),'river_id')
       call check(nf90_def_var(nc,'lon',NF90_FLOAT,(/dim/),v_lon),'lon')
       call check(nf90_def_var(nc,'lat',NF90_FLOAT,(/dim/),v_lat),'lat')
       call check(nf90_def_var(nc,'HYMAP_grid_area',NF90_FLOAT, &
            (/dim/),v_area),'grid_area')
       call check(nf90_def_var(nc,'HYMAP_next_global',NF90_INT, &
            (/dim/),v_next),'next_global')
       call check(nf90_def_var(nc,'time',NF90_FLOAT,(/dim_time/),v_time), &
            'time')
       call check(nf90_put_att(nc,v_lon,'units','degrees_east'),'lon units')
       call check(nf90_put_att(nc,v_lat,'units','degrees_north'),'lat units')
       call check(nf90_put_att(nc,v_area,'units','m2'),'area units')
       write(when,'(a,i4.4,a,i2.2,a,i2.2,1x,i2.2,a,i2.2,a,i2.2)') &
            'minutes since ',LIS_rc%yr,'-',LIS_rc%mo,'-',LIS_rc%da, &
            LIS_rc%hr,':',LIS_rc%mn,':',LIS_rc%ss
       call check(nf90_put_att(nc,v_time,'units',trim(when)),'time units')
       call check(nf90_put_att(nc,NF90_GLOBAL,'title', &
            'HyMAP-3 routing history'),'title')
       call check(nf90_put_att(nc,NF90_GLOBAL,'institution', &
            'NASA Goddard Space Flight Center'),'institution')
       call check(nf90_put_att(nc,NF90_GLOBAL,'Conventions','CF-1.8'), &
            'conventions')
       call check(nf90_put_att(nc,NF90_GLOBAL,'domain_representation', &
            'global river elements; 1-based global IDs'), &
            'domain representation')
       e=>LIS_histData(n)%head_routing_list
       do while(associated(e))
          if(e%selectOpt==1)then
             if(e%vlevels/=1)then
                write(LIS_logunit,*) &
                     '[ERR] Native vector multilevel history not supported'
                call LIS_endrun()
             endif
             call define_var(e,1)
             if(e%timeAvgOpt==2)call define_var(e,2)
             if(e%minMaxOpt/=0)then
                call define_var(e,3)
                call define_var(e,4)
             endif
          endif
          e=>e%next
       enddo
       call check(nf90_enddef(nc),'enddef vector history')
       allocate(global(ng))
       call check(nf90_put_var(nc,v_id,[(i,i=1,ng)]),'river IDs')
       call check(nf90_put_var(nc,v_lon,HYMAP3_routing_struc(n)%vector_lon), &
            'lon values')
       call check(nf90_put_var(nc,v_lat,HYMAP3_routing_struc(n)%vector_lat), &
            'lat values')
       call check(nf90_put_var(nc,v_area, &
            HYMAP3_routing_struc(n)%vector_grarea_glb),'area values')
       call check(nf90_put_var(nc,v_next, &
            HYMAP3_routing_struc(n)%vector_next_glb),'next values')
       call check(nf90_put_var(nc,v_time,[0.0]),'time value')
    else
       allocate(global(ng))
    endif
    allocate(local(HYMAP3_routing_struc(n)%nseqall))
    e=>LIS_histData(n)%head_routing_list
    do while(associated(e))
       if(e%selectOpt==1)then
          f=>native_hist(n)%fields(e%index)
          if(e%vlevels/=1)then
             write(LIS_logunit,*) &
                  '[ERR] Native vector multilevel history not supported'
             call LIS_endrun()
          endif
          do cat=1,4
             if(cat==2.and.e%timeAvgOpt/=2)cycle
             if(cat>=3.and.e%minMaxOpt==0)cycle
             select case(cat)
             case(1)
                local=f%modelOutput(1,:,1)
                if(e%timeAvgOpt==1.or.e%timeAvgOpt==2)then
                   do i=1,size(local)
                      if(f%count(i,1)>0)then
                         local(i)=local(i)/f%count(i,1)
                      else
                         local(i)=LIS_rc%udef
                      endif
                   enddo
                endif
             case(2)
                local=f%modelOutput(2,:,1)
                where(f%count(:,1)==0)local=LIS_rc%udef
             case(3)
                local=f%minimum(:,1)
                where(f%count(:,1)==0)local=LIS_rc%udef
             case(4)
                local=f%maximum(:,1)
                where(f%count(:,1)==0)local=LIS_rc%udef
             end select
             call HYMAP3_gather_tiles(n,local,global)
             if(LIS_masterproc)then
                name=variable_name(e,cat)
                call check(nf90_inq_varid(nc,trim(name),vid),'lookup '// &
                     trim(name))
                call check(nf90_put_var(nc,vid,global),'write '//trim(name))
             endif
          enddo
       endif
       e=>e%next
    enddo
    if(LIS_masterproc)then
       call check(nf90_close(nc),'close vector history')
       write(LIS_logunit,*) '[INFO] Wrote native 1D vector history: ', &
            trim(filename)
    endif
    deallocate(local,global)
    !ag(23Nov2026) Reset independent native river accumulators only.
    ! LIS's land-tile history arrays remain untouched.
    e=>LIS_histData(n)%head_routing_list
    do while(associated(e))
       if(e%selectOpt==1)then
          f=>native_hist(n)%fields(e%index)
          f%modelOutput=0.
          f%count=0
          f%minimum=huge(1.)
          f%maximum=-huge(1.)
          f%diagFlag=0
       endif
       e=>e%next
    enddo
  contains
    subroutine check(err,what)
      integer, intent(in) :: err
      character(*),intent(in) :: what
      if(err/=nf90_noerr)then
         write(LIS_logunit,*) '[ERR] HYMAP3 vector history ',trim(what), &
              ': ',trim(nf90_strerror(err))
         call LIS_endrun()
      endif
    end subroutine check
    function variable_name(entry,which) result(out)
      type(LIS_metadataEntry),intent(in) :: entry
      integer,intent(in) :: which
      character(150) :: out
      select case(which)
      case(1)
         select case(entry%timeAvgOpt)
         case(0);out=trim(entry%short_name)//'_inst'
         case(1,2);out=trim(entry%short_name)//'_tavg'
         case(3);out=trim(entry%short_name)//'_acc'
         end select
      case(2);out=trim(entry%short_name)//'_inst'
      case(3);out=trim(entry%short_name)//'_min'
      case(4);out=trim(entry%short_name)//'_max'
      end select
    end function
    subroutine define_var(entry,which)
      type(LIS_metadataEntry),intent(in) :: entry
      integer,intent(in) :: which
      integer :: var
      character(150) :: title
      title=variable_name(entry,which)
      call check(nf90_def_var(nc,trim(title),NF90_FLOAT,(/dim/),var), &
           'define '//trim(title))
      call check(nf90_put_att(nc,var,'units',trim(entry%units)),'units')
      call check(nf90_put_att(nc,var,'standard_name', &
           trim(entry%standard_name)),'standard_name')
      call check(nf90_put_att(nc,var,'long_name',trim(entry%long_name)), &
           'long_name')
      call check(nf90_put_att(nc,var,'scale_factor',1.0),'scale_factor')
      call check(nf90_put_att(nc,var,'add_offset',0.0),'add_offset')
      call check(nf90_put_att(nc,var,'missing_value',LIS_rc%udef), &
           'missing_value')
      call check(nf90_put_att(nc,var,'_FillValue',LIS_rc%udef),'fill value')
      call check(nf90_put_att(nc,var,'vmin',entry%valid_min),'vmin')
      call check(nf90_put_att(nc,var,'vmax',entry%valid_max),'vmax')
    end subroutine define_var
  end subroutine HYMAP3_vector_write_history
end module HYMAP3_vectorHistoryMod
