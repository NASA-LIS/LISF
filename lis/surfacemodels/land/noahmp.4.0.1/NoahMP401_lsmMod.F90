!-----------------------BEGIN NOTICE -- DO NOT EDIT-----------------------
! NASA Goddard Space Flight Center
! Land Information System Framework (LISF)
! Version 7.8
!
! Copyright (c) 2026 United States Government as represented by the
! Administrator of the National Aeronautics and Space Administration.
! All Rights Reserved.
!-------------------------END NOTICE -- DO NOT EDIT-----------------------

!#include "LIS_misc.h"
module NoahMP401_lsmMod
!BOP
!
! !MODULE: NoahMP401_lsmMod
!
! !DESCRIPTION:
!
! This module provides the definition of derived data type used to
! control the operation of NoahMP401 model. It also provides the entry method
! for the initialization of NoahMP401-specific variables. The derived
! data type {\tt NoahMP401\_struc} includes the variables that specify
! the runtime options and other control variables as described below:
!
! \begin{description}
! \item[rfile]
!  name of the NoahMP401 restart file
! \item[rformat]
!  format of restart file (binary or netcdf) for NoahMP401
! \item[LDT\_ncvar\_vegetype]
!   LDT NetCDF variable name for vegetation type
! \item[LDT\_ncvar\_soiltype]
!   LDT NetCDF variable name for soil type
! \item[LDT\_ncvar\_tbot]
!   LDT NetCDF variable name for deep soil temperature
! \item[LDT\_ncvar\_planting]
!   LDT NetCDF variable name for planting date
! \item[LDT\_ncvar\_harvest]
!   LDT NetCDF variable name for harvest date
! \item[LDT\_ncvar\_season\_gdd]
!   LDT NetCDF variable name for growing season GDD
! \item[LDT\_ncvar\_soilcL1]
!   LDT NetCDF variable name for soil texture in layer 1
! \item[LDT\_ncvar\_soilcL2]
!   LDT NetCDF variable name for soil texture in layer 2
! \item[LDT\_ncvar\_soilcL3]
!   LDT NetCDF variable name for soil texture in layer 3
! \item[LDT\_ncvar\_soilcL4]
!   LDT NetCDF variable name for soil texture in layer 4
! \item[ts]
!   NoahMP401 model time step in second
! \item[count]
!   variable to keep track of the number of timesteps before an output
! \item[rstInterval]
!   restart writing interval
! \item[outInterval]
!   output writing interval
! \item[noahmp401]
!  NoahMP401 model specific variables
! \item[forc\_count]
!   counter of forcing data
! \item[dz8w]
!   reference height of temperature and humidity
! \item[dt]
!   timestep
! \item[sldpth]
!   thickness of soil layers
! \item[nsoil]
!   number of soil layers
! \item[nsnow]
!   maximum number of snow layers (e.g. 3)
! \item[landuse\_tbl\_name]
!   Noah model landuse parameter table
! \item[soil\_tbl\_name]
!   Noah model soil parameter table
! \item[gen\_tbl\_name]
!   Noah model general parameter table
! \item[noahmp\_tbl\_name]
!   NoahMP parameter table
! \item[landuse\_scheme\_name]
!   Landuse classification scheme
! \item[dveg\_opt]
!   dynamic vegetation, 1->off; 2->on); with opt\_crs=1
! \item[crs\_opt]
!   canopt stomatal resistance (1->Ball-Berry; 2->Jarvis)
! \item[btr\_opt]
!   soil moisture factor for stomatal resistance(1->Noah;2->CLM;3->SSiB)
! \item[run\_opt]
!   runoff and groundwater (1->SIMGM; 2->SIMTOP; 3->Schaake96; 4->BATS)
! \item[sfc\_opt]
!   surface layer drag coeff (CH \& CM) (1->M-O; 2->Chen97)
! \item[frz\_opt]
!   supercooled liquid water (1->NY06; 2->Koren99)
! \item[inf\_opt]
!   frozen soil permeability (1->NY06; 2->Koren99)
! \item[rad\_opt]
!   radiation transfer (1->gap=F(3D,cosz); 2->gap=0; 3->gap=1-Fveg)
! \item[alb\_opt]
!   snow surface albedo (1->BATS; 2->CLASS)
! \item[snf\_opt]
!   rainfall \& snowfall (1->Jordan91; 2->BATS; 3->Noah)
! \item[tbot\_opt]
!   lower boundary of soil temperature
! \item[stc\_opt]
!   snow/soil temperature time scheme
! \item[gla\_opt]
!   glacier option (1->phase change; 2->simple)
! \item[rsf\_opt]
!   surface resistance(1->Sakaguchi/Zeng;2->Seller;3->mod Sellers;4->1+snow)
! \item[soil\_opt]
!   soil configuration option
! \item[pedo\_opt]
!   soil pedotransfer function option
! \item[crop\_opt]
!   crop model option (0->none; 1->Liu et al.; 2->Gecros)
! \item[urban\_opt]
!   urban physics option
! \end{description}
!
! !REVISION HISTORY:
!  This module is generated with the Model Implementation Toolkit developed
!  by Shugong Wang for the NASA Land Information System Version 7. The initial 
!  specification of the module is defined by Sujay Kumar. 
!  10/25/18: Shugong Wang, Zhuo Wang Initial implementation for LIS 7 and NoahMP401
!
! !USES:
    use NoahMP401_module
    use LIS_constantsMod, only : LIS_CONST_PATH_LEN

    implicit none

    PRIVATE
    !-------------------------------------------------------------------------
    ! PUBLIC MEMBER FUNCTIONS
    !-------------------------------------------------------------------------
    public :: NoahMP401_ini
    !-------------------------------------------------------------------------
    ! PUBLIC TYPES
    !-------------------------------------------------------------------------
    public :: NoahMP401_struc
!EOP
    type, public :: NoahMP401_type_dec
        character(len=LIS_CONST_PATH_LEN) :: rfile
        character*256      :: rformat
        !-------------------------------------------------------------------------
        ! Parameter file names
        !-------------------------------------------------------------------------
        character*128      :: LDT_ncvar_vegetype
        character*128      :: LDT_ncvar_soiltype
        character*128      :: LDT_ncvar_shdfac_monthly
        character*128      :: LDT_ncvar_tbot
        character*128      :: LDT_ncvar_planting
        character*128      :: LDT_ncvar_harvest
        character*128      :: LDT_ncvar_season_gdd
        character*128      :: LDT_ncvar_soilcomp
        character*128      :: LDT_ncvar_soilcL1
        character*128      :: LDT_ncvar_soilcL2
        character*128      :: LDT_ncvar_soilcL3
        character*128      :: LDT_ncvar_soilcL4
        !-------------------------------------------------------------------------
        ! ts, Count, rstInterval, outInterval
        !-------------------------------------------------------------------------
        real               :: ts
        integer            :: count
        real               :: rstInterval
        integer            :: outInterval
        integer            :: forc_count
        !-------------------------------------------------------------------------
        ! Initial Model State for cold start
        !-------------------------------------------------------------------------
        real               :: init_tskin
        real               :: init_sneqv
        real               :: init_snowh
        real               :: init_canwat
        real, pointer      :: init_tslb(:)
        real, pointer      :: init_smc(:)
        real               :: init_zwt
        real               :: init_wa
        real               :: init_wt
        real               :: init_lai
        real, pointer      :: init_gecros_state(:)
        !-------------------------------------------------------------------------
        ! Constant Parameter
        !-------------------------------------------------------------------------
        real               :: dz8w
        real               :: dt
        real, pointer      :: sldpth(:)
        integer            :: nsoil
        integer            :: nsnow
        character(len=LIS_CONST_PATH_LEN) :: soil_tbl_name
        character(len=LIS_CONST_PATH_LEN) :: gen_tbl_name
        character(len=LIS_CONST_PATH_LEN) :: noahmp_tbl_name
        character(len=256) :: landuse_scheme_name
        integer            :: dveg_opt
        integer            :: crs_opt
        integer            :: btr_opt
        integer            :: run_opt
        integer            :: sfc_opt
        integer            :: frz_opt
        integer            :: inf_opt
        integer            :: rad_opt
        integer            :: alb_opt
        integer            :: snf_opt
        integer            :: tbot_opt
        integer            :: stc_opt
        integer            :: gla_opt
        integer            :: sndpth_gla_opt
        integer            :: rsf_opt
        integer            :: soil_opt
        integer            :: pedo_opt
        integer            :: crop_opt
        integer            :: urban_opt
        integer            :: row_min, row_max, col_min, col_max ! SW, for MMF  
        real, pointer      :: smoiseq(:,:,:)
        real, pointer      :: smcwtd(:,:)     !MMF state
        real, pointer      :: deeprech(:,:)   !MMF state
        real, pointer      :: rech(:,:)       !MMF state
        real, pointer      :: wtd(:,:)        !MMF state, SW, 09142021
        real, pointer      :: qslat(:,:)      !MMF state, SW
        real, pointer      :: qrfs(:,:)       !MMF state, SW
        real, pointer      :: qsprings(:,:)   !MMF state, SW
        real, pointer      :: fdepth(:,:)     !SW for MMF 09142021
        real, pointer      :: area(:,:)       !SW for MMF
        real, pointer      :: topo(:,:)       !SW for MMF
        real, pointer      :: eqwtd(:,:)      !SW for MMF
        real, pointer      :: riverbed(:,:)   !SW for MMF
        real, pointer      :: rivercond(:,:)  !SW for MMF 
        real, pointer      :: pexp(:,:)       !Additional MMF TML
        real, pointer      :: qrf(:,:)        !MMF output SW for MMF
        real, pointer      :: qspring(:,:)    !MMF output, SW 
        real, pointer      :: rechclim(:,:)   !SW 
        real, pointer      :: soil3d(:,:,:)   !SW, for MMF
        integer, pointer      :: soil2d(:,:)     !SW, for MMF 
        real, pointer      :: vege3d(:,:,:)   !SW, for MMF
        integer, pointer      :: vege2d(:,:)   !SW, for MMF 
        integer,allocatable:: rct_idx(:,:) ! col, row, tile 
        type(NoahMP401dec), pointer :: noahmp401(:)
    end type NoahMP401_type_dec

    type(NoahMP401_type_dec), pointer :: NOAHMP401_struc(:)
 
contains 

!BOP
!
! !ROUTINE: NoahMP401_ini
! \label{NoahMP401_ini}
!
! !INTERFACE:
    subroutine NoahMP401_ini()
! !USES:
        !use LIS_coreMod, only : LIS_rc
        use LIS_coreMod
        use LIS_logMod, only : LIS_verify, LIS_logunit
        use LIS_timeMgrMod, only : LIS_clock,  LIS_calendar, &
            LIS_update_timestep, LIS_registerAlarm
        use LIS_surfaceModelDataMod, only : LIS_sfmodel_struc
! !DESCRIPTION:
!
!  This routine creates the datatypes and allocates memory for NoahMP401-specific
!  variables. It also invokes the routine to read the runtime specific options
!  for NoahMP401 from the configuration file.
!
!  The routines invoked are:
!  \begin{description}
!   \item[NoahMP401\_readcrd](\ref{NoahMP401_readcrd})\\
!    reads the runtime options for NoahMP401 model
!  \end{description}
!EOP
        implicit none        
        integer  :: n, t, num_t, col, row     
        integer  :: status   
        character*3 :: fnest ! EMK for RHMin
        ! allocate memory for nest 
        allocate(NOAHMP401_struc(LIS_rc%nnest))
 
        ! read configuation information from lis.config file
        call NoahMP401_readcrd()

        do n=1, LIS_rc%nnest
            ! allocate memory for all tiles in current nest 
            allocate(NOAHMP401_struc(n)%noahmp401(LIS_rc%npatch(n, LIS_rc%lsm_index)))
            !------------------------------------------------------------------------
            ! allocate memory for vector variables passed to model interfaces        
            ! TODO: check the following allocation statements carefully!
            !------------------------------------------------------------------------
            ! allocate memory for multilevel spatial parameter
            do t=1, LIS_rc%npatch(n, LIS_rc%lsm_index)
                allocate(NOAHMP401_struc(n)%noahmp401(t)%shdfac_monthly(12))
                allocate(NOAHMP401_struc(n)%noahmp401(t)%soilcomp(8))
             enddo

            ! allocate memory for state variables
            do t=1, LIS_rc%npatch(n, LIS_rc%lsm_index)
                allocate(NOAHMP401_struc(n)%noahmp401(t)%smc(NOAHMP401_struc(n)%nsoil))
                allocate(NOAHMP401_struc(n)%noahmp401(t)%sh2o(NOAHMP401_struc(n)%nsoil))
                allocate(NOAHMP401_struc(n)%noahmp401(t)%tslb(NOAHMP401_struc(n)%nsoil))
                allocate(NOAHMP401_struc(n)%noahmp401(t)%tsno(NOAHMP401_struc(n)%nsnow))
                allocate(NOAHMP401_struc(n)%noahmp401(t)%zss( NOAHMP401_struc(n)%nsnow + NOAHMP401_struc(n)%nsoil))
                allocate(NOAHMP401_struc(n)%noahmp401(t)%snowice(NOAHMP401_struc(n)%nsnow))
                allocate(NOAHMP401_struc(n)%noahmp401(t)%snowliq(NOAHMP401_struc(n)%nsnow))
                allocate(NOAHMP401_struc(n)%noahmp401(t)%smoiseq(NOAHMP401_struc(n)%nsoil))
                allocate(NOAHMP401_struc(n)%noahmp401(t)%gecros_state(60))
                allocate(NOAHMP401_struc(n)%noahmp401(t)%relsmc(NOAHMP401_struc(n)%nsoil))
#ifdef PARFLOW
                allocate(NOAHMP401_struc(n)%noahmp401(t)%wtrflx(NOAHMP401_struc(n)%nsoil))
#endif
            enddo

            ! initialize forcing variables to zeros
            do t=1, LIS_rc%npatch(n, LIS_rc%lsm_index)
                NOAHMP401_struc(n)%noahmp401(t)%lwdown = 0.0
                NOAHMP401_struc(n)%noahmp401(t)%swdown = 0.0
                NOAHMP401_struc(n)%noahmp401(t)%psurf = 0.0
                NOAHMP401_struc(n)%noahmp401(t)%prcp = 0.0
                NOAHMP401_struc(n)%noahmp401(t)%tair = 0.0
                NOAHMP401_struc(n)%noahmp401(t)%qair = 0.0
                NOAHMP401_struc(n)%noahmp401(t)%wind_e = 0.0
                NOAHMP401_struc(n)%noahmp401(t)%wind_n = 0.0
                NOAHMP401_struc(n)%noahmp401(t)%sfcheadrt = 0.0

                !ag(05Jan2021)
                NOAHMP401_struc(n)%noahmp401(t)%rivsto = 0.0
                NOAHMP401_struc(n)%noahmp401(t)%fldsto = 0.0
                NOAHMP401_struc(n)%noahmp401(t)%fldfrc = 0.0
#ifdef PARFLOW
                NOAHMP401_struc(n)%noahmp401(t)%wtrflx = 0.0
#endif
            enddo ! end of tile (t) loop

            !------------------------------------------------------------------------
            ! Model timestep Alarm
            !------------------------------------------------------------------------
            NOAHMP401_struc(n)%forc_count = 0

            call LIS_update_timestep(LIS_rc, n, NOAHMP401_struc(n)%ts)

            write(fnest,'(i3.3)') n
            call LIS_registerAlarm("NoahMP401 model alarm "//trim(fnest),&
                                   NOAHMP401_struc(n)%ts, &
                                   NOAHMP401_struc(n)%ts)

            call LIS_registerAlarm("NoahMP401 restart alarm "//trim(fnest), &
                                   NOAHMP401_struc(n)%ts,&
                                   NOAHMP401_struc(n)%rstInterval)
            
            ! EMK Add alarm to reset tair_agl_min for RHMin.  This should 
            ! match the output interval, since that is used for calculating 
            ! Tair_F_min.            
            call LIS_registerAlarm("NoahMP401 RHMin alarm "//trim(fnest),&
                 NOAHMP401_struc(n)%ts,&
                 LIS_sfmodel_struc(n)%outInterval)
            if (LIS_sfmodel_struc(n)%outInterval .gt. 86400 .or. &
                 trim(LIS_sfmodel_struc(n)%outIntervalType) .eq. "dekad") then
               write(LIS_logunit,*) &
                    '[WARN] If RHMin is selected for output, please reset ', &
                    'surface model output interval to no more than 24 hours.'
            end if

            ! Initialize min/max values to implausible values.
            NOAHMP401_struc(n)%noahmp401(:)%tair_agl_min = 999.0
            NOAHMP401_struc(n)%noahmp401(:)%rhmin = 999.0

            !------------------------------------------------------------------------
            ! TODO: setup number of soil moisture/temperature layers and depth here  
            !------------------------------------------------------------------------
            ! TODO: set number of soil moisture layers in surface model
            LIS_sfmodel_struc(n)%nsm_layers = NOAHMP401_struc(n)%nsoil
            ! TODO: set number of soil temperature layers in surface model
            LIS_sfmodel_struc(n)%nst_layers = NOAHMP401_struc(n)%nsoil
            allocate(LIS_sfmodel_struc(n)%lyrthk(NOAHMP401_struc(n)%nsoil))
            !LIS_sfmodel_struc(n)%lyrthk(:) = NOAHMP401_struc(n)%sldpth(:)
            !EMK...Output soil layer thicknesses in centimeters for 
            !consistency with other LSMs.  
            LIS_sfmodel_struc(n)%lyrthk(:) = &
                 100*NOAHMP401_struc(n)%sldpth(:)
            LIS_sfmodel_struc(n)%ts = NOAHMP401_struc(n)%ts
            
            !SW, for MMF, 09202021
            if(NOAHMP401_struc(n)%run_opt .eq. 5) then 
                !NOAHMP401_struc(n)%row_min = huge(1)
                !NOAHMP401_struc(n)%row_max = 0 
                !NOAHMP401_struc(n)%col_min = huge(1)
                !NOAHMP401_struc(n)%col_max = 0 
                !do t = 1, LIS_rc%npatch(n, LIS_rc%lsm_index)
                !    NOAHMP401_struc(n)%row_min = min(NOAHMP401_struc(n)%row_min, LIS_surface(n, LIS_rc%lsm_index)%tile(t)%row)
                !    NOAHMP401_struc(n)%row_max = max(NOAHMP401_struc(n)%row_max, LIS_surface(n, LIS_rc%lsm_index)%tile(t)%row) 
                !    NOAHMP401_struc(n)%col_min = min(NOAHMP401_struc(n)%col_min, LIS_surface(n, LIS_rc%lsm_index)%tile(t)%col)
                !    NOAHMP401_struc(n)%col_max = max(NOAHMP401_struc(n)%col_max, LIS_surface(n, LIS_rc%lsm_index)%tile(t)%col) 
                !enddo 


                NOAHMP401_struc(n)%row_min = 1
                NOAHMP401_struc(n)%row_max = LIS_rc%lnr(n)
                NOAHMP401_struc(n)%col_min = 1
                NOAHMP401_struc(n)%col_max = LIS_rc%lnc(n)

                allocate(NOAHMP401_struc(n)%rct_idx(NOAHMP401_struc(n)%col_min:NOAHMP401_struc(n)%col_max, &
                                                    NOAHMP401_struc(n)%row_min:NOAHMP401_struc(n)%row_max))
                
                NOAHMP401_struc(n)%rct_idx(:,:) = LIS_rc%udef 
                do t = 1, LIS_rc%npatch(n, LIS_rc%lsm_index)
                    NOAHMP401_struc(n)%rct_idx(LIS_surface(n, LIS_rc%lsm_index)%tile(t)%col, &
                                               LIS_surface(n, LIS_rc%lsm_index)%tile(t)%row) = t
                enddo

                !num_t = (NOAHMP401_struc(n)%row_max - NOAHMP401_struc(n)%row_min + 1) * &
                !        (NOAHMP401_struc(n)%col_max - NOAHMP401_struc(n)%col_min + 1) 
                !col = NOAHMP401_struc(n)%col_min
                !row = NOAHMP401_struc(n)%row_min
                !do t = 1, num_t
                !    NOAHMP401_struc(n)%rct_idx(col,row) = 1;
                !    col = col + 1;
                !    if (col .gt. NOAHMP401_struc(n)%col_max) then
                !        col = NOAHMP401_struc(n)%col_min
                !        row = row + 1;
                !        if (col .gt. NOAHMP401_struc(n)%col_max + 1) then
                !            print *, "WARNING: rct_idx array exceeds declared size"
                !        end if
                !    end if    
                !enddo                 
                !print*, t

                ! allocate 2D data structure for MMF 10 DEC 2021; Now all col x row TML
                allocate(NOAHMP401_struc(n)%smoiseq(NOAHMP401_struc(n)%col_min:NOAHMP401_struc(n)%col_max, &
                                                    NOAHMP401_struc(n)%row_min:NOAHMP401_struc(n)%row_max, &
                                                    NOAHMP401_struc(n)%nsoil))

                allocate(NOAHMP401_struc(n)%smcwtd(NOAHMP401_struc(n)%col_min:NOAHMP401_struc(n)%col_max, &
                                                    NOAHMP401_struc(n)%row_min:NOAHMP401_struc(n)%row_max))
                allocate(NOAHMP401_struc(n)%deeprech(NOAHMP401_struc(n)%col_min:NOAHMP401_struc(n)%col_max, &
                                                    NOAHMP401_struc(n)%row_min:NOAHMP401_struc(n)%row_max))
                allocate(NOAHMP401_struc(n)%rech(NOAHMP401_struc(n)%col_min:NOAHMP401_struc(n)%col_max, &
                                                    NOAHMP401_struc(n)%row_min:NOAHMP401_struc(n)%row_max))
                allocate(NOAHMP401_struc(n)%wtd(NOAHMP401_struc(n)%col_min:NOAHMP401_struc(n)%col_max, &
                                                    NOAHMP401_struc(n)%row_min:NOAHMP401_struc(n)%row_max))
                allocate(NOAHMP401_struc(n)%qslat(NOAHMP401_struc(n)%col_min:NOAHMP401_struc(n)%col_max, &
                                                    NOAHMP401_struc(n)%row_min:NOAHMP401_struc(n)%row_max))
                allocate(NOAHMP401_struc(n)%qrfs(NOAHMP401_struc(n)%col_min:NOAHMP401_struc(n)%col_max, &
                                                    NOAHMP401_struc(n)%row_min:NOAHMP401_struc(n)%row_max))
                allocate(NOAHMP401_struc(n)%qsprings(NOAHMP401_struc(n)%col_min:NOAHMP401_struc(n)%col_max, &
                                                    NOAHMP401_struc(n)%row_min:NOAHMP401_struc(n)%row_max))
                allocate(NOAHMP401_struc(n)%fdepth(NOAHMP401_struc(n)%col_min:NOAHMP401_struc(n)%col_max, &
                                                    NOAHMP401_struc(n)%row_min:NOAHMP401_struc(n)%row_max))
                allocate(NOAHMP401_struc(n)%area(NOAHMP401_struc(n)%col_min:NOAHMP401_struc(n)%col_max, &
                                                    NOAHMP401_struc(n)%row_min:NOAHMP401_struc(n)%row_max))
                allocate(NOAHMP401_struc(n)%topo(NOAHMP401_struc(n)%col_min:NOAHMP401_struc(n)%col_max, &
                                                    NOAHMP401_struc(n)%row_min:NOAHMP401_struc(n)%row_max))
                allocate(NOAHMP401_struc(n)%eqwtd(NOAHMP401_struc(n)%col_min:NOAHMP401_struc(n)%col_max, &
                                                    NOAHMP401_struc(n)%row_min:NOAHMP401_struc(n)%row_max))
                allocate(NOAHMP401_struc(n)%riverbed(NOAHMP401_struc(n)%col_min:NOAHMP401_struc(n)%col_max, &
                                                    NOAHMP401_struc(n)%row_min:NOAHMP401_struc(n)%row_max))
                allocate(NOAHMP401_struc(n)%rivercond(NOAHMP401_struc(n)%col_min:NOAHMP401_struc(n)%col_max, &
                                                    NOAHMP401_struc(n)%row_min:NOAHMP401_struc(n)%row_max))
                allocate(NOAHMP401_struc(n)%pexp(NOAHMP401_struc(n)%col_min:NOAHMP401_struc(n)%col_max, &
                                                    NOAHMP401_struc(n)%row_min:NOAHMP401_struc(n)%row_max))
                allocate(NOAHMP401_struc(n)%qrf(NOAHMP401_struc(n)%col_min:NOAHMP401_struc(n)%col_max, &
                                                    NOAHMP401_struc(n)%row_min:NOAHMP401_struc(n)%row_max))
                allocate(NOAHMP401_struc(n)%qspring(NOAHMP401_struc(n)%col_min:NOAHMP401_struc(n)%col_max, &
                                                    NOAHMP401_struc(n)%row_min:NOAHMP401_struc(n)%row_max))
                allocate(NOAHMP401_struc(n)%rechclim(NOAHMP401_struc(n)%col_min:NOAHMP401_struc(n)%col_max, &
                                                    NOAHMP401_struc(n)%row_min:NOAHMP401_struc(n)%row_max))

                allocate(NOAHMP401_struc(n)%soil3d(NOAHMP401_struc(n)%col_min:NOAHMP401_struc(n)%col_max, &
                                                    NOAHMP401_struc(n)%row_min:NOAHMP401_struc(n)%row_max, &
                                                    LIS_rc%nsoiltypes)) ! 16 is the number of soil categories, hardcoded temporarily 
                allocate(NOAHMP401_struc(n)%soil2d(NOAHMP401_struc(n)%col_min:NOAHMP401_struc(n)%col_max, &
                                                    NOAHMP401_struc(n)%row_min:NOAHMP401_struc(n)%row_max))
                allocate(NOAHMP401_struc(n)%vege3d(NOAHMP401_struc(n)%col_min:NOAHMP401_struc(n)%col_max, &
                                                    NOAHMP401_struc(n)%row_min:NOAHMP401_struc(n)%row_max, &
                                                    LIS_rc%nsurfacetypes)) ! 20 is the number of surfacetype categories, hardcoded temporarily 
                allocate(NOAHMP401_struc(n)%vege2d(NOAHMP401_struc(n)%col_min:NOAHMP401_struc(n)%col_max, &
                                                    NOAHMP401_struc(n)%row_min:NOAHMP401_struc(n)%row_max))
            endif
        enddo
    end subroutine NoahMP401_ini
end module NoahMP401_lsmMod
