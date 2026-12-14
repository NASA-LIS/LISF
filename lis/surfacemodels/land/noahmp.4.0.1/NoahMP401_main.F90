!-----------------------BEGIN NOTICE -- DO NOT EDIT-----------------------
! NASA Goddard Space Flight Center
! Land Information System Framework (LISF)
! Version 7.8
!
! Copyright (c) 2026 United States Government as represented by the
! Administrator of the National Aeronautics and Space Administration.
! All Rights Reserved.
!-------------------------END NOTICE -- DO NOT EDIT-----------------------

#include "LIS_misc.h"
!BOP
!
! !ROUTINE: NoahMP401_main
! \label{NoahMP401_main}
!
! !REVISION HISTORY:
!  This subroutine is generated with the Model Implementation Toolkit
!  developed by Shugong Wang for the NASA Land Information System V7.
!  The initial specification of the subroutine is by Sujay Kumar.
!
!   10/25/18: Shugong Wang, Zhuo Wang; initial implementation for NoahMP401 with LIS-7
!   05/15/19: Yeosang Yoon; code added for snow DA to work
!   10/29/19: David Mocko; Added RELSMC to output, and an option
!                          for different units for Qs/Qsb/Albedo
!   03/09/22: David Mocko: Fixed "input LAI" for dynamic vegetation options 7/8/9
!   06/26/26: Hiroko Beaudoing: added irrigation scheme of Rodell et al 2026
!
! !INTERFACE:
subroutine NoahMP401_main(n)
  ! !USES:
    use LIS_coreMod
    use LIS_histDataMod
    use LIS_timeMgrMod, only : LIS_isAlarmRinging
    use LIS_constantsMod,  only : LIS_CONST_RHOFW   !New
    use LIS_vegDataMod,    only : LIS_lai, LIS_sai
    use LIS_logMod, only     : LIS_logunit, LIS_endrun
    use LIS_FORC_AttributesMod
    use NoahMP401_lsmMod
    use LIS_irrigationMod, only: LIS_irrig_state
    use IRRIGATION_MODULE
    use module_sf_noahmp_groundwater_401, only : WTABLE_mmf_noahmp

    implicit none
! !ARGUMENTS:
    integer, intent(in)  :: n
    integer              :: t
    integer              :: i
    real                 :: dt
    real                 :: lat, lon
    real                 :: tempval
    integer              :: row, col, tid, ridx, cidx
    integer              :: year, month, day, hour, minute, second
    logical              :: alarmCheck

!
! !DESCRIPTION:
!  This is the entry point for calling the NoahMP401 physics.
!  This routine calls the {\tt noahmp_driver_401} routine that performs
!  the land surface computations, to solve water and energy equations.

!  The arguments are:
!  \begin{description}
!  \item[n]
!    index of the nest
!  \end{description}
!EOP

! define variables for NoahMP401
    real                 :: tmp_latitude           ! latitude in decimal degree [rad]
    real                 :: tmp_longitude          ! longitude in decimal year [rad]
    integer              :: tmp_year               ! year of the current time step [-]
    integer              :: tmp_month              ! month of the current time step [-]
    integer              :: tmp_day                ! day of the current time step [-]
    integer              :: tmp_hour               ! hour of the current time step [-]
    integer              :: tmp_minute             ! minute of the current time step [-]
    real                 :: tmp_dz8w               ! reference height of temperature and humidity [m]
    real                 :: tmp_dt                 ! timestep [s]
    integer              :: tmp_ttile              ! tile No. [-]
    integer              :: tmp_itimestep          ! timestep number [-]

    real, allocatable    :: tmp_sldpth(:)          ! thickness of soil layers [m]
    integer              :: tmp_nsoil              ! number of soil layers [-]
    integer              :: tmp_nsnow              ! maximum number of snow layers (e.g. 3) [-]
    integer              :: tmp_vegetype           ! vegetation type [-]
    integer              :: tmp_soiltype           ! soil type [-]
    real, allocatable    :: tmp_shdfac_monthly(:)  ! monthly values for green vegetation fraction []
    real                 :: tmp_tbot               ! deep soil temperature [K]
    integer              :: tmp_urban_vegetype     ! urban land cover type index [-]
    integer              :: tmp_cropcat            ! crop category [-]
    real                 :: tmp_planting           ! planting date [-]
    real                 :: tmp_harvest            ! harvest date [-]
    real                 :: tmp_season_gdd         ! growing season GDD [-]
    character            :: tmp_landuse_tbl_name   ! Noah model landuse parameter table [-]
    character            :: tmp_soil_tbl_name      ! Noah model soil parameter table [-]
    character            :: tmp_gen_tbl_name       ! Noah model general parameter table [-]
    character            :: tmp_noahmp_tbl_name    ! NoahMP parameter table [-]
    integer              :: tmp_dveg_opt           ! dynamic vegetation, (1->off; 2->on); with opt_crs=1 [-]
    integer              :: tmp_crs_opt            ! canopt stomatal resistance (1->Ball-Berry; 2->Jarvis) [-]
    integer              :: tmp_btr_opt            ! soil moisture factor for stomatal resistance (1->Noah;2->CLM;3->SSiB) [-]
    integer              :: tmp_run_opt            ! runoff and groundwater (1->SIMGM; 2->SIMTOP; 3->Schaake96; 4->BATS) [-]
    integer              :: tmp_sfc_opt            ! surface layer drag coeff (CH & CM) (1->M-O; 2->Chen97) [-]
    integer              :: tmp_frz_opt            ! supercooled liquid water (1->NY06; 2->Koren99) [-]
    integer              :: tmp_inf_opt            ! frozen soil permeability (1->NY06; 2->Koren99) [-]
    integer              :: tmp_rad_opt            ! radiation transfer (1->gap=F(3D,cosz); 2->gap=0; 3->gap=1-Fveg) [-]
    integer              :: tmp_alb_opt            ! snow surface albedo (1->BATS; 2->CLASS) [-]
    integer              :: tmp_snf_opt            ! rainfall & snowfall (1->Jordan91; 2->BATS; 3->Noah) [-]
    integer              :: tmp_tbot_opt           ! lower boundary of soil temperature [-]
    integer              :: tmp_stc_opt            ! snow/soil temperature time scheme [-]
    integer              :: tmp_gla_opt            ! glacier option (1->phase change; 2->simple) [-]
    integer              :: tmp_sndpth_gla_opt     ! snow depth max for glacier model [mm]
    integer              :: tmp_rsf_opt            ! surface resistance (1->Sakaguchi/Zeng;2->Seller;3->mod Sellers;4->1+snow) [-]
    integer              :: tmp_soil_opt           ! soil configuration option [-]
    integer              :: tmp_pedo_opt           ! soil pedotransfer function option [-]
    integer              :: tmp_crop_opt           ! crop model option (0->none; 1->Liu et al.; 2->Gecros) [-]
    integer              :: tmp_iz0tlnd            ! option of Chen adjustment of Czil (not used) [-]
    integer              :: tmp_urban_opt          ! urban physics option [-]
    real, allocatable    :: tmp_soilcomp(:)        ! soil sand and clay percentage [-]
    real                 :: tmp_soilcL1            ! soil texture in layer 1 [-]
    real                 :: tmp_soilcL2            ! soil texture in layer 2 [-]
    real                 :: tmp_soilcL3            ! soil texture in layer 3 [-]
    real                 :: tmp_soilcL4            ! soil texture in layer 4 [-]
    real                 :: tmp_tair               ! air temperature [K]
    real                 :: tmp_psurf              ! air pressure [Pa]
    real                 :: tmp_wind_e             ! U wind component [m/s]
    real                 :: tmp_wind_n             ! V wind component [m/s]
    real                 :: tmp_qair               ! specific humidity [kg/kg]
    real                 :: tmp_swdown             ! downward solar radiation [W m-2]
    real                 :: tmp_lwdown             ! downward longwave radiation [W m-2]
    real                 :: tmp_prcp               ! total precipitation (rainfall+snowfall) [mm]
    real                 :: tmp_tsk                ! surface radiative temperature [K]
    real                 :: tmp_hfx                ! sensible heat flux [W m-2]
!   real                 :: tmp_fsh                ! sensible heat flux [W/m2]

    real                 :: tmp_qfx                ! latent heat flux [kg s-1 m-2]
    real                 :: tmp_lh                 ! latent heat flux [W m-2]
    real                 :: tmp_grdflx             ! ground/snow heat flux [W m-2]
    real                 :: tmp_sfcrunoff          ! accumulated surface runoff [m]
    real                 :: tmp_udrrunoff          ! accumulated sub-surface runoff [m]
    real                 :: tmp_albedo             ! total grid albedo [-]

    real                 :: tmp_snowc              ! snow cover fraction [-]
    real, allocatable    :: tmp_smc(:)             ! volumetric soil moisture [m3/m3]
    real, allocatable    :: tmp_sh2o(:)            ! volumetric liquid soil moisture [m3/m3]
    real, allocatable    :: tmp_tslb(:)            ! soil temperature [K]
    real                 :: tmp_sneqv              ! snow water equivalent [mm]
    real                 :: tmp_snowh              ! physical snow depth [m]
    real                 :: tmp_canwat             ! total canopy water + ice [mm]
    real                 :: tmp_acsnom             ! accumulated snow melt leaving pack [-]
    real                 :: tmp_acsnow             ! accumulated snow on grid [mm]
    real                 :: tmp_emiss              ! surface bulk emissivity [-]
    real                 :: tmp_rs                 ! total stomatal resistance [s/m]
    integer              :: tmp_isnow              ! actual no. of snow layers [-]
    real                 :: tmp_tv                 ! vegetation leaf temperature [K]
    real                 :: tmp_tg                 ! bulk ground surface temperature [K]
    real                 :: tmp_canice             ! canopy-intercepted ice [mm]
    real                 :: tmp_canliq             ! canopy-intercepted liquid water [mm]
    real                 :: tmp_eah                ! canopy air vapor pressure [Pa]
    real                 :: tmp_tah                ! canopy air temperature [K]
    real                 :: tmp_cm                 ! bulk momentum drag coefficient [-]
    real                 :: tmp_ch                 ! bulk sensible heat exchange coefficient [-]
    real                 :: tmp_fwet               ! wetted or snowed fraction of canopy [-]
    real                 :: tmp_sneqvo             ! snow mass at last time step [mm h2o]
    real                 :: tmp_albold             ! snow albedo at last time step [-]
    real                 :: tmp_qsnow              ! snowfall on the ground [mm/s]
    real                 :: tmp_wslake             ! lake water storage [mm]
    real                 :: tmp_zwt                ! water table depth [m]
    real                 :: tmp_wa                 ! water in the "aquifer" [mm]
    real                 :: tmp_wt                 ! water in aquifer and saturated soil [mm]
    real, allocatable    :: tmp_tsno(:)            ! snow layer temperature [K]
    real, allocatable    :: tmp_zss(:)             ! snow/soil layer depth from snow surface [m]
    real, allocatable    :: tmp_snowice(:)         ! snow layer ice [mm]
    real, allocatable    :: tmp_snowliq(:)         ! snow layer liquid water [mm]
    real                 :: tmp_lfmass             ! leaf mass [g/m2]
    real                 :: tmp_rtmass             ! mass of fine roots [g/m2]
    real                 :: tmp_stmass             ! stem mass [g/m2]
    real                 :: tmp_wood               ! mass of wood (including woody roots) [g/m2]
    real                 :: tmp_stblcp             ! stable carbon in deep soil [g/m2]
    real                 :: tmp_fastcp             ! short-lived carbon in shallow soil [g/m2]
    real                 :: tmp_lai                ! leaf area index [-]
    real                 :: tmp_sai                ! stem area index [-]
    real                 :: tmp_tauss              ! snow age factor [-]
    real, allocatable    :: tmp_smoiseq(:)         ! equilibrium volumetric soil moisture content [m3/m3]
    real                 :: tmp_smcwtd             ! soil moisture content in the layer to the water table when deep [-]
    real                 :: tmp_deeprech           ! recharge to the water table when deep [-]
    real                 :: tmp_rech               ! recharge to the water table (diagnostic) [-]
    real                 :: tmp_grain              ! mass of grain XING [g/m2]
    real                 :: tmp_gdd                ! growing degree days XING (based on 10C) [-]
    integer              :: tmp_pgs                ! growing degree days XING [-]
    real, allocatable    :: tmp_gecros_state(:)    ! optional gecros crop [-]
    real                 :: tmp_t2mv               ! 2m temperature of vegetation part [K]
    real                 :: tmp_t2mb               ! 2m temperature of bare ground part [K]
    real                 :: tmp_q2mv               ! 2m mixing ratio of vegetation part [-]
    real                 :: tmp_q2mb               ! 2m mixing ratio of bare ground part [-]
    real                 :: tmp_trad               ! surface radiative temperature [K]
    real                 :: tmp_nee                ! net ecosys exchange of CO2 [g/m2/s CO2]
    real                 :: tmp_gpp                ! gross primary assimilation of carbon [g/m2/s C]
    real                 :: tmp_npp                ! net primary productivity of carbon [g/m2/s C]
    real                 :: tmp_fveg               ! Noah-MP green vegetation fraction [-]
    real                 :: tmp_runsf              ! surface runoff [mm/s]
    real                 :: tmp_runsb              ! subsurface runoff [mm/s]
    real                 :: tmp_ecan               ! evaporation of intercepted water [mm/s]
    real                 :: tmp_edir               ! soil surface evaporation rate [mm/s]
    real                 :: tmp_etran              ! transpiration rate [mm/s]
    real                 :: tmp_rainf              ! rainfall rate [kg s-1]
    real                 :: tmp_snowf              ! snowfall rate [kg s-1]
    real                 :: tmp_fsa                ! total absorbed solar radiation [W/m2]
    real                 :: tmp_fira               ! total net longwave radiation [+ to atm] [W/m2]
    real                 :: tmp_apar               ! photosyn active energy by canopy [W/m2]
    real                 :: tmp_psn                ! total photosynthesis [+] [umol co2/m2/s]
    real                 :: tmp_sav                ! solar radiation absorbed by vegetation [W/m2]
    real                 :: tmp_sag                ! solar radiation absorbed by ground [W/m2]
    real                 :: tmp_rssun              ! sunlit leaf stomatal resistance [s/m]
    real                 :: tmp_rssha              ! shaded leaf stomatal resistance [s/m]
    real                 :: tmp_bgap               ! between gap fraction [-]
    real                 :: tmp_wgap               ! within gap fraction [-]
    real                 :: tmp_tgb                ! bare ground temperature [K]
    real                 :: tmp_tgv                ! under canopy ground temperature [K]
    real                 :: tmp_chv                ! sensible heat exchange coefficient vegetated [-]
    real                 :: tmp_chb                ! sensible heat exchange coefficient bare-ground [-]
    real                 :: tmp_shg                ! veg ground sensible heat [+ to atm] [W/m2]
    real                 :: tmp_shc                ! canopy sensible heat [+ to atm] [W/m2]
    real                 :: tmp_shb                ! bare sensible heat [+ to atm] [W/m2]
    real                 :: tmp_evg                ! veg ground evaporation [+ to atm] [W/m2]
    real                 :: tmp_evb                ! bare soil evaporation [+ to atm] [W/m2]
    real                 :: tmp_ghv                ! veg ground heat flux [+ to soil] [W/m2]
    real                 :: tmp_ghb                ! bare ground heat flux [+ to soil] [W/m2]
    real                 :: tmp_irg                ! veg ground net LW radiation [+ to atm] [W/m2]
    real                 :: tmp_irc                ! canopy net LW radiation [+ to atm] [W/m2]
    real                 :: tmp_irb                ! bare net LW radiation [+ to atm] [W/m2]
    real                 :: tmp_tr                 ! transpiration [ to atm] [W/m2]
    real                 :: tmp_evc                ! canopy evaporation heat [to atm] [W/m2]
    real                 :: tmp_fgev_pet, tmp_fcev_pet, tmp_fctr_pet
    real                 :: tmp_potevap
    real                 :: tmp_chleaf             ! leaf exchange coefficient [-]
    real                 :: tmp_chuc               ! under canopy exchange coefficient [-]
    real                 :: tmp_chv2               ! veg 2m exchange coefficient [-]
    real                 :: tmp_chb2               ! bare 2m exchange coefficient [-]
    real                 :: tmp_qsnbot             ! melting water out of snow bottom [kg m-2 s-1]
    real                 :: tmp_subsnow            ! snow sublimation rate [kg m-2 s-1]
    real                 :: tmp_pah                ! precipitation advected heat - total (W/m2)
    real, allocatable    :: tmp_relsmc(:)          ! relative soil moisture [-]

    ! Code added by Zhuo Wang 02/28/2019
    real                 :: AvgSurfT_out           ! average surface temperature [K]
    real                 :: TWS_out                ! terrestrial water storage [mm]
    ! Code added by David Mocko 04/25/2019
    real                 :: startsm, startswe, startint, startgw, endsm

    real, dimension(1,1) :: tmp_sfcheadrt          ! extra input  for WRF-HYDRO [m]
    real, dimension(1,1) :: tmp_infxs1rt           ! extra output for WRF-HYDRO [m]
    real, dimension(1,1) :: tmp_soldrain1rt        ! extra output for WRF-HYDRO [m]
#ifdef PARFLOW
    real                 :: tmp_qinsur             ! water input on soil surface [m/s]
    real, allocatable     :: tmp_etrani(:)          ! evapotranspiration from soil layers [mm s-1]
    real, allocatable, dimension(:)   :: tmp_qinsur_array
    real, allocatable, dimension(:,:) :: tmp_etrani_array
#endif

    ! TML: Debugging term to print model variables if set to 1.
    integer                 :: tmp_printdebug              ! print model output if true

        !ag (05Jan2021)
    real                 :: tmp_rivsto
    real                 :: tmp_fldsto
    real                 :: tmp_fldfrc

    ! EMK for 557WW
    real :: tmp_q2sat, tmp_es
    character*3 :: fnest
    REAL, PARAMETER:: LVH2O = 2.501000E+6 ! Latent heat for evapo for water  

    ! irrigation variables
    type(irrigation_model) :: IM
    integer                :: croptype

    !!!! MMF scheme 
    integer :: min_row, max_row, min_col, max_col, nsoil
    integer               :: isurban  ! urban type 
    real                  :: wtddt    ! 
    real                  :: ddz      ! 
    real                  :: totwater, deltat 
    integer, allocatable  :: isltyp(:, :)   ! soil type 
    integer, allocatable  :: ivgtyp(:, :)   ! vegetation type 
    real, allocatable  :: smoiseq(:, :, :)  ! equilibrium soil moisture content [m3/m3]
    real, allocatable  :: dzs(:)            ! thickness of soil layers [m]
    real, allocatable  :: fdepth(:, :)      ! efolding depth for transmissivity (m) 
    real, allocatable  :: area(:, :)        ! grid cell area in m^2 ? 
    real, allocatable  :: topo(:, :)
    real, allocatable  :: eqwtd(:, :)
    real, allocatable  :: riverbed(:, :) 
    real, allocatable  :: rivercond(:, :)
    real, allocatable  :: rechclim(:,:)

    !inout  
    real, allocatable :: smois(:, :, :)   ! SMC
    real, allocatable :: sh2oxy(:, :, :)  ! SH2O 
    real, allocatable :: wtd(:, :)        ! the depth to water table [m]
    real, allocatable :: smcwtd(:, :)     ! soil moisture between bottom of the soil and the water table [m3/m3]
    real, allocatable :: deeprech(:, :)   ! 
    real, allocatable :: qslat(:, :)      ! lateral flow
    real, allocatable :: qrfs(:, :)
    real, allocatable :: qsprings(:, :)
    real, allocatable :: rech(:, :)       ! groundwater recharge (net vertical flux across the water table), positive up
    real, allocatable :: xland(:, :)          ! XLAND     ! =2 ocean; =1 land/seaice
    real, allocatable :: xice(:, :)           ! sea ice fraction 
    real, allocatable :: pexp(:, :)
    real, allocatable :: qrf(:, :)
    real, allocatable :: qspring(:, :)
    real, allocatable :: mmf_relsmc(:, :, :)
    
    ! local variables, need to be very careful 
    integer::                   ids,ide, jds,jde, kds,kde,                    &
                                ims,ime, jms,jme, kms,kme,                    &
                                its,ite, jts,jte, kts,kte 
    
    integer :: tmp_row, tmp_col 
    ! local
    real                        ::  xice_threshold
    integer                     ::  isice

    real, allocatable, dimension(:) :: tmp_fgev_pet_array, &
                                       tmp_fcev_pet_array, &
                                       tmp_fctr_pet_array
    
    if ( (LIS_rc%irrigation_type /= "none") .and. &
         (NOAHMP401_struc(n)%run_opt == 5) ) then
        write(LIS_logunit, *) &
           "[ERR] Irrigation scheme and MMF are not compatible."
        call LIS_endrun
    endif

    allocate( tmp_sldpth( NOAHMP401_struc(n)%nsoil ) )
    allocate( tmp_shdfac_monthly( 12 ) )
    allocate( tmp_soilcomp( 8 ) )
    allocate( tmp_smc( NOAHMP401_struc(n)%nsoil ) )
    allocate( tmp_sh2o( NOAHMP401_struc(n)%nsoil ) )
    allocate( tmp_tslb( NOAHMP401_struc(n)%nsoil ) )
    allocate( tmp_relsmc( NOAHMP401_struc(n)%nsoil ) )
    allocate( tmp_tsno( NOAHMP401_struc(n)%nsnow ) )
    allocate( tmp_zss( NOAHMP401_struc(n)%nsnow+NOAHMP401_struc(n)%nsoil) )
    allocate( tmp_snowice( NOAHMP401_struc(n)%nsnow ) )
    allocate( tmp_snowliq( NOAHMP401_struc(n)%nsnow ) )
    allocate( tmp_smoiseq( NOAHMP401_struc(n)%nsoil ) )
    allocate( tmp_gecros_state( 60 ) )
    allocate(tmp_fgev_pet_array( LIS_rc%npatch(n, LIS_rc%lsm_index) ))
    allocate(tmp_fcev_pet_array( LIS_rc%npatch(n, LIS_rc%lsm_index) ))
    allocate(tmp_fctr_pet_array( LIS_rc%npatch(n, LIS_rc%lsm_index) ))
#ifdef PARFLOW
    allocate( tmp_etrani( NOAHMP401_struc(n)%nsoil ) )
    allocate( tmp_qinsur_array( LIS_rc%npatch(n, LIS_rc%lsm_index) ))
    allocate( tmp_etrani_array( LIS_rc%npatch(n, LIS_rc_lsm_index), &
                                NOAHMP401_struc(n)%nsoil ) )
#endif

    ! check NoahMP401 alarm. If alarm is ring, run model.

    write(fnest,'(i3.3)') n
    alarmCheck = LIS_isAlarmRinging(LIS_rc, "NoahMP401 model alarm "//trim(fnest))

    if (alarmCheck) Then

        ! HKB -- Get irrigation state variables.
        !     -- Sprinkler needs to subract irrigation from precip before output
        !     -- Concurrent includes Paddy for recycling runoff
        if (LIS_rc%irrigation_type .eq. "Sprinkler" .or. &
            LIS_rc%irrigation_type .eq. "Concurrent" ) then
          call IM%get_irrigstate (n, LIS_irrig_state(n))
        endif   ! irrigation

        do t = 1, LIS_rc%npatch(n, LIS_rc%lsm_index)
            dt = LIS_rc%ts
            row = LIS_surface(n, LIS_rc%lsm_index)%tile(t)%row
            col = LIS_surface(n, LIS_rc%lsm_index)%tile(t)%col
            lat = LIS_domain(n)%grid(LIS_domain(n)%gindex(col, row))%lat
            lon = LIS_domain(n)%grid(LIS_domain(n)%gindex(col, row))%lon

            ! TML print statement for model debugging.
            tmp_printdebug = 0
            if (row .eq. 12) then
                if (col .eq. 25) then
                    tmp_printdebug = 1
                    !print *, "PRINTED DEBUG VARIABLES ON"
                endif
            endif

            ! retrieve forcing data from NOAHMP401_struc(n)%noahmp401(t) and assign to local variables
            ! tair: air temperature
            tmp_tair       = NOAHMP401_struc(n)%noahmp401(t)%tair   / NOAHMP401_struc(n)%forc_count
            ! Yeosang Yoon, for snow DA
            NOAHMP401_struc(n)%noahmp401(t)%sfctmp = tmp_tair

            ! psurf: air pressure
            tmp_psurf      = NOAHMP401_struc(n)%noahmp401(t)%psurf  / NOAHMP401_struc(n)%forc_count

            ! wind_e: U wind component
            tmp_wind_e     = NOAHMP401_struc(n)%noahmp401(t)%wind_e / NOAHMP401_struc(n)%forc_count

            ! wind_n: V wind component
            tmp_wind_n     = NOAHMP401_struc(n)%noahmp401(t)%wind_n / NOAHMP401_struc(n)%forc_count

            ! qair: specific humidity
            tmp_qair       = NOAHMP401_struc(n)%noahmp401(t)%qair   / NOAHMP401_struc(n)%forc_count

            ! swdown: downward solar radiation
            tmp_swdown     = NOAHMP401_struc(n)%noahmp401(t)%swdown / NOAHMP401_struc(n)%forc_count

            ! lwdown: downward longwave radiation
            tmp_lwdown     = NOAHMP401_struc(n)%noahmp401(t)%lwdown / NOAHMP401_struc(n)%forc_count

            ! prcp: total precipitation (rainfall+snowfall)
            ! Both NoahMP-3.6.1 and NoahMP-4.0.1 requires total precipitation as forcing input.
            ! In LIS/NoahMP-3.6.1, the input forcing is total precipitation [mm], but in
            ! LIS/NoahMP-4.0.1, the forcing data provides precipitation rate [mm/s] !!!

            ! T. Lahmers: Correct total precip for cases when model time step > forcing timestep. 
            ! Edit suggested by D. Mocko and K. Arsenault
            if (NOAHMP401_struc(n)%ts > LIS_rc%ts) then
                tmp_dt         = NOAHMP401_struc(n)%ts
                tmp_prcp       = tmp_dt * (NOAHMP401_struc(n)%noahmp401(t)%prcp   / NOAHMP401_struc(n)%forc_count)
            else
                tmp_prcp       = dt * (NOAHMP401_struc(n)%noahmp401(t)%prcp   / NOAHMP401_struc(n)%forc_count)
            endif

            !ag(05Jan2021)
            ! rivsto/fldsto: River storage and flood storage
            ! NOAHMP401_struc(n)%noahmp401(t)%rivsto and NOAHMP401_struc(n)%noahmp401(t)%fldsto
            ! are updated in noahmp401_getsws_hymap2.F90
            tmp_rivsto = NOAHMP401_struc(n)%noahmp401(t)%rivsto
            tmp_fldsto = NOAHMP401_struc(n)%noahmp401(t)%fldsto
            tmp_fldfrc = NOAHMP401_struc(n)%noahmp401(t)%fldfrc

            ! check validity of tair
            if(tmp_tair .eq. LIS_rc%udef) then
                write(LIS_logunit, *) "[ERR] undefined value found for forcing variable tair in NoahMP401"
                write(LIS_logunit, *) "for tile ", t, "latitude = ", lat, "longitude = ", lon
                call LIS_endrun()
            endif
            ! check validity of psurf
            if(tmp_psurf .eq. LIS_rc%udef) then
                write(LIS_logunit, *) "[ERR] undefined value found for forcing variable psurf in NoahMP401"
                write(LIS_logunit, *) "for tile ", t, "latitude = ", lat, "longitude = ", lon
                call LIS_endrun()
            endif
            ! check validity of wind_e
            if(tmp_wind_e .eq. LIS_rc%udef) then
                write(LIS_logunit, *) "[ERR] undefined value found for forcing variable wind_e in NoahMP401"
                write(LIS_logunit, *) "for tile ", t, "latitude = ", lat, "longitude = ", lon
                call LIS_endrun()
            endif
            ! check validity of wind_n
            if(tmp_wind_n .eq. LIS_rc%udef) then
                write(LIS_logunit, *) "[ERR] undefined value found for forcing variable wind_n in NoahMP401"
                write(LIS_logunit, *) "for tile ", t, "latitude = ", lat, "longitude = ", lon
                call LIS_endrun()
            endif
            ! check validity of qair
            if(tmp_qair .eq. LIS_rc%udef) then
                write(LIS_logunit, *) "[ERR] undefined value found for forcing variable qair in NoahMP401"
                write(LIS_logunit, *) "for tile ", t, "latitude = ", lat, "longitude = ", lon
                call LIS_endrun()
            endif
            ! check validity of swdown
            if(tmp_swdown .eq. LIS_rc%udef) then
                write(LIS_logunit, *) "[ERR] undefined value found for forcing variable swdown in NoahMP401"
                write(LIS_logunit, *) "for tile ", t, "latitude = ", lat, "longitude = ", lon
                call LIS_endrun()
            endif
            ! check validity of lwdown
            if(tmp_lwdown .eq. LIS_rc%udef) then
                write(LIS_logunit, *) "[ERR] undefined value found for forcing variable lwdown in NoahMP401"
                write(LIS_logunit, *) "for tile ", t, "latitude = ", lat, "longitude = ", lon
                call LIS_endrun()
            endif
            ! check validity of prcp
            if(tmp_prcp .eq. LIS_rc%udef) then
                write(LIS_logunit, *) "[ERR] undefined value found for forcing variable prcp in NoahMP401"
                write(LIS_logunit, *) "for tile ", t, "latitude = ", lat, "longitude = ", lon
                call LIS_endrun()
            endif
            !

            !ag (05Jan2021)
            ! check validity of rivsto
            if(tmp_rivsto .eq. LIS_rc%udef) then
                write(LIS_logunit, *) "[ERR] undefined value found for forcing variable rivsto in NoahMP36"
                write(LIS_logunit, *) "for tile ", t, "latitude = ", lat, "longitude = ", lon
                call LIS_endrun()
            endif
            ! check validity of fldsto
            if(tmp_fldsto .eq. LIS_rc%udef) then
                write(LIS_logunit, *) "[ERR] undefined value found for forcing variable fldsto in NoahMP36"
                write(LIS_logunit, *) "for tile ", t, "latitude = ", lat, "longitude = ", lon
                call LIS_endrun()
            endif
            ! check validity of fldfrc
            if(tmp_fldfrc .eq. LIS_rc%udef) then
                write(LIS_logunit, *) "[ERR] undefined value found for forcing variable fldfrc in NoahMP36"
                write(LIS_logunit, *) "for tile ", t, "latitude = ", lat, "longitude = ", lon
                call LIS_endrun()
            endif
            !

            tmp_latitude  = lat
            tmp_longitude = lon
            tmp_year   = LIS_rc%yr
            tmp_month  = LIS_rc%mo
            tmp_day    = LIS_rc%da
            tmp_hour   = LIS_rc%hr
            tmp_minute = LIS_rc%mn

            ! Added by Zhuo Wang on 11/13/2018
            tmp_ttile  = t
            tmp_itimestep  = LIS_rc%tscount(n)

            ! get parameters
            tmp_dt                = NOAHMP401_struc(n)%ts
            tmp_sldpth(:)         = NOAHMP401_struc(n)%sldpth(:)
            tmp_nsoil             = NOAHMP401_struc(n)%nsoil
            tmp_nsnow             = NOAHMP401_struc(n)%nsnow
            tmp_vegetype          = NOAHMP401_struc(n)%noahmp401(t)%vegetype
            tmp_soiltype          = NOAHMP401_struc(n)%noahmp401(t)%soiltype
            ! Multiply shdfac by 100.0 because noahmpdrv.f90
            ! expects it in units of percentage, not fraction.
            tmp_shdfac_monthly(:) = NOAHMP401_struc(n)%noahmp401(t)%shdfac_monthly(:) * 100.0
            tmp_tbot              = NOAHMP401_struc(n)%noahmp401(t)%tbot
            tmp_urban_vegetype    = LIS_rc%urbanclass
            tmp_cropcat           = LIS_rc%cropclass
            tmp_dveg_opt          = NOAHMP401_struc(n)%dveg_opt
            tmp_crs_opt           = NOAHMP401_struc(n)%crs_opt
            tmp_btr_opt           = NOAHMP401_struc(n)%btr_opt
            tmp_run_opt           = NOAHMP401_struc(n)%run_opt
            tmp_sfc_opt           = NOAHMP401_struc(n)%sfc_opt
            tmp_frz_opt           = NOAHMP401_struc(n)%frz_opt
            tmp_inf_opt           = NOAHMP401_struc(n)%inf_opt
            tmp_rad_opt           = NOAHMP401_struc(n)%rad_opt
            tmp_alb_opt           = NOAHMP401_struc(n)%alb_opt
            tmp_snf_opt           = NOAHMP401_struc(n)%snf_opt
            tmp_tbot_opt          = NOAHMP401_struc(n)%tbot_opt
            tmp_stc_opt           = NOAHMP401_struc(n)%stc_opt
            tmp_gla_opt           = NOAHMP401_struc(n)%gla_opt
            tmp_sndpth_gla_opt    = NOAHMP401_struc(n)%sndpth_gla_opt
            tmp_rsf_opt           = NOAHMP401_struc(n)%rsf_opt
            tmp_soil_opt          = NOAHMP401_struc(n)%soil_opt
            tmp_pedo_opt          = NOAHMP401_struc(n)%pedo_opt
            tmp_crop_opt          = NOAHMP401_struc(n)%crop_opt
            tmp_iz0tlnd           = 0
            tmp_urban_opt         = NOAHMP401_struc(n)%urban_opt
! Multiply reference height by 2.0 because module_sf_noahmpdrv
! expects this variable to be in terms of a thickness of the
! atmospheric layers, and it later divides this value by 2.0.
! Thus, the LIS user should specify the exact height of the
! reference in lis.config, and module_sf_noahmpdrv will then
! correctly use this actual value.  This code is confirmed in
! the HRLDAS driver, which also multiplies this value by 2.0.
! 11/30/2018 - dmm
            tmp_dz8w              = NOAHMP401_struc(n)%dz8w * 2.0

            if (tmp_crop_opt.ne.0) then 
               tmp_planting   = NOAHMP401_struc(n)%noahmp401(t)%planting
               tmp_harvest    = NOAHMP401_struc(n)%noahmp401(t)%harvest
               tmp_season_gdd = NOAHMP401_struc(n)%noahmp401(t)%season_gdd
               if (tmp_crop_opt.eq.2) then
                  tmp_gecros_state(:) = NOAHMP401_struc(n)%noahmp401(t)%gecros_state(:)
               else
                  tmp_gecros_state(:) = 0.0
               endif
            else
               tmp_planting   = 0.0
               tmp_harvest    = 0.0
               tmp_season_gdd = 0.0
            endif

! Zhuo Wang tested on 11/15/2018, not read from LDT-generated netcdf input file
            if (tmp_soil_opt.eq.2) then 
               tmp_soilcL1 = NOAHMP401_struc(n)%noahmp401(t)%soilcL1
               tmp_soilcL2 = NOAHMP401_struc(n)%noahmp401(t)%soilcL2
               tmp_soilcL3 = NOAHMP401_struc(n)%noahmp401(t)%soilcL3
               tmp_soilcL4 = NOAHMP401_struc(n)%noahmp401(t)%soilcL4
            else
               tmp_soilcL1 = 0.0
               tmp_soilcL2 = 0.0
               tmp_soilcL3 = 0.0
               tmp_soilcL4 = 0.0
            endif
            if (tmp_soil_opt.eq.3) then 
               tmp_soilcomp(:) = NOAHMP401_struc(n)%noahmp401(t)%soilcomp(:)
            else
               tmp_soilcomp = 0.0
            endif

            ! get state variables
            tmp_sfcrunoff       = NOAHMP401_struc(n)%noahmp401(t)%sfcrunoff
            tmp_udrrunoff       = NOAHMP401_struc(n)%noahmp401(t)%udrrunoff
            tmp_smc(:)          = NOAHMP401_struc(n)%noahmp401(t)%smc(:)
            tmp_sh2o(:)         = NOAHMP401_struc(n)%noahmp401(t)%sh2o(:)
            tmp_tslb(:)         = NOAHMP401_struc(n)%noahmp401(t)%tslb(:)
            tmp_sneqv           = NOAHMP401_struc(n)%noahmp401(t)%sneqv
            tmp_snowh           = NOAHMP401_struc(n)%noahmp401(t)%snowh
            tmp_canwat          = NOAHMP401_struc(n)%noahmp401(t)%canwat
            tmp_acsnom          = NOAHMP401_struc(n)%noahmp401(t)%acsnom
            tmp_acsnow          = NOAHMP401_struc(n)%noahmp401(t)%acsnow
            tmp_isnow           = NOAHMP401_struc(n)%noahmp401(t)%isnow
            tmp_tv              = NOAHMP401_struc(n)%noahmp401(t)%tv
            tmp_tg              = NOAHMP401_struc(n)%noahmp401(t)%tg
            tmp_canice          = NOAHMP401_struc(n)%noahmp401(t)%canice
            tmp_canliq          = NOAHMP401_struc(n)%noahmp401(t)%canliq
            tmp_eah             = NOAHMP401_struc(n)%noahmp401(t)%eah
            tmp_tah             = NOAHMP401_struc(n)%noahmp401(t)%tah
            tmp_cm              = NOAHMP401_struc(n)%noahmp401(t)%cm
            tmp_ch              = NOAHMP401_struc(n)%noahmp401(t)%ch
            tmp_fwet            = NOAHMP401_struc(n)%noahmp401(t)%fwet
            tmp_sneqvo          = NOAHMP401_struc(n)%noahmp401(t)%sneqvo
            tmp_albold          = NOAHMP401_struc(n)%noahmp401(t)%albold
            tmp_qsnow           = NOAHMP401_struc(n)%noahmp401(t)%qsnow
            tmp_wslake          = NOAHMP401_struc(n)%noahmp401(t)%wslake
            tmp_zwt             = NOAHMP401_struc(n)%noahmp401(t)%zwt
            tmp_wa              = NOAHMP401_struc(n)%noahmp401(t)%wa
            tmp_wt              = NOAHMP401_struc(n)%noahmp401(t)%wt
            tmp_tsno(:)         = NOAHMP401_struc(n)%noahmp401(t)%tsno(:)
            tmp_zss(:)          = NOAHMP401_struc(n)%noahmp401(t)%zss(:)
            tmp_snowice(:)      = NOAHMP401_struc(n)%noahmp401(t)%snowice(:)
            tmp_snowliq(:)      = NOAHMP401_struc(n)%noahmp401(t)%snowliq(:)
            tmp_lfmass          = NOAHMP401_struc(n)%noahmp401(t)%lfmass
            tmp_rtmass          = NOAHMP401_struc(n)%noahmp401(t)%rtmass
            tmp_stmass          = NOAHMP401_struc(n)%noahmp401(t)%stmass
            tmp_wood            = NOAHMP401_struc(n)%noahmp401(t)%wood
            tmp_stblcp          = NOAHMP401_struc(n)%noahmp401(t)%stblcp
            tmp_fastcp          = NOAHMP401_struc(n)%noahmp401(t)%fastcp
! DMM - If dynamic vegetation option DVEG = 7, 8, or 9 for "input LAI",
! then send LAI/SAI from input to the Noah-MP-4.0.1 physics.  If any
! tile has an undefined LAI/SAI value, instead use the value from the
! MPTABLE file for that vegetation class and for the month.
            if ((tmp_dveg_opt.ge.7).and.(tmp_dveg_opt.le.9)) then
               tid = LIS_surface(n,LIS_rc%lsm_index)%tile(t)%tile_id
! If "LAI data source:" is set to "none" for these three Noah-MP-4.0.1
! input LAI vegetation options, stop the run.
               if (LIS_rc%useLAImap(n).ne."none") then
                  tmp_lai          = LIS_lai(n)%tlai(tid)
               else
                  write(LIS_logunit,*)                                 &
                       '[ERR] Attempting to use input LAI, however'
                  write(LIS_logunit,*)                                 &
                       '[ERR] "LAI data source:" is set to "none".'
                  call LIS_endrun()
               endif
! If "SAI data source:" is set to "none" for these three Noah-MP-4.0.1
! input LAI vegetation options, fill in the SAI values from MPTABLE.
               if (LIS_rc%useSAImap(n).ne."none") then
                  tmp_sai          = LIS_sai(n)%tsai(tid)
               endif
! If any LAI or SAI values are undefined at a tile,
! fill in the LAI or SAI values from MPTABLE.
               if (tmp_lai.eq.LIS_rc%udef) then
                  tmp_lai          = NOAHMP401_struc(n)%noahmp401(t)%lai
               endif
               if (tmp_sai.eq.LIS_rc%udef) then
                  tmp_sai          = NOAHMP401_struc(n)%noahmp401(t)%sai
               endif
            else
               tmp_lai          = NOAHMP401_struc(n)%noahmp401(t)%lai
               tmp_sai          = NOAHMP401_struc(n)%noahmp401(t)%sai
            endif
            tmp_tauss           = NOAHMP401_struc(n)%noahmp401(t)%tauss
            tmp_smoiseq(:)      = NOAHMP401_struc(n)%noahmp401(t)%smoiseq(:)
            tmp_smcwtd          = NOAHMP401_struc(n)%noahmp401(t)%smcwtd
            tmp_deeprech        = NOAHMP401_struc(n)%noahmp401(t)%deeprech
            tmp_rech            = NOAHMP401_struc(n)%noahmp401(t)%rech
            tmp_grain           = NOAHMP401_struc(n)%noahmp401(t)%grain
            tmp_gdd             = NOAHMP401_struc(n)%noahmp401(t)%gdd
            tmp_pgs             = NOAHMP401_struc(n)%noahmp401(t)%pgs
            tmp_sfcheadrt(1,1)  = NoahMP401_struc(n)%noahmp401(t)%sfcheadrt
#ifdef PARFLOW
            tmp_etrani(:)       = 0
#endif

! Calculate water storages at start of timestep
            startsm = 0.0
            do i = 1,tmp_nsoil
               startsm = startsm +                                     &
                          (tmp_smc(i) * tmp_sldpth(i) * LIS_CONST_RHOFW)
            enddo
            startswe = tmp_sneqv
            startint = tmp_canliq + tmp_canice
            startgw  = tmp_wa

            ! call model physics
            call noahmp_driver_401(n                     , & ! in    - nest id [-]
                                   tmp_ttile             , & ! in    - tile id [-]
                                   tmp_itimestep         , & ! in    - timestep number [-]
                                   tmp_latitude          , & ! in    - latitude in decimal degree [rad]
                                   tmp_longitude         , & ! in    - longitude in decimal year [rad]
                                   tmp_year              , & ! in    - year of the currrent time step [-]
                                   tmp_month             , & ! in    - month of the current time step [-]
                                   tmp_day               , & ! in    - day of the current time step [-]
                                   tmp_hour              , & ! in    - hour of the current time step [-]
                                   tmp_minute            , & ! in    - minute of the current time step [-]
                                   tmp_dz8w              , & ! in    - thickness of atmospheric layers [m]
                                   tmp_dt                , & ! in    - timestep [s]
                                   tmp_sldpth            , & ! in    - thickness of soil layers [m]
                                   tmp_nsoil             , & ! in    - number of soil layers [-]
                                   tmp_nsnow             , & ! in    - maximum number of snow layers (e.g. 3) [-]
                                   tmp_vegetype          , & ! in    - vegetation type [-]
                                   tmp_soiltype          , & ! in    - soil type [-]
                                   tmp_shdfac_monthly    , & ! in    - monthly values for green vegetation fraction []
                                   tmp_tbot              , & ! in    - deep soil temperature [K]
                                   tmp_urban_vegetype    , & ! in    - urban land cover type index [-]
                                   tmp_cropcat           , & ! in    - crop category [-]
                                   tmp_planting          , & ! in    - planting date [-]
                                   tmp_harvest           , & ! in    - harvest date [-]
                                   tmp_season_gdd        , & ! in    - growing season GDD [-]
                                   tmp_dveg_opt          , & ! in    - dynamic vegetation, 1->off; 2->on); with opt_crs=1 [-]
                                   tmp_crs_opt           , & ! in    - canopt stomatal resistance (1->Ball-Berry; 2->Jarvis) [-]
                                   tmp_btr_opt           , & ! in    - soil moisture factor for stomatal resistance(1->Noah;2->CLM;3->SSiB) [-]
                                   tmp_run_opt           , & ! in    - runoff and groundwater (1->SIMGM; 2->SIMTOP; 3->Schaake96; 4->BATS) [-]
                                   tmp_sfc_opt           , & ! in    - surface layer drag coeff (CH & CM) (1->M-O; 2->Chen97) [-]
                                   tmp_frz_opt           , & ! in    - supercooled liquid water (1->NY06; 2->Koren99) [-]
                                   tmp_inf_opt           , & ! in    - frozen soil permeability (1->NY06; 2->Koren99) [-]
                                   tmp_rad_opt           , & ! in    - radiation transfer (1->gap=F(3D,cosz); 2->gap=0; 3->gap=1-Fveg) [-]
                                   tmp_alb_opt           , & ! in    - snow surface albedo (1->BATS; 2->CLASS) [-]
                                   tmp_snf_opt           , & ! in    - rainfall & snowfall (1->Jordan91; 2->BATS; 3->Noah) [-]
                                   tmp_tbot_opt          , & ! in    - lower boundary of soil temperature [-]
                                   tmp_stc_opt           , & ! in    - snow/soil temperature time scheme [-]
                                   tmp_gla_opt           , & ! in    - glacier option (1->phase change; 2->simple) [-]
                                   tmp_sndpth_gla_opt    , & ! in    - Snow depth max for glacier model [mm]
                                   tmp_rsf_opt           , & ! in    - surface resistance(1->Sakaguchi/Zeng;2->Seller;3->mod Sellers;4->1+snow) [-]
                                   tmp_soil_opt          , & ! in    - soil configuration option [-]
                                   tmp_pedo_opt          , & ! in    - soil pedotransfer function option [-]
                                   tmp_crop_opt          , & ! in    - crop model option (0->none; 1->Liu et al.; 2->Gecros) [-]
                                   tmp_iz0tlnd           , & ! in    - option of Chen adjustment of Czil (not used) [-]
                                   tmp_urban_opt         , & ! in    - urban physics option [-]
                                   tmp_soilcomp          , & ! in    - soil sand and clay percentage [-]
                                   tmp_soilcL1           , & ! in    - soil texture in layer 1 [-]
                                   tmp_soilcL2           , & ! in    - soil texture in layer 2 [-]
                                   tmp_soilcL3           , & ! in    - soil texture in layer 3 [-]
                                   tmp_soilcL4           , & ! in    - soil texture in layer 4 [-]
                                   tmp_tair              , & ! in    - air temperature [K]
                                   tmp_psurf             , & ! in    - air pressure [Pa]
                                   tmp_wind_e            , & ! in    - U wind component [m/s]
                                   tmp_wind_n            , & ! in    - V wind component [m/s]
                                   tmp_qair              , & ! in    - specific humidity [kg/kg]
                                   tmp_swdown            , & ! in    - downward solar radiation [W m-2]
                                   tmp_lwdown            , & ! in    - downward longwave radiation [W m-2]
                                   tmp_prcp              , & ! in    - total precipitation (rainfall+snowfall) [mm]
                                   tmp_tsk               , & ! out   - surface radiative temperature [K]
                                   tmp_hfx               , & ! out   - sensible heat flux [W m-2]
!                                  tmp_fsh               , & ! out   - sensible heat flux [W/m2]

                                   tmp_qfx               , & ! out   - latent heat flux [kg s-1 m-2]
                                   tmp_lh                , & ! out   - latent heat flux [W m-2]
                                   tmp_grdflx            , & ! out   - ground/snow heat flux [W m-2]
                                   tmp_sfcrunoff         , & ! inout - accumulated surface runoff [m]
                                   tmp_udrrunoff         , & ! inout - accumulated sub-surface runoff [m]
                                   tmp_albedo            , & ! out   - total grid albedo [-]
                                   tmp_qsnbot            , & ! out   - melting water out of snow bottom [kg m-2 s-1]
                                   tmp_subsnow           , & ! out   - snow sublimation rate [kg m-2 s-1]
                                   tmp_snowc             , & ! out   - snow cover fraction [-]
                                   tmp_smc               , & ! inout - volumetric soil moisture [m3/m3]
                                   tmp_pah               , & ! out   - precipitation advected heat - total (W/m2)
                                   tmp_sh2o              , & ! inout - volumetric liquid soil moisture [m3/m3]
                                   tmp_tslb              , & ! inout - soil temperature [K]
                                   tmp_sneqv             , & ! inout - snow water equivalent [mm]
                                   tmp_snowh             , & ! inout - physical snow depth [m]
                                   tmp_canwat            , & ! inout - total canopy water + ice [mm]
                                   tmp_acsnom            , & ! inout - accumulated snow melt leaving pack [-]
                                   tmp_acsnow            , & ! inout - accumulated snow on grid [mm]
                                   tmp_emiss             , & ! out   - surface bulk emissivity [-]
                                   tmp_rs                , & ! out   - total stomatal resistance [s/m]
                                   tmp_isnow             , & ! inout - actual no. of snow layers [-]
                                   tmp_tv                , & ! inout - vegetation leaf temperature [K]
                                   tmp_tg                , & ! inout - bulk ground surface temperature [K]
                                   tmp_canice            , & ! inout - canopy-intercepted ice [mm]
                                   tmp_canliq            , & ! inout - canopy-intercepted liquid water [mm]
                                   tmp_eah               , & ! inout - canopy air vapor pressure [Pa]
                                   tmp_tah               , & ! inout - canopy air temperature [K]
                                   tmp_cm                , & ! inout - bulk momentum drag coefficient [-]
                                   tmp_ch                , & ! inout - bulk sensible heat exchange coefficient [-]
                                   tmp_fwet              , & ! inout - wetted or snowed fraction of canopy [-]
                                   tmp_sneqvo            , & ! inout - snow mass at last time step [mm h2o]
                                   tmp_albold            , & ! inout - snow albedo at last time step [-]
                                   tmp_qsnow             , & ! inout - snowfall on the ground [mm/s]
                                   tmp_wslake            , & ! inout - lake water storage [mm]
                                   tmp_zwt               , & ! inout - water table depth [m]
                                   tmp_wa                , & ! inout - water in the "aquifer" [mm]
                                   tmp_wt                , & ! inout - water in aquifer and saturated soil [mm]
                                   tmp_tsno              , & ! inout - snow layer temperature [K]
                                   tmp_zss               , & ! inout - snow/soil layer depth from snow surface [m]
                                   tmp_snowice           , & ! inout - snow layer ice [mm]
                                   tmp_snowliq           , & ! inout - snow layer liquid water [mm]
                                   tmp_lfmass            , & ! inout - leaf mass [g/m2]
                                   tmp_rtmass            , & ! inout - mass of fine roots [g/m2]
                                   tmp_stmass            , & ! inout - stem mass [g/m2]
                                   tmp_wood              , & ! inout - mass of wood (including woody roots) [g/m2]
                                   tmp_stblcp            , & ! inout - stable carbon in deep soil [g/m2]
                                   tmp_fastcp            , & ! inout - short-lived carbon in shallow soil [g/m2]
                                   tmp_lai               , & ! inout - leaf area index [-]
                                   tmp_sai               , & ! inout - stem area index [-]
                                   tmp_tauss             , & ! inout - snow age factor [-]
                                   tmp_smoiseq           , & ! inout - equilibrium volumetric soil moisture content [m3/m3]
                                   tmp_smcwtd            , & ! inout - soil moisture content in the layer to the water table when deep [-]
                                   tmp_deeprech          , & ! inout - recharge to the water table when deep [-]
                                   tmp_rech              , & ! inout - recharge to the water table (diagnostic) [-]
                                   tmp_grain             , & ! inout - mass of grain XING [g/m2]
                                   tmp_gdd               , & ! inout - growing degree days XING (based on 10C) [-]
                                   tmp_pgs               , & ! inout - growing degree days XING [-]
                                   tmp_gecros_state      , & ! inout - optional gecros crop [-]
                                   tmp_t2mv              , & ! out   - 2m temperature of vegetation part [K]
                                   tmp_t2mb              , & ! out   - 2m temperature of bare ground part [K]
                                   tmp_q2mv              , & ! out   - 2m mixing ratio of vegetation part [-]
                                   tmp_q2mb              , & ! out   - 2m mixing ratio of bare ground part [-]
                                   tmp_trad              , & ! out   - surface radiative temperature [K]
                                   tmp_nee               , & ! out   - net ecosys exchange of CO2 [g/m2/s CO2]
                                   tmp_gpp               , & ! out   - gross primary assimilation of carbon [g/m2/s C]
                                   tmp_npp               , & ! out   - net primary productivity of carbon [g/m2/s C]
                                   tmp_fveg              , & ! out   - Noah-MP green vegetation fraction [-]
                                   tmp_runsf             , & ! out   - surface runoff [mm/s]
                                   tmp_runsb             , & ! out   - subsurface runoff [mm/s]
                                   tmp_ecan              , & ! out   - evaporation of intercepted water [mm/s]
                                   tmp_edir              , & ! out   - soil surface evaporation rate [mm/s]
                                   tmp_etran             , & ! out   - transpiration rate [mm/s]
                                   tmp_rainf             , & ! out   - raifall rate [km s-1]
                                   tmp_snowf             , & ! out   - snowfall rate [kg s-1]
                                   tmp_fsa               , & ! out   - total absorbed solar radiation [W/m2]
                                   tmp_fira              , & ! out   - total net longwave radiation [+ to atm] [W/m2]
                                   tmp_apar              , & ! out   - photosyn active energy by canopy [W/m2]
                                   tmp_psn               , & ! out   - total photosynthesis [+] [umol co2/m2/s]
                                   tmp_sav               , & ! out   - solar radiation absorbed by vegetation [W/m2]
                                   tmp_sag               , & ! out   - solar radiatiob absorbed by ground [W/m2]
                                   tmp_rssun             , & ! out   - sunlit leaf stomatal resistance [s/m]
                                   tmp_rssha             , & ! out   - shaded leaf stomatal resistance [s/m]
                                   tmp_bgap              , & ! out   - between gap fraction [-]
                                   tmp_wgap              , & ! out   - within gap fraction [-]
                                   tmp_tgb               , & ! out   - bare ground temperature [K]
                                   tmp_tgv               , & ! out   - under canopy ground temperature [K]
                                   tmp_chv               , & ! out   - sensible heat exchange coefficient vegetated [-]
                                   tmp_chb               , & ! out   - sensible heat exchange coefficient bare-ground [-]
                                   tmp_shg               , & ! out   - veg ground sensible heat [+ to atm] [W/m2]
                                   tmp_shc               , & ! out   - canopy sensible heat [+ to atm] [W/m2]
                                   tmp_shb               , & ! out   - bare sensible heat [+ to atm] [W/m2]
                                   tmp_evg               , & ! out   - veg ground evaporation [+ to atm] [W/m2]
                                   tmp_evb               , & ! out   - bare soil evaporation [+ to atm] [W/m2]
                                   tmp_ghv               , & ! out   - veg ground heat flux [+ to soil] [W/m2]
                                   tmp_ghb               , & ! out   - bare ground heat flux [+ to soil] [W/m2]
                                   tmp_irg               , & ! out   - veg ground net LW radiation [+ to atm] [W/m2]
                                   tmp_irc               , & ! out   - canopy net LW radiation [+ to atm] [W/m2]
                                   tmp_irb               , & ! out   - bare net LW radiation [+ to atm] [W/m2]
                                   tmp_tr                , & ! out   - transpiration [ to atm] [W/m2]
                                   tmp_evc               , & ! out   - canopy evaporation heat [to atm] [W/m2]
                                   tmp_fgev_pet, tmp_fcev_pet, tmp_fctr_pet, & !PET code from Sujay 
                                   tmp_chleaf            , & ! out   - leaf exchange coefficient [-]
                                   tmp_chuc              , & ! out   - under canopy exchange coefficient [-]
                                   tmp_chv2              , & ! out   - veg 2m exchange coefficient [-]
                                   tmp_chb2              , & ! out   - bare 2m exchange coefficient [-]
                                   tmp_relsmc            , &
                                    !ag (12Sep2019)
                                   tmp_rivsto            , & ! in   - river storage [m/s] 
                                   tmp_fldsto            , & ! in   - flood storage [m/s]
                                   tmp_fldfrc            , & ! in   - flooded fraction [-]
                                   NOAHMP401_struc(n)%noahmp401(t)%param, & ! out   - relative soil moisture [-]
                                   tmp_sfcheadrt         , & 
                                   tmp_infxs1rt          , &
                                   tmp_soldrain1rt         & ! out   - extra output for WRF-HYDRO [m]
                                   ,tmp_printdebug         & ! TML: Added debug print statement
#ifdef PARFLOW
                                   ,tmp_qinsur             & ! out  - water input on soil surface [m/s]
                                   ,tmp_etrani             & ! out  - evapotranspiration from soil layers [mm s-1]
#endif
                                   )

            ! save state variables from local variables to global variables
            NOAHMP401_struc(n)%noahmp401(t)%sfcrunoff       = tmp_sfcrunoff
            NOAHMP401_struc(n)%noahmp401(t)%udrrunoff       = tmp_udrrunoff
            NOAHMP401_struc(n)%noahmp401(t)%smc(:)          = tmp_smc(:)
            NOAHMP401_struc(n)%noahmp401(t)%sh2o(:)         = tmp_sh2o(:)
            NOAHMP401_struc(n)%noahmp401(t)%tslb(:)         = tmp_tslb(:)
            NOAHMP401_struc(n)%noahmp401(t)%sneqv           = tmp_sneqv
            NOAHMP401_struc(n)%noahmp401(t)%snowh           = tmp_snowh
            NOAHMP401_struc(n)%noahmp401(t)%canwat          = tmp_canwat
            NOAHMP401_struc(n)%noahmp401(t)%acsnom          = tmp_acsnom
            NOAHMP401_struc(n)%noahmp401(t)%acsnow          = tmp_acsnow
            NOAHMP401_struc(n)%noahmp401(t)%isnow           = tmp_isnow
            NOAHMP401_struc(n)%noahmp401(t)%tv              = tmp_tv
            NOAHMP401_struc(n)%noahmp401(t)%tg              = tmp_tg
            NOAHMP401_struc(n)%noahmp401(t)%canice          = tmp_canice
            NOAHMP401_struc(n)%noahmp401(t)%canliq          = tmp_canliq
            NOAHMP401_struc(n)%noahmp401(t)%eah             = tmp_eah
            NOAHMP401_struc(n)%noahmp401(t)%tah             = tmp_tah
            NOAHMP401_struc(n)%noahmp401(t)%cm              = tmp_cm
            NOAHMP401_struc(n)%noahmp401(t)%ch              = tmp_ch
            NOAHMP401_struc(n)%noahmp401(t)%fwet            = tmp_fwet
            NOAHMP401_struc(n)%noahmp401(t)%sneqvo          = tmp_sneqvo
            NOAHMP401_struc(n)%noahmp401(t)%albold          = tmp_albold
            NOAHMP401_struc(n)%noahmp401(t)%qsnow           = tmp_qsnow
            NOAHMP401_struc(n)%noahmp401(t)%wslake          = tmp_wslake
            NOAHMP401_struc(n)%noahmp401(t)%zwt             = tmp_zwt
            NOAHMP401_struc(n)%noahmp401(t)%wtd             = tmp_zwt      !!! wtd should be the same as zwt 
            NOAHMP401_struc(n)%noahmp401(t)%wa              = tmp_wa
            NOAHMP401_struc(n)%noahmp401(t)%wt              = tmp_wt
            NOAHMP401_struc(n)%noahmp401(t)%tsno(:)         = tmp_tsno(:)
            NOAHMP401_struc(n)%noahmp401(t)%zss(:)          = tmp_zss(:)
            NOAHMP401_struc(n)%noahmp401(t)%snowice(:)      = tmp_snowice(:)
            NOAHMP401_struc(n)%noahmp401(t)%snowliq(:)      = tmp_snowliq(:)
            NOAHMP401_struc(n)%noahmp401(t)%lfmass          = tmp_lfmass
            NOAHMP401_struc(n)%noahmp401(t)%rtmass          = tmp_rtmass
            NOAHMP401_struc(n)%noahmp401(t)%stmass          = tmp_stmass
            NOAHMP401_struc(n)%noahmp401(t)%wood            = tmp_wood
            NOAHMP401_struc(n)%noahmp401(t)%stblcp          = tmp_stblcp
            NOAHMP401_struc(n)%noahmp401(t)%fastcp          = tmp_fastcp
            NOAHMP401_struc(n)%noahmp401(t)%lai             = tmp_lai
            NOAHMP401_struc(n)%noahmp401(t)%sai             = tmp_sai
            NOAHMP401_struc(n)%noahmp401(t)%tauss           = tmp_tauss
            NOAHMP401_struc(n)%noahmp401(t)%smoiseq(:)      = tmp_smoiseq(:)
            NOAHMP401_struc(n)%noahmp401(t)%smcwtd          = tmp_smcwtd
            NOAHMP401_struc(n)%noahmp401(t)%deeprech        = tmp_deeprech
            NOAHMP401_struc(n)%noahmp401(t)%rech            = tmp_rech
            NOAHMP401_struc(n)%noahmp401(t)%grain           = tmp_grain
            NOAHMP401_struc(n)%noahmp401(t)%gdd             = tmp_gdd
            NOAHMP401_struc(n)%noahmp401(t)%pgs             = tmp_pgs
            NOAHMP401_struc(n)%noahmp401(t)%gecros_state(:) = tmp_gecros_state(:)

            ! save output variables from local variables to global variables
            NOAHMP401_struc(n)%noahmp401(t)%tsk       = tmp_tsk
            NOAHMP401_struc(n)%noahmp401(t)%hfx       = tmp_hfx
!           NOAHMP401_struc(n)%noahmp401(t)%fsh       = tmp_fsh

            NOAHMP401_struc(n)%noahmp401(t)%qfx       = tmp_qfx
            NOAHMP401_struc(n)%noahmp401(t)%lh        = tmp_lh
            NOAHMP401_struc(n)%noahmp401(t)%grdflx    = tmp_grdflx
            NOAHMP401_struc(n)%noahmp401(t)%albedo    = tmp_albedo
            NOAHMP401_struc(n)%noahmp401(t)%snowc     = tmp_snowc
            NOAHMP401_struc(n)%noahmp401(t)%emiss     = tmp_emiss
            NOAHMP401_struc(n)%noahmp401(t)%rs        = tmp_rs
            NOAHMP401_struc(n)%noahmp401(t)%t2mv      = tmp_t2mv
            NOAHMP401_struc(n)%noahmp401(t)%t2mb      = tmp_t2mb
            NOAHMP401_struc(n)%noahmp401(t)%q2mv      = tmp_q2mv
            NOAHMP401_struc(n)%noahmp401(t)%q2mb      = tmp_q2mb
            NOAHMP401_struc(n)%noahmp401(t)%trad      = tmp_trad
            NOAHMP401_struc(n)%noahmp401(t)%nee       = tmp_nee
            NOAHMP401_struc(n)%noahmp401(t)%gpp       = tmp_gpp
            NOAHMP401_struc(n)%noahmp401(t)%npp       = tmp_npp
            NOAHMP401_struc(n)%noahmp401(t)%fveg      = tmp_fveg
            NOAHMP401_struc(n)%noahmp401(t)%runsf     = tmp_runsf
            NOAHMP401_struc(n)%noahmp401(t)%runsb     = tmp_runsb
            NOAHMP401_struc(n)%noahmp401(t)%ecan      = tmp_ecan
! Direct soil evaporation does not include sublimation of the snowpack
! on the soil (by the strict ALMA definition of ESoil). - David Mocko
            NOAHMP401_struc(n)%noahmp401(t)%edir      = tmp_edir - tmp_subsnow
            NOAHMP401_struc(n)%noahmp401(t)%etran     = tmp_etran
            NOAHMP401_struc(n)%noahmp401(t)%rainf     = tmp_rainf
            NOAHMP401_struc(n)%noahmp401(t)%snowf     = tmp_snowf
            NOAHMP401_struc(n)%noahmp401(t)%fsa       = tmp_fsa
            NOAHMP401_struc(n)%noahmp401(t)%fira      = tmp_fira
            NOAHMP401_struc(n)%noahmp401(t)%apar      = tmp_apar
            NOAHMP401_struc(n)%noahmp401(t)%psn       = tmp_psn
            NOAHMP401_struc(n)%noahmp401(t)%sav       = tmp_sav
            NOAHMP401_struc(n)%noahmp401(t)%sag       = tmp_sag
            NOAHMP401_struc(n)%noahmp401(t)%rssun     = tmp_rssun
            NOAHMP401_struc(n)%noahmp401(t)%rssha     = tmp_rssha
            NOAHMP401_struc(n)%noahmp401(t)%bgap      = tmp_bgap
            NOAHMP401_struc(n)%noahmp401(t)%wgap      = tmp_wgap
            NOAHMP401_struc(n)%noahmp401(t)%tgb       = tmp_tgb
            NOAHMP401_struc(n)%noahmp401(t)%tgv       = tmp_tgv
            NOAHMP401_struc(n)%noahmp401(t)%chv       = tmp_chv
            NOAHMP401_struc(n)%noahmp401(t)%chb       = tmp_chb
            NOAHMP401_struc(n)%noahmp401(t)%shg       = tmp_shg
            NOAHMP401_struc(n)%noahmp401(t)%shc       = tmp_shc
            NOAHMP401_struc(n)%noahmp401(t)%shb       = tmp_shb
            NOAHMP401_struc(n)%noahmp401(t)%evg       = tmp_evg
            NOAHMP401_struc(n)%noahmp401(t)%evb       = tmp_evb
            NOAHMP401_struc(n)%noahmp401(t)%ghv       = tmp_ghv
            NOAHMP401_struc(n)%noahmp401(t)%ghb       = tmp_ghb
            NOAHMP401_struc(n)%noahmp401(t)%irg       = tmp_irg
            NOAHMP401_struc(n)%noahmp401(t)%irc       = tmp_irc
            NOAHMP401_struc(n)%noahmp401(t)%irb       = tmp_irb
            NOAHMP401_struc(n)%noahmp401(t)%tr        = tmp_tr
            NOAHMP401_struc(n)%noahmp401(t)%evc       = tmp_evc
            NOAHMP401_struc(n)%noahmp401(t)%chleaf    = tmp_chleaf
            NOAHMP401_struc(n)%noahmp401(t)%chuc      = tmp_chuc
            NOAHMP401_struc(n)%noahmp401(t)%chv2      = tmp_chv2
            NOAHMP401_struc(n)%noahmp401(t)%chb2      = tmp_chb2
            !SW
            noahmp401_struc(n)%noahmp401(t)%subsnow    = tmp_subsnow
            noahmp401_struc(n)%noahmp401(t)%qsnbot     = tmp_qsnbot
            noahmp401_struc(n)%noahmp401(t)%pah        = tmp_pah
            noahmp401_struc(n)%noahmp401(t)%relsmc(:)  = tmp_relsmc(:)
            NOAHMP401_struc(n)%noahmp401(t)%infxs1rt  = tmp_infxs1rt(1,1)
            NOAHMP401_struc(n)%noahmp401(t)%soldrain1rt  = tmp_soldrain1rt(1,1)
            tmp_fgev_pet_array(t) = tmp_fgev_pet
            tmp_fcev_pet_array(t) = tmp_fcev_pet
            tmp_fctr_pet_array(t) = tmp_fctr_pet
#ifdef PARFLOW
            tmp_qinsur_array(t) = tmp_qinsur
            tmp_etrani_array(t,:) = tmp_etrani(:)
            NOAHMP401_struc(n)%noahmp401(t)%wtrflx(1)    = (tmp_qinsur*1000.0) &
              - ((tmp_edir + tmp_etrani(1)))
            do i=2, NOAHMP401_struc(n)%nsoil
              NOAHMP401_struc(n)%noahmp401(t)%wtrflx(i)  = - (tmp_etrani(i))
            enddo
#endif

            ! EMK Update RHMin for 557WW
            if (tmp_tair .lt. &
                 noahmp401_struc(n)%noahmp401(t)%tair_agl_min) then
               noahmp401_struc(n)%noahmp401(t)%tair_agl_min = tmp_tair
               ! Use formulation based on Noah.3.6 code, which treats
               ! q2sat as saturated specific humidity
               tmp_es = 611.0*exp(2.501E6/461.0*(1./273.15 - 1./tmp_tair))
               tmp_q2sat = 0.622*tmp_es/(tmp_psurf-(1.-0.622)*tmp_es)
               noahmp401_struc(n)%noahmp401(t)%rhmin = tmp_qair / tmp_q2sat
            endif

           ! Sprinkler Irrigation added water needs to be removed - HKB
           ! Paddy Irrigation recycle runoff QRI
           if (LIS_rc%irrigation_type .eq. "Sprinkler" .or. &
               LIS_rc%irrigation_type .eq. "Concurrent" ) then
               ! Save total runoff before QRI for all tiles in mm/s as in qs+qsb
               IM%totR(t) =   NOAHMP401_struc(n)%noahmp401(t)%runsf+ &
                              NOAHMP401_struc(n)%noahmp401(t)%runsb

               if ( IM%irrigType(t) .eq. 1 ) then  ! Sprinkler
               ! Compute wchange before removing irrigRate from precip - HKB
                tmp_prcp = tmp_prcp - IM%irrigRate(t)
                IM%recR(t) = 0.0
                IM%outR(t) = 0.0
               !-- Runoff Recycling Irrigation start
               else if ( IM%irrigType(t) .eq. 3 ) then  ! Flood
               croptype = tmp_vegetype - (LIS_rc%nsurfacetypes - LIS_rc%numbercrops)   ! crop index 1-26; ricecrop = 3 for MIRCA
                if ( croptype .eq. LIS_rc%ricecrop ) then !paddy
!! -- Preprocess without QRI for computing Qs and Qsb with irrigation (max)
!! -- set QRI to negative for no qri -- do nothing
!!                IM%irrigQRI(t) = -10.    ! noqri
                  if ( IM%cropgs(t) .gt. 0 ) then  ! rice growing season
                    if ( IM%irrigQRI(t) .gt. 0 ) then  ! do not adjust if QRI is negative
                      IM%recR(t) = min(IM%irrigQRI(t)*IM%totR(t),IM%irrigRate(t))
                      IM%outR(t) = IM%totR(t) - IM%recR(t)
                       if ( IM%outR(t) .lt. 0 ) then
                        write(LIS_logunit,*) " Negative ourR ...Stopping program ...",t
                        call LIS_endrun()
                       end if
                      IM%irrigAppRate(t) = IM%irrigRate(t) - IM%recR(t)
                       if ( IM%irrigAppRate(t) .lt. 0 ) then
                        IM%irrigAppRate(t) = 0.0
                        write(LIS_logunit,*) " Negative newI ...Stopping program ...",t
                        call LIS_endrun()
                       end if
                      ! baseflow in m/s, outR & totR in mm/s
                      if ( IM%totR(t) .ne. 0 ) then   ! handle invalid
                       NOAHMP401_struc(n)%noahmp401(t)%runsb = NOAHMP401_struc(n)%noahmp401(t)%runsb *(IM%outR(t)/IM%totR(t))
                       NOAHMP401_struc(n)%noahmp401(t)%runsf = NOAHMP401_struc(n)%noahmp401(t)%runsf *(IM%outR(t)/IM%totR(t))
                      endif

                    else
                     IM%irrigAppRate(t) = IM%irrigRate(t)
                     IM%recR(t) = 0.0
                     IM%outR(t) = IM%totR(t)
                    endif     ! QRI negative

                  else ! not in growing season
                    IM%irrigAppRate(t) = IM%irrigRate(t)   ! should be zero
                    IM%recR(t) = 0.0
                    IM%outR(t) = IM%totR(t)
                  endif    ! growing season
                endif   ! paddy

               else    ! Drip
               ! Compute wchange after adjusted surface runoff & baseflow - HKB
                IM%recR(t) = 0.0
                IM%outR(t) = 0.0
               endif    ! Flood
               !-- Runoff Recycling Irrigation end
            endif   ! irrigation
        enddo ! end of tile (t) loop, for Noah-MP physics 
        
        !!! MMF scheme, SW 
        if(NOAHMP401_struc(n)%run_opt .eq. 5) then
            ! determine nrow, ncol 
            min_row = noahmp401_struc(n)%row_min
            max_row = noahmp401_struc(n)%row_max
            min_col = noahmp401_struc(n)%col_min
            max_col = noahmp401_struc(n)%col_max 
            !do t = 1, LIS_rc%npatch(n, LIS_rc%lsm_index)
            !    dt = LIS_rc%ts
            !    row = LIS_surface(n, LIS_rc%lsm_index)%tile(t)%row
            !    col = LIS_surface(n, LIS_rc%lsm_index)%tile(t)%col
            !    min_row = min(min_row, row)
            !    max_row = max(max_row, row) 
            !    min_col = min(min_col, col)
            !    max_col = max(max_col, col) 
            !enddo 
            
            !print *, 'max row'
            !print *, max_row 
            !print *, 'max col'
            !print *, max_col
            ims = min_col 
            ime = max_col
            jms = min_row
            jme = max_row 
            ids = min_col 
            ide = max_col
            jds = min_row
            jde = max_row
            its = min_col 
            ite = max_col
            jts = min_row
            jte = max_row 

            kds = 1 
            kde = 1 
            kms = 1 
            kme = 2 
            kts = 1 
            kte = 2 
            nsoil = NOAHMP401_struc(n)%nsoil

            ! assume i corresponds to col and j corresponds to row
            ! this assumption should not matter to results
            allocate(    fdepth(min_col:max_col, min_row:max_row))      ! P
            allocate(      area(min_col:max_col, min_row:max_row))      ! P
            allocate(      topo(min_col:max_col, min_row:max_row))      ! P
            allocate(     eqwtd(min_col:max_col, min_row:max_row))      ! P 
            allocate(      pexp(min_col:max_col, min_row:max_row))      ! P
            allocate(  riverbed(min_col:max_col, min_row:max_row))      ! P
            allocate( rivercond(min_col:max_col, min_row:max_row))      ! P
            allocate(  rechclim(min_col:max_col, min_row:max_row))      ! P
            
            allocate(    isltyp(min_col:max_col, min_row:max_row))      ! P
            allocate(    ivgtyp(min_col:max_col, min_row:max_row))      ! P

            allocate(   smoiseq(min_col:max_col, 1:NOAHMP401_struc(n)%nsoil, min_row:max_row)) ! S
            allocate(     smois(min_col:max_col, 1:NOAHMP401_struc(n)%nsoil, min_row:max_row)) ! S
            allocate(    sh2oxy(min_col:max_col, 1:NOAHMP401_struc(n)%nsoil, min_row:max_row)) ! S
            allocate(   dzs(NOAHMP401_struc(n)%nsoil))                  ! P
            allocate(       wtd(min_col:max_col, min_row:max_row))      ! S
            allocate(    smcwtd(min_col:max_col, min_row:max_row))      ! S
            allocate(  deeprech(min_col:max_col, min_row:max_row))      ! S recharge to or from the water table when deep [m]
            allocate(     qslat(min_col:max_col, min_row:max_row))      ! S cumulative term of qlat 
            allocate(      qrfs(min_col:max_col, min_row:max_row))      ! S cumulative term of groundwater-river water flux
            allocate(  qsprings(min_col:max_col, min_row:max_row))      ! S cumulative term of water springing at the surface from groundwater convergence in the column
            allocate(      rech(min_col:max_col, min_row:max_row))      ! S recharge to or from the water table when shallow [m] (diagnostic)
            allocate(     xland(min_col:max_col, min_row:max_row))      ! P
            allocate(      xice(min_col:max_col, min_row:max_row))      ! P
            allocate(       qrf(min_col:max_col, min_row:max_row))      ! O groundwater - river water flux
            allocate(   qspring(min_col:max_col, min_row:max_row))      ! O water springing at the surface from groundwater convergence in the column
            allocate(   mmf_relsmc(min_col:max_col, 1:NOAHMP401_struc(n)%nsoil, min_row:max_row))

            ! we may not run sub-grid tiling with MMF 
            
            ! land, ice, sea ice setup 
            xland(:,:)     = 1.0 ! the grid is fully filled with land 
            xice(:,:)      = 0.0 ! ice fraction is 0
            xice_threshold = 0.5 ! be consistent with hrldas 
            isice          = 100 ! this number should not be one of vegetation type id 
            isurban        = LIS_rc%urbanclass  ! be consistent with hrldas 
            ! soil layer thickness 
            dzs(:) = tmp_sldpth(:) 
            
            do row = min_row, max_row
                do col = min_col, max_col
                    t = NOAHMP401_struc(n)%rct_idx(col,row) ! rct_idx is col x row TML 
                    if(t .eq. LIS_rc%udef) then ! undefined for land, but maybe still valid for MMF 
                        xland(col,row)     = 2 ! 2 is used for the undefined grid cells in the HRLDAS test case 
                        isltyp(col,row)    = NOAHMP401_struc(n)%soil2d(col,row)  ! required by MMF, soil2d is col x row TML  
                        ivgtyp(col,row)    = NOAHMP401_struc(n)%vege2d(col,row)  ! vege2d is col x row TML 
                    else
                        ! soil type 
                        isltyp(col,row)    = NOAHMP401_struc(n)%noahmp401(t)%soiltype 
                        ! vegetation type 
                        ivgtyp(col,row)    = NOAHMP401_struc(n)%noahmp401(t)%vegetype
                        ! soil moisture
                        smois(col, :, row)   = NOAHMP401_struc(n)%noahmp401(t)%smc(:)
                        sh2oxy(col, :, row)  = NOAHMP401_struc(n)%noahmp401(t)%sh2o(:) 
                        smoiseq(col, :, row) = NOAHMP401_struc(n)%noahmp401(t)%smoiseq(:)
                        smcwtd(col, row)     = NOAHMP401_struc(n)%noahmp401(t)%smcwtd
                        deeprech(col, row)   = NOAHMP401_struc(n)%noahmp401(t)%deeprech
                        rechclim(col, row)   = NOAHMP401_struc(n)%noahmp401(t)%rechclim
                        wtd(col,row)         = noahmp401_struc(n)%noahmp401(t)%wtd

                        rech(col,row)        = noahmp401_struc(n)%noahmp401(t)%rech
                        qslat(col,row)       = noahmp401_struc(n)%noahmp401(t)%qslat
                        qrfs(col,row)        = noahmp401_struc(n)%noahmp401(t)%qrfs   
                        qsprings(col,row)    = noahmp401_struc(n)%noahmp401(t)%qsprings 
                        qrf(col,row)         = noahmp401_struc(n)%noahmp401(t)%qrf
                        qspring(col,row)     = noahmp401_struc(n)%noahmp401(t)%qspring

                    endif
                    
                    if(isltyp(col,row) .eq. 14) then
                        smcwtd(col, row) = 1.0
                        wtd(col,row) = 0.0 
                    endif

                    ! MMF parameters may be needed for undefined grid cells 
                    ridx = row - NOAHMP401_struc(n)%row_min + 1
                    cidx = col - NOAHMP401_struc(n)%col_min + 1
                    fdepth(col,row)    = NOAHMP401_struc(n)%fdepth(cidx, ridx)    !! all variables col x row TML 
                    topo(col,row)      = NOAHMP401_struc(n)%topo(cidx, ridx)
                    area(col,row)      = NOAHMP401_struc(n)%area(cidx, ridx)
                    riverbed(col,row)  = NOAHMP401_struc(n)%riverbed(cidx, ridx)
                    eqwtd(col,row)     = NOAHMP401_struc(n)%eqwtd(cidx, ridx)
                    rivercond(col,row) = NOAHMP401_struc(n)%rivercond(cidx, ridx)
                    rechclim(col,row)  = NOAHMP401_struc(n)%rechclim(cidx, ridx)
                    pexp(col,row)      = NOAHMP401_struc(n)%pexp(cidx, ridx)
                enddo ! col loop
            enddo ! row loop
            
            wtddt = LIS_rc%ts/60.0 ! time step in minutes? 

            !print*, 'WTABLE_mmf_noahmp Initial Values'
            !print*, 'FDEPTH = ',fdepth(25,12)
            !print*, 'AREA = ',area(25,12)
            !print*, 'TOPO = ',topo(25,12)
            !print*, 'ISURBAN = ',isurban(25,12)
            !print*, 'IVGTYP = ',ivgtyp(25,12)
            !print*, 'RIVERCOND = ',rivercond(25,12)
            !print*, 'RIVERBED = ',riverbed(25,12)
            !print*, 'EQWTD = ',eqwtd(25,12)
            !print*, 'PEXP = ',pexp(25,12)
            !print*, 'SMC-1 = ',smois(25,1,12)
            !print*, 'SMC-2 = ',smois(25,2,12)
            !print*, 'SMC-3 = ',smois(25,3,12)
            !print*, 'SMC-4 = ',smois(25,4,12)
            !print*, 'SH2O-1 = ',sh2oxy(25,1,12)
            !print*, 'SH2O-2 = ',sh2oxy(25,2,12)
            !print*, 'SH2O-3 = ',sh2oxy(25,3,12)
            !print*, 'SH2O-4 = ',sh2oxy(25,4,12)
            !print*, 'SMCWTD = ',smcwtd(25,12)
            !print*, 'WTD = ',wtd(25,12)
            !print*, 'QRF = ',qrf(25,12)
            !print*, 'DEEPRECH = ',deeprech(25,12)
            !print*, 'QSPRING = ',qspring(25,12)
            !print*, 'QSLAT = ',qslat(25,12)
            !print*, 'QRFS = ',qrfs(25,12)
            !print*, 'QSPRINGS = ',qsprings(25,12)
            !print*, 'RECH = ',rech(25,12)

            !!! call MMF physics 
            call  WTABLE_mmf_noahmp (nsoil     ,xland    ,xice    ,xice_threshold  ,isice ,& !in
                                     isltyp    ,smoiseq  ,dzs     ,wtddt                  ,& !in
                                     fdepth    ,area     ,topo    ,isurban ,ivgtyp        ,& !in
                                     rivercond ,riverbed ,eqwtd   ,pexp                   ,& !in
                                     smois     ,sh2oxy   ,smcwtd  ,wtd  ,qrf              ,& !inout
                                     deeprech  ,qspring  ,qslat   ,qrfs ,qsprings  ,rech  ,& !inout
                                     mmf_relsmc, & ! out
                                     ids,ide, jds,jde, kds,kde,                    &
                                     ims,ime, jms,jme, kms,kme,                    &
                                     its,ite, jts,jte, kts,kte                     )

            !print*, 'WTABLE_mmf_noahmp Final Values'
            !print*, 'FDEPTH = ',fdepth(25,12)
            !print*, 'AREA = ',area(25,12)
            !print*, 'TOPO = ',topo(25,12)
            !print*, 'ISURBAN = ',isurban(25,12)
            !print*, 'IVGTYP = ',ivgtyp(25,12)
            !print*, 'RIVERCOND = ',rivercond(25,12)
            !print*, 'RIVERBED = ',riverbed(25,12)
            !print*, 'EQWTD = ',eqwtd(25,12)
            !print*, 'PEXP = ',pexp(25,12)
            !print*, 'SMC-1 = ',smois(25,1,12)
            !print*, 'SMC-2 = ',smois(25,2,12)
            !print*, 'SMC-3 = ',smois(25,3,12)
            !print*, 'SMC-4 = ',smois(25,4,12)
            !print*, 'SH2O-1 = ',sh2oxy(25,1,12)
            !print*, 'SH2O-2 = ',sh2oxy(25,2,12)
            !print*, 'SH2O-3 = ',sh2oxy(25,3,12)
            !print*, 'SH2O-4 = ',sh2oxy(25,4,12)
            !print*, 'SMCWTD = ',smcwtd(25,12)
            !print*, 'WTD = ',wtd(25,12)
            !print*, 'QRF = ',qrf(25,12)
            !print*, 'DEEPRECH = ',deeprech(25,12)
            !print*, 'QSPRING = ',qspring(25,12)
            !print*, 'QSLAT = ',qslat(25,12)
            !print*, 'QRFS = ',qrfs(25,12)
            !print*, 'QSPRINGS = ',qsprings(25,12)
            !print*, 'RECH = ',rech(25,12)

            ! get state and output 
            do row = min_row, max_row
                do col = min_col, max_col
                    NOAHMP401_struc(n)%eqwtd(col, row) = eqwtd(col,row)

                    t = NOAHMP401_struc(n)%rct_idx(col,row) ! rct_idx is row major, Shugong Wang 
                    if (t .eq. LIS_rc%udef)  cycle 
                    noahmp401_struc(n)%noahmp401(t)%smc(:)      = smois(col, :, row)
                    noahmp401_struc(n)%noahmp401(t)%sh2o(:)     = sh2oxy(col, :, row)
                    noahmp401_struc(n)%noahmp401(t)%smoiseq(:)  = smoiseq(col, :, row)
                    noahmp401_struc(n)%noahmp401(t)%smcwtd      = smcwtd(col,row)
                    noahmp401_struc(n)%noahmp401(t)%wtd         = wtd(col,row)  !TML added wtd and zwt.
                    noahmp401_struc(n)%noahmp401(t)%zwt         = wtd(col,row)  !Same variable...
                    noahmp401_struc(n)%noahmp401(t)%deeprech    = deeprech(col,row)
                    noahmp401_struc(n)%noahmp401(t)%rech        = rech(col,row)
                    noahmp401_struc(n)%noahmp401(t)%qslat       = qslat(col,row)
                    noahmp401_struc(n)%noahmp401(t)%qrfs        = qrfs(col,row)
                    noahmp401_struc(n)%noahmp401(t)%qsprings    = qsprings(col,row)
                    noahmp401_struc(n)%noahmp401(t)%qrf         = qrf(col,row)
                    noahmp401_struc(n)%noahmp401(t)%qspring     = qspring(col,row)
                    noahmp401_struc(n)%noahmp401(t)%relsmc(:)      = mmf_relsmc(col, :, row)
                enddo ! col loop
            enddo ! row loop

            ! free memory
            deallocate(   fdepth)
            deallocate(     area)
            deallocate(     topo)
            deallocate(    eqwtd)
            deallocate(     pexp)
            deallocate( riverbed)
            deallocate(rivercond)
            deallocate( rechclim)
            
            deallocate(   isltyp)
            deallocate(   ivgtyp)

            deallocate(  smoiseq)
            deallocate(    smois)
            deallocate(   sh2oxy)
            deallocate(  dzs)   
            deallocate(      wtd)
            deallocate(   smcwtd)
            deallocate( deeprech)
            deallocate(    qslat)
            deallocate(     qrfs)
            deallocate( qsprings)
            deallocate(     rech)
            deallocate(    xland)
            deallocate(     xice)
            deallocate(      qrf)
            deallocate(  qspring)
            deallocate(mmf_relsmc)
        endif ! if run MMF 

        ! write output 
        do t = 1, LIS_rc%npatch(n, LIS_rc%lsm_index)

            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_RHMIN, &
             value=noahmp401_struc(n)%noahmp401(t)%rhmin, &
             vlevel=1, unit="-", direction="-",&
             surface_type=LIS_rc%lsm_index)
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_RHMIN, &
             value=(100.*noahmp401_struc(n)%noahmp401(t)%rhmin), &
             vlevel=1, unit="%", direction="-",&
             surface_type=LIS_rc%lsm_index)

            ![ 1] output variable: tsk (unit=K  ). ***  surface radiative temperature
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_RADT, value = NOAHMP401_struc(n)%noahmp401(t)%tsk, &
                                              vlevel=1, unit="K", direction="-", surface_type = LIS_rc%lsm_index)

            ![ 2] output variable: fsh (unit=W/m2). ***  sensible heat flux to atmosphere
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_QH, value = NOAHMP401_struc(n)%noahmp401(t)%hfx, &
                                              vlevel=1, unit="W m-2", direction="UP", surface_type = LIS_rc%lsm_index)

           !call LIS_diagnoseSurfaceOutputVar(n, t,LIS_MOC_QH,value = NOAHMP401_struc(n)%noahmp401(t)%fsh,   &
           !                                  vlevel=1,unit="W m-2",direction="UP",surface_type=LIS_rc%lsm_index)


            ![ 3] output variable: lh (unit=W/m2). ***  latent heat flux
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_QLE, value = NOAHMP401_struc(n)%noahmp401(t)%lh, &
                                              vlevel=1, unit="W m-2", direction="UP", surface_type = LIS_rc%lsm_index)

            ![ 4] output variable: grdflx (unit=W/m2). ***  ground/snow heat flux to soil
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_QG, value = NOAHMP401_struc(n)%noahmp401(t)%grdflx, &
                                              vlevel=1, unit="W m-2", direction="DN", surface_type = LIS_rc%lsm_index)

            ![ 5] output variable: albedo (unit=- ). ***  total grid albedo
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_ALBEDO, value = NOAHMP401_struc(n)%noahmp401(t)%albedo, &
                                              vlevel=1, unit="-", direction="-", surface_type = LIS_rc%lsm_index)

            !if (tmp_albedo.ne.LIS_rc%udef) tmp_albedo = tmp_albedo * 100.0
            if (NOAHMP401_struc(n)%noahmp401(t)%albedo .ne. LIS_rc%udef) tmp_albedo = NOAHMP401_struc(n)%noahmp401(t)%albedo * 100.0

            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_ALBEDO, value = tmp_albedo, &
                                              vlevel=1, unit="%", direction="-", surface_type = LIS_rc%lsm_index)

            ![ 6] output variable: snowc (unit=-). ***  snow cover fraction
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_SNOWCOVER, value = NOAHMP401_struc(n)%noahmp401(t)%snowc, &
                                              vlevel=1, unit="-", direction="-", surface_type = LIS_rc%lsm_index)

            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_SNOWCOVER, value = (NOAHMP401_struc(n)%noahmp401(t)%snowc*100.0), &
                                              vlevel=1, unit="%", direction="-", surface_type = LIS_rc%lsm_index)

            ![ 7] output variable: smc (unit=m3/m3). ***  volumetric soil moisture
            do i=1, NOAHMP401_struc(n)%nsoil
                call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_SOILMOIST, value = NOAHMP401_struc(n)%noahmp401(t)%smc(i), &
                                                  vlevel=i, unit="m^3 m-3", direction="-", surface_type = LIS_rc%lsm_index)
            end do

            ![ 8] output variable: sh2o (unit=m3/m3). ***  equilibrium volumetric liquid soil moisture content
            do i=1, NOAHMP401_struc(n)%nsoil
                call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_SMLIQFRAC, value = NOAHMP401_struc(n)%noahmp401(t)%sh2o(i), &
                                                  vlevel=i, unit="m^3 m-3", direction="-", surface_type = LIS_rc%lsm_index)
            end do

            ![ 9] output variable: tslb (unit=K). ***  soil temperature
            do i=1, NOAHMP401_struc(n)%nsoil
                call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_SOILTEMP, value = NOAHMP401_struc(n)%noahmp401(t)%tslb(i), &
                                                  vlevel=i, unit="K", direction="-", surface_type = LIS_rc%lsm_index)
            end do

            ![ 10] output variable: sneqv (unit=mm ). ***  snow water equivalent
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_SWE, value = NOAHMP401_struc(n)%noahmp401(t)%sneqv, &
                                              vlevel=1, unit="kg m-2", direction="-", surface_type = LIS_rc%lsm_index)

            ![ 11] output variable: snowh (unit=m ). ***  physical snow depth
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_SNOWDEPTH, value = NOAHMP401_struc(n)%noahmp401(t)%snowh, &
                                              vlevel=1, unit="m ", direction="-", surface_type = LIS_rc%lsm_index)

            ![ 12] output variable: canwat (unit=kg/m2). ***  total canopy water storage
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_CANOPINT, value = NOAHMP401_struc(n)%noahmp401(t)%canwat, &
                                              vlevel=1, unit="kg m-2", direction="- ", surface_type = LIS_rc%lsm_index)

            ![ 13] output variable: emiss (unit=- ). ***  surface bulk emissivity
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_EMISSFORC, value = NOAHMP401_struc(n)%noahmp401(t)%emiss, &
                                              vlevel=1, unit="- ", direction="-", surface_type = LIS_rc%lsm_index)

            ![ 14] output variable: rs (unit=s/m). ***  total stomatal resistance
            ! call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_RS, value = NOAHMP401_struc(n)%noahmp401(t)%rs, &
            !                                  vlevel=1, unit="s/m", direction="-", surface_type = LIS_rc%lsm_index)

            ![ 15] output variable: isnow (unit=-). ***  actual number of snow layers
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_SOWN_NLAYER, value = -1.0*NOAHMP401_struc(n)%noahmp401(t)%isnow, &
                                              vlevel=1, unit="-", direction="-", surface_type = LIS_rc%lsm_index)

            ![ 16] output variable: tv (unit=K ). ***  vegetation leaf temperature
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_VEGT, value = NOAHMP401_struc(n)%noahmp401(t)%tv, &
                                              vlevel=1, unit="K", direction="-", surface_type = LIS_rc%lsm_index)

            ![ 17] output variable: tg (unit=K). ***  averaged ground surface temperature
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_GROUNDAVGT, value = NOAHMP401_struc(n)%noahmp401(t)%tg, &
                                              vlevel=1, unit="K", direction="-", surface_type = LIS_rc%lsm_index)

            ![ 18] output variable: canice (unit=mm). ***  canopy intercepted ice
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_SWEVEG, value = NOAHMP401_struc(n)%noahmp401(t)%canice, &
                                              vlevel=1, unit="kg m-2", direction="-", surface_type = LIS_rc%lsm_index)

            ![ 19] output variable: canliq (unit=mm). ***  canopy intercepted liquid water
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_CANOPY_INTL, value = NOAHMP401_struc(n)%noahmp401(t)%canliq, &
                                              vlevel=1, unit="mm", direction="-", surface_type = LIS_rc%lsm_index)

            ![ 20] output variable: eah (unit=Pa  ). ***  canopy air vapor pressure
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_CANOPY_VP, value = NOAHMP401_struc(n)%noahmp401(t)%eah, &
                                              vlevel=1, unit="Pa", direction="-", surface_type = LIS_rc%lsm_index)

            ![ 21] output variable: tah (unit=K  ). ***  canopy air temperature
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_CANOPY_TEMP, value = NOAHMP401_struc(n)%noahmp401(t)%tah, &
                                              vlevel=1, unit="K", direction="-", surface_type = LIS_rc%lsm_index)

            ![ 22] output variable: cm (unit=s/m ). ***  bulk momentum drag coefficient
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_CM, value = NOAHMP401_struc(n)%noahmp401(t)%cm, &
                                              vlevel=1, unit="-", direction="-", surface_type = LIS_rc%lsm_index)

            ![ 23] output variable: ch (unit=s/m ). ***  bulk sensible heat exchange coefficient
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_CH, value = NOAHMP401_struc(n)%noahmp401(t)%ch, &
                                              vlevel=1, unit="m", direction="-", surface_type = LIS_rc%lsm_index)

            ![ 24] output variable: fwet (unit=-  ). ***  wetted or snowed fraction of canopy
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_CANOPY_WF, value = NOAHMP401_struc(n)%noahmp401(t)%fwet, &
                                              vlevel=1, unit="-", direction="-", surface_type = LIS_rc%lsm_index)

            ![ 25] output variable: wslake (unit=mm). ***  lake water storage
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_LAKEWATER, value = NOAHMP401_struc(n)%noahmp401(t)%wslake, &
                                              vlevel=1, unit="mm", direction="-", surface_type = LIS_rc%lsm_index)

            ![ 26] output variable: zwt (unit=m). ***  water table depth
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_WATERTABLED, value = NOAHMP401_struc(n)%noahmp401(t)%zwt, &
                                              vlevel=1, unit="m", direction="-", surface_type = LIS_rc%lsm_index)

            ![ 27] output variable: wa (unit=mm). ***  water storage in the "aquifer"
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_GWS, value = NOAHMP401_struc(n)%noahmp401(t)%wa, &
                                              vlevel=1, unit="mm", direction="-", surface_type = LIS_rc%lsm_index)

            ![ 28] output variable: wt (unit=mm). ***  water in aquifer and saturated soil
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_WT_AQUI_SATSOIL, value = NOAHMP401_struc(n)%noahmp401(t)%wt, &
                                              vlevel=1, unit="mm", direction="-", surface_type = LIS_rc%lsm_index)

            ![ 29] output variable: tsno (unit=K). ***  snow layer temperature
            do i=1, NOAHMP401_struc(n)%nsnow
                call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_SNOWTPROF, value = NOAHMP401_struc(n)%noahmp401(t)%tsno(i), &
                                                  vlevel=i, unit="K", direction="-", surface_type = LIS_rc%lsm_index)
            end do

            ![ 30] output variable: snowice (unit=mm ). ***  snow layer ice
            do i=1, NOAHMP401_struc(n)%nsnow
                call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_SNOWICE, value = NOAHMP401_struc(n)%noahmp401(t)%snowice(i), &
                                                  vlevel=i, unit="mm", direction="-", surface_type = LIS_rc%lsm_index)
            end do

            ![ 31] output variable: snowliq (unit=mm ). ***  snow layer liquid water
            do i=1, NOAHMP401_struc(n)%nsnow
                call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_SNOWLIQ, value = NOAHMP401_struc(n)%noahmp401(t)%snowliq(i), &
                                                  vlevel=i, unit="mm", direction="-", surface_type = LIS_rc%lsm_index)
            end do

            ! Yeosang Yoon, for snow DA
            ! output variable: z_snow (unit=m). ***  snow layer-bottom depth from snow surface
            do i=1, NOAHMP401_struc(n)%nsnow
                call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_SNOW_LBDFSS, value = NOAHMP401_struc(n)%noahmp401(t)%zss(i), &
                                                  vlevel=i, unit="m", direction="-", surface_type = LIS_rc%lsm_index)
            end do

            ![ 32] output variable: lfmass (unit=g/m2). ***  leaf mass
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_LEAFMASS, value = NOAHMP401_struc(n)%noahmp401(t)%lfmass, &
                                              vlevel=1, unit="g m-2", direction="-", surface_type = LIS_rc%lsm_index)

            ![ 33] output variable: rtmass (unit=g/m2 ). ***  mass of fine roots
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_ROOTMASS, value = NOAHMP401_struc(n)%noahmp401(t)%rtmass, &
                                              vlevel=1, unit="g m-2 ", direction="-", surface_type = LIS_rc%lsm_index)

            ![ 34] output variable: stmass (unit=g/m2 ). ***  stem mass
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_STEMMASS, value = NOAHMP401_struc(n)%noahmp401(t)%stmass, &
                                              vlevel=1, unit="g m-2", direction="-", surface_type = LIS_rc%lsm_index)

            ![ 35] output variable: wood (unit=g/m2). ***  mass of wood including woody roots
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_WOODMASS, value = NOAHMP401_struc(n)%noahmp401(t)%wood, &
                                              vlevel=1, unit="g m-2", direction="-", surface_type = LIS_rc%lsm_index)

            ![ 36] output variable: stblcp (unit=g/m2). ***  stable carbon in deep soil
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_CARBON_DEEPSOIL, value = NOAHMP401_struc(n)%noahmp401(t)%stblcp, &
                                              vlevel=1, unit="g m-2", direction="-", surface_type = LIS_rc%lsm_index)

            ![ 37] output variable: fastcp (unit=g/m2 ). ***  short-lived carbon in shallow soil
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_CARBON_SHALLOWSOIL, value = NOAHMP401_struc(n)%noahmp401(t)%fastcp, &
                                              vlevel=1, unit="g m-2", direction="-", surface_type = LIS_rc%lsm_index)

            ![ 38] output variable: lai (unit=-). ***  leave area index
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_LAI, value = NOAHMP401_struc(n)%noahmp401(t)%lai, &
                                              vlevel=1, unit="-", direction="-", surface_type = LIS_rc%lsm_index)

            ![ 39] output variable: sai (unit=- ). ***  stem area index
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_SAI, value = NOAHMP401_struc(n)%noahmp401(t)%sai, &
                                              vlevel=1, unit="-", direction="-", surface_type = LIS_rc%lsm_index)

            ![ 40] output variable: tauss (unit=- ). ***  snow aging factor
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_SNOWAGE, value = NOAHMP401_struc(n)%noahmp401(t)%tauss, &
                                              vlevel=1, unit="-", direction="-", surface_type = LIS_rc%lsm_index)

            ![ 41] output variable: smcwtd (unit=m3/m3). ***  soil moisture content in the layer to the water table when deep
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_BETWEENWATER, value = NOAHMP401_struc(n)%noahmp401(t)%smcwtd, &
                                              vlevel=1, unit="m^3 m-3", direction="-", surface_type = LIS_rc%lsm_index)

            ![ 42] output variable: deeprech (unit=m). ***  recharge to the water table when groundwater is deep
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_QRECTOGW, value = NOAHMP401_struc(n)%noahmp401(t)%deeprech, &
                                              vlevel=1, unit="m", direction="-", surface_type = LIS_rc%lsm_index)

            ![ 43] output variable: rech (unit=m). ***  recharge from the water table when groundwater is shallow
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_QRECFROMGW, value = NOAHMP401_struc(n)%noahmp401(t)%rech, &
                                              vlevel=1, unit="m", direction="-", surface_type = LIS_rc%lsm_index)

            ![ 44] output variable: t2mv (unit=K). ***  2-m air temperature over vegetated part
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_VEGE2MT, value = NOAHMP401_struc(n)%noahmp401(t)%t2mv, &
                                              vlevel=1, unit="K", direction="-", surface_type = LIS_rc%lsm_index)

            ![ 45] output variable: t2mb (unit=K ). ***  2-m height air temperature
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_BARE2MT, value = NOAHMP401_struc(n)%noahmp401(t)%t2mb, &
                                              vlevel=1, unit="K", direction="-", surface_type = LIS_rc%lsm_index)

            ![ 46] output variable: q2mv (unit=kg/kg). ***  2-m mixing ratio of vegetation part
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_VEGE2MQ2, value = NOAHMP401_struc(n)%noahmp401(t)%q2mv, &
                                              vlevel=1, unit="kg kg-1", direction="-", surface_type = LIS_rc%lsm_index)

            ![ 47] output variable: q2mb (unit=kg/kg). ***  2-m mixing ratio of bare ground part
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_BARE2MQ2, value = NOAHMP401_struc(n)%noahmp401(t)%q2mb, &
                                              vlevel=1, unit="kg kg-1", direction="-", surface_type = LIS_rc%lsm_index)

            ![ 48] output variable: trad (unit=K). ***  surface radiative temperature
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_RADT, value = NOAHMP401_struc(n)%noahmp401(t)%trad, &
                                              vlevel=1, unit="K", direction="-", surface_type = LIS_rc%lsm_index)

            ![ 49] output variable: nee (unit=g/m2/s ). ***  net ecosystem exchange of CO2
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_NEE, value = NOAHMP401_struc(n)%noahmp401(t)%nee, &
                                              vlevel=1, unit="g m-2 s-1", direction="OUT", surface_type = LIS_rc%lsm_index)

            ![ 50] output variable: gpp (unit=g/m2/s  ). ***  gross primary assimilation of carbon
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_GPP, value = NOAHMP401_struc(n)%noahmp401(t)%gpp, &
                                              vlevel=1, unit="g m-2 s-1", direction="IN", surface_type = LIS_rc%lsm_index)

            ![ 51] output variable: npp (unit=g/m2/s). ***  net primary productivity of carbon
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_NPP, value = NOAHMP401_struc(n)%noahmp401(t)%npp, &
                                              vlevel=1, unit="g m-2 s-1", direction="OUT", surface_type = LIS_rc%lsm_index)

            ![ 52] output variable: fveg (unit=-). ***  Noah-MP green vegetation fraction
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_GREENNESS, value = NOAHMP401_struc(n)%noahmp401(t)%fveg, &
                                              vlevel=1, unit="-", direction="-", surface_type = LIS_rc%lsm_index)

            ![ 53] output variable: runsf (unit=mm/s). ***  surface runoff
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_QS, value = NOAHMP401_struc(n)%noahmp401(t)%runsf, &
                                              vlevel=1, unit="kg m-2 s-1", direction="OUT", surface_type = LIS_rc%lsm_index)

            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_QS, value = NOAHMP401_struc(n)%noahmp401(t)%runsf*dt, &
                                              vlevel=1, unit="kg m-2", direction="OUT", surface_type = LIS_rc%lsm_index)

            ![ 54] output variable: runsb (unit=mm/s ). ***  baseflow (saturation excess)
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_QSB, value = NOAHMP401_struc(n)%noahmp401(t)%runsb, &
                                              vlevel=1, unit="kg m-2 s-1", direction="OUT", surface_type = LIS_rc%lsm_index)

            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_QSB, value = NOAHMP401_struc(n)%noahmp401(t)%runsb*dt, &
                                              vlevel=1, unit="kg m-2", direction="OUT", surface_type = LIS_rc%lsm_index)

            ! Combined output variable:  qtot (unit=mm | mm/s). *** total runoff
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_QTOT, &
                             value = NOAHMP401_struc(n)%noahmp401(t)%runsf + NOAHMP401_struc(n)%noahmp401(t)%runsb, &
                             vlevel=1, unit="kg m-2 s-1", direction="OUT", surface_type = LIS_rc%lsm_index)

            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_QTOT, &
                             value = NOAHMP401_struc(n)%noahmp401(t)%runsf*dt + NOAHMP401_struc(n)%noahmp401(t)%runsb*dt, &
                             vlevel=1, unit="kg m-2", direction="OUT", surface_type = LIS_rc%lsm_index)

            ![ 55] output variable: ecan (unit=mm/s ). ***  evaporation of intercepted water
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_ECANOP, value = NOAHMP401_struc(n)%noahmp401(t)%ecan, &
                                              vlevel=1, unit="kg m-2 s-1", direction="UP", surface_type = LIS_rc%lsm_index)

            ![ 56] output variable: edir (unit=mm/s ). ***  soil surface evaporation rate
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_ESOIL, value = NOAHMP401_struc(n)%noahmp401(t)%edir, &
                                              vlevel=1, unit="kg m-2 s-1", direction="UP", surface_type = LIS_rc%lsm_index)

            ![ 57] output variable: etran (unit=mm/s ). ***  transpiration rate
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_TVEG, value = NOAHMP401_struc(n)%noahmp401(t)%etran, &
                                              vlevel=1, unit="kg m-2 s-1", direction="UP", surface_type = LIS_rc%lsm_index)

            ![ 58] output variable: fsa (unit=W/m2). ***  total absorbed solar radiation
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_SWNET, value = NOAHMP401_struc(n)%noahmp401(t)%fsa, &
                                              vlevel=1, unit="W m-2", direction="DN", surface_type = LIS_rc%lsm_index)

            ![ 59] output variable: fira (unit=W/m2 ). ***  total net longwave radiation [+ to atm]
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_LWUP, value = NOAHMP401_struc(n)%noahmp401(t)%fira, &
                                              vlevel=1, unit="W m-2", direction="UP", surface_type = LIS_rc%lsm_index)

            ![ 60] output variable: apar (unit=W/m2). ***  photosynthesis active energy by canopy
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_APAR, value = NOAHMP401_struc(n)%noahmp401(t)%apar, &
                                              vlevel=1, unit="W m-2", direction="IN", surface_type = LIS_rc%lsm_index)

            ![ 61] output variable: psn (unit=umol/m2/s ). ***  total photosynthesis of CO2 [+]
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_PSCO2, value = NOAHMP401_struc(n)%noahmp401(t)%psn, &
                                              vlevel=1, unit="umol m-2 s-1", direction="IN", surface_type = LIS_rc%lsm_index)

            !![ 62] output variable: sav (unit=W/m2 ). ***  solar radiation absorbed by vegetation
            !call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_SAV, value = NOAHMP401_struc(n)%noahmp401(t)%sav, &
            !                                  vlevel=1, unit="W/m2 ", direction="IN", surface_type = LIS_rc%lsm_index)

            ![ 63] output variable: sag (unit=W/m2 ). ***  solar radiation absorbed by ground
            !call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_SAQ, value = NOAHMP401_struc(n)%noahmp401(t)%sag, &
            !                                  vlevel=1, unit="W/m2 ", direction="IN", surface_type = LIS_rc%lsm_index)

            ![ 64] output variable: rssun (unit=s/m). ***  sunlit leaf stomatal resistance
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_RSSUN, value = NOAHMP401_struc(n)%noahmp401(t)%rssun, &
                                              vlevel=1, unit="s m-1", direction="-", surface_type = LIS_rc%lsm_index)

            ![ 65] output variable: rssha (unit=s/m). ***  shaded leaf stomatal resistance
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_RSSHA, value = NOAHMP401_struc(n)%noahmp401(t)%rssha, &
                                              vlevel=1, unit="s m-1", direction="-", surface_type = LIS_rc%lsm_index)

            ![ 66] output variable: bgap (unit=-). ***  between gap fraction
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_BGAP, value = NOAHMP401_struc(n)%noahmp401(t)%bgap, &
                                              vlevel=1, unit="-", direction="-", surface_type = LIS_rc%lsm_index)

            ![ 67] output variable: wgap (unit=- ). ***  within gap fraction
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_WGAP, value = NOAHMP401_struc(n)%noahmp401(t)%wgap, &
                                              vlevel=1, unit="-", direction="-", surface_type = LIS_rc%lsm_index)

            ![ 68] output variable: tgb (unit=K). ***  bare ground temperature
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_BARESOILT, value = NOAHMP401_struc(n)%noahmp401(t)%tgb, &
                                              vlevel=1, unit="K", direction="-", surface_type = LIS_rc%lsm_index)

            ![ 69] output variable: tgv (unit=K). ***  vegetated ground surface temperature
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_GROUNDVEGT, value = NOAHMP401_struc(n)%noahmp401(t)%tgv, &
                                              vlevel=1, unit="K", direction="-", surface_type = LIS_rc%lsm_index)

            ![ 70] output variable: chv (unit=s/m). ***  sensible heat exchange coefficient over vegetated fraction
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_CHV, value = NOAHMP401_struc(n)%noahmp401(t)%chv, &
                                              vlevel=1, unit="-", direction="-", surface_type = LIS_rc%lsm_index)

            ![ 71] output variable: chb (unit=s/m). ***  sensible heat exchange coefficient over bare-ground fraction
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_CHB, value = NOAHMP401_struc(n)%noahmp401(t)%chb, &
                                              vlevel=1, unit="-", direction="-", surface_type = LIS_rc%lsm_index)

            ![ 72] output variable: shg (unit=W/m2     ). ***  get ground sensible heat [+ to atm]
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_SHG, value = NOAHMP401_struc(n)%noahmp401(t)%shg, &
                                              vlevel=1, unit="W m-2", direction="UP", surface_type = LIS_rc%lsm_index)

            ![ 73] output variable: shc (unit=W/m2   ). ***  canopy sensible heat [+ to atm]
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_SHC, value = NOAHMP401_struc(n)%noahmp401(t)%shc, &
                                              vlevel=1, unit="W m-2", direction="UP", surface_type = LIS_rc%lsm_index)

            ![ 74] output variable: shb (unit=W/m2     ). ***  bare ground sensible heat [+ to atm]
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_SHB, value = NOAHMP401_struc(n)%noahmp401(t)%shb, &
                                              vlevel=1, unit="W m-2", direction="UP", surface_type = LIS_rc%lsm_index)

            ![ 75] output variable: evg (unit=W/m2  ). ***  veg ground evaporation [+ to atm]
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_EVG, value = NOAHMP401_struc(n)%noahmp401(t)%evg, &
                                              vlevel=1, unit="W m-2", direction="UP", surface_type = LIS_rc%lsm_index)

            ![ 76] output variable: evb (unit=W/m2  ). ***  bare soil evaporation [+ to atm]
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_EVB, value = NOAHMP401_struc(n)%noahmp401(t)%evb, &
                                              vlevel=1, unit="W m-2", direction="UP", surface_type = LIS_rc%lsm_index)

            ![ 77] output variable: ghv (unit=W/m2 ). ***  vegetated ground heat flux [+ to soil]
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_GHV, value = NOAHMP401_struc(n)%noahmp401(t)%ghv, &
                                              vlevel=1, unit="W m-2", direction="UP", surface_type = LIS_rc%lsm_index)

            ![ 78] output variable: ghb (unit=W/m2 ). ***  bare ground heat flux [+ to soil]
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_GHB, value = NOAHMP401_struc(n)%noahmp401(t)%ghb, &
                                              vlevel=1, unit="W m-2", direction="UP", surface_type = LIS_rc%lsm_index)

            ![ 79] output variable: irg (unit=W/m2 ). ***  veg ground net long wave radiation [+ to atm]
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_IRV, value = NOAHMP401_struc(n)%noahmp401(t)%irg, &
                                              vlevel=1, unit="W m-2", direction="UP", surface_type = LIS_rc%lsm_index)

            ![ 80] output variable: irc (unit=W/m2 ). ***  canopy net long wave radiation [+ to atm]
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_IRC, value = NOAHMP401_struc(n)%noahmp401(t)%irc, &
                                              vlevel=1, unit="W m-2", direction="UP", surface_type = LIS_rc%lsm_index)

            ![ 81] output variable: irb (unit=W/m2 ). ***  bare net long wave radiation [+ to atm]
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_IRB, value = NOAHMP401_struc(n)%noahmp401(t)%irb, &
                                              vlevel=1, unit="W m-2", direction="UP", surface_type = LIS_rc%lsm_index)

            ![ 82] output variable: tr (unit=W/m2 ). ***  transpiration heat [to atm]
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_HTR, value = NOAHMP401_struc(n)%noahmp401(t)%tr, &
                                              vlevel=1, unit="W m-2", direction="UP", surface_type = LIS_rc%lsm_index)

            ![ 83] output variable: evc (unit=W/m2 ). ***  canopy evaporation heat [to atm]
            !call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_EVC, value = NOAHMP401_struc(n)%noahmp401(t)%evc, &
            !                                  vlevel=1, unit="W/m2 ", direction="UP", surface_type = LIS_rc%lsm_index)

            ![ 84] output variable: chleaf (unit=m/s). ***  leaf exchange coefficient
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_CHLEAF, value = NOAHMP401_struc(n)%noahmp401(t)%chleaf, &
                                              vlevel=1, unit="m s-1", direction="-", surface_type = LIS_rc%lsm_index)

            ![ 85] output variable: chuc (unit=m/s). ***  under canopy exchange coefficient
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_CHUC, value = NOAHMP401_struc(n)%noahmp401(t)%chuc, &
                                              vlevel=1, unit="m s-1", direction="-", surface_type = LIS_rc%lsm_index)

            ![ 86] output variable: chv2 (unit=m/s). ***  veg 2m exchange coefficient
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_CHV2, value = NOAHMP401_struc(n)%noahmp401(t)%chv2, &
                                              vlevel=1, unit="m s-1", direction="-", surface_type = LIS_rc%lsm_index)

            ![ 87] output variable: chb2 (unit=m/s). ***  bare 2m exchange coefficient
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_CHB2, value = NOAHMP401_struc(n)%noahmp401(t)%chb2, &
                                              vlevel=1, unit="m s-1", direction="-", surface_type = LIS_rc%lsm_index)

            ![ 88] output variable: evap (unit=kg/m2/s). ***  total evapotranspiration
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_EVAP, value = NOAHMP401_struc(n)%noahmp401(t)%qfx, &
                                              vlevel=1, unit="kg m-2 s-1", direction="UP", surface_type = LIS_rc%lsm_index)
            !PET
            !EMK...Calculate Potential Evapotranspiration, accounting for
            !missing data
            if (tmp_fgev_pet_array(t) == -9999 .or. &
                tmp_fcev_pet_array(t) == -9999 .or. &
                tmp_fctr_pet_array(t) == -9999) then
               tmp_potevap = -9999
            else
               tmp_potevap = tmp_fgev_pet_array(t) + &
                             tmp_fcev_pet_array(t) + &
                             tmp_fctr_pet_array(t)
            end if
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_POTEVAP, &
                 value=(tmp_potevap), vlevel=1,unit="W m-2",&
                 direction="UP",surface_type=LIS_rc%lsm_index)
            if (tmp_potevap .ne. -9999) then
               tmp_potevap = tmp_potevap / LVH2O
            end if
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_POTEVAP, &
                 value=(tmp_potevap), vlevel=1,unit="kg m-2 s-1",&
                  direction="UP",surface_type=LIS_rc%lsm_index)

            ![ 89] output variable: rainf (unit=kg/m2). ***  precipitation rate
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_RAINF, value = NOAHMP401_struc(n)%noahmp401(t)%rainf, &
                                              vlevel=1, unit="kg m-2 s-1", direction="DN", surface_type = LIS_rc%lsm_index)

            ![ 90] output variable: snowf (unit=kg/m2). ***  snowfall rate
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_SNOWF, value = NOAHMP401_struc(n)%noahmp401(t)%snowf, &
                                              vlevel=1, unit="kg m-2 s-1", direction="DN", surface_type = LIS_rc%lsm_index)

            ![ 91] LWnet
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_LWNET,vlevel=1,  &
                  value=(-1.0 * NOAHMP401_struc(n)%noahmp401(t)%fira), &
                  unit="W m-2", direction="DN", surface_type=LIS_rc%lsm_index)

            ! Code added by Zhuo Wang on 02/28/2019
            ![ 92] output variable: qsnbot (unit=kg m-2 s-1). ***  melting water out of snow bottom 
            !call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_QSM, value = tmp_qsnbot, &
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_QSM, value = NOAHMP401_struc(n)%noahmp401(t)%qsnbot, &
                  vlevel=1, unit="kg m-2 s-1", direction="S2L", surface_type = LIS_rc%lsm_index)

            ![ 93] output variable: subsnow (unit=kg m-2 s-1). ***  snow sublimation 
            !call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_SUBSNOW, value = tmp_subsnow, &
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_SUBSNOW, value = NOAHMP401_struc(n)%noahmp401(t)%subsnow, &
                  vlevel=1, unit="kg m-2 s-1", direction="-", surface_type = LIS_rc%lsm_index)

            ![ 94] output variable: AvgSurfT (unit=K). *** average surface temperature 
            AvgSurfT_out = NOAHMP401_struc(n)%noahmp401(t)%fveg * NOAHMP401_struc(n)%noahmp401(t)%tv + &
                  (1.0-NOAHMP401_struc(n)%noahmp401(t)%fveg) * NOAHMP401_struc(n)%noahmp401(t)%tgb
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_AVGSURFT, value = AvgSurfT_out, &
                  vlevel=1, unit="K", direction="-",surface_type = LIS_rc%lsm_index)

            ![ 95] TWS should be SWE + CanopInt + Soil moisture + WA - David Mocko
            TWS_out = NOAHMP401_struc(n)%noahmp401(t)%sneqv
            if ((NOAHMP401_struc(n)%noahmp401(t)%canliq.ge.0.0).and.   &
                (NOAHMP401_struc(n)%noahmp401(t)%canice.ge.0.0)) then
               TWS_out = TWS_out +                                     &
                            (NOAHMP401_struc(n)%noahmp401(t)%canliq  + &
                             NOAHMP401_struc(n)%noahmp401(t)%canice)
            endif
            
            do i = 1,NOAHMP401_struc(n)%nsoil
               TWS_out = TWS_out +                                     &
                      (NOAHMP401_struc(n)%noahmp401(t)%smc(i)  *       &
                      !tmp_sldpth(i)*lis_const_rhofw)
                      NOAHMP401_struc(n)%sldpth(i)*lis_const_rhofw)
            enddo
            if (NOAHMP401_struc(n)%noahmp401(t)%wa.ge.0.0) then
               TWS_out = TWS_out + NOAHMP401_struc(n)%noahmp401(t)%wa
            endif
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_TWS, value = TWS_out, &
                   vlevel=1, unit="mm", direction="-", surface_type = LIS_rc%lsm_index)

            ![ 96] Qa - Advective energy - Heat transferred to a snow cover by rain
            !         - (unit=W m-2) - added by David Mocko
            !call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_QA, value = tmp_pah, &
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_QA, value = NOAHMP401_struc(n)%noahmp401(t)%pah, &
                  vlevel=1, unit="W m-2",direction="DN",surface_type=LIS_rc%lsm_index)

            ![ 97] Qslat - Accumulated Lateral Flow (for MMF Groundwater) - (unit=mm) 
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_QSLAT, value = NOAHMP401_struc(n)%noahmp401(t)%qslat, &
                  vlevel=1, unit="mm", direction="-", surface_type = LIS_rc%lsm_index)

            ![ 98] Qsprings - Accumulated Seeping Water (for MMF Groundwater) - (unit=mm) 
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_QSPRINGS, value = NOAHMP401_struc(n)%noahmp401(t)%qsprings, &
                  vlevel=1, unit="mm", direction="-", surface_type = LIS_rc%lsm_index)

            ![ 99] Qrfs - Accumulated Flux From Groundwater to Rivers (for MMF Groundwater) - (unit=mm) 
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_QRFS, value = NOAHMP401_struc(n)%noahmp401(t)%qrfs, &
                  vlevel=1, unit="mm", direction="-", surface_type = LIS_rc%lsm_index)

            ![ 100] Wtd - Water Table Depth (for MMF Groundwater) - (unit=m) 
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_WTD, value = NOAHMP401_struc(n)%noahmp401(t)%wtd, &
                  vlevel=1, unit="m", direction="-", surface_type = LIS_rc%lsm_index)

            ![ 101] Rech - Accumulated Recharge (for MMF Groundwater) - (unit=mm) 
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_RECH, value = NOAHMP401_struc(n)%noahmp401(t)%rech, &
                  vlevel=1, unit="mm", direction="-", surface_type = LIS_rc%lsm_index)

! Added water balance change terms - David Mocko
            endsm = 0.0
            do i = 1,tmp_nsoil
               endsm = endsm +                                         &
                          (tmp_smc(i) * tmp_sldpth(i) * LIS_CONST_RHOFW)
            enddo
            call LIS_diagnoseSurfaceOutputVar(n,t,LIS_MOC_DELSOILMOIST,&
                     value=(endsm - startsm),vlevel=1,unit="kg m-2",   &
                     direction="INC",surface_type=LIS_rc%lsm_index)
            call LIS_diagnoseSurfaceOutputVar(n,t,LIS_MOC_DELSWE,      &
                     value=(NOAHMP401_struc(n)%noahmp401(t)%sneqv -    &
                            startswe),                                 &
                     vlevel=1,unit="kg m-2",direction="INC",           &
                     surface_type=LIS_rc%lsm_index)
            call LIS_diagnoseSurfaceOutputVar(n,t,LIS_MOC_DELINTERCEPT,&
                     value=((NOAHMP401_struc(n)%noahmp401(t)%canliq +  &
                             NOAHMP401_struc(n)%noahmp401(t)%canice) - &
                            startint),                                 &
                     vlevel=1,unit="kg m-2",direction="INC",           &
                     surface_type=LIS_rc%lsm_index)
! For now, the ALMA standard does not provide a variable for the
! change in groundwater storage.  Instead, temporarily writing it
! to the DELSURFSTOR (which is the change in surface water storage).
! This is only a temporary fix, until LIS_MOC_DELGROUNDWATER or
! a similarly-named variable is added into LIS_histDataMod.F90.
            call LIS_diagnoseSurfaceOutputVar(n,t,LIS_MOC_DELSURFSTOR, &
                     value=(NOAHMP401_struc(n)%noahmp401(t)%wa -       &
                            startgw),                                  &
                     vlevel=1,unit="kg m-2",direction="INC",           &
                     surface_type=LIS_rc%lsm_index)

           tmp_relsmc(:) = noahmp401_struc(n)%noahmp401(t)%relsmc(:)
! David Mocko (10/29/2019) - Copy RELSMC calculation from Noah-3.X
           do i = 1, NOAHMP401_struc(n)%nsoil
              if (tmp_relsmc(i).gt.1.0) then
                 tmp_relsmc(i) = 1.0
              endif
              if (tmp_relsmc(i).lt.0.01) then
                 tmp_relsmc(i) = 0.01
              endif

! J.Case (9/11/2014) -- Set relative soil moisture to missing (LIS_rc%udef)
! if the vegetation type is urban class.
              if (NOAHMP401_struc(n)%noahmp401(t)%vegetype.eq.tmp_urban_vegetype) then
                 tmp_relsmc(i) = LIS_rc%udef
              endif
              call LIS_diagnoseSurfaceOutputVar(n,t,LIS_MOC_RELSMC,vlevel=i, &
                       value=tmp_relsmc(i),unit='-',direction="-",surface_type=LIS_rc%lsm_index)
              if (tmp_relsmc(i).eq.LIS_rc%udef) then
                 tempval = tmp_relsmc(i)
              else
                 tempval = tmp_relsmc(i)*100.0
              endif
              call LIS_diagnoseSurfaceOutputVar(n,t,LIS_MOC_RELSMC,vlevel=i, &
                       value=tempval,unit='%',direction="-",surface_type=LIS_rc%lsm_index)
            enddo

#ifdef PARFLOW
            ! output variable: qinsur (unit=kg/m2). ***  water input on soil surface
            call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_QINSUR, value = (tmp_qinsur_array(t)*1000.0), &
                                              vlevel=1, unit="kg m-2 s-1", direction="DN", surface_type = LIS_rc%lsm_index)

            ! output variable: etrani (unit=kg/m2). ***  evapotranspiration from soil layers
            ! output variable: wtrflx (unit=kg/m2). ***  total water flux
            do i=1, NOAHMP401_struc(n)%nsoil
                call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_ETRANI, value = tmp_etrani_array(t,i), &
                                              vlevel=i, unit="kg m-2 s-1", direction="UP", surface_type = LIS_rc%lsm_index)
                call LIS_diagnoseSurfaceOutputVar(n, t, LIS_MOC_WTRFLX, value = NOAHMP401_struc(n)%noahmp401(t)%wtrflx(i), &
                                              vlevel=i, unit="kg m-2 s-1", direction="DN", surface_type = LIS_rc%lsm_index)
            end do

#endif
            ! reset forcing variables to zeros
            NOAHMP401_struc(n)%noahmp401(t)%tair = 0.0
            NOAHMP401_struc(n)%noahmp401(t)%psurf = 0.0
            NOAHMP401_struc(n)%noahmp401(t)%wind_e = 0.0
            NOAHMP401_struc(n)%noahmp401(t)%wind_n = 0.0
            NOAHMP401_struc(n)%noahmp401(t)%qair = 0.0
            NOAHMP401_struc(n)%noahmp401(t)%swdown = 0.0
            NOAHMP401_struc(n)%noahmp401(t)%lwdown = 0.0
            NOAHMP401_struc(n)%noahmp401(t)%prcp = 0.0

        enddo ! end of tile (t) loop
        ! reset forcing counter to be zero
        NOAHMP401_struc(n)%forc_count = 0

    endif ! end of alarmCheck loop

    deallocate( tmp_sldpth )
    deallocate( tmp_shdfac_monthly )
    deallocate( tmp_soilcomp )
    deallocate( tmp_smc )
    deallocate( tmp_sh2o )
    deallocate( tmp_tslb )
    deallocate( tmp_tsno )
    deallocate( tmp_zss )
    deallocate( tmp_snowice )
    deallocate( tmp_snowliq )
    deallocate( tmp_smoiseq )
    deallocate( tmp_gecros_state )
    deallocate( tmp_fgev_pet_array )
    deallocate( tmp_fcev_pet_array )
    deallocate( tmp_fctr_pet_array )
#ifdef PARFLOW
    deallocate( tmp_etrani )
    deallocate( tmp_qinsur_array )
    deallocate( tmp_etrani_array )
#endif

    ! EMK...See if noahmp401_struc(n)%noahmp401(t)%tair_agl_min needs to be 
    ! reset for calculating RHMin.  
    alarmCheck = LIS_isAlarmRinging(LIS_rc, &
         "NoahMP401 RHMin alarm "//trim(fnest))
    if (alarmCheck) then
       write(LIS_logunit,*) &
            '[INFO] Resetting tair_agl_min for RHMin calculation'
       do t = 1,LIS_rc%npatch(n,LIS_rc%lsm_index)
          noahmp401_struc(n)%noahmp401(t)%tair_agl_min = 999.
       end do
    end if

end subroutine NoahMP401_main
