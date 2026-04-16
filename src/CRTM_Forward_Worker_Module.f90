!
! CRTM_Forward_Worker_Module
!
! Helper module to execute batches of per-channel forward-model work.
!

MODULE CRTM_Forward_Worker_Module

  USE Type_Kinds,                 ONLY: fp
  USE Message_Handler,            ONLY: SUCCESS, FAILURE, Display_Message
  USE CRTM_Parameters,            ONLY: ZERO, ONE, MIN_COVERAGE_THRESHOLD, &
                                        MAX_N_AZIMUTH_FOURIER,             &
                                        MAX_SOURCE_ZENITH_ANGLE
  USE CRTM_SpcCoeff,              ONLY: SC,                                &
                                        SpcCoeff_IsVisibleSensor,          &
                                        SpcCoeff_IsUltravioletSensor
  USE CRTM_Atmosphere_Define,     ONLY: CRTM_Atmosphere_type
  USE CRTM_Surface_Define,        ONLY: CRTM_Surface_type
  USE CRTM_GeometryInfo_Define,   ONLY: CRTM_GeometryInfo_type
  USE CRTM_ChannelInfo_Define,    ONLY: CRTM_ChannelInfo_type
  USE CRTM_RTSolution_Define,     ONLY: CRTM_RTSolution_type,              &
                                        CRTM_RTSolution_Zero
  USE CRTM_Options_Define,        ONLY: CRTM_Options_type
  USE CRTM_Atmosphere,            ONLY: CRTM_Atmosphere_IsFractional
  USE CRTM_Predictor_Define,      ONLY: CRTM_Predictor_type
  USE CRTM_AtmAbsorption,         ONLY: CRTM_AAvar_type => iVar_type,      &
                                        CRTM_Compute_AtmAbsorption
  USE CRTM_AtmOptics_Define,      ONLY: CRTM_AtmOptics_type,               &
                                        CRTM_AtmOptics_Zero,               &
                                        CRTM_AtmOptics_Destroy
  USE CRTM_CloudScatter,          ONLY: CRTM_Compute_CloudScatter
  USE CRTM_AerosolScatter,        ONLY: CRTM_Compute_AerosolScatter
  USE CRTM_AtmOptics,             ONLY: CRTM_Compute_Transmittance,        &
                                        CRTM_AtmOptics_Combine,            &
                                        CRTM_AtmOptics_NoScatterCopy
  USE CRTM_SfcOptics_Define,      ONLY: CRTM_SfcOptics_type,               &
                                        CRTM_SfcOptics_Destroy
  USE CRTM_RTSolution,            ONLY: CRTM_Compute_nStreams,             &
                                        CRTM_Compute_RTSolution
  USE CRTM_AntennaCorrection,     ONLY: CRTM_Compute_AntCorr
  USE CRTM_MoleculeScatter,       ONLY: CRTM_Compute_MoleculeScatter
  USE CRTM_AncillaryInput_Define, ONLY: CRTM_AncillaryInput_type
  USE CRTM_NLTECorrection,        ONLY: NLTE_Predictor_type,               &
                                        NLTE_Predictor_IsActive,           &
                                        Compute_NLTE_Correction
  USE CRTM_Planck_Functions,      ONLY: CRTM_Planck_Temperature
  USE CRTM_CloudCover_Define,     ONLY: CRTM_CloudCover_type
  USE CRTM_Active_Sensor,         ONLY: CRTM_Compute_Reflectivity
  USE AOvar_Define,               ONLY: AOvar_type, AOvar_Destroy
  USE CSvar_Define,               ONLY: CSvar_type, CSvar_Destroy
  USE ASvar_Define,               ONLY: ASvar_type, ASvar_Destroy
  USE RTV_Define,                 ONLY: RTV_type, RTV_Destroy
  USE ADA_Module,                 ONLY: CRTM_SurfRef

  IMPLICIT NONE

  PRIVATE
  PUBLIC :: CRTM_Forward_Workspace_type
  PUBLIC :: CRTM_Forward_Run_Channel_Batch
  PUBLIC :: CRTM_Forward_Workspace_Destroy


  TYPE :: CRTM_Forward_Workspace_type
    TYPE(CRTM_AtmOptics_type)  :: AtmOptics
    TYPE(CRTM_AtmOptics_type)  :: AtmOptics_Clear
    TYPE(CRTM_SfcOptics_type)  :: SfcOptics
    TYPE(CRTM_SfcOptics_type)  :: SfcOptics_Clear
    TYPE(CRTM_RTSolution_type) :: RTSolution_Clear
    TYPE(CRTM_AAvar_type)      :: AAvar
    TYPE(CSvar_type)           :: CSvar
    TYPE(ASvar_type)           :: ASvar
    TYPE(AOvar_type)           :: AOvar
    TYPE(RTV_type)             :: RTV
    TYPE(RTV_type)             :: RTV_Clear
  END TYPE CRTM_Forward_Workspace_type

CONTAINS

  SUBROUTINE CRTM_Forward_Workspace_Destroy( Workspace )
    TYPE(CRTM_Forward_Workspace_type), INTENT(IN OUT) :: Workspace

    CALL CRTM_AtmOptics_Destroy( Workspace%AtmOptics )
    CALL CRTM_AtmOptics_Destroy( Workspace%AtmOptics_Clear )
    CALL CRTM_SfcOptics_Destroy( Workspace%SfcOptics )
    CALL CRTM_SfcOptics_Destroy( Workspace%SfcOptics_Clear )
    CALL AOvar_Destroy( Workspace%AOvar )
    CALL CSvar_Destroy( Workspace%CSvar )
    CALL ASvar_Destroy( Workspace%ASvar )
    CALL RTV_Destroy( Workspace%RTV )
    CALL RTV_Destroy( Workspace%RTV_Clear )
  END SUBROUTINE CRTM_Forward_Workspace_Destroy

  SUBROUTINE CRTM_Forward_Run_Channel_Batch( &
    m                         , &
    start_ch                  , &
    end_ch                    , &
    ln_start                  , &
    SensorIndex               , &
    Source_ZA                 , &
    cloud_coverage_flag       , &
    compute_antenna_correction, &
    Options_Present           , &
    Atm                       , &
    Atm_Clear                 , &
    Surface                   , &
    GeometryInfo              , &
    AncillaryInput            , &
    Predictor                 , &
    Opt                       , &
    NLTE_Predictor            , &
    CloudCover                , &
    SensorChannelInfo         , &
    RTSolution                , &
    Workspace                 , &
    Error_Status              )

    INTEGER,                      INTENT(IN)     :: m
    INTEGER,                      INTENT(IN)     :: start_ch
    INTEGER,                      INTENT(IN)     :: end_ch
    INTEGER,                      INTENT(IN)     :: ln_start
    INTEGER,                      INTENT(IN)     :: SensorIndex
    REAL(fp),                     INTENT(IN)     :: Source_ZA
    INTEGER,                      INTENT(IN)     :: cloud_coverage_flag
    LOGICAL,                      INTENT(IN)     :: compute_antenna_correction
    LOGICAL,                      INTENT(IN)     :: Options_Present
    TYPE(CRTM_Atmosphere_type),   INTENT(IN)     :: Atm
    TYPE(CRTM_Atmosphere_type),   INTENT(IN)     :: Atm_Clear
    TYPE(CRTM_Surface_type),      INTENT(IN)     :: Surface
    TYPE(CRTM_GeometryInfo_type), INTENT(IN OUT) :: GeometryInfo
    TYPE(CRTM_AncillaryInput_type),INTENT(IN)    :: AncillaryInput
    TYPE(CRTM_Predictor_type),    INTENT(IN OUT) :: Predictor
    TYPE(CRTM_Options_type),      INTENT(IN)     :: Opt
    TYPE(NLTE_Predictor_type),    INTENT(IN)     :: NLTE_Predictor
    TYPE(CRTM_CloudCover_type),   INTENT(IN)     :: CloudCover
    TYPE(CRTM_ChannelInfo_type),  INTENT(IN)     :: SensorChannelInfo
    TYPE(CRTM_RTSolution_type),   INTENT(IN OUT) :: RTSolution(:)
    TYPE(CRTM_Forward_Workspace_type), INTENT(IN OUT) :: Workspace
    INTEGER,                      INTENT(IN OUT) :: Error_Status

    CHARACTER(*), PARAMETER :: ROUTINE_NAME = 'CRTM_Forward_Run_Channel_Batch'
    CHARACTER(256) :: Message
    LOGICAL :: fractional_cloud
    INTEGER :: ChannelIndex
    INTEGER :: n_Full_Streams
    INTEGER :: l, ln, mth_Azi, ks
    REAL(fp) :: Wavenumber
    REAL(fp) :: transmittance
    REAL(fp) :: transmittance_clear

    fractional_cloud = CRTM_Atmosphere_IsFractional(cloud_coverage_flag)
    ln = ln_start

    Channel_Loop: DO l = start_ch, end_ch

      IF ( .NOT. SensorChannelInfo%Process_Channel(l) ) CYCLE Channel_Loop

      ChannelIndex = SensorChannelInfo%Channel_Index(l)
      ln = ln + 1

      RTSolution(ln)%Sensor_Id        = SensorChannelInfo%Sensor_Id
      RTSolution(ln)%WMO_Satellite_Id = SensorChannelInfo%WMO_Satellite_Id
      RTSolution(ln)%WMO_Sensor_Id    = SensorChannelInfo%WMO_Sensor_Id
      RTSolution(ln)%Sensor_Channel   = SensorChannelInfo%Sensor_Channel(l)

      CALL CRTM_AtmOptics_Zero( Workspace%AtmOptics )
      IF ( fractional_cloud ) THEN
        CALL CRTM_AtmOptics_Zero( Workspace%AtmOptics_Clear )
        CALL CRTM_RTSolution_Zero( Workspace%RTSolution_Clear )
        Workspace%RTSolution_Clear%Sensor_Id        = SensorChannelInfo%Sensor_Id
        Workspace%RTSolution_Clear%WMO_Satellite_Id = SensorChannelInfo%WMO_Satellite_Id
        Workspace%RTSolution_Clear%WMO_Sensor_Id    = SensorChannelInfo%WMO_Sensor_Id
        Workspace%RTSolution_Clear%Sensor_Channel   = SensorChannelInfo%Sensor_Channel(l)
      END IF

      IF ( Opt%Use_N_Streams ) THEN
        n_Full_Streams = Opt%n_Streams
        RTSolution(ln)%n_Full_Streams = n_Full_Streams + 2
        RTSolution(ln)%Scattering_Flag = .TRUE.
        IF ( fractional_cloud ) THEN
          Workspace%RTSolution_Clear%n_Full_Streams = 0
          Workspace%RTSolution_Clear%Scattering_Flag = .FALSE.
        END IF
      ELSE
        n_Full_Streams = CRTM_Compute_nStreams( Atm            , &
                                                SensorIndex    , &
                                                ChannelIndex   , &
                                                RTSolution(ln) )
      END IF
      Workspace%AtmOptics%n_Legendre_Terms = n_Full_Streams

      CALL CRTM_Compute_AtmAbsorption( SensorIndex   , &
                                       ChannelIndex  , &
                                       AncillaryInput, &
                                       Predictor     , &
                                       Workspace%AtmOptics, &
                                       Workspace%AAvar      )

      IF ( SC(SensorIndex)%Solar_Irradiance(ChannelIndex) > ZERO .AND. &
           Source_ZA < MAX_SOURCE_ZENITH_ANGLE ) THEN
        Workspace%RTV%Solar_Flag_true = .TRUE.
        IF ( fractional_cloud ) Workspace%RTV_Clear%Solar_Flag_true = .TRUE.
      ELSE
        Workspace%RTV%Solar_Flag_true = .FALSE.
        IF ( fractional_cloud ) Workspace%RTV_Clear%Solar_Flag_true = .FALSE.
      END IF

      IF ( (SpcCoeff_IsVisibleSensor(SC(SensorIndex)) .OR. &
            SpcCoeff_IsUltravioletSensor(SC(SensorIndex))) .AND. Workspace%RTV%Solar_Flag_true ) THEN
        Workspace%RTV%Visible_Flag_true = .TRUE.
        IF ( Workspace%AtmOptics%n_Legendre_Terms <= 4 ) THEN
          Workspace%AtmOptics%n_Legendre_Terms = 4
          RTSolution(ln)%Scattering_FLAG = .TRUE.
          RTSolution(ln)%n_Full_Streams = Workspace%AtmOptics%n_Legendre_Terms + 2
        END IF
        Workspace%RTV%n_Azi = MIN( Workspace%AtmOptics%n_Legendre_Terms - 1, MAX_N_AZIMUTH_FOURIER )
        Wavenumber = SC(SensorIndex)%Wavenumber(ChannelIndex)
        Error_Status = CRTM_Compute_MoleculeScatter( Wavenumber, Atm, Workspace%AtmOptics )
        IF ( Error_Status /= SUCCESS ) THEN
          WRITE( Message,'("Error computing MoleculeScatter for ",a,&
               &", channel ",i0,", profile #",i0)') &
               TRIM(SensorChannelInfo%Sensor_ID), SensorChannelInfo%Sensor_Channel(l), m
          CALL Display_Message( ROUTINE_NAME, Message, Error_Status )
        END IF
      ELSE
        Workspace%RTV%Visible_Flag_true = .FALSE.
        Workspace%RTV%n_Azi = 0
        IF ( fractional_cloud ) THEN
          Workspace%RTV_Clear%Visible_Flag_true = .FALSE.
          Workspace%RTV_Clear%n_Azi = 0
        END IF
      END IF

      IF ( fractional_cloud ) THEN
        Error_Status = CRTM_AtmOptics_NoScatterCopy( Workspace%AtmOptics, Workspace%AtmOptics_Clear )
        IF ( Error_Status /= SUCCESS ) THEN
          WRITE( Message,'("Error copying CLEAR SKY AtmOptics for ",a,&
               &", channel ",i0,", profile #",i0)' ) &
               TRIM(SensorChannelInfo%Sensor_ID), SensorChannelInfo%Sensor_Channel(l), m
          CALL Display_Message( ROUTINE_NAME, Message, Error_Status )
        END IF
      END IF

      IF ( Atm%n_Clouds > 0 ) THEN
        Error_Status = CRTM_Compute_CloudScatter( Atm         , &
                                                  GeometryInfo, &
                                                  SensorIndex , &
                                                  ChannelIndex, &
                                                  Workspace%AtmOptics, &
                                                  Workspace%CSvar      )
        IF ( Error_Status /= SUCCESS ) THEN
          WRITE( Message,'("Error computing CloudScatter for ",a,&
               &", channel ",i0,", profile #",i0)' ) &
               TRIM(SensorChannelInfo%Sensor_ID), SensorChannelInfo%Sensor_Channel(l), m
          CALL Display_Message( ROUTINE_NAME, Message, Error_Status )
        END IF
      END IF

      IF ( Atm%n_Aerosols > 0 ) THEN
        Error_Status = CRTM_Compute_AerosolScatter( Atm         , &
                                                    SensorIndex , &
                                                    ChannelIndex, &
                                                    Workspace%AtmOptics, &
                                                    Workspace%ASvar      )
        IF ( Error_Status /= SUCCESS ) THEN
          WRITE( Message,'("Error computing AerosolScatter for ",a,&
               &", channel ",i0,", profile #",i0)' ) &
               TRIM(SensorChannelInfo%Sensor_ID), SensorChannelInfo%Sensor_Channel(l), m
          CALL Display_Message( ROUTINE_NAME, Message, Error_Status )
        END IF
      END IF

      IF ( Workspace%AtmOptics%Include_Scattering ) THEN
        CALL CRTM_AtmOptics_Combine( Workspace%AtmOptics, Workspace%AOvar )
      END IF

      RTSolution(ln)%SOD = Workspace%AtmOptics%Scattering_Optical_Depth

      CALL CRTM_Compute_Transmittance( Workspace%AtmOptics, transmittance )
      Workspace%SfcOptics%Transmittance = transmittance
      IF ( fractional_cloud ) THEN
        CALL CRTM_Compute_Transmittance( Workspace%AtmOptics_Clear, transmittance_clear )
        Workspace%SfcOptics_Clear%Transmittance = transmittance_clear
        Workspace%SfcOptics_Clear%Compute = .TRUE.
      END IF

      Workspace%SfcOptics%Compute = .TRUE.
      IF ( Opt%Use_Emissivity ) THEN
        Workspace%SfcOptics%Compute = .FALSE.
        Workspace%SfcOptics%Emissivity(1,1)       = Opt%Emissivity(ln)
        Workspace%SfcOptics%Reflectivity(1,1,1,1) = ONE - Opt%Emissivity(ln)
        IF ( Opt%Use_Direct_Reflectivity ) THEN
          Workspace%SfcOptics%Direct_Reflectivity(1,1) = Opt%Direct_Reflectivity(ln)
        ELSE
          Workspace%SfcOptics%Direct_Reflectivity(1,1) = Workspace%SfcOptics%Reflectivity(1,1,1,1)
        END IF
        IF ( fractional_cloud ) THEN
          Workspace%SfcOptics_Clear%Compute = .FALSE.
          Workspace%SfcOptics_Clear%Emissivity(1,1)       = Opt%Emissivity(ln)
          Workspace%SfcOptics_Clear%Reflectivity(1,1,1,1) = ONE - Opt%Emissivity(ln)
          IF ( Opt%Use_Direct_Reflectivity ) THEN
            Workspace%SfcOptics_Clear%Direct_Reflectivity(1,1) = Opt%Direct_Reflectivity(ln)
          ELSE
            Workspace%SfcOptics_Clear%Direct_Reflectivity(1,1) = Workspace%SfcOptics%Reflectivity(1,1,1,1)
          END IF
        END IF
      END IF

      IF ( .NOT. RTSolution(ln)%Scattering_FLAG .OR. .NOT. Workspace%AtmOptics%Include_Scattering ) THEN
        Workspace%RTV%n_Azi = 0
      END IF

      RTSolution(ln)%Radiance = ZERO
      Azimuth_Fourier_Loop: DO mth_Azi = 0, Workspace%RTV%n_Azi
        Workspace%RTV%mth_Azi = mth_Azi
        Workspace%SfcOptics%mth_Azi = mth_Azi

        Error_Status = CRTM_Compute_RTSolution( Atm           , &
                                                Surface       , &
                                                Workspace%AtmOptics , &
                                                Workspace%SfcOptics , &
                                                GeometryInfo  , &
                                                SensorIndex   , &
                                                ChannelIndex  , &
                                                RTSolution(ln), &
                                                Workspace%RTV   )
        IF ( Error_Status /= SUCCESS ) THEN
          WRITE( Message,'( "Error computing RTSolution for ", a, &
               &", channel ", i0,", profile #",i0)' ) &
               TRIM(SensorChannelInfo%Sensor_ID), SensorChannelInfo%Sensor_Channel(l), m
          CALL Display_Message( ROUTINE_NAME, Message, Error_Status )
        END IF

        IF ( Options_Present ) THEN
          IF ( Opt%Derive_Surface_Refl .AND. Workspace%RTV%mth_Azi == 0 .AND. Workspace%RTV%COS_SUN > ZERO ) THEN
            CALL CRTM_SurfRef( Atm%n_Layers, SUM(Workspace%AtmOptics%Optical_Depth(:)), &
                               Workspace%SfcOptics%Direct_Reflectivity(Workspace%SfcOptics%Index_Sat_Ang,1), &
                               Workspace%SfcOptics%Index_Sat_Ang, RTSolution(ln)%Surface_Planck_Radiance, &
                               RTSolution(ln)%Up_Radiance, RTSolution(ln)%Down_Radiance, &
                               Workspace%RTV, Error_Status )
          END IF
        END IF

        IF ( fractional_cloud .AND. Workspace%RTV%mth_Azi == 0 ) THEN
          Workspace%RTV_Clear%mth_Azi = mth_Azi
          Workspace%SfcOptics_Clear%mth_Azi = mth_Azi
          Error_Status = CRTM_Compute_RTSolution( Atm_Clear       , &
                                                  Surface         , &
                                                  Workspace%AtmOptics_Clear , &
                                                  Workspace%SfcOptics_Clear , &
                                                  GeometryInfo    , &
                                                  SensorIndex     , &
                                                  ChannelIndex    , &
                                                  Workspace%RTSolution_Clear, &
                                                  Workspace%RTV_Clear         )
          IF ( Error_Status /= SUCCESS ) THEN
            WRITE( Message,'( "Error computing CLEAR SKY RTSolution for ", a, &
                 &", channel ", i0,", profile #",i0)' ) &
                 TRIM(SensorChannelInfo%Sensor_ID), SensorChannelInfo%Sensor_Channel(l), m
            CALL Display_Message( ROUTINE_NAME, Message, Error_Status )
          END IF
        END IF
      END DO Azimuth_Fourier_Loop

      IF ( fractional_cloud ) THEN
        DO ks = 1, Workspace%RTV%n_Stokes
          RTSolution(ln)%Stokes(ks) = &
            ((ONE - CloudCover%Total_Cloud_Cover) * Workspace%RTSolution_Clear%Stokes(ks)) + &
            (CloudCover%Total_Cloud_Cover * RTSolution(ln)%Stokes(ks))
          RTSolution(ln)%Total_Cloud_Cover = CloudCover%Total_Cloud_Cover
        END DO
        RTSolution(ln)%Radiance = RTSolution(ln)%Stokes(1)
        RTSolution(ln)%Reflectance = &
          ((ONE - CloudCover%Total_Cloud_Cover) * Workspace%RTSolution_Clear%Reflectance) + &
          (CloudCover%Total_Cloud_Cover * RTSolution(ln)%Reflectance)
      END IF

      CALL Post_Process_RTSolution( Opt                       , &
                                    RTSolution(ln)            , &
                                    NLTE_Predictor            , &
                                    ChannelIndex              , &
                                    SensorIndex               , &
                                    compute_antenna_correction, &
                                    GeometryInfo                )

      IF ( fractional_cloud ) THEN
        CALL Post_Process_RTSolution( Opt                       , &
                                      Workspace%RTSolution_Clear, &
                                      NLTE_Predictor            , &
                                      ChannelIndex              , &
                                      SensorIndex               , &
                                      compute_antenna_correction, &
                                      GeometryInfo                )
        RTSolution(ln)%R_Clear  = Workspace%RTSolution_Clear%Radiance
        RTSolution(ln)%Tb_Clear = Workspace%RTSolution_Clear%Brightness_Temperature
      END IF

      IF ( Atm%n_Clouds == 0 .OR. CloudCover%Total_Cloud_Cover < MIN_COVERAGE_THRESHOLD ) THEN
        RTSolution(ln)%Tb_Clear = RTSolution(ln)%Brightness_Temperature
        RTSolution(ln)%R_Clear  = RTSolution(ln)%Radiance
      END IF

      IF ( SC(SensorIndex)%Is_Active_Sensor .AND. Workspace%AtmOptics%Include_Scattering ) THEN
        CALL CRTM_Compute_Reflectivity( Atm         , &
                                        Workspace%AtmOptics, &
                                        GeometryInfo, &
                                        SensorIndex , &
                                        ChannelIndex, &
                                        RTSolution(ln) )
      END IF

    END DO Channel_Loop

  END SUBROUTINE CRTM_Forward_Run_Channel_Batch


  SUBROUTINE Post_Process_RTSolution( Opt                       , &
                                      rts                       , &
                                      NLTE_Predictor            , &
                                      ChannelIndex              , &
                                      SensorIndex               , &
                                      compute_antenna_correction, &
                                      GeometryInfo                )
    TYPE(CRTM_Options_type),      INTENT(IN)     :: Opt
    TYPE(CRTM_RTSolution_type),   INTENT(IN OUT) :: rts
    TYPE(NLTE_Predictor_type),    INTENT(IN)     :: NLTE_Predictor
    INTEGER,                      INTENT(IN)     :: ChannelIndex
    INTEGER,                      INTENT(IN)     :: SensorIndex
    LOGICAL,                      INTENT(IN)     :: compute_antenna_correction
    TYPE(CRTM_GeometryInfo_type), INTENT(IN)     :: GeometryInfo

    IF ( Opt%Apply_NLTE_Correction .AND. NLTE_Predictor_IsActive(NLTE_Predictor) ) THEN
      CALL Compute_NLTE_Correction( SC(SensorIndex)%NC, &
                                    ChannelIndex      , &
                                    NLTE_Predictor    , &
                                    rts%Radiance        )
    END IF

    CALL CRTM_Planck_Temperature( SensorIndex                  , &
                                  ChannelIndex                 , &
                                  rts%Radiance                 , &
                                  rts%Brightness_Temperature     )

    IF ( compute_antenna_correction ) THEN
      CALL CRTM_Compute_AntCorr( GeometryInfo, SensorIndex, ChannelIndex, rts )
    END IF
  END SUBROUTINE Post_Process_RTSolution

END MODULE CRTM_Forward_Worker_Module



