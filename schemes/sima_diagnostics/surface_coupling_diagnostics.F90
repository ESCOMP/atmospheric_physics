! Surface coupling diagnostics:
! - surface_coupling_precip_diagnostics: surface precipitation rates exported to the coupler.
! - surface_coupling_import_diagnostics: surface fluxes, near-surface state, and area fractions
!   received from the coupler (place at the start of physics_after_coupler, as in CAM diag_surf).
module surface_coupling_diagnostics
  implicit none
  private

  public :: surface_coupling_precip_diagnostics_init
  public :: surface_coupling_precip_diagnostics_run
  public :: surface_coupling_import_diagnostics_init
  public :: surface_coupling_import_diagnostics_run

  ! Index of water vapor in the constituent array (QFLX is written only when present).
  integer :: wv_idx

contains

!> \section arg_table_surface_coupling_precip_diagnostics_init  Argument Table
!! \htmlinclude arg_table_surface_coupling_precip_diagnostics_init.html
  subroutine surface_coupling_precip_diagnostics_init(errmsg, errflg)
    use cam_history,         only: history_add_field
    use cam_history_support, only: horiz_only

    character(len=*), intent(out) :: errmsg
    integer,          intent(out) :: errflg

    errmsg = ''
    errflg = 0

    call history_add_field('PRECC',  'lwe_convective_precipitation_rate_at_surface', horiz_only, 'avg', 'm s-1')
    call history_add_field('PRECL',  'lwe_large_scale_precipitation_rate_at_surface', horiz_only, 'avg', 'm s-1')
    call history_add_field('PRECT',  'total_precipitation_rate_at_surface', horiz_only, 'avg', 'm s-1')
    call history_add_field('PRECSC', 'lwe_convective_snowfall_rate_at_surface', horiz_only, 'avg', 'm s-1')
    call history_add_field('PRECSL', 'lwe_snow_and_cloud_ice_precipitation_rate_at_surface_due_to_microphysics', &
                           horiz_only, 'avg', 'm s-1')

  end subroutine surface_coupling_precip_diagnostics_init

!> \section arg_table_surface_coupling_precip_diagnostics_run  Argument Table
!! \htmlinclude arg_table_surface_coupling_precip_diagnostics_run.html
  subroutine surface_coupling_precip_diagnostics_run(ncol, prec_dp, snow_dp, prec_sh, snow_sh, &
      prec_str, snow_str, errmsg, errflg)
    use ccpp_kinds,  only: kind_phys
    use cam_history, only: history_out_field

    integer,          intent(in)  :: ncol
    real(kind_phys),  intent(in)  :: prec_dp(:)   ! Deep convective precipitation rate at surface [m s-1]
    real(kind_phys),  intent(in)  :: snow_dp(:)   ! Deep convective snow rate at surface [m s-1]
    real(kind_phys),  intent(in)  :: prec_sh(:)   ! Shallow convective precipitation rate at surface [m s-1]
    real(kind_phys),  intent(in)  :: snow_sh(:)   ! Shallow convective snow rate at surface [m s-1]
    real(kind_phys),  intent(in)  :: prec_str(:)  ! Stratiform precipitation rate at surface [m s-1]
    real(kind_phys),  intent(in)  :: snow_str(:)  ! Stratiform snow rate at surface [m s-1]
    character(len=*), intent(out) :: errmsg
    integer,          intent(out) :: errflg

    real(kind_phys) :: precc(ncol)   ! Total convective precipitation rate [m s-1]
    real(kind_phys) :: precsc(ncol)  ! Total convective snow rate [m s-1]

    errmsg = ''
    errflg = 0

    precc(:)  = prec_dp(:) + prec_sh(:)
    precsc(:) = snow_dp(:) + snow_sh(:)

    call history_out_field('PRECC',  precc)
    call history_out_field('PRECL',  prec_str)
    call history_out_field('PRECT',  precc(:) + prec_str(:))
    call history_out_field('PRECSC', precsc)
    call history_out_field('PRECSL', snow_str)

  end subroutine surface_coupling_precip_diagnostics_run

!> \section arg_table_surface_coupling_import_diagnostics_init  Argument Table
!! \htmlinclude arg_table_surface_coupling_import_diagnostics_init.html
  subroutine surface_coupling_import_diagnostics_init(errmsg, errflg)
    use cam_history,               only: history_add_field
    use cam_history_support,       only: horiz_only
    use ccpp_scheme_utils,         only: ccpp_constituent_index
    use ccpp_constituent_prop_mod, only: int_unassigned

    character(len=*), intent(out) :: errmsg
    integer,          intent(out) :: errflg

    errmsg = ''
    errflg = 0

    ! Surface fluxes
    call history_add_field('SHFLX', 'surface_upward_sensible_heat_flux_from_coupler', horiz_only, 'avg', 'W m-2')
    call history_add_field('LHFLX', 'surface_upward_latent_heat_flux_from_coupler', horiz_only, 'avg', 'W m-2')
    call history_add_field('TAUX',  'surface_eastward_wind_stress_from_coupler', horiz_only, 'avg', 'N m-2')
    call history_add_field('TAUY',  'surface_northward_wind_stress_from_coupler', horiz_only, 'avg', 'N m-2')

    ! Surface and reference-height quantities
    call history_add_field('TS',       'blackbody_temperature_at_surface_from_coupler', horiz_only, 'avg', 'K')
    call history_add_field('TREFHT',   'air_temperature_at_2m_from_coupler', horiz_only, 'avg', 'K')
    call history_add_field('QREFHT',   'water_vapor_mixing_ratio_wrt_moist_air_and_condensed_water_at_2m_from_coupler', &
                           horiz_only, 'avg', 'kg kg-1')
    call history_add_field('TREFHTMN', 'air_temperature_at_2m_from_coupler', horiz_only, 'min', 'K')
    call history_add_field('TREFHTMX', 'air_temperature_at_2m_from_coupler', horiz_only, 'max', 'K')
    call history_add_field('U10',      'wind_speed_at_10m_from_coupler', horiz_only, 'avg', 'm s-1')
    call history_add_field('RHREFHT',  'relative_humidity_at_2m', horiz_only, 'avg', 'percent')

    ! Surface area fractions
    call history_add_field('LANDFRAC', 'land_area_fraction_from_coupler', horiz_only, 'avg', 'fraction')
    call history_add_field('ICEFRAC',  'sea_ice_area_fraction_from_coupler', horiz_only, 'avg', 'fraction')
    call history_add_field('OCNFRAC',  'ocean_area_fraction_from_coupler', horiz_only, 'avg', 'fraction')

    call ccpp_constituent_index('water_vapor_mixing_ratio_wrt_moist_air_and_condensed_water', wv_idx, errflg, errmsg)
    if (errflg /= 0) then
      return
    end if
    if (wv_idx /= int_unassigned) then
      call history_add_field('QFLX', 'surface_upward_water_vapor_flux_from_coupler', horiz_only, 'avg', 'kg m-2 s-1')
    end if

  end subroutine surface_coupling_import_diagnostics_init

!> \section arg_table_surface_coupling_import_diagnostics_run  Argument Table
!! \htmlinclude arg_table_surface_coupling_import_diagnostics_run.html
  subroutine surface_coupling_import_diagnostics_run(ncol, shf, lhf, cflx, wsx, wsy, &
      ts, tref, qref, ps, u10, landfrac, ocnfrac, icefrac, errmsg, errflg)
    use ccpp_kinds,                only: kind_phys
    use cam_history,               only: history_out_field, is_history_field_active
    use ccpp_constituent_prop_mod, only: int_unassigned
    use wv_saturation,             only: qsat

    integer,          intent(in)  :: ncol
    real(kind_phys),  intent(in)  :: shf(:)       ! Surface upward sensible heat flux [W m-2]
    real(kind_phys),  intent(in)  :: lhf(:)       ! Surface upward latent heat flux [W m-2]
    real(kind_phys),  intent(in)  :: cflx(:,:)    ! Surface upward constituent fluxes [kg m-2 s-1]
    real(kind_phys),  intent(in)  :: wsx(:)       ! Surface eastward wind stress [N m-2]
    real(kind_phys),  intent(in)  :: wsy(:)       ! Surface northward wind stress [N m-2]
    real(kind_phys),  intent(in)  :: ts(:)        ! Surface temperature (radiative) [K]
    real(kind_phys),  intent(in)  :: tref(:)      ! Reference height (2 m) temperature [K]
    real(kind_phys),  intent(in)  :: qref(:)      ! Reference height (2 m) water vapor mixing ratio [kg kg-1]
    real(kind_phys),  intent(in)  :: ps(:)        ! Surface pressure [Pa]
    real(kind_phys),  intent(in)  :: u10(:)       ! 10 m wind speed [m s-1]
    real(kind_phys),  intent(in)  :: landfrac(:)  ! Land area fraction [fraction]
    real(kind_phys),  intent(in)  :: ocnfrac(:)   ! Ocean area fraction [fraction]
    real(kind_phys),  intent(in)  :: icefrac(:)   ! Sea ice area fraction [fraction]
    character(len=*), intent(out) :: errmsg
    integer,          intent(out) :: errflg

    real(kind_phys) :: sate(ncol)    ! Saturation vapor pressure at 2 m [Pa]
    real(kind_phys) :: satq(ncol)    ! Saturation specific humidity at 2 m [kg kg-1]

    errmsg = ''
    errflg = 0

    call history_out_field('SHFLX',    shf)
    call history_out_field('LHFLX',    lhf)
    call history_out_field('TAUX',     wsx)
    call history_out_field('TAUY',     wsy)
    call history_out_field('TS',       ts)
    call history_out_field('TREFHT',   tref)
    call history_out_field('QREFHT',   qref)
    call history_out_field('TREFHTMN', tref)
    call history_out_field('TREFHTMX', tref)
    call history_out_field('U10',      u10)

    if (is_history_field_active('RHREFHT')) then
      ! 2 m RH using surface pressure (as in CAM diag_surf)
      call qsat(tref, ps, sate, satq, ncol)
      call history_out_field('RHREFHT', qref(:)/satq(:)*100._kind_phys)
    end if

    call history_out_field('LANDFRAC', landfrac)
    call history_out_field('ICEFRAC',  icefrac)
    call history_out_field('OCNFRAC',  ocnfrac)
    if (wv_idx /= int_unassigned) then
      call history_out_field('QFLX', cflx(:, wv_idx))
    end if

  end subroutine surface_coupling_import_diagnostics_run

end module surface_coupling_diagnostics
