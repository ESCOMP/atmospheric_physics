!-----------------------------------------------------------------------
! Module to handle data that is exchanged between the atmosphere
! model and the surface models (land, sea-ice, ocean, etc.).
!
! Please note that currently this is a SIMA-specific module,
! but could be made more host model-independent in the future.
!-----------------------------------------------------------------------
module set_surface_coupling_vars

  implicit none
  private

  ! Public interfaces
  public :: set_surface_coupling_vars_run

!===============================================================================
CONTAINS
!===============================================================================

!> \section arg_table_set_surface_coupling_vars_run Argument Table
!! \htmlinclude set_surface_coupling_vars_run.html
!!
subroutine set_surface_coupling_vars_run(ncol, pver, ncnst, gravit, rair, phis,     &
                                         surf_pres, air_temp, inv_ps_exner, zm,     &
                                         rho, uwnd, vwnd, air_pres, cnst_array,     &
                                         prec_dp, snow_dp, prec_sh, snow_sh,        &
                                         prec_str, snow_str, do_diagnostic_co2,     &
                                         air_temp_bot,                              &
                                         pot_temp_bot, zm_bot, rho_bot,             &
                                         uwnd_bot, vwnd_bot, air_pres_bot,          &
                                         topo_height, sea_lev_pres, cnst_bot,       &
                                         conv_prec, conv_snow, strat_prec,          &
                                         strat_snow, co2diag, co2prog,              &
                                         errmsg, errcode)

   ! Set surface variables needed for atmosphere-surface coupling.

   ! Use statements
   use ccpp_kinds,         only: kind_phys
   use ccpp_scheme_utils,  only: ccpp_constituent_index
   use sea_level_pressure, only: calc_sea_level_pressure

   ! Input arguments
   integer, intent(in) :: ncol
   integer, intent(in) :: pver
   integer, intent(in) :: ncnst

   real(kind_phys), intent(in) :: gravit            ! Gravitational acceleration [m s-2]
   real(kind_phys), intent(in) :: rair              ! Dry air gas constant [J kg-1 K-1]
   real(kind_phys), intent(in) :: phis(:)           ! Surface geopotential [m2 s-2]
   real(kind_phys), intent(in) :: surf_pres(:)      ! Surface pressure [Pa]
   real(kind_phys), intent(in) :: air_temp(:,:)     ! Air temperature [K]
   real(kind_phys), intent(in) :: inv_ps_exner(:,:) ! Inverse Exner function w.r.t. surface pressure  [1]
   real(kind_phys), intent(in) :: zm(:,:)           ! Geopotential height wrt surface [m]
   real(kind_phys), intent(in) :: rho(:,:)          ! Dry air density [kg m-3]
   real(kind_phys), intent(in) :: uwnd(:,:)         ! Eastward wind [m s-1]
   real(kind_phys), intent(in) :: vwnd(:,:)         ! Northward wind [m s-1]
   real(kind_phys), intent(in) :: air_pres(:,:)     ! Air pressure [Pa]
   real(kind_phys), intent(in) :: cnst_array(:,:,:) ! CCPP constituents array [none]

   real(kind_phys), intent(in) :: prec_dp(:)        ! LWE deep convective precipitation (all phases) [m s-1]
   real(kind_phys), intent(in) :: snow_dp(:)        ! LWE deep convective frozen precipitation (e.g. snow) [m s-1]
   real(kind_phys), intent(in) :: prec_sh(:)        ! LWE shallow convective precipitation (all phases) [m s-1]
   real(kind_phys), intent(in) :: snow_sh(:)        ! LWE shallow convective frozen precipitation (all phases) [m s-1]
   real(kind_phys), intent(in) :: prec_str(:)       ! LWE stratiform precipitation (all phases) [m s-1]
   real(kind_phys), intent(in) :: snow_str(:)       ! LWE stratiform frozen precipitation (e.g. snow) [m s-1]

   logical, intent(in) :: do_diagnostic_co2         ! Export CO2 in the diagnostic (T) or prognostic (F) coupler field [flag]

   ! Output arguments
   real(kind_phys), intent(out) :: air_temp_bot(:) ! Air temperature at bottom of atmosphere for coupling [K]
   real(kind_phys), intent(out) :: pot_temp_bot(:) ! Potential air temprature at bottom of atmosphere for coupling [K]
   real(kind_phys), intent(out) :: zm_bot(:)       ! Geopotential height wrt surface at bottom of atmosphere for coupling [m]
   real(kind_phys), intent(out) :: rho_bot(:)      ! Dry air density at bottom of atmosphere for coupling [kg m-3]
   real(kind_phys), intent(out) :: uwnd_bot(:)     ! Eastward wind at bottom of atmosphere for coupling [m s-1]
   real(kind_phys), intent(out) :: vwnd_bot(:)     ! Northward wind at bottom of atmosphere for coupling [m s-1]
   real(kind_phys), intent(out) :: air_pres_bot(:) ! Air pressure at bottom of atmosphere for coupling [Pa]
   real(kind_phys), intent(out) :: topo_height(:)  ! Geopotential height of surface topography [m]
   real(kind_phys), intent(out) :: sea_lev_pres(:) ! Sea Level Pressure [Pa]
   real(kind_phys), intent(out) :: cnst_bot(:,:)   ! Constituent mixing ratios at bottom of atmosphere for coupling [kg kg-1]

   real(kind_phys), intent(out) :: conv_prec(:)    ! LWE Convective precipitation (all phases) [m s-1]
   real(kind_phys), intent(out) :: conv_snow(:)    ! LWE Frozen convective precipitation (e.g. snow) [m s-1]
   real(kind_phys), intent(out) :: strat_prec(:)   ! LWE Stratiform (large-scale) precipitation (all phases) [m s-1]
   real(kind_phys), intent(out) :: strat_snow(:)   ! LWE Frozen stratiform (large-scale)precipitation (e.g. snow) [m s-1]

   real(kind_phys), intent(out) :: co2diag(:)      ! Diagnostic CO2 volume mixing ratio for coupler [ppmv]
   real(kind_phys), intent(out) :: co2prog(:)      ! Prognostic CO2 volume mixing ratio for coupler [ppmv]

   character(len=512), intent(out) :: errmsg       ! CCPP error message
   integer,            intent(out) :: errcode      ! CCPP error code

   ! Local variables
   integer :: i              ! column index
   integer :: m              ! constituent index

   integer         :: co2_idx   ! CO2 constituent index

   ! Ratio of dry air molar mass to CO2 molar mass.
   ! Duplicated from radiation_utils rather than used from there to avoid a build dependency.
   real(kind_phys), parameter :: dry_air_to_co2_molar_mass_ratio = 0.658114_kind_phys

   !-----------------------------------------------------------------------

   errmsg  = ''
   errcode = 0

   ! Copy over atmospheric 3-D variables to surface fields:
   do i=1,ncol
     air_temp_bot(i) = air_temp(i,pver)
     pot_temp_bot(i) = air_temp(i,pver) * inv_ps_exner(i,pver)
     zm_bot(i)       = zm(i,pver)
     rho_bot(i)      = rho(i,pver)
     uwnd_bot(i)     = uwnd(i,pver)
     vwnd_bot(i)     = vwnd(i,pver)
     air_pres_bot(i) = air_pres(i,pver)
     topo_height(i)  = phis(i)/gravit
   end do

   ! Calculate Sea Level Pressure (PSL):
   sea_lev_pres(:ncol) = calc_sea_level_pressure(gravit, rair, air_pres_bot(:ncol), phis(:ncol), &
                                                 surf_pres(:ncol), air_temp_bot(:ncol))

   ! Set surface constituent values:
   do m = 1, ncnst
     do i = 1, ncol
       cnst_bot(i,m) = cnst_array(i,pver,m)
     end do
   end do

   ! Export the CO2 volume mixing ratio for surface models.
   ! do_diagnostic_co2 selects whether it is sent in the diagnostic
   ! or prognostic coupler field (for surface model).
   co2diag(:) = 0._kind_phys
   co2prog(:) = 0._kind_phys
   call ccpp_constituent_index('CO2', co2_idx, errcode, errmsg)
   if (errcode /= 0) return

   if (co2_idx > 0) then
     ! Convert bottom-layer dry mass mixing ratio to ppmv expected by the coupler:
     if (do_diagnostic_co2) then
       do i = 1, ncol
         co2diag(i) = cnst_array(i,pver,co2_idx) * dry_air_to_co2_molar_mass_ratio * 1.0e+6_kind_phys
       end do
     else
       do i = 1, ncol
         co2prog(i) = cnst_array(i,pver,co2_idx) * dry_air_to_co2_molar_mass_ratio * 1.0e+6_kind_phys
       end do
     end if
   end if

   !
   ! Precipation and snow rates from shallow convection, deep convection and stratiform processes.
   ! Compute total convective and stratiform precipitation and snow rates
   !
   do i=1,ncol
      conv_prec(i)  = prec_dp(i) + prec_sh(i)
      conv_snow(i)  = snow_dp(i) + snow_sh(i)

      strat_prec(i) = prec_str(i)  !Might be better to have microphysics set these directly
      strat_snow(i) = snow_str(i)
   end do

end subroutine set_surface_coupling_vars_run

end module set_surface_coupling_vars
