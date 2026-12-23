! Declares the RRTMGP derived-type objects shared across the RRTMGP suite.
!
! This scheme exists only to be the first producer (intent(out)) of the
! RRTMGP DDT objects, so that the CCPP framework allocates them as
! suite-owned variables at init time.  Every downstream scheme can then
! use them as intent(inout), which avoids the automatic deallocation of
! allocatable DDT components that a Fortran intent(out) dummy argument
! triggers on every call (problematic for OpenACC device-resident data).
!
! No component of any object is allocated here; the downstream schemes
! still own their initialization.

module rrtmgp_objects_init

   implicit none
   private

   public :: rrtmgp_objects_init_init

contains

!> \section arg_table_rrtmgp_objects_init_init Argument Table
!! \htmlinclude rrtmgp_objects_init_init.html
!!
   subroutine rrtmgp_objects_init_init(&
        available_gases, gas_concs_lw, gas_concs_sw, atm_optics_lw, aer_lw, &
        cloud_lw, sources_lw, atm_optics_sw, aer_sw, cloud_sw, &
        errmsg, errflg)
      use ccpp_gas_concentrations, only: ty_gas_concs_ccpp
      use ccpp_optical_props,      only: ty_optical_props_1scl_ccpp, ty_optical_props_2str_ccpp
      use ccpp_source_functions,   only: ty_source_func_lw_ccpp

      type(ty_gas_concs_ccpp),          intent(out) :: available_gases ! Gas concentrations object (active gas list)
      type(ty_gas_concs_ccpp),          intent(out) :: gas_concs_lw  ! Gas concentrations object for longwave radiation
      type(ty_gas_concs_ccpp),          intent(out) :: gas_concs_sw  ! Gas concentrations object for shortwave radiation
      type(ty_optical_props_1scl_ccpp), intent(out) :: atm_optics_lw ! Atmosphere optical properties object for longwave radiation
      type(ty_optical_props_1scl_ccpp), intent(out) :: aer_lw        ! Aerosol optical properties object for longwave radiation
      type(ty_optical_props_1scl_ccpp), intent(out) :: cloud_lw      ! Cloud optical properties object for longwave radiation
      type(ty_source_func_lw_ccpp),     intent(out) :: sources_lw    ! Longwave sources object for longwave radiation
      type(ty_optical_props_2str_ccpp), intent(out) :: atm_optics_sw ! Atmosphere optical properties object for shortwave radiation
      type(ty_optical_props_2str_ccpp), intent(out) :: aer_sw        ! Aerosol optical properties object for shortwave radiation
      type(ty_optical_props_2str_ccpp), intent(out) :: cloud_sw      ! Cloud optical properties object for shortwave radiation
      character(len=*),                 intent(out) :: errmsg
      integer,                          intent(out) :: errflg

      ! The objects are left in their default-initialized state;
      ! intent(out) is all that is needed to declare them.
      errmsg = ''
      errflg = 0

   end subroutine rrtmgp_objects_init_init

end module rrtmgp_objects_init
