! Prepare flux variables for the energy checker after UW shallow convection.
! Has to run after uw_convect_shallow, which provides the surface precipitation rates
! and the reserved liquid, and before check_energy_chng.
module uw_convect_shallow_prepare_flux_for_check_energy
  implicit none
  private

  public :: uw_convect_shallow_prepare_flux_for_check_energy_run

contains

!> \section arg_table_uw_convect_shallow_prepare_flux_for_check_energy_run Argument Table
!! \htmlinclude arg_table_uw_convect_shallow_prepare_flux_for_check_energy_run.html
  subroutine uw_convect_shallow_prepare_flux_for_check_energy_run( &
    ncol, &
    precip_sh, rliq_sh, snow_sh, &
    scheme_name, &
    flx_cnd, flx_ice, &
    errmsg, errflg)

    use ccpp_kinds, only: kind_phys

    ! Input arguments
    integer,            intent(in)  :: ncol
    real(kind_phys),    intent(in)  :: precip_sh(:)           ! Shallow convection precipitation rate [m s-1]
    real(kind_phys),    intent(in)  :: rliq_sh(:)             ! Reserved liquid water tendency from shallow convection [m s-1]
    real(kind_phys),    intent(in)  :: snow_sh(:)             ! Shallow convection frozen precipitation rate [m s-1]

    ! Output arguments
    character(len=64),  intent(out) :: scheme_name            ! Scheme name for energy checking
    real(kind_phys),    intent(out) :: flx_cnd(:)             ! Liquid and ice fluxes [m s-1]
    real(kind_phys),    intent(out) :: flx_ice(:)             ! Ice fluxes [m s-1]
    character(len=*),   intent(out) :: errmsg
    integer,            intent(out) :: errflg

    errmsg = ''
    errflg = 0

    ! Set scheme name for energy checking
    scheme_name = "uw_convect_shallow"

    ! Water leaving the column as shallow convective precipitation,
    ! plus the detrained condensate reserved for later application by the stratiform scheme.
    flx_cnd(:ncol) = precip_sh(:ncol) + rliq_sh(:ncol)

    ! Frozen precipitation represents net ice fluxes through column boundaries
    flx_ice(:ncol) = snow_sh(:ncol)

  end subroutine uw_convect_shallow_prepare_flux_for_check_energy_run

end module uw_convect_shallow_prepare_flux_for_check_energy
