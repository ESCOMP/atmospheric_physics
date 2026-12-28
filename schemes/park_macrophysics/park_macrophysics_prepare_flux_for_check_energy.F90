! Prepare flux variables for the energy checker after the Park macrophysics block:
! - detrainment of convective condensate
! - stratiform liquid/ice macrophysics
! Has to run after park_macrophysics_detrain, which provides the column integrals of the
! detrained ice and its freezing energy, and before check_energy_chng.
module park_macrophysics_prepare_flux_for_check_energy
  implicit none
  private

  public :: park_macrophysics_prepare_flux_for_check_energy_run

contains

!> \section arg_table_park_macrophysics_prepare_flux_for_check_energy_run Argument Table
!! \htmlinclude arg_table_park_macrophysics_prepare_flux_for_check_energy_run.html
  subroutine park_macrophysics_prepare_flux_for_check_energy_run( &
    ncol, &
    rliq, det_ice, det_s, &
    scheme_name, &
    flx_cnd, flx_ice, flx_sen, &
    errmsg, errflg)

    use ccpp_kinds, only: kind_phys

    ! Input arguments
    integer,            intent(in)  :: ncol
    real(kind_phys),    intent(in)  :: rliq(:)                ! Reserved liquid water tendency [m s-1]
    real(kind_phys),    intent(in)  :: det_ice(:)             ! Column-integrated detrained ice, liquid water equivalent [m s-1]
    real(kind_phys),    intent(in)  :: det_s(:)               ! Column-integrated energy from ice detrainment [J m-2 s-1]

    ! Output arguments
    character(len=64),  intent(out) :: scheme_name            ! Scheme name for energy checking
    real(kind_phys),    intent(out) :: flx_cnd(:)             ! Liquid and ice fluxes [m s-1]
    real(kind_phys),    intent(out) :: flx_ice(:)             ! Ice fluxes [m s-1]
    real(kind_phys),    intent(out) :: flx_sen(:)             ! Sensible heat flux [W m-2]
    character(len=*),   intent(out) :: errmsg
    integer,            intent(out) :: errflg

    errmsg = ''
    errflg = 0

    ! Set scheme name for energy checking
    scheme_name = "park_macrophysics"

    ! The reserved convective liquid enters the column through detrainment.
    ! The convection schemes already counted it as water leaving the column.
    flx_cnd(:ncol) = -1._kind_phys*rliq(:ncol)

    ! Part of the reserved liquid is detrained as ice.
    ! The checker assumes the condensate flux is liquid, so the detrained ice is passed as an ice flux.
    flx_ice(:ncol) = det_ice(:ncol)

    ! The heat released by freezing the detrained ice is passed as a heat flux.
    flx_sen(:ncol) = det_s(:ncol)

  end subroutine park_macrophysics_prepare_flux_for_check_energy_run

end module park_macrophysics_prepare_flux_for_check_energy
