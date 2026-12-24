module sea_level_pressure
  implicit none
  private

  public :: calc_sea_level_pressure
contains
  ! Compute sea level pressure.
  !
  ! Uses ECMWF formulation Algorithm: See section 3.1.b in NCAR NT-396 "Vertical
  ! Interpolation and Truncation of Model-Coordinate Data"
  ! DOI: 10.5065/D6HX19NH
  pure elemental function calc_sea_level_pressure(gravit, rair, pbot, phis, ps, tbot) result(psl)
    use ccpp_kinds, only: kind_phys

    !-----------------------------Arguments---------------------------------
    real(kind_phys), intent(in) :: gravit     ! Gravitational acceleration [m s-2]
    real(kind_phys), intent(in) :: rair       ! Gas constant for dry air [J kg-1 K-1]
    real(kind_phys), intent(in) :: pbot       ! Bottom layer atmospheric pressure [Pa]
    real(kind_phys), intent(in) :: phis       ! Surface geopotential [m2 s-2]
    real(kind_phys), intent(in) :: ps         ! Surface air pressure [Pa]
    real(kind_phys), intent(in) :: tbot       ! Bottom layer atmospheric temperature [K]

    real(kind_phys) :: psl                    ! Sea level pressure [Pa]

    !-----------------------------Parameters--------------------------------
    ! US Standard Atmosphere air temperature lapse rate [K m-1]
    real(kind_phys), parameter :: xlapse = 6.5e-3_kind_phys

    !-----------------------------Local Variables---------------------------
    real(kind_phys) :: alpha  ! Temperature lapse rate in terms of pressure ratio (unitless)
    real(kind_phys) :: Tstar  ! Computed surface temperature
    real(kind_phys) :: TT0    ! Computed temperature at sea-level
    real(kind_phys) :: alph   ! Power to raise P/Ps to get rate of increase of T with pressure
    real(kind_phys) :: beta   ! phis/(R*T) term used in approximation of PSL
    !-----------------------------------------------------------------------

    alpha = rair*xlapse/gravit
    if (abs(phis/gravit) < 1.e-4_kind_phys) then
      psl = ps
    else
      Tstar = tbot*(1._kind_phys+alpha*(ps/pbot-1._kind_phys)) ! pg 7 eq 5

      TT0 = Tstar + xlapse*phis/gravit                                      ! pg 8 eq 13

      if (Tstar <= 290.5_kind_phys .and. TT0 > 290.5_kind_phys) then        ! pg 8 eq 14.1
        alph = rair/phis*(290.5_kind_phys-Tstar)
      else if (Tstar > 290.5_kind_phys .and. TT0 > 290.5_kind_phys) then    ! pg 8 eq 14.2
        alph = 0._kind_phys
        Tstar = 0.5_kind_phys * (290.5_kind_phys + Tstar)
      else
        alph = alpha
        if (Tstar < 255._kind_phys) then
          Tstar = 0.5_kind_phys * (255._kind_phys + Tstar)                  ! pg 8 eq 14.3
        end if
      end if

      beta = phis/(rair*Tstar)
      psl = ps*exp(beta*(1._kind_phys-alph*beta/2._kind_phys+((alph*beta)**2)/3._kind_phys))
    end if

  end function calc_sea_level_pressure
end module sea_level_pressure
