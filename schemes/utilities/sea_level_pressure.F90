! Sea level pressure reduction, shared by the surface coupling export
! (set_surface_coupling_vars) and history diagnostics (sima_derived_diagnostics).
module sea_level_pressure

  implicit none
  private

  public :: calc_sea_level_pressure

contains

subroutine calc_sea_level_pressure(ncol, gravit, rair, pbot, phis, ps, tbot, psl)

!-----------------------------------------------------------------------
!
! Compute sea level pressure.
!
! Uses ECMWF formulation Algorithm: See section 3.1.b in NCAR NT-396 "Vertical
! Interpolation and Truncation of Model-Coordinate Data
!
!-----------------------------------------------------------------------

  ! Use statements
  use ccpp_kinds, only: kind_phys

  !-----------------------------Arguments---------------------------------
  integer , intent(in) :: ncol             ! longitude dimension

  real(kind_phys), intent(in) :: gravit     ! Gravitational acceleration [m s-2]
  real(kind_phys), intent(in) :: rair       ! gas constant for dry air [J kg-1 K-1]
  real(kind_phys), intent(in) :: pbot(:)    ! Bottom layer atmospheric pressure [Pa]
  real(kind_phys), intent(in) :: phis(:)    ! Surface geopotential [m2 s-2]
  real(kind_phys), intent(in) :: ps(:)      ! Surface air pressure [Pa]
  real(kind_phys), intent(in) :: Tbot(:)    ! Bottom layer Atmospheric temperature [K]

  real(kind_phys), intent(out) :: psl(:)    ! Sea level pressures [Pa]

  !-----------------------------Parameters--------------------------------
  real(kind_phys), parameter :: xlapse = 6.5e-3_kind_phys   ! Temperature lapse rate [K m-1]

  !-----------------------------Local Variables---------------------------
  integer  :: i             ! Loop index
  real(kind_phys) :: alpha  ! Temperature lapse rate in terms of pressure ratio (unitless)
  real(kind_phys) :: Tstar  ! Computed surface temperature
  real(kind_phys) :: TT0    ! Computed temperature at sea-level
  real(kind_phys) :: alph   ! Power to raise P/Ps to get rate of increase of T with pressure
  real(kind_phys) :: beta   ! alpha*phis/(R*T) term used in approximation of PSL
  !-----------------------------------------------------------------------

  alpha = rair*xlapse/gravit
  do i=1,ncol
    if ( abs(phis(i)/gravit) < 1.e-4_kind_phys )then
      psl(i)=ps(i)
    else
      Tstar=Tbot(i)*(1._kind_phys+alpha*(ps(i)/pbot(i)-1._kind_phys)) ! pg 7 eq 5

      TT0=Tstar + xlapse*phis(i)/gravit                                      ! pg 8 eq 13

      if ( Tstar<=290.5_kind_phys .and. TT0>290.5_kind_phys ) then           ! pg 8 eq 14.1
        alph=rair/phis(i)*(290.5_kind_phys-Tstar)
      else if (Tstar>290.5_kind_phys  .and. TT0>290.5_kind_phys) then        ! pg 8 eq 14.2
        alph=0._kind_phys
        Tstar= 0.5_kind_phys * (290.5_kind_phys + Tstar)
      else
        alph=alpha
        if (Tstar<255._kind_phys) then
          Tstar= 0.5_kind_phys * (255._kind_phys + Tstar)                    ! pg 8 eq 14.3
        end if
      end if

      beta = phis(i)/(rair*Tstar)
      psl(i)=ps(i)*exp( beta*(1._kind_phys-alph*beta/2._kind_phys+((alph*beta)**2)/3._kind_phys))
    end if
  end do

end subroutine calc_sea_level_pressure

end module sea_level_pressure
