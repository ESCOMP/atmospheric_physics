! Convert wet constituent tendencies from dry to moist air basis
module convert_wet_constituent_tendencies_to_moist_air_basis
  use ccpp_kinds, only: kind_phys

  implicit none
  private
  save

  ! public CCPP-compliant subroutines
  public :: convert_wet_constituent_tendencies_to_moist_air_basis_run

contains

  ! For schemes that compute tendencies from dry mixing ratios (e.g., CLUBB,
  ! whose CAM interface calls set_wet_to_dry before running it): convert the
  ! tendencies of the wet (moist-air basis) constituents back to the moist air
  ! basis before apply_constituent_tendencies.
!> \section arg_table_convert_wet_constituent_tendencies_to_moist_air_basis_run Argument Table
!! \htmlinclude convert_wet_constituent_tendencies_to_moist_air_basis_run.html
  subroutine convert_wet_constituent_tendencies_to_moist_air_basis_run( &
    ncol, pver, pcnst, &
    pdel, pdeldry, &
    const_props, &
    tend_q, &
    errmsg, errflg)

    ! Framework dependency for constituent properties
    use ccpp_constituent_prop_mod, only: ccpp_constituent_prop_ptr_t

    ! Input arguments
    integer,          intent(in)    :: ncol
    integer,          intent(in)    :: pver
    integer,          intent(in)    :: pcnst
    real(kind_phys),  intent(in)    :: pdel(:, :)          ! Layer thickness (moist air) [Pa]
    real(kind_phys),  intent(in)    :: pdeldry(:, :)       ! Layer thickness (dry air) [Pa]

    type(ccpp_constituent_prop_ptr_t), &
                      intent(in)    :: const_props(:)      ! CCPP constituent properties pointer

    ! Input/Output arguments
    real(kind_phys),  intent(inout) :: tend_q(:, :, :)     ! Constituent tendencies [kg kg-1 s-1]

    ! Output arguments
    character(len=512), intent(out) :: errmsg
    integer,            intent(out) :: errflg

    ! Local variables
    integer :: i, k, m
    logical :: const_is_dry

    errmsg = ''
    errflg = 0

    ! Convert the tendencies for the wet constituents to moist air basis
    do m = 1, pcnst
       call const_props(m)%is_dry(const_is_dry, errflg, errmsg)
       if (errflg /= 0) return

       if (.not. const_is_dry) then
          do k = 1, pver
             do i = 1, ncol
                tend_q(i, k, m) = tend_q(i, k, m) * pdeldry(i, k) / pdel(i, k)
             end do
          end do
       end if
    end do

  end subroutine convert_wet_constituent_tendencies_to_moist_air_basis_run

end module convert_wet_constituent_tendencies_to_moist_air_basis
