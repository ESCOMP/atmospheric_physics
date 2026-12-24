! Diagnostics derived from the physics state.
! n.b. RELHUM and TMQ here require water vapor to be present in the model state.
module sima_derived_diagnostics
  implicit none
  private

  public :: sima_derived_diagnostics_init
  public :: sima_derived_diagnostics_run

contains

!> \section arg_table_sima_derived_diagnostics_init  Argument Table
!! \htmlinclude arg_table_sima_derived_diagnostics_init.html
  subroutine sima_derived_diagnostics_init(errmsg, errflg)
    use cam_history,         only: history_add_field
    use cam_history_support, only: horiz_only

    character(len=*), intent(out) :: errmsg
    integer,          intent(out) :: errflg

    errmsg = ''
    errflg = 0

    call history_add_field('Z3',     'geopotential_height (w.r.t mean sea level)', 'lev', 'avg', 'm')
    call history_add_field('RELHUM', 'relative_humidity', 'lev', 'avg', 'percent')
    call history_add_field('PSL',    'air_pressure_at_mean_sea_level', horiz_only, 'avg', 'Pa')
    call history_add_field('TMQ',    'vertically_integrated_water_vapor', horiz_only, 'avg', 'kg m-2')

  end subroutine sima_derived_diagnostics_init

!> \section arg_table_sima_derived_diagnostics_run  Argument Table
!! \htmlinclude arg_table_sima_derived_diagnostics_run.html
  subroutine sima_derived_diagnostics_run(ncol, pver, gravit, rair, phis, zm, &
      t, pmid, pdel, ps, qv, errmsg, errflg)
    use ccpp_kinds,         only: kind_phys
    use cam_history,        only: history_out_field, is_history_field_active
    use wv_saturation,      only: qsat
    use sea_level_pressure, only: calc_sea_level_pressure

    integer,          intent(in)  :: ncol
    integer,          intent(in)  :: pver
    real(kind_phys),  intent(in)  :: gravit     ! Gravitational acceleration [m s-2]
    real(kind_phys),  intent(in)  :: rair       ! Dry air gas constant [J kg-1 K-1]
    real(kind_phys),  intent(in)  :: phis(:)    ! Surface geopotential [m2 s-2]
    real(kind_phys),  intent(in)  :: zm(:,:)    ! Geopotential height wrt surface at layer centers [m]
    real(kind_phys),  intent(in)  :: t(:,:)     ! Air temperature at layer centers [K]
    real(kind_phys),  intent(in)  :: pmid(:,:)  ! Air pressure at layer centers [Pa]
    real(kind_phys),  intent(in)  :: pdel(:,:)  ! Air pressure thickness [Pa]
    real(kind_phys),  intent(in)  :: ps(:)      ! Surface air pressure [Pa]
    real(kind_phys),  intent(in)  :: qv(:,:)    ! Water vapor mixing ratio wrt moist air and condensed water [kg kg-1]
    character(len=*), intent(out) :: errmsg
    integer,          intent(out) :: errflg

    real(kind_phys) :: rga                ! Reciprocal of gravitational acceleration [s2 m-1]
    real(kind_phys) :: z3(ncol, pver)     ! Geopotential height above sea level [m]
    real(kind_phys) :: sate(ncol, pver)   ! Saturation vapor pressure [Pa]
    real(kind_phys) :: satq(ncol, pver)   ! Saturation specific humidity [kg kg-1]
    real(kind_phys) :: relhum(ncol, pver) ! Relative humidity [percent]
    real(kind_phys) :: psl(ncol)          ! Sea level pressure [Pa]
    real(kind_phys) :: tmq(ncol)          ! Vertically integrated water vapor [kg m-2]
    integer         :: k

    errmsg = ''
    errflg = 0

    if (is_history_field_active('Z3')) then
      ! Multiply by 1/gravit to match CAM's physconst rga.
      rga = 1._kind_phys/gravit
      do k = 1, pver
        z3(:, k) = zm(:, k) + phis(:)*rga
      end do
      call history_out_field('Z3', z3)
    end if

    if (is_history_field_active('RELHUM')) then
      call qsat(t, pmid, sate, satq, ncol, pver)
      relhum(:, :) = qv(:, :)/satq(:, :)*100._kind_phys
      call history_out_field('RELHUM', relhum)
    end if

    if (is_history_field_active('PSL')) then
      psl(:) = calc_sea_level_pressure(gravit, rair, pmid(:, pver), phis, ps, t(:, pver))
      call history_out_field('PSL', psl)
    end if

    if (is_history_field_active('TMQ')) then
      tmq(:) = 0._kind_phys
      do k = 1, pver
        tmq(:) = tmq(:) + qv(:, k) * pdel(:, k)
      end do
      tmq(:) = tmq(:) / gravit
      call history_out_field('TMQ', tmq)
    end if

  end subroutine sima_derived_diagnostics_run

end module sima_derived_diagnostics
