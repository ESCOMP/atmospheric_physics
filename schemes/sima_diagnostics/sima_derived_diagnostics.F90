! Diagnostics derived from the physics state: geopotential height above sea
! level (Z3), relative humidity (RELHUM), and sea level pressure (PSL).
! These mirror CAM's diag_phys_writeout outputs; place this scheme in the
! suite where CAM calls diag_phys_writeout, i.e. after the moist physics
! and before radiation heating is applied.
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

    character(len=*),  intent(out) :: errmsg
    integer,           intent(out) :: errflg

    errmsg = ''
    errflg = 0

    ! Geopotential height (above sea level)
    call history_add_field('Z3',     'geopotential_height_wrt_sea_level', 'lev', 'avg', 'm')
    ! Relative humidity
    call history_add_field('RELHUM', 'relative_humidity', 'lev', 'avg', 'percent')
    ! Sea level pressure
    call history_add_field('PSL',    'air_pressure_at_sea_level', horiz_only, 'avg', 'Pa')

  end subroutine sima_derived_diagnostics_init

!> \section arg_table_sima_derived_diagnostics_run  Argument Table
!! \htmlinclude arg_table_sima_derived_diagnostics_run.html
  subroutine sima_derived_diagnostics_run(ncol, pver, gravit, rair, phis, zm, &
      t, pmid, ps, qv, errmsg, errflg)
    use ccpp_kinds,          only: kind_phys
    use cam_history,         only: history_out_field
    use wv_saturation,       only: qsat
    use sea_level_pressure,  only: calc_sea_level_pressure

    integer,           intent(in)  :: ncol
    integer,           intent(in)  :: pver
    real(kind_phys),   intent(in)  :: gravit     ! Gravitational acceleration [m s-2]
    real(kind_phys),   intent(in)  :: rair       ! Dry air gas constant [J kg-1 K-1]
    real(kind_phys),   intent(in)  :: phis(:)    ! Surface geopotential [m2 s-2]
    real(kind_phys),   intent(in)  :: zm(:,:)    ! Geopotential height wrt surface at layer centers [m]
    real(kind_phys),   intent(in)  :: t(:,:)     ! Air temperature at layer centers [K]
    real(kind_phys),   intent(in)  :: pmid(:,:)  ! Air pressure at layer centers [Pa]
    real(kind_phys),   intent(in)  :: ps(:)      ! Surface air pressure [Pa]
    real(kind_phys),   intent(in)  :: qv(:,:)    ! Water vapor mixing ratio wrt moist air and condensed water [kg kg-1]
    character(len=*),  intent(out) :: errmsg
    integer,           intent(out) :: errflg

    ! Local variables
    real(kind_phys) :: rga               ! Reciprocal of gravitational acceleration [s2 m-1]
    real(kind_phys) :: z3(ncol, pver)    ! Geopotential height above sea level [m]
    real(kind_phys) :: sate(ncol, pver)  ! Saturation vapor pressure [Pa]
    real(kind_phys) :: satq(ncol, pver)  ! Saturation specific humidity [kg kg-1]
    real(kind_phys) :: relhum(ncol, pver)! Relative humidity [percent]
    real(kind_phys) :: psl(ncol)         ! Sea level pressure [Pa]
    integer         :: k

    errmsg = ''
    errflg = 0

    ! Add height of surface to midpoint height above surface.
    ! Multiply by the reciprocal of gravit to match CAM's use of physconst rga.
    rga = 1._kind_phys/gravit
    do k = 1, pver
      z3(:, k) = zm(:, k) + phis(:)*rga
    end do
    call history_out_field('Z3', z3)

    ! Relative humidity wrt the hybrid water/ice saturation vapor pressure,
    ! as CAM computes RELHUM when no scheme provides it through the physics buffer.
    call qsat(t, pmid, sate, satq, ncol, pver)
    relhum(:, :) = qv(:, :)/satq(:, :)*100._kind_phys
    call history_out_field('RELHUM', relhum)

    ! Sea level pressure
    call calc_sea_level_pressure(ncol, gravit, rair, pmid(:, pver), phis, &
                                 ps, t(:, pver), psl)
    call history_out_field('PSL', psl)

  end subroutine sima_derived_diagnostics_run

end module sima_derived_diagnostics
