! Interstitials for Park (CAM5) cloud macrophysics: equilibrium state and cloud-fraction
! persistence (from CAM macrop_driver_tend) and saved PUMAS forcings (from micro_pumas_cam).
module park_macrophysics_interstitials

  implicit none
  private

  public :: park_macrophysics_set_use_shfrc_init
  public :: park_macrophysics_save_qtlcwat_run
  public :: park_macrophysics_save_concld_run
  public :: park_macrophysics_save_microphysics_forcings_run

contains

  ! Test-suite stub setting use_shfrc = .true. (normally set by UW shallow convection)
  ! so convective_cloud_cover reads shfrc from the snapshot.
!> \section arg_table_park_macrophysics_set_use_shfrc_init Argument Table
!! \htmlinclude park_macrophysics_set_use_shfrc_init.html
  subroutine park_macrophysics_set_use_shfrc_init(use_shfrc, errmsg, errflg)

    ! Output arguments
    logical,            intent(out)   :: use_shfrc
    character(len=512), intent(out)   :: errmsg
    integer,            intent(out)   :: errflg

    errmsg = ''
    errflg = 0

    use_shfrc = .true.

  end subroutine park_macrophysics_set_use_shfrc_init

  ! Save post-macrophysics equilibrium state (levels top_lev:pver only, matching CAM)
  ! as the previous-timestep reference for the next step.
!> \section arg_table_park_macrophysics_save_qtlcwat_run Argument Table
!! \htmlinclude park_macrophysics_save_qtlcwat_run.html
  subroutine park_macrophysics_save_qtlcwat_run( &
    ncol, pver, top_lev, &
    t, q_wv, cldice, cldliq, nlwat_bfb, numice, &
    tcwat, qcwat, lcwat, iccwat, nlwat, niwat, &
    errmsg, errflg)

    use ccpp_kinds, only: kind_phys

    ! Input arguments
    integer,            intent(in)    :: ncol
    integer,            intent(in)    :: pver
    integer,            intent(in)    :: top_lev
    real(kind_phys),    intent(in)    :: t(:, :)        ! Temperature [K]
    real(kind_phys),    intent(in)    :: q_wv(:, :)     ! Water vapor mixing ratio [kg kg-1]
    real(kind_phys),    intent(in)    :: cldice(:, :)   ! Cloud ice mixing ratio [kg kg-1]
    real(kind_phys),    intent(in)    :: cldliq(:, :)   ! Cloud liquid water mixing ratio [kg kg-1]
    ! Sequential (collapsed) liquid droplet number for reproducible nlwat [kg-1]
    real(kind_phys),    intent(in)    :: nlwat_bfb(:, :)
    real(kind_phys),    intent(in)    :: numice(:, :)   ! Cloud ice crystal number concentration [kg-1]

    ! Output arguments (saved equilibrium reference state for the next timestep)
    real(kind_phys),    intent(inout) :: tcwat(:, :)    ! Equilibrium reference temperature [K]
    real(kind_phys),    intent(inout) :: qcwat(:, :)    ! Equilibrium reference water vapor [kg kg-1]
    real(kind_phys),    intent(inout) :: lcwat(:, :)    ! Equilibrium reference total cloud water (liquid + ice) [kg kg-1]
    real(kind_phys),    intent(inout) :: iccwat(:, :)   ! Equilibrium reference cloud ice [kg kg-1]
    real(kind_phys),    intent(inout) :: nlwat(:, :)    ! Equilibrium reference liquid droplet number [kg-1]
    real(kind_phys),    intent(inout) :: niwat(:, :)    ! Equilibrium reference ice crystal number [kg-1]
    character(len=512), intent(out)   :: errmsg
    integer,            intent(out)   :: errflg

    ! Local variables
    integer :: k

    errmsg = ''
    errflg = 0

    do k = top_lev, pver
      tcwat(:ncol, k)  = t(:ncol, k)
      qcwat(:ncol, k)  = q_wv(:ncol, k)
      lcwat(:ncol, k)  = cldliq(:ncol, k) + cldice(:ncol, k)
      iccwat(:ncol, k) = cldice(:ncol, k)
      ! Save the CAM-equivalent sequential droplet number (see park_macrophysics_run).
      nlwat(:ncol, k)  = nlwat_bfb(:ncol, k)
      niwat(:ncol, k)  = numice(:ncol, k)
    end do

  end subroutine park_macrophysics_save_qtlcwat_run

  ! Save previous-timestep convective cloud fraction before convective_cloud_cover overwrites it.
!> \section arg_table_park_macrophysics_save_concld_run Argument Table
!! \htmlinclude park_macrophysics_save_concld_run.html
  subroutine park_macrophysics_save_concld_run( &
    ncol, pver, top_lev, concld, concld_old, errmsg, errflg)

    use ccpp_kinds, only: kind_phys

    ! Input arguments
    integer,            intent(in)    :: ncol
    integer,            intent(in)    :: pver
    integer,            intent(in)    :: top_lev
    real(kind_phys),    intent(in)    :: concld(:, :)     ! Convective cloud area fraction [fraction]

    ! Output arguments
    real(kind_phys),    intent(inout) :: concld_old(:, :) ! Previous-timestep convective cloud fraction [fraction]
    character(len=512), intent(out)   :: errmsg
    integer,            intent(out)   :: errflg

    errmsg = ''
    errflg = 0

    concld_old(:ncol, top_lev:pver) = concld(:ncol, top_lev:pver)

  end subroutine park_macrophysics_save_concld_run

  ! Save PUMAS microphysical tendencies (CAM's CC_* pbuf fields) for the next step's macrophysics.
  ! Must run after micro_pumas_ccpp_dimensions_post and before tendencies are applied.
!> \section arg_table_park_macrophysics_save_microphysics_forcings_run Argument Table
!! \htmlinclude park_macrophysics_save_microphysics_forcings_run.html
  subroutine park_macrophysics_save_microphysics_forcings_run( &
    ncol, pver, top_lev, cpair, &
    dse_tend, qv_tend, ql_tend, qi_tend, nl_tend, ni_tend, ast, &
    cc_t, cc_qv, cc_ql, cc_qi, cc_nl, cc_ni, cc_qlst, &
    errmsg, errflg)

    use ccpp_kinds, only: kind_phys

    ! Input arguments
    integer,            intent(in)    :: ncol
    integer,            intent(in)    :: pver
    integer,            intent(in)    :: top_lev
    real(kind_phys),    intent(in)    :: cpair            ! Specific heat of dry air [J kg-1 K-1]
    real(kind_phys),    intent(in)    :: dse_tend(:, :)   ! Dry air enthalpy tendency from microphysics [J kg-1 s-1]
    real(kind_phys),    intent(in)    :: qv_tend(:, :)    ! Water vapor tendency [kg kg-1 s-1]
    real(kind_phys),    intent(in)    :: ql_tend(:, :)    ! Cloud liquid tendency [kg kg-1 s-1]
    real(kind_phys),    intent(in)    :: qi_tend(:, :)    ! Cloud ice tendency [kg kg-1 s-1]
    real(kind_phys),    intent(in)    :: nl_tend(:, :)    ! Cloud droplet number tendency [kg-1 s-1]
    real(kind_phys),    intent(in)    :: ni_tend(:, :)    ! Cloud ice number tendency [kg-1 s-1]
    real(kind_phys),    intent(in)    :: ast(:, :)        ! Stratiform cloud area fraction [fraction]

    ! Output arguments (microphysical forcings for the next timestep's macrophysics)
    real(kind_phys),    intent(inout) :: cc_t(:, :)       ! Temperature tendency [K s-1]
    real(kind_phys),    intent(inout) :: cc_qv(:, :)      ! Water vapor tendency [kg kg-1 s-1]
    real(kind_phys),    intent(inout) :: cc_ql(:, :)      ! Cloud liquid tendency [kg kg-1 s-1]
    real(kind_phys),    intent(inout) :: cc_qi(:, :)      ! Cloud ice tendency [kg kg-1 s-1]
    real(kind_phys),    intent(inout) :: cc_nl(:, :)      ! Cloud droplet number tendency [kg-1 s-1]
    real(kind_phys),    intent(inout) :: cc_ni(:, :)      ! Cloud ice number tendency [kg-1 s-1]
    real(kind_phys),    intent(inout) :: cc_qlst(:, :)    ! In-stratus cloud liquid tendency [kg kg-1 s-1]
    character(len=512), intent(out)   :: errmsg
    integer,            intent(out)   :: errflg

    ! Local variables
    integer :: k

    errmsg = ''
    errflg = 0

    do k = top_lev, pver
      cc_t(:ncol, k)    = dse_tend(:ncol, k) / cpair
      cc_qv(:ncol, k)   = qv_tend(:ncol, k)
      cc_ql(:ncol, k)   = ql_tend(:ncol, k)
      cc_qi(:ncol, k)   = qi_tend(:ncol, k)
      cc_nl(:ncol, k)   = nl_tend(:ncol, k)
      cc_ni(:ncol, k)   = ni_tend(:ncol, k)
      cc_qlst(:ncol, k) = ql_tend(:ncol, k) / max(0.01_kind_phys, ast(:ncol, k))
    end do

  end subroutine park_macrophysics_save_microphysics_forcings_run

end module park_macrophysics_interstitials
