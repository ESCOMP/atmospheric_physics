! CCPP wrapper for CLUBB in CAM-SIMA.
!
! This module plays the role that clubb_intr.F90 plays in CAM: it owns the
! CLUBB-internal state (derived types from clubb_api_module and the allocatable
! stats output buffers) as module variables and passes it to the shared,
! host-agnostic CLUBB layer in clubb.F90 (clubb_setup_init and clubb1_run).
! clubb.F90 is NOT modified, so CAM's clubb_intr.F90 continues to call it
! directly.
!
! FIRST DRAFT (AI-assisted). Argument declarations were generated from the
! clubb_setup/clubb1 metadata tables; see TODOs below before relying on results.
module clubb_ccpp

  use ccpp_kinds,       only: kind_phys
  use clubb_api_module, only: &
       stats, stats_metadata_type, hm_metadata_type, clubb_config_flags_type, &
       sclr_idx_type, grid, pdf_parameter, implicit_coefs_terms, nparams, &
       set_default_clubb_config_flags_api, initialize_clubb_config_flags_type_api, &
       init_pdf_params_api, init_pdf_implicit_coefs_terms_api, &
       iiPDF_new, iiPDF_new_hybrid
  use clubb,            only: clubb_setup_init, clubb1_run

  implicit none
  private

  public :: clubb_ccpp_init
  public :: clubb_ccpp_run

  ! ---------------------------------------------------------------------------
  ! CLUBB-internal state (mirrors the module data in CAM's clubb_intr.F90)
  ! ---------------------------------------------------------------------------
  type(clubb_config_flags_type) :: clubb_config_flags
  type(stats_metadata_type)     :: stats_metadata
  type(hm_metadata_type)        :: hm_metadata
  type(sclr_idx_type)           :: sclr_idx

  ! Stats objects, one per column (CAM: dimension(pcols))
  type(stats), allocatable :: stats_zt(:), stats_zm(:), stats_sfc(:)
  type(stats), allocatable :: stats_rad_zt(:), stats_rad_zm(:)

  ! Stats output buffers; allocated inside clubb_setup_init only if stats are on
  real(kind_phys), allocatable :: out_zt(:,:,:), out_zm(:,:,:), out_sfc(:,:,:)
  real(kind_phys), allocatable :: out_radzt(:,:,:), out_radzm(:,:,:)

  ! Adjustable CLUBB parameters (C1, C2, ...); set in clubb_setup_init
  real(kind_phys) :: clubb_params_single_col(1,nparams)

  ! PDF parameters. CAM keeps one per chunk (begchunk:endchunk); CAM-SIMA
  ! calls the run phase with a single block of columns, so one of each.
  type(pdf_parameter)        :: pdf_params
  type(pdf_parameter)        :: pdf_params_zm
  type(implicit_coefs_terms) :: pdf_implicit_coefs_terms

  ! ---------------------------------------------------------------------------
  ! CLUBB+MF state. In CAM these are physics-buffer fields, added only when
  ! do_clubb_mf is true (zero-size otherwise). Allocated in clubb_ccpp_init.
  ! ---------------------------------------------------------------------------
  logical :: mf_on  = .false.   ! do_clubb_mf
  integer :: mf_nup = 0         ! clubb_mf_nup (number of plumes)
  ! CAM pbuf persistence 'global': carried across timesteps AND written to
  ! CAM restart files. TODO: these are not yet in CAM-SIMA restart files.
  real(kind_phys), allocatable :: ztopmn(:,:,:)
  real(kind_phys), allocatable :: ztopma(:,:)
  real(kind_phys), allocatable :: ddcp(:,:)
  real(kind_phys), allocatable :: ddcpmn(:,:,:)
  real(kind_phys), allocatable :: cbm1(:)
  ! CAM pbuf persistence 'physpkg': carried across macro/microphysics
  ! substeps within a physics timestep
  real(kind_phys), allocatable :: ztopm1_macmic(:,:)
  real(kind_phys), allocatable :: ddcp_macmic(:,:)
  real(kind_phys), allocatable :: cbm1_macmic(:)
  real(kind_phys), allocatable :: s_mfup_macmic(:,:)
  real(kind_phys), allocatable :: s_entup_macmic(:,:)
  real(kind_phys), allocatable :: s_detup_macmic(:,:)
  real(kind_phys), allocatable :: s_mfdn_macmic(:,:)
  real(kind_phys), allocatable :: s_entdn_macmic(:,:)
  real(kind_phys), allocatable :: s_detdn_macmic(:,:)
  real(kind_phys), allocatable :: s_awwup_macmic(:,:)
  real(kind_phys), allocatable :: s_awup_macmic(:,:)
  real(kind_phys), allocatable :: mf_sqtac_macmic(:,:)
  real(kind_phys), allocatable :: mf_sqtev_macmic(:,:)
  real(kind_phys), allocatable :: mf_kctop_macmic(:)
  real(kind_phys), allocatable :: wup_gath(:,:)

contains
!> \section arg_table_clubb_ccpp_init Argument Table
!! \htmlinclude arg_table_clubb_ccpp_init.html
  subroutine clubb_ccpp_init(pcols, pver, pverp, pcnst, masterproc, iulog, sclr_dim, hydromet_dim, &
                             nzt_clubb, nzm_clubb, l_implemented, l_input_fields, &
                             clubb_l_do_expldiff_rtm_thlm, cnst_ndropmixed, subcol_scheme, clubb_vars_zt, &
                             clubb_vars_zm, clubb_vars_sfc, clubb_vars_rad_zt, clubb_vars_rad_zm, &
                             edsclr_dim, clubb_C2rtthl, clubb_C8, clubb_c11, clubb_c11b, clubb_c14, &
                             clubb_C_wp3_pr_turb, clubb_c_K10, clubb_mult_coef, clubb_Skw_denom_coef, &
                             clubb_C2rt, clubb_C2thl, clubb_beta, clubb_c6rt, clubb_c6rtb, clubb_c6rtc, &
                             clubb_c6thl, clubb_c6thlb, clubb_c6thlc, clubb_wpxp_L_thresh, clubb_C7, &
                             clubb_C7b, clubb_gamma_coef, clubb_c_K10h, clubb_lambda0_stability_coef, &
                             clubb_lmin_coef, clubb_C8b, clubb_skw_max_mag, clubb_C1, clubb_C1b, &
                             clubb_gamma_coefb, clubb_up2_sfc_coef, clubb_C4, clubb_C_uu_shr, &
                             clubb_C_uu_buoy, clubb_c_K1, clubb_c_K2, clubb_nu2, clubb_c_K8, clubb_c_K9, &
                             clubb_nu9, clubb_C_wp2_splat, clubb_C_invrs_tau_bkgnd, clubb_C_invrs_tau_sfc, &
                             clubb_C_invrs_tau_shear, clubb_C_invrs_tau_N2, clubb_C_invrs_tau_N2_wp2, &
                             clubb_C_invrs_tau_N2_xp2, clubb_C_invrs_tau_N2_wpxp, &
                             clubb_C_invrs_tau_N2_clear_wp3, clubb_bv_efold, clubb_wpxp_Ri_exp, &
                             clubb_z_displace, lq, clubb_history, clubb_rad_history, &
                             clubb_ipdf_call_placement, clubb_penta_solve_method, &
                             clubb_tridiag_solve_method, clubb_grid_remap_method, &
                             clubb_grid_adapt_in_time_method, clubb_fill_holes_type, &
                             clubb_l_use_precip_frac, clubb_l_predict_upwp_vpwp, &
                             clubb_l_ho_nontrad_coriolis, clubb_l_ho_trad_coriolis, &
                             clubb_l_min_wp2_from_corr_wx, clubb_l_min_xp2_from_corr_wx, &
                             clubb_l_C2_cloud_frac, clubb_l_diffuse_rtm_and_thlm, &
                             clubb_l_stability_correct_Kh_N2_zm, clubb_l_calc_thlp2_rad, &
                             clubb_l_upwind_xpyp_ta, clubb_l_upwind_xm_ma, clubb_l_rtm_nudge, &
                             clubb_l_tke_aniso, clubb_l_vert_avg_closure, clubb_l_trapezoidal_rule_zt, &
                             clubb_l_trapezoidal_rule_zm, clubb_l_call_pdf_closure_twice, &
                             clubb_l_standard_term_ta, clubb_l_partial_upwind_wp3, &
                             clubb_l_godunov_upwind_wpxp_ta, clubb_l_godunov_upwind_xpyp_ta, &
                             clubb_l_use_cloud_cover, clubb_l_diagnose_correlations, clubb_l_calc_w_corr, &
                             clubb_l_const_Nc_in_cloud, clubb_l_fix_w_chi_eta_correlations, &
                             clubb_l_stability_correct_tau_zm, clubb_l_damp_wp2_using_em, &
                             clubb_l_Lscale_plume_centered, clubb_l_diag_Lscale_from_tau, &
                             clubb_l_use_C7_Richardson, clubb_l_use_C11_Richardson, &
                             clubb_l_use_shear_Richardson, clubb_l_brunt_vaisala_freq_moist, &
                             clubb_l_use_thvm_in_bv_freq, clubb_l_rcm_supersat_adj, &
                             clubb_l_damp_wp3_Skw_squared, clubb_l_prescribed_avg_deltaz, &
                             clubb_l_lmm_stepping, clubb_l_e3sm_config, clubb_l_vary_convect_depth, &
                             clubb_l_use_tke_in_wp3_pr_turb_term, clubb_l_use_tke_in_wp2_wp3_K_dfsn, &
                             clubb_l_smooth_Heaviside_tau_wpxp, clubb_l_enable_relaxed_clipping, &
                             clubb_l_mono_flux_lim_thlm, clubb_l_mono_flux_lim_rtm, &
                             clubb_l_mono_flux_lim_um, clubb_l_mono_flux_lim_vm, &
                             clubb_l_mono_flux_lim_spikefix, clubb_l_add_dycore_grid, do_clubb_mf, &
                             clubb_mf_nup, clubb_mf_up_ndt, clubb_mf_cp_ndt, errmsg, errflg)

    integer, intent(in) :: pcols
    integer, intent(in) :: pver
    integer, intent(in) :: pverp
    integer, intent(in) :: pcnst
    logical, intent(in) :: masterproc
    integer, intent(in) :: iulog
    integer, intent(in) :: sclr_dim
    integer, intent(in) :: hydromet_dim
    integer, intent(in) :: nzt_clubb
    integer, intent(in) :: nzm_clubb
    logical, intent(in) :: l_implemented
    logical, intent(in) :: l_input_fields
    logical, intent(in) :: clubb_l_do_expldiff_rtm_thlm
    logical, intent(in) :: cnst_ndropmixed(:)
    character(len=16), intent(in) :: subcol_scheme
    character(len=30), intent(in) :: clubb_vars_zt(:)
    character(len=30), intent(in) :: clubb_vars_zm(:)
    character(len=30), intent(in) :: clubb_vars_sfc(:)
    character(len=30), intent(in) :: clubb_vars_rad_zt(:)
    character(len=30), intent(in) :: clubb_vars_rad_zm(:)
    integer, intent(inout) :: edsclr_dim
    real(kind_phys), intent(inout) :: clubb_C2rtthl
    real(kind_phys), intent(inout) :: clubb_C8
    real(kind_phys), intent(inout) :: clubb_c11
    real(kind_phys), intent(inout) :: clubb_c11b
    real(kind_phys), intent(inout) :: clubb_c14
    real(kind_phys), intent(inout) :: clubb_C_wp3_pr_turb
    real(kind_phys), intent(inout) :: clubb_c_K10
    real(kind_phys), intent(inout) :: clubb_mult_coef
    real(kind_phys), intent(inout) :: clubb_Skw_denom_coef
    real(kind_phys), intent(inout) :: clubb_C2rt
    real(kind_phys), intent(inout) :: clubb_C2thl
    real(kind_phys), intent(inout) :: clubb_beta
    real(kind_phys), intent(inout) :: clubb_c6rt
    real(kind_phys), intent(inout) :: clubb_c6rtb
    real(kind_phys), intent(inout) :: clubb_c6rtc
    real(kind_phys), intent(inout) :: clubb_c6thl
    real(kind_phys), intent(inout) :: clubb_c6thlb
    real(kind_phys), intent(inout) :: clubb_c6thlc
    real(kind_phys), intent(inout) :: clubb_wpxp_L_thresh
    real(kind_phys), intent(inout) :: clubb_C7
    real(kind_phys), intent(inout) :: clubb_C7b
    real(kind_phys), intent(inout) :: clubb_gamma_coef
    real(kind_phys), intent(inout) :: clubb_c_K10h
    real(kind_phys), intent(inout) :: clubb_lambda0_stability_coef
    real(kind_phys), intent(inout) :: clubb_lmin_coef
    real(kind_phys), intent(inout) :: clubb_C8b
    real(kind_phys), intent(inout) :: clubb_skw_max_mag
    real(kind_phys), intent(inout) :: clubb_C1
    real(kind_phys), intent(inout) :: clubb_C1b
    real(kind_phys), intent(inout) :: clubb_gamma_coefb
    real(kind_phys), intent(inout) :: clubb_up2_sfc_coef
    real(kind_phys), intent(inout) :: clubb_C4
    real(kind_phys), intent(inout) :: clubb_C_uu_shr
    real(kind_phys), intent(inout) :: clubb_C_uu_buoy
    real(kind_phys), intent(inout) :: clubb_c_K1
    real(kind_phys), intent(inout) :: clubb_c_K2
    real(kind_phys), intent(inout) :: clubb_nu2
    real(kind_phys), intent(inout) :: clubb_c_K8
    real(kind_phys), intent(inout) :: clubb_c_K9
    real(kind_phys), intent(inout) :: clubb_nu9
    real(kind_phys), intent(inout) :: clubb_C_wp2_splat
    real(kind_phys), intent(inout) :: clubb_C_invrs_tau_bkgnd
    real(kind_phys), intent(inout) :: clubb_C_invrs_tau_sfc
    real(kind_phys), intent(inout) :: clubb_C_invrs_tau_shear
    real(kind_phys), intent(inout) :: clubb_C_invrs_tau_N2
    real(kind_phys), intent(inout) :: clubb_C_invrs_tau_N2_wp2
    real(kind_phys), intent(inout) :: clubb_C_invrs_tau_N2_xp2
    real(kind_phys), intent(inout) :: clubb_C_invrs_tau_N2_wpxp
    real(kind_phys), intent(inout) :: clubb_C_invrs_tau_N2_clear_wp3
    real(kind_phys), intent(inout) :: clubb_bv_efold
    real(kind_phys), intent(inout) :: clubb_wpxp_Ri_exp
    real(kind_phys), intent(inout) :: clubb_z_displace
    logical, intent(inout) :: lq(:)
    logical, intent(in) :: clubb_history
    logical, intent(in) :: clubb_rad_history
    integer, intent(in) :: clubb_ipdf_call_placement
    integer, intent(in) :: clubb_penta_solve_method
    integer, intent(in) :: clubb_tridiag_solve_method
    integer, intent(in) :: clubb_grid_remap_method
    integer, intent(in) :: clubb_grid_adapt_in_time_method
    integer, intent(in) :: clubb_fill_holes_type
    logical, intent(in) :: clubb_l_use_precip_frac
    logical, intent(in) :: clubb_l_predict_upwp_vpwp
    logical, intent(in) :: clubb_l_ho_nontrad_coriolis
    logical, intent(in) :: clubb_l_ho_trad_coriolis
    logical, intent(in) :: clubb_l_min_wp2_from_corr_wx
    logical, intent(in) :: clubb_l_min_xp2_from_corr_wx
    logical, intent(in) :: clubb_l_C2_cloud_frac
    logical, intent(in) :: clubb_l_diffuse_rtm_and_thlm
    logical, intent(in) :: clubb_l_stability_correct_Kh_N2_zm
    logical, intent(in) :: clubb_l_calc_thlp2_rad
    logical, intent(in) :: clubb_l_upwind_xpyp_ta
    logical, intent(in) :: clubb_l_upwind_xm_ma
    logical, intent(in) :: clubb_l_rtm_nudge
    logical, intent(in) :: clubb_l_tke_aniso
    logical, intent(in) :: clubb_l_vert_avg_closure
    logical, intent(in) :: clubb_l_trapezoidal_rule_zt
    logical, intent(in) :: clubb_l_trapezoidal_rule_zm
    logical, intent(in) :: clubb_l_call_pdf_closure_twice
    logical, intent(in) :: clubb_l_standard_term_ta
    logical, intent(in) :: clubb_l_partial_upwind_wp3
    logical, intent(in) :: clubb_l_godunov_upwind_wpxp_ta
    logical, intent(in) :: clubb_l_godunov_upwind_xpyp_ta
    logical, intent(in) :: clubb_l_use_cloud_cover
    logical, intent(in) :: clubb_l_diagnose_correlations
    logical, intent(in) :: clubb_l_calc_w_corr
    logical, intent(in) :: clubb_l_const_Nc_in_cloud
    logical, intent(in) :: clubb_l_fix_w_chi_eta_correlations
    logical, intent(in) :: clubb_l_stability_correct_tau_zm
    logical, intent(in) :: clubb_l_damp_wp2_using_em
    logical, intent(in) :: clubb_l_Lscale_plume_centered
    logical, intent(in) :: clubb_l_diag_Lscale_from_tau
    logical, intent(in) :: clubb_l_use_C7_Richardson
    logical, intent(in) :: clubb_l_use_C11_Richardson
    logical, intent(in) :: clubb_l_use_shear_Richardson
    logical, intent(in) :: clubb_l_brunt_vaisala_freq_moist
    logical, intent(in) :: clubb_l_use_thvm_in_bv_freq
    logical, intent(in) :: clubb_l_rcm_supersat_adj
    logical, intent(in) :: clubb_l_damp_wp3_Skw_squared
    logical, intent(in) :: clubb_l_prescribed_avg_deltaz
    logical, intent(in) :: clubb_l_lmm_stepping
    logical, intent(in) :: clubb_l_e3sm_config
    logical, intent(in) :: clubb_l_vary_convect_depth
    logical, intent(in) :: clubb_l_use_tke_in_wp3_pr_turb_term
    logical, intent(in) :: clubb_l_use_tke_in_wp2_wp3_K_dfsn
    logical, intent(in) :: clubb_l_smooth_Heaviside_tau_wpxp
    logical, intent(in) :: clubb_l_enable_relaxed_clipping
    logical, intent(in) :: clubb_l_mono_flux_lim_thlm
    logical, intent(in) :: clubb_l_mono_flux_lim_rtm
    logical, intent(in) :: clubb_l_mono_flux_lim_um
    logical, intent(in) :: clubb_l_mono_flux_lim_vm
    logical, intent(in) :: clubb_l_mono_flux_lim_spikefix
    logical, intent(in) :: clubb_l_add_dycore_grid
    logical, intent(in) :: do_clubb_mf
    integer, intent(in) :: clubb_mf_nup
    integer, intent(in) :: clubb_mf_up_ndt
    integer, intent(in) :: clubb_mf_cp_ndt
    character(len=*), intent(out) :: errmsg
    integer, intent(out) :: errflg

    ! Local copies of the CLUBB configuration flags
    integer :: &
      iiPDF_type, &
      ipdf_call_placement, &
      penta_solve_method, &
      tridiag_solve_method, &
      saturation_formula, &
      grid_remap_method, &
      grid_adapt_in_time_method, &
      fill_holes_type
    logical :: &
      l_use_precip_frac, &
      l_predict_upwp_vpwp, &
      l_ho_nontrad_coriolis, &
      l_ho_trad_coriolis, &
      l_min_wp2_from_corr_wx, &
      l_min_xp2_from_corr_wx, &
      l_C2_cloud_frac, &
      l_diffuse_rtm_and_thlm, &
      l_stability_correct_Kh_N2_zm, &
      l_calc_thlp2_rad, &
      l_upwind_xpyp_ta, &
      l_upwind_xm_ma, &
      l_uv_nudge, &
      l_rtm_nudge, &
      l_tke_aniso, &
      l_vert_avg_closure, &
      l_trapezoidal_rule_zt, &
      l_trapezoidal_rule_zm, &
      l_call_pdf_closure_twice, &
      l_standard_term_ta, &
      l_partial_upwind_wp3, &
      l_godunov_upwind_wpxp_ta, &
      l_godunov_upwind_xpyp_ta, &
      l_use_cloud_cover, &
      l_diagnose_correlations, &
      l_calc_w_corr, &
      l_const_Nc_in_cloud, &
      l_fix_w_chi_eta_correlations, &
      l_stability_correct_tau_zm, &
      l_damp_wp2_using_em, &
      l_do_expldiff_rtm_thlm, &
      l_Lscale_plume_centered, &
      l_diag_Lscale_from_tau, &
      l_use_C7_Richardson, &
      l_use_C11_Richardson, &
      l_use_shear_Richardson, &
      l_brunt_vaisala_freq_moist, &
      l_use_thvm_in_bv_freq, &
      l_rcm_supersat_adj, &
      l_damp_wp3_Skw_squared, &
      l_prescribed_avg_deltaz, &
      l_lmm_stepping, &
      l_e3sm_config, &
      l_vary_convect_depth, &
      l_use_tke_in_wp3_pr_turb_term, &
      l_use_tke_in_wp2_wp3_K_dfsn, &
      l_use_wp3_lim_with_smth_Heaviside, &
      l_smooth_Heaviside_tau_wpxp, &
      l_modify_limiters_for_cnvg_test, &
      l_enable_relaxed_clipping, &
      l_linearize_pbl_winds, &
      l_mono_flux_lim_thlm, &
      l_mono_flux_lim_rtm, &
      l_mono_flux_lim_um, &
      l_mono_flux_lim_vm, &
      l_mono_flux_lim_spikefix, &
      l_host_applies_sfc_fluxes, &
      l_wp2_fill_holes_tke, &
      l_add_dycore_grid

    integer :: ierr

    errmsg = ''
    errflg = 0

    ! -------------------------------------------------------------------------
    ! Configuration flags (CAM: clubb_readnl). Start from the CLUBB library
    ! defaults, then override the flags that CAM sets from the clubb_params_nl
    ! namelist (clubb_ccpp_namelist.xml). Flags CAM does not expose in its
    ! namelist keep the CLUBB defaults, as in CAM.
    ! -------------------------------------------------------------------------
    call set_default_clubb_config_flags_api( &
         iiPDF_type=iiPDF_type, ipdf_call_placement=ipdf_call_placement,  &
         penta_solve_method=penta_solve_method, tridiag_solve_method=tridiag_solve_method,  &
         saturation_formula=saturation_formula, grid_remap_method=grid_remap_method,  &
         grid_adapt_in_time_method=grid_adapt_in_time_method, fill_holes_type=fill_holes_type,  &
         l_use_precip_frac=l_use_precip_frac, l_predict_upwp_vpwp=l_predict_upwp_vpwp,  &
         l_ho_nontrad_coriolis=l_ho_nontrad_coriolis, l_ho_trad_coriolis=l_ho_trad_coriolis,  &
         l_min_wp2_from_corr_wx=l_min_wp2_from_corr_wx,  &
         l_min_xp2_from_corr_wx=l_min_xp2_from_corr_wx, l_C2_cloud_frac=l_C2_cloud_frac,  &
         l_diffuse_rtm_and_thlm=l_diffuse_rtm_and_thlm,  &
         l_stability_correct_Kh_N2_zm=l_stability_correct_Kh_N2_zm,  &
         l_calc_thlp2_rad=l_calc_thlp2_rad, l_upwind_xpyp_ta=l_upwind_xpyp_ta,  &
         l_upwind_xm_ma=l_upwind_xm_ma, l_uv_nudge=l_uv_nudge, l_rtm_nudge=l_rtm_nudge,  &
         l_tke_aniso=l_tke_aniso, l_vert_avg_closure=l_vert_avg_closure,  &
         l_trapezoidal_rule_zt=l_trapezoidal_rule_zt, l_trapezoidal_rule_zm=l_trapezoidal_rule_zm,  &
         l_call_pdf_closure_twice=l_call_pdf_closure_twice, l_standard_term_ta=l_standard_term_ta,  &
         l_partial_upwind_wp3=l_partial_upwind_wp3,  &
         l_godunov_upwind_wpxp_ta=l_godunov_upwind_wpxp_ta,  &
         l_godunov_upwind_xpyp_ta=l_godunov_upwind_xpyp_ta, l_use_cloud_cover=l_use_cloud_cover,  &
         l_diagnose_correlations=l_diagnose_correlations, l_calc_w_corr=l_calc_w_corr,  &
         l_const_Nc_in_cloud=l_const_Nc_in_cloud,  &
         l_fix_w_chi_eta_correlations=l_fix_w_chi_eta_correlations,  &
         l_stability_correct_tau_zm=l_stability_correct_tau_zm,  &
         l_damp_wp2_using_em=l_damp_wp2_using_em, l_do_expldiff_rtm_thlm=l_do_expldiff_rtm_thlm,  &
         l_Lscale_plume_centered=l_Lscale_plume_centered,  &
         l_diag_Lscale_from_tau=l_diag_Lscale_from_tau, l_use_C7_Richardson=l_use_C7_Richardson,  &
         l_use_C11_Richardson=l_use_C11_Richardson, l_use_shear_Richardson=l_use_shear_Richardson,  &
         l_brunt_vaisala_freq_moist=l_brunt_vaisala_freq_moist,  &
         l_use_thvm_in_bv_freq=l_use_thvm_in_bv_freq, l_rcm_supersat_adj=l_rcm_supersat_adj,  &
         l_damp_wp3_Skw_squared=l_damp_wp3_Skw_squared,  &
         l_prescribed_avg_deltaz=l_prescribed_avg_deltaz, l_lmm_stepping=l_lmm_stepping,  &
         l_e3sm_config=l_e3sm_config, l_vary_convect_depth=l_vary_convect_depth,  &
         l_use_tke_in_wp3_pr_turb_term=l_use_tke_in_wp3_pr_turb_term,  &
         l_use_tke_in_wp2_wp3_K_dfsn=l_use_tke_in_wp2_wp3_K_dfsn,  &
         l_use_wp3_lim_with_smth_Heaviside=l_use_wp3_lim_with_smth_Heaviside,  &
         l_smooth_Heaviside_tau_wpxp=l_smooth_Heaviside_tau_wpxp,  &
         l_modify_limiters_for_cnvg_test=l_modify_limiters_for_cnvg_test,  &
         l_enable_relaxed_clipping=l_enable_relaxed_clipping,  &
         l_linearize_pbl_winds=l_linearize_pbl_winds, l_mono_flux_lim_thlm=l_mono_flux_lim_thlm,  &
         l_mono_flux_lim_rtm=l_mono_flux_lim_rtm, l_mono_flux_lim_um=l_mono_flux_lim_um,  &
         l_mono_flux_lim_vm=l_mono_flux_lim_vm, l_mono_flux_lim_spikefix=l_mono_flux_lim_spikefix,  &
         l_host_applies_sfc_fluxes=l_host_applies_sfc_fluxes,  &
         l_wp2_fill_holes_tke=l_wp2_fill_holes_tke, l_add_dycore_grid=l_add_dycore_grid )

    ! Namelist overrides
    ipdf_call_placement = clubb_ipdf_call_placement
    penta_solve_method = clubb_penta_solve_method
    tridiag_solve_method = clubb_tridiag_solve_method
    grid_remap_method = clubb_grid_remap_method
    grid_adapt_in_time_method = clubb_grid_adapt_in_time_method
    fill_holes_type = clubb_fill_holes_type
    l_use_precip_frac = clubb_l_use_precip_frac
    l_predict_upwp_vpwp = clubb_l_predict_upwp_vpwp
    l_ho_nontrad_coriolis = clubb_l_ho_nontrad_coriolis
    l_ho_trad_coriolis = clubb_l_ho_trad_coriolis
    l_min_wp2_from_corr_wx = clubb_l_min_wp2_from_corr_wx
    l_min_xp2_from_corr_wx = clubb_l_min_xp2_from_corr_wx
    l_C2_cloud_frac = clubb_l_C2_cloud_frac
    l_diffuse_rtm_and_thlm = clubb_l_diffuse_rtm_and_thlm
    l_stability_correct_Kh_N2_zm = clubb_l_stability_correct_Kh_N2_zm
    l_calc_thlp2_rad = clubb_l_calc_thlp2_rad
    l_upwind_xpyp_ta = clubb_l_upwind_xpyp_ta
    l_upwind_xm_ma = clubb_l_upwind_xm_ma
    l_rtm_nudge = clubb_l_rtm_nudge
    l_tke_aniso = clubb_l_tke_aniso
    l_vert_avg_closure = clubb_l_vert_avg_closure
    l_trapezoidal_rule_zt = clubb_l_trapezoidal_rule_zt
    l_trapezoidal_rule_zm = clubb_l_trapezoidal_rule_zm
    l_call_pdf_closure_twice = clubb_l_call_pdf_closure_twice
    l_standard_term_ta = clubb_l_standard_term_ta
    l_partial_upwind_wp3 = clubb_l_partial_upwind_wp3
    l_godunov_upwind_wpxp_ta = clubb_l_godunov_upwind_wpxp_ta
    l_godunov_upwind_xpyp_ta = clubb_l_godunov_upwind_xpyp_ta
    l_use_cloud_cover = clubb_l_use_cloud_cover
    l_diagnose_correlations = clubb_l_diagnose_correlations
    l_calc_w_corr = clubb_l_calc_w_corr
    l_const_Nc_in_cloud = clubb_l_const_Nc_in_cloud
    l_fix_w_chi_eta_correlations = clubb_l_fix_w_chi_eta_correlations
    l_stability_correct_tau_zm = clubb_l_stability_correct_tau_zm
    l_damp_wp2_using_em = clubb_l_damp_wp2_using_em
    l_do_expldiff_rtm_thlm = clubb_l_do_expldiff_rtm_thlm
    l_Lscale_plume_centered = clubb_l_Lscale_plume_centered
    l_diag_Lscale_from_tau = clubb_l_diag_Lscale_from_tau
    l_use_C7_Richardson = clubb_l_use_C7_Richardson
    l_use_C11_Richardson = clubb_l_use_C11_Richardson
    l_use_shear_Richardson = clubb_l_use_shear_Richardson
    l_brunt_vaisala_freq_moist = clubb_l_brunt_vaisala_freq_moist
    l_use_thvm_in_bv_freq = clubb_l_use_thvm_in_bv_freq
    l_rcm_supersat_adj = clubb_l_rcm_supersat_adj
    l_damp_wp3_Skw_squared = clubb_l_damp_wp3_Skw_squared
    l_prescribed_avg_deltaz = clubb_l_prescribed_avg_deltaz
    l_lmm_stepping = clubb_l_lmm_stepping
    l_e3sm_config = clubb_l_e3sm_config
    l_vary_convect_depth = clubb_l_vary_convect_depth
    l_use_tke_in_wp3_pr_turb_term = clubb_l_use_tke_in_wp3_pr_turb_term
    l_use_tke_in_wp2_wp3_K_dfsn = clubb_l_use_tke_in_wp2_wp3_K_dfsn
    l_smooth_Heaviside_tau_wpxp = clubb_l_smooth_Heaviside_tau_wpxp
    l_enable_relaxed_clipping = clubb_l_enable_relaxed_clipping
    l_mono_flux_lim_thlm = clubb_l_mono_flux_lim_thlm
    l_mono_flux_lim_rtm = clubb_l_mono_flux_lim_rtm
    l_mono_flux_lim_um = clubb_l_mono_flux_lim_um
    l_mono_flux_lim_vm = clubb_l_mono_flux_lim_vm
    l_mono_flux_lim_spikefix = clubb_l_mono_flux_lim_spikefix
    l_add_dycore_grid = clubb_l_add_dycore_grid

    call initialize_clubb_config_flags_type_api( &
         iiPDF_type=iiPDF_type, ipdf_call_placement=ipdf_call_placement,  &
         penta_solve_method=penta_solve_method, tridiag_solve_method=tridiag_solve_method,  &
         saturation_formula=saturation_formula, grid_remap_method=grid_remap_method,  &
         grid_adapt_in_time_method=grid_adapt_in_time_method, fill_holes_type=fill_holes_type,  &
         l_use_precip_frac=l_use_precip_frac, l_predict_upwp_vpwp=l_predict_upwp_vpwp,  &
         l_ho_nontrad_coriolis=l_ho_nontrad_coriolis, l_ho_trad_coriolis=l_ho_trad_coriolis,  &
         l_min_wp2_from_corr_wx=l_min_wp2_from_corr_wx,  &
         l_min_xp2_from_corr_wx=l_min_xp2_from_corr_wx, l_C2_cloud_frac=l_C2_cloud_frac,  &
         l_diffuse_rtm_and_thlm=l_diffuse_rtm_and_thlm,  &
         l_stability_correct_Kh_N2_zm=l_stability_correct_Kh_N2_zm,  &
         l_calc_thlp2_rad=l_calc_thlp2_rad, l_upwind_xpyp_ta=l_upwind_xpyp_ta,  &
         l_upwind_xm_ma=l_upwind_xm_ma, l_uv_nudge=l_uv_nudge, l_rtm_nudge=l_rtm_nudge,  &
         l_tke_aniso=l_tke_aniso, l_vert_avg_closure=l_vert_avg_closure,  &
         l_trapezoidal_rule_zt=l_trapezoidal_rule_zt, l_trapezoidal_rule_zm=l_trapezoidal_rule_zm,  &
         l_call_pdf_closure_twice=l_call_pdf_closure_twice, l_standard_term_ta=l_standard_term_ta,  &
         l_partial_upwind_wp3=l_partial_upwind_wp3,  &
         l_godunov_upwind_wpxp_ta=l_godunov_upwind_wpxp_ta,  &
         l_godunov_upwind_xpyp_ta=l_godunov_upwind_xpyp_ta, l_use_cloud_cover=l_use_cloud_cover,  &
         l_diagnose_correlations=l_diagnose_correlations, l_calc_w_corr=l_calc_w_corr,  &
         l_const_Nc_in_cloud=l_const_Nc_in_cloud,  &
         l_fix_w_chi_eta_correlations=l_fix_w_chi_eta_correlations,  &
         l_stability_correct_tau_zm=l_stability_correct_tau_zm,  &
         l_damp_wp2_using_em=l_damp_wp2_using_em, l_do_expldiff_rtm_thlm=l_do_expldiff_rtm_thlm,  &
         l_Lscale_plume_centered=l_Lscale_plume_centered,  &
         l_diag_Lscale_from_tau=l_diag_Lscale_from_tau, l_use_C7_Richardson=l_use_C7_Richardson,  &
         l_use_C11_Richardson=l_use_C11_Richardson, l_use_shear_Richardson=l_use_shear_Richardson,  &
         l_brunt_vaisala_freq_moist=l_brunt_vaisala_freq_moist,  &
         l_use_thvm_in_bv_freq=l_use_thvm_in_bv_freq, l_rcm_supersat_adj=l_rcm_supersat_adj,  &
         l_damp_wp3_Skw_squared=l_damp_wp3_Skw_squared,  &
         l_prescribed_avg_deltaz=l_prescribed_avg_deltaz, l_lmm_stepping=l_lmm_stepping,  &
         l_e3sm_config=l_e3sm_config, l_vary_convect_depth=l_vary_convect_depth,  &
         l_use_tke_in_wp3_pr_turb_term=l_use_tke_in_wp3_pr_turb_term,  &
         l_use_tke_in_wp2_wp3_K_dfsn=l_use_tke_in_wp2_wp3_K_dfsn,  &
         l_use_wp3_lim_with_smth_Heaviside=l_use_wp3_lim_with_smth_Heaviside,  &
         l_smooth_Heaviside_tau_wpxp=l_smooth_Heaviside_tau_wpxp,  &
         l_modify_limiters_for_cnvg_test=l_modify_limiters_for_cnvg_test,  &
         l_enable_relaxed_clipping=l_enable_relaxed_clipping,  &
         l_linearize_pbl_winds=l_linearize_pbl_winds, l_mono_flux_lim_thlm=l_mono_flux_lim_thlm,  &
         l_mono_flux_lim_rtm=l_mono_flux_lim_rtm, l_mono_flux_lim_um=l_mono_flux_lim_um,  &
         l_mono_flux_lim_vm=l_mono_flux_lim_vm, l_mono_flux_lim_spikefix=l_mono_flux_lim_spikefix,  &
         l_host_applies_sfc_fluxes=l_host_applies_sfc_fluxes,  &
         l_wp2_fill_holes_tke=l_wp2_fill_holes_tke, l_add_dycore_grid=l_add_dycore_grid,  &
         clubb_config_flags=clubb_config_flags )

    ! -------------------------------------------------------------------------
    ! Stats switches (CAM: clubb_his_nl)
    ! -------------------------------------------------------------------------
    stats_metadata%l_stats            = clubb_history
    stats_metadata%l_output_rad_files = clubb_rad_history

    ! Per-column stats objects (CAM: module arrays dimensioned pcols)
    if (.not. allocated(stats_zt)) then
      allocate(stats_zt(pcols), stats_zm(pcols), stats_sfc(pcols), &
               stats_rad_zt(pcols), stats_rad_zm(pcols), stat=ierr)
      if (ierr /= 0) then
        errflg = 1
        errmsg = 'clubb_ccpp_init: failed to allocate CLUBB stats objects'
        return
      end if
    end if

    ! -------------------------------------------------------------------------
    ! CLUBB+MF state (CAM: pbuf fields from clubb_register_cam, or zero-size
    ! targets when do_clubb_mf is false). Initialized to zero.
    ! -------------------------------------------------------------------------
    mf_on  = do_clubb_mf
    mf_nup = clubb_mf_nup
    if (.not. allocated(ztopma)) then
      if (mf_on) then
        allocate(ztopmn(clubb_mf_up_ndt, pcols, clubb_mf_nup), stat=ierr)
        if (ierr /= 0) then
          errflg = 1
          errmsg = 'clubb_ccpp_init: failed to allocate ztopmn'
          return
        end if
        allocate(ztopma(pcols, clubb_mf_nup), stat=ierr)
        if (ierr /= 0) then
          errflg = 1
          errmsg = 'clubb_ccpp_init: failed to allocate ztopma'
          return
        end if
        allocate(ddcp(pcols, clubb_mf_nup), stat=ierr)
        if (ierr /= 0) then
          errflg = 1
          errmsg = 'clubb_ccpp_init: failed to allocate ddcp'
          return
        end if
        allocate(ddcpmn(clubb_mf_cp_ndt, pcols, clubb_mf_nup), stat=ierr)
        if (ierr /= 0) then
          errflg = 1
          errmsg = 'clubb_ccpp_init: failed to allocate ddcpmn'
          return
        end if
        allocate(cbm1(pcols), stat=ierr)
        if (ierr /= 0) then
          errflg = 1
          errmsg = 'clubb_ccpp_init: failed to allocate cbm1'
          return
        end if
        allocate(ztopm1_macmic(pcols, clubb_mf_nup), stat=ierr)
        if (ierr /= 0) then
          errflg = 1
          errmsg = 'clubb_ccpp_init: failed to allocate ztopm1_macmic'
          return
        end if
        allocate(ddcp_macmic(pcols, clubb_mf_nup), stat=ierr)
        if (ierr /= 0) then
          errflg = 1
          errmsg = 'clubb_ccpp_init: failed to allocate ddcp_macmic'
          return
        end if
        allocate(cbm1_macmic(pcols), stat=ierr)
        if (ierr /= 0) then
          errflg = 1
          errmsg = 'clubb_ccpp_init: failed to allocate cbm1_macmic'
          return
        end if
        allocate(s_mfup_macmic(pcols, nzm_clubb), stat=ierr)
        if (ierr /= 0) then
          errflg = 1
          errmsg = 'clubb_ccpp_init: failed to allocate s_mfup_macmic'
          return
        end if
        allocate(s_entup_macmic(pcols, nzm_clubb), stat=ierr)
        if (ierr /= 0) then
          errflg = 1
          errmsg = 'clubb_ccpp_init: failed to allocate s_entup_macmic'
          return
        end if
        allocate(s_detup_macmic(pcols, nzm_clubb), stat=ierr)
        if (ierr /= 0) then
          errflg = 1
          errmsg = 'clubb_ccpp_init: failed to allocate s_detup_macmic'
          return
        end if
        allocate(s_mfdn_macmic(pcols, nzm_clubb), stat=ierr)
        if (ierr /= 0) then
          errflg = 1
          errmsg = 'clubb_ccpp_init: failed to allocate s_mfdn_macmic'
          return
        end if
        allocate(s_entdn_macmic(pcols, nzm_clubb), stat=ierr)
        if (ierr /= 0) then
          errflg = 1
          errmsg = 'clubb_ccpp_init: failed to allocate s_entdn_macmic'
          return
        end if
        allocate(s_detdn_macmic(pcols, nzm_clubb), stat=ierr)
        if (ierr /= 0) then
          errflg = 1
          errmsg = 'clubb_ccpp_init: failed to allocate s_detdn_macmic'
          return
        end if
        allocate(s_awwup_macmic(pcols, nzm_clubb), stat=ierr)
        if (ierr /= 0) then
          errflg = 1
          errmsg = 'clubb_ccpp_init: failed to allocate s_awwup_macmic'
          return
        end if
        allocate(s_awup_macmic(pcols, nzm_clubb), stat=ierr)
        if (ierr /= 0) then
          errflg = 1
          errmsg = 'clubb_ccpp_init: failed to allocate s_awup_macmic'
          return
        end if
        allocate(mf_sqtac_macmic(pcols, nzt_clubb), stat=ierr)
        if (ierr /= 0) then
          errflg = 1
          errmsg = 'clubb_ccpp_init: failed to allocate mf_sqtac_macmic'
          return
        end if
        allocate(mf_sqtev_macmic(pcols, nzt_clubb), stat=ierr)
        if (ierr /= 0) then
          errflg = 1
          errmsg = 'clubb_ccpp_init: failed to allocate mf_sqtev_macmic'
          return
        end if
        allocate(mf_kctop_macmic(pcols), stat=ierr)
        if (ierr /= 0) then
          errflg = 1
          errmsg = 'clubb_ccpp_init: failed to allocate mf_kctop_macmic'
          return
        end if
        allocate(wup_gath(pcols, pver), stat=ierr)
        if (ierr /= 0) then
          errflg = 1
          errmsg = 'clubb_ccpp_init: failed to allocate wup_gath'
          return
        end if
      else
        allocate(ztopmn(0,0,0))
        allocate(ztopma(0,0))
        allocate(ddcp(0,0))
        allocate(ddcpmn(0,0,0))
        allocate(cbm1(0))
        allocate(ztopm1_macmic(0,0))
        allocate(ddcp_macmic(0,0))
        allocate(cbm1_macmic(0))
        allocate(s_mfup_macmic(0,0))
        allocate(s_entup_macmic(0,0))
        allocate(s_detup_macmic(0,0))
        allocate(s_mfdn_macmic(0,0))
        allocate(s_entdn_macmic(0,0))
        allocate(s_detdn_macmic(0,0))
        allocate(s_awwup_macmic(0,0))
        allocate(s_awup_macmic(0,0))
        allocate(mf_sqtac_macmic(0,0))
        allocate(mf_sqtev_macmic(0,0))
        allocate(mf_kctop_macmic(0))
        allocate(wup_gath(0,0))
      end if
      ztopmn = 0._kind_phys
      ztopma = 0._kind_phys
      ddcp = 0._kind_phys
      ddcpmn = 0._kind_phys
      cbm1 = 0._kind_phys
      ztopm1_macmic = 0._kind_phys
      ddcp_macmic = 0._kind_phys
      cbm1_macmic = 0._kind_phys
      s_mfup_macmic = 0._kind_phys
      s_entup_macmic = 0._kind_phys
      s_detup_macmic = 0._kind_phys
      s_mfdn_macmic = 0._kind_phys
      s_entdn_macmic = 0._kind_phys
      s_detdn_macmic = 0._kind_phys
      s_awwup_macmic = 0._kind_phys
      s_awup_macmic = 0._kind_phys
      mf_sqtac_macmic = 0._kind_phys
      mf_sqtev_macmic = 0._kind_phys
      mf_kctop_macmic = 0._kind_phys
      wup_gath = 0._kind_phys
    end if

    call clubb_setup_init( &
         pcols=pcols, pver=pver, pverp=pverp, pcnst=pcnst, masterproc=masterproc, iulog=iulog,  &
         sclr_dim=sclr_dim, hydromet_dim=hydromet_dim, nzt_clubb=nzt_clubb, nzm_clubb=nzm_clubb,  &
         l_implemented=l_implemented, l_input_fields=l_input_fields,  &
         clubb_l_do_expldiff_rtm_thlm=clubb_l_do_expldiff_rtm_thlm, cnst_ndropmixed=cnst_ndropmixed,  &
         subcol_scheme=subcol_scheme, clubb_vars_zt=clubb_vars_zt, clubb_vars_zm=clubb_vars_zm,  &
         clubb_vars_sfc=clubb_vars_sfc, clubb_vars_rad_zt=clubb_vars_rad_zt,  &
         clubb_vars_rad_zm=clubb_vars_rad_zm, edsclr_dim=edsclr_dim,  &
         clubb_params_single_col=clubb_params_single_col, out_zt=out_zt, out_zm=out_zm,  &
         out_sfc=out_sfc, out_radzt=out_radzt, out_radzm=out_radzm, clubb_C2rtthl=clubb_C2rtthl,  &
         clubb_C8=clubb_C8, clubb_c11=clubb_c11, clubb_c11b=clubb_c11b, clubb_c14=clubb_c14,  &
         clubb_C_wp3_pr_turb=clubb_C_wp3_pr_turb, clubb_c_K10=clubb_c_K10,  &
         clubb_mult_coef=clubb_mult_coef, clubb_Skw_denom_coef=clubb_Skw_denom_coef,  &
         clubb_C2rt=clubb_C2rt, clubb_C2thl=clubb_C2thl, clubb_beta=clubb_beta,  &
         clubb_c6rt=clubb_c6rt, clubb_c6rtb=clubb_c6rtb, clubb_c6rtc=clubb_c6rtc,  &
         clubb_c6thl=clubb_c6thl, clubb_c6thlb=clubb_c6thlb, clubb_c6thlc=clubb_c6thlc,  &
         clubb_wpxp_L_thresh=clubb_wpxp_L_thresh, clubb_C7=clubb_C7, clubb_C7b=clubb_C7b,  &
         clubb_gamma_coef=clubb_gamma_coef, clubb_c_K10h=clubb_c_K10h,  &
         clubb_lambda0_stability_coef=clubb_lambda0_stability_coef, clubb_lmin_coef=clubb_lmin_coef,  &
         clubb_C8b=clubb_C8b, clubb_skw_max_mag=clubb_skw_max_mag, clubb_C1=clubb_C1,  &
         clubb_C1b=clubb_C1b, clubb_gamma_coefb=clubb_gamma_coefb,  &
         clubb_up2_sfc_coef=clubb_up2_sfc_coef, clubb_C4=clubb_C4, clubb_C_uu_shr=clubb_C_uu_shr,  &
         clubb_C_uu_buoy=clubb_C_uu_buoy, clubb_c_K1=clubb_c_K1, clubb_c_K2=clubb_c_K2,  &
         clubb_nu2=clubb_nu2, clubb_c_K8=clubb_c_K8, clubb_c_K9=clubb_c_K9, clubb_nu9=clubb_nu9,  &
         clubb_C_wp2_splat=clubb_C_wp2_splat, clubb_C_invrs_tau_bkgnd=clubb_C_invrs_tau_bkgnd,  &
         clubb_C_invrs_tau_sfc=clubb_C_invrs_tau_sfc,  &
         clubb_C_invrs_tau_shear=clubb_C_invrs_tau_shear, clubb_C_invrs_tau_N2=clubb_C_invrs_tau_N2,  &
         clubb_C_invrs_tau_N2_wp2=clubb_C_invrs_tau_N2_wp2,  &
         clubb_C_invrs_tau_N2_xp2=clubb_C_invrs_tau_N2_xp2,  &
         clubb_C_invrs_tau_N2_wpxp=clubb_C_invrs_tau_N2_wpxp,  &
         clubb_C_invrs_tau_N2_clear_wp3=clubb_C_invrs_tau_N2_clear_wp3,  &
         clubb_bv_efold=clubb_bv_efold, clubb_wpxp_Ri_exp=clubb_wpxp_Ri_exp,  &
         clubb_z_displace=clubb_z_displace, lq=lq, stats_zt=stats_zt, stats_zm=stats_zm,  &
         stats_sfc=stats_sfc, stats_rad_zt=stats_rad_zt, stats_rad_zm=stats_rad_zm,  &
         stats_metadata=stats_metadata, hm_metadata=hm_metadata,  &
         clubb_config_flags=clubb_config_flags, sclr_idx=sclr_idx, errmsg=errmsg, errflg=errflg )

  end subroutine clubb_ccpp_init

  !-----------------------------------------------------------------------------

!> \section arg_table_clubb_ccpp_run Argument Table
!! \htmlinclude arg_table_clubb_ccpp_run.html
  subroutine clubb_ccpp_run(ncol, iam, nstep, lat, lon, hdtime, pver, pverp, pcnst, clubb_timestep, &
                            nzt_clubb, nzm_clubb, sclr_dim, edsclr_dim, hydromet_dim, clubb_do_adv, &
                            first_step, first_restart_step, single_column, scm_cambfb_mode, &
                            scm_clubb_iop_name, shr_const_karman, shr_const_pi, shr_const_g, omega_const, &
                            theta0, macmic_it, top_lev, rtpthlp_const, wpthlp_const, wprtp_const, sclr_tol, &
                            ts_nudge, rtm_min, rtm_nudge_max_altitude, wp3_const, cld_macmic_num_steps, &
                            cpair, cpairv, rair, inv_p0_clubb, rairv, zvir, latvap, latice, h2otrip, rga, &
                            clubb_rnevap_effic, do_cldcool, do_rainturb, l_implemented, grid_type, lq, &
                            deep_scheme, state_q, state_t, state_pmid, state_zm, state_phis, state_pdel, &
                            state_pdeldry, state_exner, state_pint, state_zi, state_omega, wsx, wsy, cflx, &
                            shf, landfrac, ts, tpert, clubb_l_ascending_grid, clubb_do_energyfix, ixq, &
                            ixcldliq, ixcldice, ixrtpthlp, ixwpthlp, ixwprtp, ixwp3, ixwp2, ixthlp2, &
                            ixrtp2, ixup2, ixvp2, clubb_l_intr_sfc_flux_smooth, apply_const, ztodtptr, u, &
                            v, s, wprcp, ptend_q, ptend_u, ptend_v, ptend_s, eleak, se_dis, rho_zm, rho_zt, &
                            exner, cloud_frac, zi_g, zt_g, grid_dx, grid_dy, thlm, rtm, um, vm, wm_zt, rcm, &
                            rcm_in_layer, wp2_pbuf, wp3_pbuf, wpthlp_pbuf, wprtp_pbuf, rtpthlp_pbuf, &
                            rtp2_pbuf, thlp2_pbuf, rtp3_pbuf, thlp3_pbuf, up2_pbuf, vp2_pbuf, up3_pbuf, &
                            vp3_pbuf, upwp_pbuf, vpwp_pbuf, wpthvp_pbuf, wp2thvp_pbuf, wp2up_pbuf, &
                            rtpthvp_pbuf, thlpthvp_pbuf, pdf_zm_w_1_pbuf, pdf_zm_w_2_pbuf, &
                            pdf_zm_varnce_w_1_pbuf, pdf_zm_varnce_w_2_pbuf, pdf_zm_mixt_frac_pbuf, &
                            wp2rtp_pbuf, wp2thlp_pbuf, uprcp_pbuf, vprcp_pbuf, rc_coef_zm_pbuf, wp4_pbuf, &
                            wpup2_pbuf, wpvp2_pbuf, wp2up2_pbuf, wp2vp2_pbuf, cld_pbuf, khzm_pbuf, &
                            pblh_pbuf, tke_pbuf, ice_supersat_frac_pbuf, relvar_pbuf, prer_evap_pbuf, &
                            qrl_pbuf, rtp2_mc_zt_pbuf, thlp2_mc_zt_pbuf, wprtp_mc_zt_pbuf, &
                            wpthlp_mc_zt_pbuf, rtpthlp_mc_zt_pbuf, ttend_clubb_pbuf, upwp_clubb_gw_pbuf, &
                            vpwp_clubb_gw_pbuf, thlp2_clubb_gw_pbuf, wpthlp_clubb_gw_pbuf, &
                            ttend_clubb_mc_pbuf, upwp_clubb_gw_mc_pbuf, vpwp_clubb_gw_mc_pbuf, &
                            thlp2_clubb_gw_mc_pbuf, wpthlp_clubb_gw_mc_pbuf, invrs_cpairv, clubbtop_pbuf, &
                            prec_dp_pbuf, snow_dp_pbuf, rprddp, evapcdp, mu, md, du, eu, ed, dpg, dsubcld, &
                            jt, maxg, ideep, mf_cloudfrac_output, mf_qc_output, errmsg, errflg)

    integer, intent(in) :: ncol
    integer, intent(in) :: iam
    integer, intent(in) :: nstep
    real(kind_phys), intent(in) :: lat(:)
    real(kind_phys), intent(in) :: lon(:)
    real(kind_phys), intent(in) :: hdtime
    integer, intent(in) :: pver
    integer, intent(in) :: pverp
    integer, intent(in) :: pcnst
    real(kind_phys), intent(in) :: clubb_timestep
    integer, intent(in) :: nzt_clubb
    integer, intent(in) :: nzm_clubb
    integer, intent(in) :: sclr_dim
    integer, intent(in) :: edsclr_dim
    integer, intent(in) :: hydromet_dim
    logical, intent(in) :: clubb_do_adv
    logical, intent(in) :: first_step
    logical, intent(in) :: first_restart_step
    logical, intent(in) :: single_column
    logical, intent(in) :: scm_cambfb_mode
    character(len=20), intent(in) :: scm_clubb_iop_name
    real(kind_phys), intent(in) :: shr_const_karman
    real(kind_phys), intent(in) :: shr_const_pi
    real(kind_phys), intent(in) :: shr_const_g
    real(kind_phys), intent(in) :: omega_const
    real(kind_phys), intent(in) :: theta0
    integer, intent(in) :: macmic_it
    integer, intent(in) :: top_lev
    real(kind_phys), intent(in) :: rtpthlp_const
    real(kind_phys), intent(in) :: wpthlp_const
    real(kind_phys), intent(in) :: wprtp_const
    real(kind_phys), intent(in) :: sclr_tol(:)
    real(kind_phys), intent(in) :: ts_nudge
    real(kind_phys), intent(in) :: rtm_min
    real(kind_phys), intent(in) :: rtm_nudge_max_altitude
    real(kind_phys), intent(in) :: wp3_const
    integer, intent(in) :: cld_macmic_num_steps
    real(kind_phys), intent(in) :: cpair
    real(kind_phys), intent(in) :: cpairv(:,:)
    real(kind_phys), intent(in) :: rair
    real(kind_phys), intent(in) :: inv_p0_clubb
    real(kind_phys), intent(in) :: rairv(:,:)
    real(kind_phys), intent(in) :: zvir
    real(kind_phys), intent(in) :: latvap
    real(kind_phys), intent(in) :: latice
    real(kind_phys), intent(in) :: h2otrip
    real(kind_phys), intent(in) :: rga
    real(kind_phys), intent(in) :: clubb_rnevap_effic
    logical, intent(in) :: do_cldcool
    logical, intent(in) :: do_rainturb
    logical, intent(in) :: l_implemented
    integer, intent(in) :: grid_type
    logical, intent(in) :: lq(:)
    character(len=16), intent(in) :: deep_scheme
    real(kind_phys), intent(in) :: state_q(:,:,:)
    real(kind_phys), intent(in) :: state_t(:,:)
    real(kind_phys), intent(in) :: state_pmid(:,:)
    real(kind_phys), intent(in) :: state_zm(:,:)
    real(kind_phys), intent(in) :: state_phis(:)
    real(kind_phys), intent(in) :: state_pdel(:,:)
    real(kind_phys), intent(in) :: state_pdeldry(:,:)
    real(kind_phys), intent(in) :: state_exner(:,:)
    real(kind_phys), intent(in) :: state_pint(:,:)
    real(kind_phys), intent(in) :: state_zi(:,:)
    real(kind_phys), intent(in) :: state_omega(:,:)
    real(kind_phys), intent(in) :: wsx(:)
    real(kind_phys), intent(in) :: wsy(:)
    real(kind_phys), intent(in) :: cflx(:,:)
    real(kind_phys), intent(in) :: shf(:)
    real(kind_phys), intent(in) :: landfrac(:)
    real(kind_phys), intent(in) :: ts(:)
    real(kind_phys), intent(inout) :: tpert(:)
    logical, intent(in) :: clubb_l_ascending_grid
    logical, intent(in) :: clubb_do_energyfix
    integer, intent(in) :: ixq
    integer, intent(in) :: ixcldliq
    integer, intent(in) :: ixcldice
    integer, intent(in) :: ixrtpthlp
    integer, intent(in) :: ixwpthlp
    integer, intent(in) :: ixwprtp
    integer, intent(in) :: ixwp3
    integer, intent(in) :: ixwp2
    integer, intent(in) :: ixthlp2
    integer, intent(in) :: ixrtp2
    integer, intent(in) :: ixup2
    integer, intent(in) :: ixvp2
    logical, intent(in) :: clubb_l_intr_sfc_flux_smooth
    real(kind_phys), intent(inout) :: apply_const
    real(kind_phys), intent(inout) :: ztodtptr
    real(kind_phys), intent(inout) :: u(:,:)
    real(kind_phys), intent(inout) :: v(:,:)
    real(kind_phys), intent(inout) :: s(:,:)
    real(kind_phys), intent(inout) :: wprcp(:,:)
    real(kind_phys), intent(inout) :: ptend_q(:,:,:)
    real(kind_phys), intent(inout) :: ptend_u(:,:)
    real(kind_phys), intent(inout) :: ptend_v(:,:)
    real(kind_phys), intent(inout) :: ptend_s(:,:)
    real(kind_phys), intent(inout) :: eleak(:)
    real(kind_phys), intent(inout) :: se_dis(:)
    real(kind_phys), intent(inout) :: rho_zm(:,:)
    real(kind_phys), intent(inout) :: rho_zt(:,:)
    real(kind_phys), intent(inout) :: exner(:,:)
    real(kind_phys), intent(inout) :: cloud_frac(:,:)
    real(kind_phys), intent(inout) :: zi_g(:,:)
    real(kind_phys), intent(inout) :: zt_g(:,:)
    real(kind_phys), intent(inout) :: grid_dx(:)
    real(kind_phys), intent(inout) :: grid_dy(:)
    real(kind_phys), intent(inout) :: thlm(:,:)
    real(kind_phys), intent(inout) :: rtm(:,:)
    real(kind_phys), intent(inout) :: um(:,:)
    real(kind_phys), intent(inout) :: vm(:,:)
    real(kind_phys), intent(inout) :: wm_zt(:,:)
    real(kind_phys), intent(inout) :: rcm(:,:)
    real(kind_phys), intent(inout) :: rcm_in_layer(:,:)
    real(kind_phys), intent(inout) :: wp2_pbuf(:,:)
    real(kind_phys), intent(inout) :: wp3_pbuf(:,:)
    real(kind_phys), intent(inout) :: wpthlp_pbuf(:,:)
    real(kind_phys), intent(inout) :: wprtp_pbuf(:,:)
    real(kind_phys), intent(inout) :: rtpthlp_pbuf(:,:)
    real(kind_phys), intent(inout) :: rtp2_pbuf(:,:)
    real(kind_phys), intent(inout) :: thlp2_pbuf(:,:)
    real(kind_phys), intent(inout) :: rtp3_pbuf(:,:)
    real(kind_phys), intent(inout) :: thlp3_pbuf(:,:)
    real(kind_phys), intent(inout) :: up2_pbuf(:,:)
    real(kind_phys), intent(inout) :: vp2_pbuf(:,:)
    real(kind_phys), intent(inout) :: up3_pbuf(:,:)
    real(kind_phys), intent(inout) :: vp3_pbuf(:,:)
    real(kind_phys), intent(inout) :: upwp_pbuf(:,:)
    real(kind_phys), intent(inout) :: vpwp_pbuf(:,:)
    real(kind_phys), intent(inout) :: wpthvp_pbuf(:,:)
    real(kind_phys), intent(inout) :: wp2thvp_pbuf(:,:)
    real(kind_phys), intent(inout) :: wp2up_pbuf(:,:)
    real(kind_phys), intent(inout) :: rtpthvp_pbuf(:,:)
    real(kind_phys), intent(inout) :: thlpthvp_pbuf(:,:)
    real(kind_phys), intent(inout) :: pdf_zm_w_1_pbuf(:,:)
    real(kind_phys), intent(inout) :: pdf_zm_w_2_pbuf(:,:)
    real(kind_phys), intent(inout) :: pdf_zm_varnce_w_1_pbuf(:,:)
    real(kind_phys), intent(inout) :: pdf_zm_varnce_w_2_pbuf(:,:)
    real(kind_phys), intent(inout) :: pdf_zm_mixt_frac_pbuf(:,:)
    real(kind_phys), intent(inout) :: wp2rtp_pbuf(:,:)
    real(kind_phys), intent(inout) :: wp2thlp_pbuf(:,:)
    real(kind_phys), intent(inout) :: uprcp_pbuf(:,:)
    real(kind_phys), intent(inout) :: vprcp_pbuf(:,:)
    real(kind_phys), intent(inout) :: rc_coef_zm_pbuf(:,:)
    real(kind_phys), intent(inout) :: wp4_pbuf(:,:)
    real(kind_phys), intent(inout) :: wpup2_pbuf(:,:)
    real(kind_phys), intent(inout) :: wpvp2_pbuf(:,:)
    real(kind_phys), intent(inout) :: wp2up2_pbuf(:,:)
    real(kind_phys), intent(inout) :: wp2vp2_pbuf(:,:)
    real(kind_phys), intent(inout) :: cld_pbuf(:,:)
    real(kind_phys), intent(inout) :: khzm_pbuf(:,:)
    real(kind_phys), intent(inout) :: pblh_pbuf(:)
    real(kind_phys), intent(inout) :: tke_pbuf(:,:)
    real(kind_phys), intent(inout) :: ice_supersat_frac_pbuf(:,:)
    real(kind_phys), intent(inout) :: relvar_pbuf(:,:)
    real(kind_phys), intent(inout) :: prer_evap_pbuf(:,:)
    real(kind_phys), intent(inout) :: qrl_pbuf(:,:)
    real(kind_phys), intent(inout) :: rtp2_mc_zt_pbuf(:,:)
    real(kind_phys), intent(inout) :: thlp2_mc_zt_pbuf(:,:)
    real(kind_phys), intent(inout) :: wprtp_mc_zt_pbuf(:,:)
    real(kind_phys), intent(inout) :: wpthlp_mc_zt_pbuf(:,:)
    real(kind_phys), intent(inout) :: rtpthlp_mc_zt_pbuf(:,:)
    real(kind_phys), intent(inout) :: ttend_clubb_pbuf(:,:)
    real(kind_phys), intent(inout) :: upwp_clubb_gw_pbuf(:,:)
    real(kind_phys), intent(inout) :: vpwp_clubb_gw_pbuf(:,:)
    real(kind_phys), intent(inout) :: thlp2_clubb_gw_pbuf(:,:)
    real(kind_phys), intent(inout) :: wpthlp_clubb_gw_pbuf(:,:)
    real(kind_phys), intent(inout) :: ttend_clubb_mc_pbuf(:,:)
    real(kind_phys), intent(inout) :: upwp_clubb_gw_mc_pbuf(:,:)
    real(kind_phys), intent(inout) :: vpwp_clubb_gw_mc_pbuf(:,:)
    real(kind_phys), intent(inout) :: thlp2_clubb_gw_mc_pbuf(:,:)
    real(kind_phys), intent(inout) :: wpthlp_clubb_gw_mc_pbuf(:,:)
    real(kind_phys), intent(inout) :: invrs_cpairv(:,:)
    integer, intent(inout) :: clubbtop_pbuf(:)
    real(kind_phys), intent(inout) :: prec_dp_pbuf(:)
    real(kind_phys), intent(inout) :: snow_dp_pbuf(:)
    real(kind_phys), intent(inout) :: rprddp(:,:)
    real(kind_phys), intent(inout) :: evapcdp(:,:)
    real(kind_phys), intent(inout) :: mu(:,:)
    real(kind_phys), intent(inout) :: md(:,:)
    real(kind_phys), intent(inout) :: du(:,:)
    real(kind_phys), intent(inout) :: eu(:,:)
    real(kind_phys), intent(inout) :: ed(:,:)
    real(kind_phys), intent(inout) :: dpg(:,:)
    real(kind_phys), intent(inout) :: dsubcld(:)
    integer, intent(inout) :: jt(:)
    integer, intent(inout) :: maxg(:)
    integer, intent(inout) :: ideep(:)
    real(kind_phys), intent(out) :: mf_cloudfrac_output(:,:)
    real(kind_phys), intent(out) :: mf_qc_output(:,:)
    character(len=*), intent(out) :: errmsg
    integer, intent(out) :: errflg

    ! CLUBB grid object. As in CAM's clubb_tend_cam this is a local that
    ! clubb1_run sets up on every call (allocatable components are freed on
    ! return).
    type(grid) :: gr

    ! CLUBB+MF work arrays (CAM: local arrays in clubb_tend_cam; besides history
    ! output, only mf_cloudfrac_output/mf_qc_output below are derived from them)
    real(kind_phys) :: mf_dry_a(ncol, nzm_clubb)
    real(kind_phys) :: mf_moist_a(ncol, nzm_clubb)
    real(kind_phys) :: mf_dry_w(ncol, nzm_clubb)
    real(kind_phys) :: mf_moist_w(ncol, nzm_clubb)
    real(kind_phys) :: mf_dry_qt(ncol, nzm_clubb)
    real(kind_phys) :: mf_moist_qt(ncol, nzm_clubb)
    real(kind_phys) :: mf_dry_thl(ncol, nzm_clubb)
    real(kind_phys) :: mf_moist_thl(ncol, nzm_clubb)
    real(kind_phys) :: mf_dry_u(ncol, nzm_clubb)
    real(kind_phys) :: mf_moist_u(ncol, nzm_clubb)
    real(kind_phys) :: mf_dry_v(ncol, nzm_clubb)
    real(kind_phys) :: mf_moist_v(ncol, nzm_clubb)
    real(kind_phys) :: mf_moist_qc(ncol, nzm_clubb)
    real(kind_phys) :: s_ae(ncol, nzm_clubb)
    real(kind_phys) :: s_aw(ncol, nzm_clubb)
    real(kind_phys) :: s_awthl(ncol, nzm_clubb)
    real(kind_phys) :: s_awqt(ncol, nzm_clubb)
    real(kind_phys) :: s_awu(ncol, nzm_clubb)
    real(kind_phys) :: s_awv(ncol, nzm_clubb)
    real(kind_phys) :: mf_thlflx(ncol, nzm_clubb)
    real(kind_phys) :: mf_qtflx(ncol, nzm_clubb)
    real(kind_phys) :: mf_ztop_nadv(ncol, mf_nup)
    real(kind_phys) :: mf_L0_nadv(ncol, mf_nup)
    real(kind_phys) :: mf_cape_nadv(ncol, mf_nup)
    real(kind_phys) :: max_cfl_nadv(ncol)
    real(kind_phys) :: mf_freq_nadv(ncol)
    real(kind_phys) :: s_aww(ncol, nzm_clubb)
    real(kind_phys) :: s_awthlup(ncol, nzm_clubb)
    real(kind_phys) :: s_awqtup(ncol, nzm_clubb)
    real(kind_phys) :: s_awuup(ncol, nzm_clubb)
    real(kind_phys) :: s_awvup(ncol, nzm_clubb)
    real(kind_phys) :: s_awthldn(ncol, nzm_clubb)
    real(kind_phys) :: s_awqtdn(ncol, nzm_clubb)
    real(kind_phys) :: s_awudn(ncol, nzm_clubb)
    real(kind_phys) :: s_awvdn(ncol, nzm_clubb)
    real(kind_phys) :: mf_precc(ncol, nzm_clubb)
    real(kind_phys) :: mf_thlflxup(ncol, nzm_clubb)
    real(kind_phys) :: mf_qtflxup(ncol, nzm_clubb)
    real(kind_phys) :: mf_uflxup(ncol, nzm_clubb)
    real(kind_phys) :: mf_vflxup(ncol, nzm_clubb)
    real(kind_phys) :: mf_thlflxdn(ncol, nzm_clubb)
    real(kind_phys) :: mf_qtflxdn(ncol, nzm_clubb)
    real(kind_phys) :: mf_uflxdn(ncol, nzm_clubb)
    real(kind_phys) :: mf_vflxdn(ncol, nzm_clubb)
    real(kind_phys) :: mf_uflx(ncol, nzm_clubb)
    real(kind_phys) :: mf_vflx(ncol, nzm_clubb)
    real(kind_phys) :: mf_thvflx(ncol, nzm_clubb)
    real(kind_phys) :: mf_rcm(ncol, nzm_clubb)
    real(kind_phys) :: mf_ent_nadv(ncol, nzm_clubb)
    real(kind_phys) :: mf_cloudfrac_zt(ncol, nzt_clubb)
    real(kind_phys) :: mf_qc_zt(ncol, nzt_clubb)
    real(kind_phys) :: mf_upa(ncol, nzm_clubb, mf_nup)
    real(kind_phys) :: mf_upw(ncol, nzm_clubb, mf_nup)
    real(kind_phys) :: mf_dnw(ncol, nzm_clubb, mf_nup)
    real(kind_phys) :: mf_upmf(ncol, nzm_clubb, mf_nup)
    real(kind_phys) :: mf_upqt(ncol, nzm_clubb, mf_nup)
    real(kind_phys) :: mf_dnqt(ncol, nzm_clubb, mf_nup)
    real(kind_phys) :: mf_upthl(ncol, nzm_clubb, mf_nup)
    real(kind_phys) :: mf_dnthl(ncol, nzm_clubb, mf_nup)
    real(kind_phys) :: mf_upthv(ncol, nzm_clubb, mf_nup)
    real(kind_phys) :: mf_upth(ncol, nzm_clubb, mf_nup)
    real(kind_phys) :: mf_upqc(ncol, nzm_clubb, mf_nup)
    real(kind_phys) :: mf_upbuoy(ncol, nzm_clubb, mf_nup)
    real(kind_phys) :: mf_updet(ncol, nzm_clubb, mf_nup)
    real(kind_phys) :: mf_upent(ncol, nzm_clubb, mf_nup)
    real(kind_phys) :: mf_thlforcup_nadv(ncol, nzt_clubb)
    real(kind_phys) :: mf_qtforcup_nadv(ncol, nzt_clubb)
    real(kind_phys) :: mf_thlforcdn_nadv(ncol, nzt_clubb)
    real(kind_phys) :: mf_qtforcdn_nadv(ncol, nzt_clubb)
    real(kind_phys) :: mf_thlforc_nadv(ncol, nzt_clubb)
    real(kind_phys) :: mf_qtforc_nadv(ncol, nzt_clubb)
    real(kind_phys) :: mf_sqtup(ncol, nzt_clubb)
    real(kind_phys) :: mf_sqtdn(ncol, nzt_clubb)

    integer :: k

    errmsg = ''
    errflg = 0

    mf_dry_a = 0._kind_phys
    mf_moist_a = 0._kind_phys
    mf_dry_w = 0._kind_phys
    mf_moist_w = 0._kind_phys
    mf_dry_qt = 0._kind_phys
    mf_moist_qt = 0._kind_phys
    mf_dry_thl = 0._kind_phys
    mf_moist_thl = 0._kind_phys
    mf_dry_u = 0._kind_phys
    mf_moist_u = 0._kind_phys
    mf_dry_v = 0._kind_phys
    mf_moist_v = 0._kind_phys
    mf_moist_qc = 0._kind_phys
    s_ae = 0._kind_phys
    s_aw = 0._kind_phys
    s_awthl = 0._kind_phys
    s_awqt = 0._kind_phys
    s_awu = 0._kind_phys
    s_awv = 0._kind_phys
    mf_thlflx = 0._kind_phys
    mf_qtflx = 0._kind_phys
    mf_ztop_nadv = 0._kind_phys
    mf_L0_nadv = 0._kind_phys
    mf_cape_nadv = 0._kind_phys
    max_cfl_nadv = 0._kind_phys
    mf_freq_nadv = 0._kind_phys
    s_aww = 0._kind_phys
    s_awthlup = 0._kind_phys
    s_awqtup = 0._kind_phys
    s_awuup = 0._kind_phys
    s_awvup = 0._kind_phys
    s_awthldn = 0._kind_phys
    s_awqtdn = 0._kind_phys
    s_awudn = 0._kind_phys
    s_awvdn = 0._kind_phys
    mf_precc = 0._kind_phys
    mf_thlflxup = 0._kind_phys
    mf_qtflxup = 0._kind_phys
    mf_uflxup = 0._kind_phys
    mf_vflxup = 0._kind_phys
    mf_thlflxdn = 0._kind_phys
    mf_qtflxdn = 0._kind_phys
    mf_uflxdn = 0._kind_phys
    mf_vflxdn = 0._kind_phys
    mf_uflx = 0._kind_phys
    mf_vflx = 0._kind_phys
    mf_thvflx = 0._kind_phys
    mf_rcm = 0._kind_phys
    mf_ent_nadv = 0._kind_phys
    mf_cloudfrac_zt = 0._kind_phys
    mf_qc_zt = 0._kind_phys
    mf_upa = 0._kind_phys
    mf_upw = 0._kind_phys
    mf_dnw = 0._kind_phys
    mf_upmf = 0._kind_phys
    mf_upqt = 0._kind_phys
    mf_dnqt = 0._kind_phys
    mf_upthl = 0._kind_phys
    mf_dnthl = 0._kind_phys
    mf_upthv = 0._kind_phys
    mf_upth = 0._kind_phys
    mf_upqc = 0._kind_phys
    mf_upbuoy = 0._kind_phys
    mf_updet = 0._kind_phys
    mf_upent = 0._kind_phys
    mf_thlforcup_nadv = 0._kind_phys
    mf_qtforcup_nadv = 0._kind_phys
    mf_thlforcdn_nadv = 0._kind_phys
    mf_qtforcdn_nadv = 0._kind_phys
    mf_thlforc_nadv = 0._kind_phys
    mf_qtforc_nadv = 0._kind_phys
    mf_sqtup = 0._kind_phys
    mf_sqtdn = 0._kind_phys

    ! Allocate pdf_params only if they aren't allocated already
    ! (CAM: clubb_tend_cam, before the call to clubb1_run).
    ! NOTE: sized by the first ncol seen; assumes ncol does not change between
    ! calls (true for CAM-SIMA's single-block run phase).
    if ( .not. allocated(pdf_params%mixt_frac) ) then
      call init_pdf_params_api( nzt_clubb, ncol, pdf_params )
    end if

    ! pdf_params_zm are only used if l_call_pdf_closure_twice=.true.
    if ( clubb_config_flags%l_call_pdf_closure_twice ) then
      if ( .not. allocated(pdf_params_zm%mixt_frac) ) then
        call init_pdf_params_api( nzm_clubb, ncol, pdf_params_zm )
      end if
    end if

    ! pdf_implicit_coefs_terms are only used if iiPDF_type = iiPDF_new or iiPDF_new_hybrid
    if ( clubb_config_flags%iiPDF_type == iiPDF_new        .or. &
         clubb_config_flags%iiPDF_type == iiPDF_new_hybrid      ) then
      if ( .not. allocated(pdf_implicit_coefs_terms%coef_wp4_implicit) ) then
        call init_pdf_implicit_coefs_terms_api( nzt_clubb, ncol, sclr_dim, &
                                                pdf_implicit_coefs_terms )
      end if
    end if

    call clubb1_run( &
         ncol=ncol, iam=iam, nstep=nstep, lat=lat, lon=lon, hdtime=hdtime, pver=pver, pverp=pverp,  &
         pcnst=pcnst, clubb_timestep=clubb_timestep, nzt_clubb=nzt_clubb, nzm_clubb=nzm_clubb,  &
         sclr_dim=sclr_dim, edsclr_dim=edsclr_dim, hydromet_dim=hydromet_dim,  &
         stats_metadata=stats_metadata, hm_metadata=hm_metadata, clubb_do_adv=clubb_do_adv,  &
         first_step=first_step, first_restart_step=first_restart_step, single_column=single_column,  &
         scm_cambfb_mode=scm_cambfb_mode, scm_clubb_iop_name=scm_clubb_iop_name,  &
         shr_const_karman=shr_const_karman, shr_const_pi=shr_const_pi, shr_const_g=shr_const_g,  &
         omega_const=omega_const, theta0=theta0, macmic_it=macmic_it, top_lev=top_lev,  &
         rtpthlp_const=rtpthlp_const, wpthlp_const=wpthlp_const, wprtp_const=wprtp_const,  &
         sclr_tol=sclr_tol, ts_nudge=ts_nudge, rtm_min=rtm_min,  &
         rtm_nudge_max_altitude=rtm_nudge_max_altitude, wp3_const=wp3_const,  &
         cld_macmic_num_steps=cld_macmic_num_steps, clubb_params_single_col=clubb_params_single_col,  &
         cpair=cpair, cpairv=cpairv, rair=rair, inv_p0_clubb=inv_p0_clubb, rairv=rairv, zvir=zvir,  &
         latvap=latvap, latice=latice, h2otrip=h2otrip, rga=rga, gravit=shr_const_g,  &
         clubb_rnevap_effic=clubb_rnevap_effic, do_cldcool=do_cldcool, do_rainturb=do_rainturb,  &
         l_implemented=l_implemented, grid_type=grid_type, lq=lq, deep_scheme=deep_scheme,  &
         state_q=state_q, state_t=state_t, state_pmid=state_pmid, state_zm=state_zm,  &
         state_phis=state_phis, state_pdel=state_pdel, state_pdeldry=state_pdeldry,  &
         state_exner=state_exner, state_pint=state_pint, state_zi=state_zi, state_omega=state_omega,  &
         wsx=wsx, wsy=wsy, cflx=cflx, shf=shf, landfrac=landfrac, ts=ts, tpert=tpert,  &
         sclr_idx=sclr_idx, clubb_l_ascending_grid=clubb_l_ascending_grid,  &
         clubb_do_energyfix=clubb_do_energyfix, ixq=ixq, ixcldliq=ixcldliq, ixcldice=ixcldice,  &
         ixrtpthlp=ixrtpthlp, ixwpthlp=ixwpthlp, ixwprtp=ixwprtp, ixwp3=ixwp3, ixwp2=ixwp2,  &
         ixthlp2=ixthlp2, ixrtp2=ixrtp2, ixup2=ixup2, ixvp2=ixvp2,  &
         clubb_l_intr_sfc_flux_smooth=clubb_l_intr_sfc_flux_smooth,  &
         clubb_config_flags=clubb_config_flags, apply_const=apply_const, gr=gr, ztodtptr=ztodtptr,  &
         u=u, v=v, s=s, wprcp=wprcp, ptend_q=ptend_q, ptend_u=ptend_u, ptend_v=ptend_v,  &
         ptend_s=ptend_s, pdf_params_chnk=pdf_params, pdf_params_zm_chnk=pdf_params_zm,  &
         pdf_implicit_coefs_terms_chnk=pdf_implicit_coefs_terms, eleak=eleak, se_dis=se_dis,  &
         rho_zm=rho_zm, rho_zt=rho_zt, exner=exner, cloud_frac=cloud_frac, zi_g=zi_g, zt_g=zt_g,  &
         grid_dx=grid_dx, grid_dy=grid_dy, mf_dry_a=mf_dry_a, mf_moist_a=mf_moist_a,  &
         mf_dry_w=mf_dry_w, mf_moist_w=mf_moist_w, mf_dry_qt=mf_dry_qt, mf_moist_qt=mf_moist_qt,  &
         mf_dry_thl=mf_dry_thl, mf_moist_thl=mf_moist_thl, mf_dry_u=mf_dry_u, mf_moist_u=mf_moist_u,  &
         mf_dry_v=mf_dry_v, mf_moist_v=mf_moist_v, mf_moist_qc=mf_moist_qc, s_ae=s_ae, s_aw=s_aw,  &
         s_awthl=s_awthl, s_awqt=s_awqt, s_awu=s_awu, s_awv=s_awv, mf_thlflx=mf_thlflx,  &
         mf_qtflx=mf_qtflx, ztopm1_macmic=ztopm1_macmic, ddcp=ddcp, ddcp_macmic=ddcp_macmic,  &
         cbm1=cbm1, cbm1_macmic=cbm1_macmic, thlm=thlm, rtm=rtm, um=um, vm=vm, wm_zt=wm_zt, rcm=rcm,  &
         rcm_in_layer=rcm_in_layer, wp2_pbuf=wp2_pbuf, wp3_pbuf=wp3_pbuf, wpthlp_pbuf=wpthlp_pbuf,  &
         wprtp_pbuf=wprtp_pbuf, rtpthlp_pbuf=rtpthlp_pbuf, rtp2_pbuf=rtp2_pbuf,  &
         thlp2_pbuf=thlp2_pbuf, rtp3_pbuf=rtp3_pbuf, thlp3_pbuf=thlp3_pbuf, up2_pbuf=up2_pbuf,  &
         vp2_pbuf=vp2_pbuf, up3_pbuf=up3_pbuf, vp3_pbuf=vp3_pbuf, upwp_pbuf=upwp_pbuf,  &
         vpwp_pbuf=vpwp_pbuf, wpthvp_pbuf=wpthvp_pbuf, wp2thvp_pbuf=wp2thvp_pbuf,  &
         wp2up_pbuf=wp2up_pbuf, rtpthvp_pbuf=rtpthvp_pbuf, thlpthvp_pbuf=thlpthvp_pbuf,  &
         pdf_zm_w_1_pbuf=pdf_zm_w_1_pbuf, pdf_zm_w_2_pbuf=pdf_zm_w_2_pbuf,  &
         pdf_zm_varnce_w_1_pbuf=pdf_zm_varnce_w_1_pbuf,  &
         pdf_zm_varnce_w_2_pbuf=pdf_zm_varnce_w_2_pbuf, pdf_zm_mixt_frac_pbuf=pdf_zm_mixt_frac_pbuf,  &
         wp2rtp_pbuf=wp2rtp_pbuf, wp2thlp_pbuf=wp2thlp_pbuf, uprcp_pbuf=uprcp_pbuf,  &
         vprcp_pbuf=vprcp_pbuf, rc_coef_zm_pbuf=rc_coef_zm_pbuf, wp4_pbuf=wp4_pbuf,  &
         wpup2_pbuf=wpup2_pbuf, wpvp2_pbuf=wpvp2_pbuf, wp2up2_pbuf=wp2up2_pbuf,  &
         wp2vp2_pbuf=wp2vp2_pbuf, cld_pbuf=cld_pbuf, khzm_pbuf=khzm_pbuf, pblh_pbuf=pblh_pbuf,  &
         tke_pbuf=tke_pbuf, ice_supersat_frac_pbuf=ice_supersat_frac_pbuf, relvar_pbuf=relvar_pbuf,  &
         prer_evap_pbuf=prer_evap_pbuf, qrl_pbuf=qrl_pbuf, rtp2_mc_zt_pbuf=rtp2_mc_zt_pbuf,  &
         thlp2_mc_zt_pbuf=thlp2_mc_zt_pbuf, wprtp_mc_zt_pbuf=wprtp_mc_zt_pbuf,  &
         wpthlp_mc_zt_pbuf=wpthlp_mc_zt_pbuf, rtpthlp_mc_zt_pbuf=rtpthlp_mc_zt_pbuf,  &
         ttend_clubb_pbuf=ttend_clubb_pbuf, upwp_clubb_gw_pbuf=upwp_clubb_gw_pbuf,  &
         vpwp_clubb_gw_pbuf=vpwp_clubb_gw_pbuf, thlp2_clubb_gw_pbuf=thlp2_clubb_gw_pbuf,  &
         wpthlp_clubb_gw_pbuf=wpthlp_clubb_gw_pbuf, ttend_clubb_mc_pbuf=ttend_clubb_mc_pbuf,  &
         upwp_clubb_gw_mc_pbuf=upwp_clubb_gw_mc_pbuf, vpwp_clubb_gw_mc_pbuf=vpwp_clubb_gw_mc_pbuf,  &
         thlp2_clubb_gw_mc_pbuf=thlp2_clubb_gw_mc_pbuf,  &
         wpthlp_clubb_gw_mc_pbuf=wpthlp_clubb_gw_mc_pbuf, stats_zt=stats_zt, stats_zm=stats_zm,  &
         stats_sfc=stats_sfc, stats_rad_zt=stats_rad_zt, stats_rad_zm=stats_rad_zm, out_zt=out_zt,  &
         out_zm=out_zm, out_sfc=out_sfc, out_radzt=out_radzt, out_radzm=out_radzm,  &
         invrs_cpairv=invrs_cpairv, clubbtop_pbuf=clubbtop_pbuf, mf_ztop_nadv=mf_ztop_nadv,  &
         mf_L0_nadv=mf_L0_nadv, mf_cape_nadv=mf_cape_nadv, max_cfl_nadv=max_cfl_nadv,  &
         mf_freq_nadv=mf_freq_nadv, s_aww=s_aww, s_awthlup=s_awthlup, s_awqtup=s_awqtup,  &
         s_awuup=s_awuup, s_awvup=s_awvup, s_awthldn=s_awthldn, s_awqtdn=s_awqtdn, s_awudn=s_awudn,  &
         s_awvdn=s_awvdn, mf_precc=mf_precc, mf_thlflxup=mf_thlflxup, mf_qtflxup=mf_qtflxup,  &
         mf_uflxup=mf_uflxup, mf_vflxup=mf_vflxup, mf_thlflxdn=mf_thlflxdn, mf_qtflxdn=mf_qtflxdn,  &
         mf_uflxdn=mf_uflxdn, mf_vflxdn=mf_vflxdn, mf_uflx=mf_uflx, mf_vflx=mf_vflx,  &
         mf_thvflx=mf_thvflx, mf_rcm=mf_rcm, mf_ent_nadv=mf_ent_nadv,  &
         mf_cloudfrac_zt=mf_cloudfrac_zt, mf_qc_zt=mf_qc_zt, mf_upa=mf_upa, mf_upw=mf_upw,  &
         mf_dnw=mf_dnw, mf_upmf=mf_upmf, mf_upqt=mf_upqt, mf_dnqt=mf_dnqt, mf_upthl=mf_upthl,  &
         mf_dnthl=mf_dnthl, mf_upthv=mf_upthv, mf_upth=mf_upth, mf_upqc=mf_upqc,  &
         mf_upbuoy=mf_upbuoy, mf_updet=mf_updet, mf_upent=mf_upent,  &
         mf_thlforcup_nadv=mf_thlforcup_nadv, mf_qtforcup_nadv=mf_qtforcup_nadv,  &
         mf_thlforcdn_nadv=mf_thlforcdn_nadv, mf_qtforcdn_nadv=mf_qtforcdn_nadv,  &
         mf_thlforc_nadv=mf_thlforc_nadv, mf_qtforc_nadv=mf_qtforc_nadv, ztopma=ztopma,  &
         ztopmn=ztopmn, mf_sqtup=mf_sqtup, mf_sqtdn=mf_sqtdn, prec_dp_pbuf=prec_dp_pbuf,  &
         snow_dp_pbuf=snow_dp_pbuf, ddcpmn=ddcpmn, s_mfup_macmic=s_mfup_macmic,  &
         s_entup_macmic=s_entup_macmic, s_detup_macmic=s_detup_macmic, s_mfdn_macmic=s_mfdn_macmic,  &
         s_entdn_macmic=s_entdn_macmic, s_detdn_macmic=s_detdn_macmic,  &
         s_awwup_macmic=s_awwup_macmic, s_awup_macmic=s_awup_macmic,  &
         mf_sqtac_macmic=mf_sqtac_macmic, mf_sqtev_macmic=mf_sqtev_macmic,  &
         mf_kctop_macmic=mf_kctop_macmic, rprddp=rprddp, evapcdp=evapcdp, mu=mu, md=md, du=du,  &
         eu=eu, ed=ed, dpg=dpg, dsubcld=dsubcld, jt=jt, maxg=maxg, ideep=ideep, wup_gath=wup_gath,  &
         errmsg=errmsg, errflg=errflg )

    if (errflg /= 0) return

    ! MF cloud fraction and condensate on CAM levels, for clubb3
    ! (CAM: clubb_tend_cam, after the call to clubb1_run)
    mf_cloudfrac_output(:,:) = 0._kind_phys
    mf_qc_output(:,:)        = 0._kind_phys
    if (mf_on) then
      do k = top_lev, pver
        mf_cloudfrac_output(:ncol,k) = mf_cloudfrac_zt(:ncol,k+1-top_lev)
        mf_qc_output(:ncol,k)        = mf_qc_zt(:ncol,k+1-top_lev)
      end do
    end if

  end subroutine clubb_ccpp_run

end module clubb_ccpp
