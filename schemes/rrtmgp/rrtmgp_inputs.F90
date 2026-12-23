module rrtmgp_inputs
 implicit none
 private

 public :: rrtmgp_inputs_run

 contains

!> \section arg_table_rrtmgp_inputs_run Argument Table
!! \htmlinclude rrtmgp_inputs_run.html
!!
subroutine rrtmgp_inputs_run(dosw, dolw, do_snow, do_graupel, trick_rrtmgp,    &
                  pmid, pint, t, nday, idxday, coszrs, kdist_sw, kdist_lw,     &
                  lwup, stebol, ncol, ktopcam, ktoprad, nswbands, asdir, asdif,&
                  sw_low_bounds, sw_high_bounds, aldir, aldif, nlay, nlayp, pverp, &
                  pver, cld, cldfsnow, cldfgrau, graupel_in_rad, gaslist_lc,   &
                  cldfprime, t_sfc, emis_sfc, t_rad, pmid_rad, pint_rad, t_day,&
                  pmid_day, pint_day, coszrs_day, alb_dir, alb_dif, gas_concs_lw, &
                  aer_lw, atm_optics_lw, sources_lw, aer_sw, atm_optics_sw,       &
                  gas_concs_sw, errmsg, errflg)
     use ccpp_kinds,              only: kind_phys
     use ccpp_gas_optics_rrtmgp,  only: ty_gas_optics_rrtmgp_ccpp
     use ccpp_optical_props,      only: ty_optical_props_1scl_ccpp, ty_optical_props_2str_ccpp
     use ccpp_gas_concentrations, only: ty_gas_concs_ccpp
     use ccpp_source_functions,   only: ty_source_func_lw_ccpp
     use atmos_phys_rad_utils,    only: is_visible

     ! Inputs
     logical,                              intent(in) :: graupel_in_rad        ! Flag to include graupel in radiation calculation
     integer,                              intent(in) :: ncol                  ! Number of columns
     integer,                              intent(in) :: pver                  ! Number of vertical layers
     integer,                              intent(in) :: pverp                 ! Number of vertical interfaces
     integer,                              intent(in) :: nlay                  ! Number of vertical layers used in radiation calculation
     integer,                              intent(in) :: nlayp                 ! Number of radiation vertical interfaces (nlay + 1)
     integer,                              intent(in) :: nswbands              ! Number of shortwave bands
     integer,                              intent(in) :: ktopcam               ! Index in host model arrays of top level (layer or interface) at which RRTMGP is active
     integer,                              intent(in) :: ktoprad               ! Index in RRTMGP array corresponding to top layer or interface of host model arrays
     integer,                              intent(in) :: nday                  ! Number of daylight columns
     logical,                              intent(in) :: dosw                  ! Flag for performing the shortwave calculation
     logical,                              intent(in) :: dolw                  ! Flag for performing the longwave calculation
     logical,                              intent(in) :: do_snow               ! Flag for whether the cloud snow fraction argument should be used
     logical,                              intent(in) :: do_graupel            ! Flag for whether the cloud graupel fraction argument should be used
     logical,                              intent(in) :: trick_rrtmgp          ! Flag for whether to trick RRTMGP levels
     integer,         dimension(:),        intent(in) :: idxday                ! Indices of daylight columns
     real(kind_phys), dimension(:,:),      intent(in) :: pmid                  ! Air pressure at midpoint (Pa)
     real(kind_phys), dimension(:,:),      intent(in) :: pint                  ! Air pressure at interface (Pa)
     real(kind_phys), dimension(:,:),      intent(in) :: t                     ! Air temperature (K)
     real(kind_phys), dimension(:,:),      intent(in) :: cldfsnow              ! Cloud fraction of just "snow clouds"
     real(kind_phys), dimension(:,:),      intent(in) :: cldfgrau              ! Cloud fraction of just "graupel clouds"
     real(kind_phys), dimension(:,:),      intent(in) :: cld                   ! Cloud fraction (liq+ice)
     real(kind_phys), dimension(:),        intent(in) :: sw_low_bounds         ! Lower bounds for shortwave bands
     real(kind_phys), dimension(:),        intent(in) :: sw_high_bounds        ! Upper bounds for shortwave bands
     real(kind_phys), dimension(:),        intent(in) :: coszrs                ! Cosine of solar senith angle (radians)
     real(kind_phys), dimension(:),        intent(in) :: lwup                  ! Longwave up flux (W m-2)
     real(kind_phys), dimension(:),        intent(in) :: asdir                 ! Shortwave direct albedo (fraction)
     real(kind_phys), dimension(:),        intent(in) :: asdif                 ! Shortwave diffuse albedo (fraction)
     real(kind_phys), dimension(:),        intent(in) :: aldir                 ! Longwave direct albedo (fraction)
     real(kind_phys), dimension(:),        intent(in) :: aldif                 ! Longwave diffuse albedo (fraction)
     real(kind_phys),                      intent(in) :: stebol                ! Stefan-Boltzmann constant (W m-2 K-4)
     type(ty_gas_optics_rrtmgp_ccpp),      intent(in) :: kdist_sw              ! Shortwave gas optics object
     type(ty_gas_optics_rrtmgp_ccpp),      intent(in) :: kdist_lw              ! Longwave gas optics object
     character(len=*), dimension(:),       intent(in) :: gaslist_lc            ! Radiatively active gases
     ! Outputs
     real(kind_phys), dimension(:,:),      intent(out) :: t_rad                ! Air temperature with radiation indexing (K)
     real(kind_phys), dimension(:,:),      intent(out) :: pmid_rad             ! Midpoint pressure with radiation indexing (Pa)
     real(kind_phys), dimension(:,:),      intent(out) :: pint_rad             ! Interface pressure with radiation indexing (Pa)
     real(kind_phys), dimension(:,:), allocatable, intent(out) :: t_day        ! Air temperature of daylight columns (K)
     real(kind_phys), dimension(:,:), allocatable, intent(out) :: pint_day     ! Interface pressure of daylight columns (Pa)
     real(kind_phys), dimension(:,:), allocatable, intent(out) :: pmid_day     ! Midpoint pressure of daylight columns (Pa)
     real(kind_phys), dimension(:,:),      intent(out) :: emis_sfc             ! Surface emissivity (fraction)
     real(kind_phys), dimension(:,:), allocatable, intent(out) :: alb_dir      ! Surface albedo due to UV and VIS direct (fraction)
     real(kind_phys), dimension(:,:), allocatable, intent(out) :: alb_dif      ! Surface albedo due to IR diffused (fraction)
     real(kind_phys), dimension(:,:),      intent(out) :: cldfprime            ! modified cloud fraciton

     real(kind_phys), dimension(:),        intent(out) :: t_sfc                ! Surface temperature (K)
     real(kind_phys), dimension(:), allocatable, intent(out) :: coszrs_day     ! Cosine of solar zenith angle for daylight columns
     type(ty_gas_concs_ccpp),              intent(inout) :: gas_concs_lw       ! Gas concentrations object for longwave radiation
     type(ty_optical_props_1scl_ccpp),     intent(inout) :: atm_optics_lw      ! Atmosphere optical properties object (longwave)
     type(ty_optical_props_1scl_ccpp),     intent(inout) :: aer_lw             ! Aerosol optical properties object (longwave)
     type(ty_source_func_lw_ccpp),         intent(inout) :: sources_lw         ! Longwave sources object for longwave radiation
     type(ty_gas_concs_ccpp),              intent(inout) :: gas_concs_sw       ! Gas concentrations object for shortwave radiation
     type(ty_optical_props_2str_ccpp),     intent(inout) :: atm_optics_sw      ! Atmosphere optical properties object (shortwave)
     type(ty_optical_props_2str_ccpp),     intent(inout) :: aer_sw             ! Aerosol optical properties object (shortwave)
     character(len=*),                     intent(out) :: errmsg
     integer,                              intent(out) :: errflg

     ! Local variables
     real(kind_phys) :: tref_min
     real(kind_phys) :: tref_max
     integer :: idx, kdx, iband
     logical :: ltrick_rrtmgp
     integer :: istat
     integer :: nday_alloc  ! Daytime-column extent to allocate (0 if no shortwave this timestep)
     character(len=256) :: alloc_errmsg
     character(len=*), parameter :: sub = 'rrtmgp_inputs_run'

     ! Set error variables
     errmsg = ''
     errflg = 0

     ! The daytime-column arrays are only used by the shortwave schemes, which all
     ! return early when dosw is false. So allocate them with zero columns on
     ! non-shortwave timesteps in order to save memory.
     !
     ! NOTE: A zero extent in any dimension makes the whole array zero-sized,
     ! even though the other dimension (nlay, nlayp or nswbands) is non-zero.
     if (dosw) then
        nday_alloc = nday
     else
        nday_alloc = 0
     end if

     allocate(t_day(nday_alloc, nlay), stat=istat, errmsg=alloc_errmsg)
     if (istat /= 0) then
        write(errmsg, '(a,a,a)') sub, ': ERROR allocating array: t_day(nday_alloc, nlay); message - ', trim(alloc_errmsg)
        errflg = 1
        return
     end if
     allocate(pmid_day(nday_alloc, nlay), stat=istat, errmsg=alloc_errmsg)
     if (istat /= 0) then
        write(errmsg, '(a,a,a)') sub, ': ERROR allocating array: pmid_day(nday_alloc, nlay); message - ', trim(alloc_errmsg)
        errflg = 1
        return
     end if
     allocate(pint_day(nday_alloc, nlayp), stat=istat, errmsg=alloc_errmsg)
     if (istat /= 0) then
        write(errmsg, '(a,a,a)') sub, ': ERROR allocating array: pint_day(nday_alloc, nlayp); message - ', trim(alloc_errmsg)
        errflg = 1
        return
     end if
     allocate(coszrs_day(nday_alloc), stat=istat, errmsg=alloc_errmsg)
     if (istat /= 0) then
        write(errmsg, '(a,a,a)') sub, ': ERROR allocating array: coszrs_day(nday_alloc); message - ', trim(alloc_errmsg)
        errflg = 1
        return
     end if
     allocate(alb_dir(nswbands, nday_alloc), stat=istat, errmsg=alloc_errmsg)
     if (istat /= 0) then
        write(errmsg, '(a,a,a)') sub, ': ERROR allocating array: alb_dir(nswbands, nday_alloc); message - ', trim(alloc_errmsg)
        errflg = 1
        return
     end if
     allocate(alb_dif(nswbands, nday_alloc), stat=istat, errmsg=alloc_errmsg)
     if (istat /= 0) then
        write(errmsg, '(a,a,a)') sub, ': ERROR allocating array: alb_dif(nswbands, nday_alloc); message - ', trim(alloc_errmsg)
        errflg = 1
        return
     end if

     if (.not. dosw .and. .not. dolw) then
        ! No radiation this timestep: set the intent(out) arrays so they are
        ! not left undefined.  Downstream schemes skip them when dosw/dolw
        ! are false, so these values are not used.
        t_sfc      = 0._kind_phys
        emis_sfc   = 0._kind_phys
        cldfprime  = 0._kind_phys
        t_rad      = 0._kind_phys
        pmid_rad   = 0._kind_phys
        pint_rad   = 0._kind_phys
        t_day      = 0._kind_phys
        pmid_day   = 0._kind_phys
        pint_day   = 0._kind_phys
        coszrs_day = 0._kind_phys
        alb_dir    = 0._kind_phys
        alb_dif    = 0._kind_phys
        return
     end if

     !------------------------------------------------------------------------------
     ! Compile logic to determine whether it is necessary AND possible to 'trick'
     ! rrtmgp to violate its own validity limits by hacking its vertical grid.
     ! Conditions:
     !   1) top CAM interface (k=1) is above 1 Pa
     !   2) next interface (k=2) is below 1 Pa
     !   3) RRTMGP is asked to active over ALL CAM layers
     !      (nlay=pverp, e.g., set by spec p_top_for_equil_rad=0.)
     !   4) dycore is NOT MPAS
     !
     ! These conditions are generally only satisfied in a non-MPAS MT configuration
     !------------------------------------------------------------------------------
     if (( trick_rrtmgp ) .and. &
          (nlay==pverp) .and. &
          (minval(pint(:,1)) < 1._kind_phys) .and. &
          (minval(pint(:,2)) > 1._kind_phys) ) then
        ! we can and need to trick rrtmgp
        ltrick_rrtmgp = .true.
     else
        ! we cannot or don't need to trick rrtmgp
        ltrick_rrtmgp = .false.
     end if

     ! RRTMGP set state
     t_sfc = sqrt(sqrt(lwup(:)/stebol))  ! Surface temp set based on longwave up flux.

     ! Set surface emissivity to 1.0.
     ! The land model *does* have its own surface emissivity, but is not spectrally resolved.
     ! The LW upward flux is calculated with that land emissivity, and the "radiative temperature"
     ! t_sfc is derived from that flux. We assume, therefore, that the emissivity is unity
     ! to be consistent with t_sfc.
     emis_sfc(:,:) = 1._kind_phys

     !-------------------------------------------------------------------------
     ! RRTMGP enforces  P > 1 Pa for validity.
     ! Actual range of RRTMGP in CAM is set with namelist variable p_top_for_equil_rad.
     ! In rrtmg_inputs_setup.F90, active layers for RRTMGP are counted based on
     ! the logical P_ref > p_top_for_equil_rad. Returned as nlay.
     !
     ! If
     ! 1) entire vertical domain has P_ref> p_top_for_equil_rad then
     !    nlay = pverp
     !    ktoprad = 2
     !    ktopcam = 1
     ! 2) min(P_ref) < p_top_for_equil_rad (e.g. MPAS MT) then
     !    nlay < pverp
     !    ktoprad = 1
     !    ktopcam = pver - nlay + 1
     !
     ! Level ordering is the same for both CAM and RRTMGP (top to bottom)
     ! Note in Case 2, tops of {t,pint,pmid}_rad start at a 'valid' level,
     ! i.e. pref > p_top_for_rrtmgp
     !-------------------------------------------------------
     t_rad(:,ktoprad:) = t(:,ktopcam:)
     pmid_rad(:,ktoprad:) = pmid(:,ktopcam:)
     pint_rad(:,ktoprad:) = pint(:,ktopcam:)

     ! Deal with vertical grid for RRTMGP
     if (nlay == pverp) then
        ! All model layers are within RRTMGP's range of valid pressures
        ! as specified by p_top_for_equil_rad - (Case 1 above)
        t_rad(:,1)      = t(:,1)
        if (ltrick_rrtmgp) then
           ! The top reference pressure from the RRTMGP coefficients datasets is 1.005183574463 Pa
           ! Set the top of the extra layer just below that.
           pint_rad(:,1) = 1.01_kind_phys
           pint_rad(:,2) = 1.02_kind_phys
           ! set the highest pmid (in the "extra layer") to the midpoint (guarantees > 1Pa)
           pmid_rad(:,1)   = 1.015_kind_phys ! pint_rad(:,1) + 0.5_kind_phys * (pint_rad(:,2) - pint_rad(:,1))
           pmid_rad(:,2)   = 0.5_kind_phys*(pint_rad(:,2) + pint_rad(:,3))
        else
           ! The top reference pressure from the RRTMGP coefficients datasets is 1.005183574463 Pa
           ! Set the top of the extra layer just below that.
           pint_rad(:,1) = 1.01_kind_phys
           ! set the highest pmid (in the "extra layer") to the midpoint (guarantees > 1Pa)
           pmid_rad(:,1)   = pint_rad(:,1) + 0.5_kind_phys * (pint_rad(:,2) - pint_rad(:,1))
        end if
     else
        ! nlay < pverp : model min(pref) < p_top_for_rrtmgp  (Case 2 above)
        ! Not sure why is this needed since pint_rad should have been specified
        ! at RRTMGP valid values above. But this is the way it was done in
        ! original RRTMG implementation.
        pint_rad(:,1) = 1.01_kind_phys
        ! The following *should* work since pint_rad is all in valid range.
        pmid_rad(:,1) = 0.5_kind_phys * (pint_rad(:,1) + pint_rad(:,2))
     end if

     ! Limit temperatures to be within the limits of RRTMGP validity.
     tref_min = kdist_sw%gas_props%get_temp_min()
     tref_max = kdist_sw%gas_props%get_temp_max()
     t_rad = merge(t_rad, tref_min, t_rad > tref_min)
     t_rad = merge(t_rad, tref_max, t_rad < tref_max)

     ! The daytime-column arrays are size 0 unless dosw is true (see above)
     if (dosw) then
        ! Construct arrays containing only daylight columns
        do idx = 1, nday
           t_day(idx,:)    = t_rad(idxday(idx),:)
           pmid_day(idx,:) = pmid_rad(idxday(idx),:)
           pint_day(idx,:) = pint_rad(idxday(idx),:)
           coszrs_day(idx) = coszrs(idxday(idx))
        end do

        ! Assign albedos to the daylight columns (from E3SM implementation)
        ! Albedos are imported from the surface models as broadband (visible, and near-IR),
        ! and we need to map these to appropriate narrower bands used in RRTMGP. Bands
        ! are categorized broadly as "visible/UV" or "infrared" based on wavenumber.
        ! Loop over bands, and determine for each band whether it is broadly in the
        ! visible or infrared part of the spectrum based on a dividing line of
        ! 0.7 micron, or 14286 cm^-1
        do iband = 1,nswbands
           if (is_visible(sw_low_bounds(iband)) .and. &
              is_visible(sw_high_bounds(iband))) then

              ! Entire band is in the visible
              do idx = 1, nday
                 alb_dir(iband,idx) = asdir(idxday(idx))
                 alb_dif(iband,idx) = asdif(idxday(idx))
              end do

           else if (.not.is_visible(sw_low_bounds(iband)) .and. &
                    .not.is_visible(sw_high_bounds(iband))) then
              ! Entire band is in the longwave (near-infrared)
              do idx = 1, nday
                 alb_dir(iband,idx) = aldir(idxday(idx))
                 alb_dif(iband,idx) = aldif(idxday(idx))
              end do
           else
              ! Band straddles the visible to near-infrared transition, so we take
              ! the albedo to be the average of the visible and near-infrared
              ! broadband albedos
              do idx = 1, nday
                 alb_dir(iband,idx) = 0.5_kind_phys * (aldir(idxday(idx)) + asdir(idxday(idx)))
                 alb_dif(iband,idx) = 0.5_kind_phys * (aldif(idxday(idx)) + asdif(idxday(idx)))
              end do
           end if
        end do
        ! Strictly enforce albedo bounds
        where (alb_dir < 0)
           alb_dir = 0.0_kind_phys
        end where
        where (alb_dir > 1)
           alb_dir = 1.0_kind_phys
        end where
        where (alb_dif < 0)
           alb_dif = 0.0_kind_phys
        end where
        where (alb_dif > 1)
           alb_dif = 1.0_kind_phys
        end where
     end if !dosw

     ! modified cloud fraction
     ! Compute modified cloud fraction, cldfprime.
     ! 1. initialize as cld
     ! 2. modify for snow. use max(cld, cldfsnow)
     ! 3. modify for graupel if graupel_in_rad is true.
     !    use max(cldfprime, cldfgrau)
     if (do_snow) then
        do kdx = 1, pver
           do idx = 1, ncol
              cldfprime(idx,kdx) = max(cld(idx,kdx), cldfsnow(idx,kdx))
           end do
        end do
     else
        cldfprime(:,:) = cld(:,:)
     end if

     if (do_graupel .and. graupel_in_rad) then
        do kdx = 1, pver
           do idx = 1, ncol
              cldfprime(idx,kdx) = max(cldfprime(idx,kdx), cldfgrau(idx,kdx))
           end do
        end do
     end if

     ! If no daylight columns, can't create empty RRTMGP objects
     if (dosw .and. nday > 0) then
        ! Initialize object for gas concentrations.
        errmsg = gas_concs_sw%gas_concs%init(gaslist_lc)
        if (len_trim(errmsg) > 0) then
           errflg = 1
           return
        end if

        ! Initialize object for combined gas + aerosol + cloud optics.
        ! Allocates arrays for properties represented on g-points.
        errmsg = atm_optics_sw%optical_props%alloc_2str(nday, nlay, kdist_sw%gas_props)
        if (len_trim(errmsg) > 0) then
           errflg = 1
           return
        end if

        ! Initialize object for SW aerosol optics.  Allocates arrays
        ! for properties represented by band.
        errmsg = aer_sw%optical_props%alloc_2str(nday, nlay, kdist_sw%gas_props%get_band_lims_wavenumber())
        if (len_trim(errmsg) > 0) then
           errflg = 1
           return
        end if
     end if

     if (dolw) then
        ! Initialize object for gas concentrations
        errmsg = gas_concs_lw%gas_concs%init(gaslist_lc)
        if (len_trim(errmsg) > 0) then
           errflg = 1
           return
        end if

        ! Initialize object for combined gas + aerosol + cloud optics.
        errmsg = atm_optics_lw%optical_props%alloc_1scl(ncol, nlay, kdist_lw%gas_props)
        if (len_trim(errmsg) > 0) then
           errflg = 1
           return
        end if

        ! Initialize object for LW aerosol optics.
        errmsg = aer_lw%optical_props%alloc_1scl(ncol, nlay, kdist_lw%gas_props%get_band_lims_wavenumber())
        if (len_trim(errmsg) > 0) then
           errflg = 1
           return
        end if

        ! Initialize object for Planck sources.
        errmsg = sources_lw%sources%alloc(ncol, nlay, kdist_lw%gas_props)
        if (len_trim(errmsg) > 0) then
           errflg = 1
           return
        end if
     end if

  end subroutine rrtmgp_inputs_run

end module rrtmgp_inputs
