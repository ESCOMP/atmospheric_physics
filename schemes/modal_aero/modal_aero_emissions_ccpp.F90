! CCPP wrapper for modal aerosol surface emissions of mineral dust and sea salt.
!
! 1. Mineral dust (modal_dust_emissions):
!    Rebins coupler dust mass fluxes (dstflx, 4 land-surface size bins) onto
!    the active MAM modes using precomputed lognormal mass fractions
!    (dust_emis_sclfctr), optionally weighted by an atmospheric soil erodibility
!    map (zender_soil_erod_from_atm; Zender et al., 2003,
!    https://doi.org/10.1029/2002JD002775), and derives the emitted number flux
!    from each mode's volume-weighted mean diameter (dust_dmt_vwr).
!
! 2. Sea salt (modal_seasalt_emissions):
!    Computes open-ocean whitecap sea spray generation from bottom-layer wind
!    speed and sea surface temperature (Martensson et al., 2003,
!    https://doi.org/10.1029/2002JD002263; Monahan et al., 1986,
!    https://doi.org/10.1007/978-94-009-4668-2_16) across discrete sectional
!    bins (sslt_sections) and aggregates mass and number fluxes into each mode.
module modal_aero_emissions_ccpp
  use ccpp_kinds, only: kind_phys

  implicit none
  private

  public :: modal_aero_emissions_ccpp_init
  public :: modal_aero_emissions_ccpp_run

  ! Resolved species tables (public for aero_emissions_diagnostics):
  ! slots 1..nbin hold mass species; slots nbin+1..2*nbin hold the paired mode number species.
  integer,                        public, protected :: dust_nbin      = 0
  integer,                        public, protected :: seasalt_nbin   = 0
  character(len=32), allocatable, public, protected :: dust_names(:)
  character(len=32), allocatable, public, protected :: seasalt_names(:)
  integer,           allocatable, public, protected :: dust_indices(:)     ! CCPP constituent indices
  integer,           allocatable, public, protected :: seasalt_indices(:)  ! CCPP constituent indices
  logical,                        public, protected :: dust_active    = .false.
  logical,                        public, protected :: seasalt_active = .false.

  ! Configuration from the emissions namelist, set at init.
  real(kind_phys) :: dust_emis_fact_cfg = 0._kind_phys  ! tuning parameter for dust emissions
  real(kind_phys) :: emis_scale         = 0._kind_phys  ! sea salt emission tuning factor
  logical         :: zender_soil_erod_from_atm_cfg = .false.

  ! Emitted dust size distribution, set by modal_dust_emissions_init.
  real(kind_phys), allocatable :: dust_emis_sclfctr(:)  ! mass fraction of emissions per bin
  real(kind_phys), allocatable :: dust_dmt_vwr(:)       ! mass-weighted diameter per bin [m]

contains

!> \section arg_table_modal_aero_emissions_ccpp_init Argument Table
!! \htmlinclude arg_table_modal_aero_emissions_ccpp_init.html
  subroutine modal_aero_emissions_ccpp_init(amIRoot, iulog, dust_emis_fact,       &
    seasalt_emis_scale, zender_soil_erod_from_atm, pi, rair, gravit,        &
    errmsg, errflg)
    use mam_mode_metadata,    only: ntot_amode_val, nspec_amode_arr, &
                                    spec_name_amode_arr, &
                                    lmassptr_amode_arr, numptr_amode_arr
    use modal_dust_emissions, only: modal_dust_emissions_init
    use sslt_sections,        only: sslt_sections_init

    logical,          intent(in)  :: amIRoot
    integer,          intent(in)  :: iulog               ! log output unit
    real(kind_phys),  intent(in)  :: dust_emis_fact      ! tuning parameter for dust emissions
    real(kind_phys),  intent(in)  :: seasalt_emis_scale  ! sea salt emission tuning factor
    logical,          intent(in)  :: zender_soil_erod_from_atm ! Zender_2003 with soil erodibility applied in atm
    real(kind_phys),  intent(in)  :: pi
    real(kind_phys),  intent(in)  :: rair                ! gas constant of dry air [J K-1 kg-1]
    real(kind_phys),  intent(in)  :: gravit              ! gravitational acceleration [m s-2]
    character(len=*), intent(out) :: errmsg
    integer,          intent(out) :: errflg

    ! modal_dust_emissions_init orders its precomputed size distribution tables
    ! (dust_emis_sclfctr, dust_dmt_vwr) from smallest to largest mode diameter
    ! (Aitken mode 2, accumulation mode 1, coarse mode 3). Scanning modes in
    ! mymodes order pairs each dust species with its corresponding size bin.
    integer, parameter :: mymodes(7) = [2, 1, 3, 4, 5, 6, 7]

    integer            :: nmodes, m, mm, l, ndx, nspec
    character(len=32)  :: spec_name
    character(len=*), parameter :: subname = 'modal_aero_emissions_ccpp_init'

    errmsg = ''
    errflg = 0

    dust_emis_fact_cfg            = dust_emis_fact
    zender_soil_erod_from_atm_cfg = zender_soil_erod_from_atm

    nmodes = ntot_amode_val

    ! Count dust mass species ('dst_*') across modes.
    dust_nbin = 0
    do mm = 1, nmodes
      m = mymodes(mm)
      nspec = nspec_amode_arr(m)
      do l = 1, nspec
        spec_name = spec_name_amode_arr(l, m)
        if (spec_name(:3) == 'dst') dust_nbin = dust_nbin + 1
      end do
    end do
    dust_active = dust_nbin > 0

    if (dust_active) then
      allocate(dust_names(2*dust_nbin), dust_indices(2*dust_nbin), &
               stat=errflg, errmsg=errmsg)
      if (errflg /= 0) return

      ! Populate dust mass and number species in mymodes diameter order.
      ndx = 0
      do mm = 1, nmodes
        m = mymodes(mm)
        nspec = nspec_amode_arr(m)
        do l = 1, nspec
          spec_name = spec_name_amode_arr(l, m)
          if (spec_name(:3) == 'dst') then
            ndx = ndx + 1
            dust_names(ndx)             = spec_name
            dust_names(dust_nbin+ndx)   = 'num_'//spec_name(5:)
            dust_indices(ndx)           = lmassptr_amode_arr(l, m)
            dust_indices(dust_nbin+ndx) = numptr_amode_arr(m)
            if (dust_indices(ndx) <= 0 .or. dust_indices(dust_nbin+ndx) <= 0) then
              errflg = 1
              errmsg = subname//': unresolved dust constituent index for '//trim(spec_name)
              return
            end if
          end if
        end do
      end do

      allocate(dust_emis_sclfctr(dust_nbin), dust_dmt_vwr(dust_nbin), &
               stat=errflg, errmsg=errmsg)
      if (errflg /= 0) return

      call modal_dust_emissions_init( ntot_amode=nmodes, dust_nbin=dust_nbin,   &
                                      pi=pi, rair=rair, gravit=gravit,          &
                                      dust_emis_sclfctr=dust_emis_sclfctr,      &
                                      dust_dmt_vwr=dust_dmt_vwr,                &
                                      errmsg=errmsg, errflg=errflg )
      if (errflg /= 0) return
    end if

    ! Sea salt: scan modes in natural order for 'ncl_*' mass species.
    seasalt_nbin = 0
    do m = 1, nmodes
      nspec = nspec_amode_arr(m)
      do l = 1, nspec
        spec_name = spec_name_amode_arr(l, m)
        if (spec_name(:3) == 'ncl') seasalt_nbin = seasalt_nbin + 1
      end do
    end do
    seasalt_active = seasalt_nbin > 0

    if (seasalt_active) then
      allocate(seasalt_names(2*seasalt_nbin), seasalt_indices(2*seasalt_nbin), &
               stat=errflg, errmsg=errmsg)
      if (errflg /= 0) return

      ndx = 0
      do m = 1, nmodes
        nspec = nspec_amode_arr(m)
        do l = 1, nspec
          spec_name = spec_name_amode_arr(l, m)
          if (spec_name(:3) == 'ncl') then
            ndx = ndx + 1
            seasalt_names(ndx)                = spec_name
            seasalt_names(seasalt_nbin+ndx)   = 'num_'//spec_name(5:)
            seasalt_indices(ndx)              = lmassptr_amode_arr(l, m)
            seasalt_indices(seasalt_nbin+ndx) = numptr_amode_arr(m)
            if (seasalt_indices(ndx) <= 0 .or. seasalt_indices(seasalt_nbin+ndx) <= 0) then
              errflg = 1
              errmsg = subname//': unresolved sea-salt constituent index for '//trim(spec_name)
              return
            end if
          end if
        end do
      end do

      call sslt_sections_init()

      emis_scale = seasalt_emis_scale
    end if

    if (amIRoot) then
      write(iulog,*) subname//': dust_nbin = ', dust_nbin, ', seasalt_nbin = ', seasalt_nbin
      write(iulog,*) subname//': dust_emis_fact = ', dust_emis_fact_cfg, &
                     ', seasalt_emis_scale = ', emis_scale,              &
                     ', zender_soil_erod_from_atm = ', zender_soil_erod_from_atm_cfg
    end if
  end subroutine modal_aero_emissions_ccpp_init

!> \section arg_table_modal_aero_emissions_ccpp_run Argument Table
!! \htmlinclude arg_table_modal_aero_emissions_ccpp_run.html
  subroutine modal_aero_emissions_ccpp_run(ncol, pver, u, v, zm, sst, ocnfrac, &
    dstflx, soil_erodibility, pi, cflx, soil_erod_diag, cflx_dust_diag,  &
    errmsg, errflg)
    use modal_dust_emissions,    only: modal_dust_emissions_run
    use modal_seasalt_emissions, only: modal_seasalt_emissions_run

    integer,          intent(in)    :: ncol
    integer,          intent(in)    :: pver
    real(kind_phys),  intent(in)    :: u(:,:)              ! (ncol,pver) zonal wind [m s-1]
    real(kind_phys),  intent(in)    :: v(:,:)              ! (ncol,pver) meridional wind [m s-1]
    real(kind_phys),  intent(in)    :: zm(:,:)             ! (ncol,pver) geopotential height above surface at layer centers [m]
    real(kind_phys),  intent(in)    :: sst(:)              ! (ncol) sea surface temperature [K]
    real(kind_phys),  intent(in)    :: ocnfrac(:)          ! (ncol) ocean fraction
    ! (ncol,nbins) dust emission fluxes from the coupler [kg m-2 s-1, negative down]
    real(kind_phys),  intent(in)    :: dstflx(:,:)
    real(kind_phys),  intent(in)    :: soil_erodibility(:) ! (ncol) soil erodibility factor
    real(kind_phys),  intent(in)    :: pi
    real(kind_phys),  intent(inout) :: cflx(:,:)           ! (ncol,num_const) constituent surface fluxes [kg m-2 s-1]
    real(kind_phys),  intent(out)   :: soil_erod_diag(:)   ! (ncol) thresholded soil erodibility (CAM LND_MBL)
    real(kind_phys),  intent(out)   :: cflx_dust_diag(:,:) ! (ncol,num_const) dust-only constituent fluxes [kg m-2 s-1]
    character(len=*), intent(out)   :: errmsg
    integer,          intent(out)   :: errflg

    real(kind_phys) :: soil_erod_in(ncol)
    integer         :: m

    errmsg = ''
    errflg = 0

    ! Zero diagnostic exports.
    !REMOVECAM: modal_dust_emissions_run declares soil_erod as intent(out) and
    ! only writes it when zender_soil_erod_from_atm is true, leaving it
    ! undefined on the Leung (clm_dstflx) branch just as CAM leaves LND_MBL.
    !REMOVECAM_END
    soil_erod_diag(:)     = 0._kind_phys
    cflx_dust_diag(:,:)   = 0._kind_phys

    ! Zero owned dust and sea salt cflx rows before computing emissions:
    if (dust_active) then
      do m = 1, 2*dust_nbin
        cflx(:ncol, dust_indices(m)) = 0._kind_phys
      end do
    end if
    if (seasalt_active) then
      do m = 1, 2*seasalt_nbin
        cflx(:ncol, seasalt_indices(m)) = 0._kind_phys
      end do
    end if

    if (dust_active) then
      ! Apply atmospheric soil erodibility map only when Zender atmospheric
      ! erodibility scaling is enabled.
      if (zender_soil_erod_from_atm_cfg) then
        soil_erod_in(:ncol) = soil_erodibility(:ncol)
      else
        soil_erod_in(:ncol) = 0._kind_phys
      end if

      call modal_dust_emissions_run( ncol=ncol, dust_nbin=dust_nbin,                      &
                                     dust_indices=dust_indices,                           &
                                     dust_emis_sclfctr=dust_emis_sclfctr,                 &
                                     dust_dmt_vwr=dust_dmt_vwr,                           &
                                     dust_emis_fact=dust_emis_fact_cfg,                   &
                                     zender_soil_erod_from_atm=zender_soil_erod_from_atm_cfg, &
                                     soil_erodibility=soil_erod_in,                       &
                                     dust_flux_in=dstflx,                                 &
                                     pi=pi, cflx=cflx, soil_erod=soil_erod_diag )

      ! Snapshot dust-only surface fluxes (including shared num_a* rows) for
      ! aero_emissions_diagnostics before sea salt accumulates into num_a*.
      do m = 1, 2*dust_nbin
        cflx_dust_diag(:ncol, dust_indices(m)) = cflx(:ncol, dust_indices(m))
      end do
    end if

    if (seasalt_active) then
      call modal_seasalt_emissions_run( ncol=ncol, nslt=seasalt_nbin,                &
                                        seasalt_indices=seasalt_indices,             &
                                        emis_scale=emis_scale,                       &
                                        u_bottom=u(:ncol,pver), v_bottom=v(:ncol,pver), &
                                        zmid_bottom=zm(:ncol,pver),                  &
                                        srf_temp=sst, ocnfrc=ocnfrac,                &
                                        pi=pi, cflx=cflx )
    end if
  end subroutine modal_aero_emissions_ccpp_run

end module modal_aero_emissions_ccpp
