! Copyright (C) 2024-2025 University Corporation for Atmospheric Research
! SPDX-License-Identifier: Apache-2.0
module musica_ccpp_tuvx

  ! Note: "tuvx_t" is included in an external pre-built TUV-x library that the host
  ! model is responsible for linking to during compilation
  use ccpp_kinds,           only: kind_phys
  use musica_ccpp_photolysis_namelist, only: filename_of_tuvx_configuration
  use musica_ccpp_util,     only: has_error_occurred
  use musica_tuvx,          only: tuvx_t, grid_t, profile_t, radiator_t
  use musica_util,          only: mappings_t

  implicit none
  private
  save

  public :: tuvx_register, tuvx_count_photolysis_rate_constants, tuvx_init, &
            tuvx_run, tuvx_final

  real(kind_phys), parameter :: MIN_SOLAR_ZENITH_ANGLE = 0.0_kind_phys  ! degrees

  type(tuvx_t),            pointer :: tuvx => null()
  type(grid_t),            pointer :: height_grid => null()
  type(grid_t),            pointer :: wavelength_grid => null()
  type(profile_t),         pointer :: temperature_profile => null()
  type(profile_t),         pointer :: surface_albedo_profile => null()
  type(profile_t),         pointer :: extraterrestrial_flux_profile => null()
  type(profile_t),         pointer :: dry_air_profile => null()
  type(profile_t),         pointer :: O2_profile => null()
  type(profile_t),         pointer :: O3_profile => null()
  type(radiator_t),        pointer :: cloud_optics => null()
  type(radiator_t),        pointer :: aerosol_optics => null()
  integer,               parameter :: DEFAULT_NUM_PHOTOLYSIS_RATE_CONSTANTS = 0
  !> Count of TUV-x photolysis rate constants; set during the register phase
  !! from the TUV-x configuration file and cross-checked against the core at init
  integer,               protected, public :: number_of_photolysis_rate_constants = DEFAULT_NUM_PHOTOLYSIS_RATE_CONSTANTS
  !> Names and positions of the TUV-x photolysis rate constants, in TUV-x's own
  !! ordering; consumers (the MICM rate-parameter mapper, a chemistry-mechanism
  !! mapper) build their name-based maps against this at init, after tuvx_init
  type(mappings_t),      protected, public :: photolysis_rate_constants_ordering

contains

  !> Deallocates TUV-x resources
  subroutine reset_tuvx_map_state( grids, profiles, radiators )
    use musica_tuvx, only: grid_map_t, profile_map_t, radiator_map_t

    type(grid_map_t),     pointer :: grids
    type(profile_map_t),  pointer :: profiles
    type(radiator_map_t), pointer :: radiators

    if (associated( grids )) deallocate( grids )
    if (associated( profiles )) deallocate( profiles )
    if (associated( radiators )) deallocate( radiators )

  end subroutine reset_tuvx_map_state

  !> Deallocates objects associated with TUV-x
  subroutine cleanup_tuvx_resources()

    if (associated( height_grid )) then
      deallocate( height_grid )
      height_grid => null()
    end if

    if (associated( wavelength_grid )) then
      deallocate( wavelength_grid )
      wavelength_grid => null()
    end if

    if (associated( temperature_profile )) then
      deallocate( temperature_profile )
      temperature_profile => null()
    end if

    if (associated( surface_albedo_profile )) then
      deallocate( surface_albedo_profile )
      surface_albedo_profile => null()
    end if

    if (associated( extraterrestrial_flux_profile )) then
      deallocate( extraterrestrial_flux_profile )
      extraterrestrial_flux_profile => null()
    end if

    if (associated( dry_air_profile )) then
      deallocate( dry_air_profile )
      dry_air_profile => null()
    end if

    if (associated( O2_profile )) then
      deallocate( O2_profile )
      O2_profile => null()
    end if

    if (associated( O3_profile )) then
      deallocate( O3_profile )
      O3_profile => null()
    end if

    if (associated( cloud_optics )) then
      deallocate( cloud_optics )
      cloud_optics => null()
    end if

    if (associated( aerosol_optics )) then
      deallocate( aerosol_optics )
      aerosol_optics => null()
    end if

  end subroutine cleanup_tuvx_resources

  !> Registers constituent properties with the CCPP needed by TUV-x
  subroutine tuvx_register(dynamic_species_names, tuvx_species, constituent_props, &
                           errmsg, errcode)
    use ccpp_constituent_prop_mod,     only: ccpp_constituent_properties_t
    use musica_ccpp_species,           only: musica_species_t
    use musica_ccpp_tuvx_load_species, only: configure_tuvx_species
    use musica_util,                   only: error_t

    character(len=*),                                 intent(in)  :: dynamic_species_names(:)
    type(musica_species_t),              allocatable, intent(out) :: tuvx_species(:)
    type(ccpp_constituent_properties_t), allocatable, intent(out) :: constituent_props(:)
    character(len=512),                               intent(out) :: errmsg
    integer,                                          intent(out) :: errcode

    call configure_tuvx_species(dynamic_species_names, tuvx_species, constituent_props, &
                                errmsg, errcode)
    if (errcode /= 0) return

  end subroutine tuvx_register

  !> Counts the photolysis reactions in the TUV-x configuration file and
  !! stores the count as number_of_photolysis_rate_constants.
  !!
  !! Runs during the register phase so the host can size the rate-constant
  !! array before the TUV-x core exists: the core is created at init (it
  !! needs grids and eagerly reads cross-section data), but it defines one
  !! rate constant per 'photolysis.reactions' entry, so the entry count
  !! sizes the array and init cross-checks the core's actual ordering.
  !! The read uses TUV-x's own configuration module, so the file is parsed
  !! exactly as the core will parse it (YAML or JSON).
  !! A malformed configuration file aborts here rather than returning an
  !! error code, which is acceptable at register.
  subroutine tuvx_count_photolysis_rate_constants(errmsg, errcode)
    use musica_config, only: config_t

    character(len=512), intent(out) :: errmsg
    integer,            intent(out) :: errcode

    character(len=*), parameter :: my_name = 'TUV-x photolysis reaction count'
    type(config_t) :: config, photolysis_config, reactions_config
    logical        :: found

    errmsg = ''
    errcode = 0

    call config%from_file( trim(filename_of_tuvx_configuration) )
    call config%get( "photolysis", photolysis_config, my_name, found = found )
    if (.not. found) then
      number_of_photolysis_rate_constants = 0
      return
    end if

    call photolysis_config%get( "reactions", reactions_config, my_name, found = found )
    if (.not. found) then
      number_of_photolysis_rate_constants = 0
      return
    end if

    number_of_photolysis_rate_constants = reactions_config%number_of_children()

  end subroutine tuvx_count_photolysis_rate_constants

  !> Initializes TUV-x
  subroutine tuvx_init(vertical_layer_dimension, vertical_interface_dimension, &
                       photolysis_wavelength_grid_interfaces_nm,               &
                       errmsg, errcode)
    use ccpp_constituent_prop_mod, only: ccpp_constituent_prop_ptr_t
    use musica_tuvx, only: grid_map_t, profile_map_t, radiator_map_t
    use musica_util, only: error_t
    use musica_ccpp_util, only: PI
    use musica_ccpp_tuvx_height_grid, &
      only: create_height_grid, height_grid_label, height_grid_unit
    use musica_ccpp_tuvx_wavelength_grid, &
      only: create_wavelength_grid, wavelength_grid_label, wavelength_grid_unit
    use musica_ccpp_tuvx_temperature, &
      only: create_temperature_profile, temperature_label, temperature_unit
    use musica_ccpp_tuvx_surface_albedo, &
      only: create_surface_albedo_profile, surface_albedo_label, surface_albedo_unit
    use musica_ccpp_tuvx_extraterrestrial_flux, &
      only: create_extraterrestrial_flux_profile, extraterrestrial_flux_label, &
            extraterrestrial_flux_unit
    use musica_ccpp_tuvx_gas_species, &
      only: create_dry_air_profile, create_O2_profile, create_O3_profile
    use musica_ccpp_tuvx_cloud_optics, &
      only: create_cloud_optics_radiator, cloud_optics_label
    use musica_ccpp_tuvx_aerosol_optics, &
      only: create_aerosol_optics_radiator, aerosol_optics_label
    use musica_ccpp_tuvx_load_species, &
      only: DRY_AIR_LABEL, O2_LABEL, O3_LABEL, TUVX_GAS_SPECIES_UNITS

    integer,            intent(in)  :: vertical_layer_dimension      ! (count)
    integer,            intent(in)  :: vertical_interface_dimension  ! (count)
    real(kind_phys),    intent(in)  :: photolysis_wavelength_grid_interfaces_nm(:) ! nm
    character(len=512), intent(out) :: errmsg
    integer,            intent(out) :: errcode

    ! local variables
    type(grid_map_t),      pointer :: grids
    type(profile_map_t),   pointer :: profiles
    type(radiator_map_t),  pointer :: radiators
    type(mappings_t),      pointer :: ordering_ptr
    type(error_t)                  :: error
    integer                        :: i_rate, j_rate

    grids => grid_map_t( error )
    if (has_error_occurred( error, errmsg, errcode )) return

    height_grid => create_height_grid( vertical_layer_dimension, &
        vertical_interface_dimension, errmsg, errcode )
    if (errcode /= 0) then
      call reset_tuvx_map_state( grids, null(), null() )
      return
    endif

    call grids%add( height_grid, error )
    if (has_error_occurred( error, errmsg, errcode )) then
      call reset_tuvx_map_state( grids, null(), null() )
      call cleanup_tuvx_resources()
      return
    end if

    wavelength_grid => create_wavelength_grid( &
            photolysis_wavelength_grid_interfaces_nm, errmsg, errcode )
    if (errcode /= 0) then
      call reset_tuvx_map_state( grids, null(), null() )
      call cleanup_tuvx_resources()
      return
    endif

    call grids%add( wavelength_grid, error )
    if (has_error_occurred( error, errmsg, errcode )) then
      call reset_tuvx_map_state( grids, null(), null() )
      call cleanup_tuvx_resources()
      return
    end if

    profiles => profile_map_t( error )
    if (has_error_occurred( error, errmsg, errcode )) then
      call reset_tuvx_map_state( grids, null(), null() )
      call cleanup_tuvx_resources()
      return
    end if

    temperature_profile => create_temperature_profile( height_grid, errmsg, errcode )
    if (errcode /= 0) then
      call reset_tuvx_map_state( grids, profiles, null() )
      call cleanup_tuvx_resources()
      return
    endif

    call profiles%add( temperature_profile, error )
    if (has_error_occurred( error, errmsg, errcode )) then
      call reset_tuvx_map_state( grids, profiles, null() )
      call cleanup_tuvx_resources()
      return
    end if

    surface_albedo_profile => create_surface_albedo_profile( wavelength_grid, &
                                                             errmsg, errcode )
    if (errcode /= 0) then
      call reset_tuvx_map_state( grids, profiles, null() )
      call cleanup_tuvx_resources()
      return
    endif

    call profiles%add( surface_albedo_profile, error )
    if (has_error_occurred( error, errmsg, errcode )) then
      call reset_tuvx_map_state( grids, profiles, null() )
      call cleanup_tuvx_resources()
      return
    end if

    extraterrestrial_flux_profile => create_extraterrestrial_flux_profile( &
      wavelength_grid, photolysis_wavelength_grid_interfaces_nm, errmsg, errcode )
    if (errcode /= 0) then
      call reset_tuvx_map_state( grids, profiles, null() )
      call cleanup_tuvx_resources()
      return
    endif

    call profiles%add( extraterrestrial_flux_profile, error )
    if (has_error_occurred( error, errmsg, errcode )) then
      call reset_tuvx_map_state( grids, profiles, null() )
      call cleanup_tuvx_resources()
      return
    end if

    dry_air_profile => create_dry_air_profile( height_grid, errmsg, errcode )
    if (errcode /= 0) then
      call reset_tuvx_map_state( grids, profiles, null() )
      call cleanup_tuvx_resources()
      return
    endif

    call profiles%add( dry_air_profile, error )
    if (has_error_occurred( error, errmsg, errcode )) then
      call reset_tuvx_map_state( grids, profiles, null() )
      call cleanup_tuvx_resources()
      return
    end if

    O2_profile => create_O2_profile( height_grid, errmsg, errcode )
    if (errcode /= 0) then
      call reset_tuvx_map_state( grids, profiles, null() )
      call cleanup_tuvx_resources()
      return
    endif

    call profiles%add( O2_profile, error )
    if (has_error_occurred( error, errmsg, errcode )) then
      call reset_tuvx_map_state( grids, profiles, null() )
      call cleanup_tuvx_resources()
      return
    end if

    O3_profile => create_O3_profile( height_grid, errmsg, errcode )
    if (errcode /= 0) then
      call reset_tuvx_map_state( grids, profiles, null() )
      call cleanup_tuvx_resources()
      return
    endif

    call profiles%add( O3_profile, error )
    if (has_error_occurred( error, errmsg, errcode )) then
      call reset_tuvx_map_state( grids, profiles, null() )
      call cleanup_tuvx_resources()
      return
    end if

    radiators => radiator_map_t( error )
    if (has_error_occurred( error, errmsg, errcode )) then
      call reset_tuvx_map_state( grids, profiles, null() )
      call cleanup_tuvx_resources()
      return
    end if

    cloud_optics => create_cloud_optics_radiator( height_grid, wavelength_grid, &
                                                  errmsg, errcode )
    if (errcode /= 0) then
      call reset_tuvx_map_state( grids, profiles, radiators )
      call cleanup_tuvx_resources()
      return
    endif

    call radiators%add( cloud_optics, error )
    if (has_error_occurred( error, errmsg, errcode )) then
      call reset_tuvx_map_state( grids, profiles, radiators )
      call cleanup_tuvx_resources()
      return
    end if

    aerosol_optics => create_aerosol_optics_radiator( height_grid, wavelength_grid, &
                                                      errmsg, errcode )
    if (errcode /= 0) then
      call reset_tuvx_map_state( grids, profiles, radiators )
      call cleanup_tuvx_resources()
      return
    endif

    call radiators%add( aerosol_optics, error )
    if (has_error_occurred( error, errmsg, errcode )) then
      call reset_tuvx_map_state( grids, profiles, radiators )
      call cleanup_tuvx_resources()
      return
    end if

    tuvx => tuvx_t( trim(filename_of_tuvx_configuration), grids, profiles, &
                    radiators, error )
    if (has_error_occurred( error, errmsg, errcode )) then
      call reset_tuvx_map_state( grids, profiles, radiators )
      call cleanup_tuvx_resources()
      return
    end if

    call reset_tuvx_map_state( grids, profiles, radiators )
    call cleanup_tuvx_resources()

    ! Gets resources associated with TUV-x from 'tuvx' pointer
    grids => tuvx%get_grids( error )
    if (has_error_occurred( error, errmsg, errcode )) then
      deallocate( tuvx )
      tuvx => null()
      call cleanup_tuvx_resources()
      return
    end if

    height_grid => grids%get( height_grid_label, height_grid_unit, error )
    if (has_error_occurred( error, errmsg, errcode )) then
      deallocate( tuvx )
      tuvx => null()
      call reset_tuvx_map_state( grids, null(), null() )
      call cleanup_tuvx_resources()
      return
    end if

    wavelength_grid => grids%get( wavelength_grid_label, wavelength_grid_unit, &
                                  error )
    if (has_error_occurred( error, errmsg, errcode )) then
      deallocate( tuvx )
      tuvx => null()
      call reset_tuvx_map_state( grids, null(), null() )
      call cleanup_tuvx_resources()
      return
    end if

    profiles => tuvx%get_profiles( error )
    if (has_error_occurred( error, errmsg, errcode )) then
      deallocate( tuvx )
      tuvx => null()
      call reset_tuvx_map_state( grids, null(), null() )
      call cleanup_tuvx_resources()
      return
    end if

    temperature_profile => profiles%get( temperature_label, temperature_unit, error )
    if (has_error_occurred( error, errmsg, errcode )) then
      deallocate( tuvx )
      tuvx => null()
      call reset_tuvx_map_state( grids, profiles, null() )
      call cleanup_tuvx_resources()
      return
    end if

    surface_albedo_profile => profiles%get( surface_albedo_label, surface_albedo_unit, error )
    if (has_error_occurred( error, errmsg, errcode )) then
      deallocate( tuvx )
      tuvx => null()
      call reset_tuvx_map_state( grids, profiles, null() )
      call cleanup_tuvx_resources()
      return
    end if

    extraterrestrial_flux_profile => &
      profiles%get( extraterrestrial_flux_label, extraterrestrial_flux_unit, error )
    if (has_error_occurred( error, errmsg, errcode )) then
      deallocate( tuvx )
      tuvx => null()
      call reset_tuvx_map_state( grids, profiles, null() )
      call cleanup_tuvx_resources()
      return
    end if

    dry_air_profile => profiles%get( DRY_AIR_LABEL, TUVX_GAS_SPECIES_UNITS, error )
    if (has_error_occurred( error, errmsg, errcode )) then
      deallocate( tuvx )
      tuvx => null()
      call reset_tuvx_map_state( grids, profiles, null() )
      call cleanup_tuvx_resources()
      return
    end if

    O2_profile => profiles%get( O2_LABEL, TUVX_GAS_SPECIES_UNITS, error )
    if (has_error_occurred( error, errmsg, errcode )) then
      deallocate( tuvx )
      tuvx => null()
      call reset_tuvx_map_state( grids, profiles, null() )
      call cleanup_tuvx_resources()
      return
    end if

    O3_profile => profiles%get( O3_LABEL, TUVX_GAS_SPECIES_UNITS, error )
    if (has_error_occurred( error, errmsg, errcode )) then
      deallocate( tuvx )
      tuvx => null()
      call reset_tuvx_map_state( grids, profiles, null() )
      call cleanup_tuvx_resources()
      return
    end if

    radiators => tuvx%get_radiators( error )
    if (has_error_occurred( error, errmsg, errcode )) then
      deallocate( tuvx )
      tuvx => null()
      call reset_tuvx_map_state( grids, profiles, null() )
      call cleanup_tuvx_resources()
      return
    end if

    cloud_optics => radiators%get( cloud_optics_label, error )
    if (has_error_occurred( error, errmsg, errcode )) then
      deallocate( tuvx )
      tuvx => null()
      call reset_tuvx_map_state( grids, profiles, radiators )
      call cleanup_tuvx_resources()
      return
    end if

    aerosol_optics => radiators%get( aerosol_optics_label, error )
    if (has_error_occurred( error, errmsg, errcode )) then
      deallocate( tuvx )
      tuvx => null()
      call reset_tuvx_map_state( grids, profiles, radiators )
      call cleanup_tuvx_resources()
      return
    end if

    call reset_tuvx_map_state( grids, profiles, radiators )

    ordering_ptr => tuvx%get_photolysis_rate_constants_ordering( error )
    if (has_error_occurred( error, errmsg, errcode )) then
      deallocate( tuvx )
      tuvx => null()
      call cleanup_tuvx_resources()
      return
    end if

    ! The output array was sized at register from the configuration file's
    ! reaction count; the C interface trusts that shape, so a mismatch here
    ! would silently overrun memory in tuvx%run. Fail loudly instead.
    if (ordering_ptr%size() /= number_of_photolysis_rate_constants) then
      write(errmsg, '(a,i0,a,i0,a)') &
          "[MUSICA Error] TUV-x core defines ", ordering_ptr%size(), &
          " photolysis rate constants but the register phase counted ", &
          number_of_photolysis_rate_constants, &
          " reactions in the configuration file."
      errcode = 1
      deallocate( ordering_ptr )
      deallocate( tuvx )
      tuvx => null()
      call cleanup_tuvx_resources()
      return
    end if

    ! Duplicate names would make every entry after the first unreachable by
    ! the name-based consumer mappings, silently zeroing those rates.
    do i_rate = 1, number_of_photolysis_rate_constants - 1
      do j_rate = i_rate + 1, number_of_photolysis_rate_constants
        if (ordering_ptr%name( i_rate ) == ordering_ptr%name( j_rate )) then
          errmsg = "[MUSICA Error] Duplicate TUV-x photolysis reaction name '" // &
                   ordering_ptr%name( i_rate ) // "' in the configuration file."
          errcode = 1
          deallocate( ordering_ptr )
          deallocate( tuvx )
          tuvx => null()
          call cleanup_tuvx_resources()
          return
        end if
      end do
    end do

    ! Keep a module-level copy for consumers to build their maps against
    photolysis_rate_constants_ordering = ordering_ptr
    deallocate( ordering_ptr )

  end subroutine tuvx_init

  !> Calculates photolysis rate constants for the current model conditions
  subroutine tuvx_run(temperature, dry_air_density,                 &
                      constituents,                                 &
                      geopotential_height_wrt_surface_at_midpoint,  &
                      geopotential_height_wrt_surface_at_interface, &
                      surface_geopotential, surface_temperature,    &
                      surface_albedo,                               &
                      extraterrestrial_flux,                        &
                      standard_gravitational_acceleration,          &
                      cloud_area_fraction,                          &
                      air_pressure_thickness,                       &
                      solar_zenith_angle,                           &
                      max_solar_zenith_angle,                       &
                      earth_sun_distance,                           &
                      photolysis_rates,                             &
                      errmsg, errcode)
    use musica_util,                            only: error_t
    use musica_ccpp_tuvx_height_grid,           only: set_height_grid_values, calculate_heights
    use musica_ccpp_tuvx_temperature,           only: set_temperature_values
    use musica_ccpp_util,                       only: has_error_occurred, PI
    use musica_ccpp_tuvx_surface_albedo,        only: set_surface_albedo_values
    use musica_ccpp_tuvx_extraterrestrial_flux, only: set_extraterrestrial_flux_values
    use musica_ccpp_tuvx_cloud_optics,          only: set_cloud_optics_values
    use musica_ccpp_tuvx_aerosol_optics,        only: set_aerosol_optics_values
    use musica_ccpp_tuvx_load_species,          only: index_cloud_liquid_water_content, &
                                                      index_dry_air, index_O2, index_O3
    use musica_ccpp_tuvx_gas_species,           only: set_gas_species_values

    real(kind_phys),    intent(in)    :: temperature(:,:)                                  ! K (column, layer)
    real(kind_phys),    intent(in)    :: dry_air_density(:,:)                              ! kg m-3 (column, layer)
    real(kind_phys),    intent(in)    :: constituents(:,:,:)                               ! kg kg-1 (column, layer, constituent)
    real(kind_phys),    intent(in)    :: geopotential_height_wrt_surface_at_midpoint(:,:)  ! m (column, layer)
    real(kind_phys),    intent(in)    :: geopotential_height_wrt_surface_at_interface(:,:) ! m (column, interface)
    real(kind_phys),    intent(in)    :: surface_geopotential(:)                           ! m2 s-2 (column)
    real(kind_phys),    intent(in)    :: surface_temperature(:)                            ! K (column)
    real(kind_phys),    intent(in)    :: surface_albedo(:)                                 ! fraction (column)
    real(kind_phys),    intent(in)    :: extraterrestrial_flux(:)              ! photons cm-2 s-1 nm-1 (wavelength interface)
    real(kind_phys),    intent(in)    :: standard_gravitational_acceleration               ! m s-2
    real(kind_phys),    intent(in)    :: cloud_area_fraction(:,:)                          ! fraction (column, layer)
    real(kind_phys),    intent(in)    :: air_pressure_thickness(:,:)                       ! Pa (column, layer)
    real(kind_phys),    intent(in)    :: solar_zenith_angle(:)                             ! radians (column)
    real(kind_phys),    intent(in)    :: max_solar_zenith_angle                            ! degrees
    real(kind_phys),    intent(in)    :: earth_sun_distance                                ! AU
    real(kind_phys),    intent(inout) :: photolysis_rates(:,:,:)               ! s-1 (column, layer, TUV-x rate ordering)
    character(len=512), intent(out)   :: errmsg
    integer,            intent(out)   :: errcode

    ! local variables
    real(kind_phys), dimension(size(geopotential_height_wrt_surface_at_midpoint, dim = 2))  :: height_midpoints
    real(kind_phys), dimension(size(geopotential_height_wrt_surface_at_interface, dim = 2)) :: height_interfaces
    real(kind_phys), dimension(size(height_interfaces))                                     :: height_deltas ! km
    ! TUV-x returns rates on the pver+2 edges of its height grid; the
    ! surface edge (1) and model-top edge (pver+2) are dropped on copy-out
    real(kind_phys), dimension(size(photolysis_rates, dim=2)+2, &
                               number_of_photolysis_rate_constants) :: rate_constants_edges, & ! s-1
                                                                       heating_rates           ! K s-1 (TODO: check units)
    real(kind_phys) :: reciprocal_of_gravitational_acceleration ! s2 m-1
    real(kind_phys) :: solar_zenith_angle_degrees
    type(error_t)   :: error
    integer         :: i_col, i_level, index

    reciprocal_of_gravitational_acceleration = 1.0_kind_phys / standard_gravitational_acceleration

    call set_extraterrestrial_flux_values( extraterrestrial_flux_profile,            &
                                           extraterrestrial_flux, errmsg, errcode )
    if (errcode /= 0) return

    do i_col = 1, size(temperature, dim=1)

      ! check if solar zenith angle is within the range to calculate photolysis rate constants
      solar_zenith_angle_degrees = solar_zenith_angle(i_col) * 180.0_kind_phys / PI
      if (solar_zenith_angle_degrees > max_solar_zenith_angle .or. &
          solar_zenith_angle_degrees < MIN_SOLAR_ZENITH_ANGLE) then
        rate_constants_edges(:,:) = 0.0_kind_phys
      else
        call calculate_heights( geopotential_height_wrt_surface_at_midpoint(i_col,:),  &
                                geopotential_height_wrt_surface_at_interface(i_col,:), &
                                surface_geopotential(i_col),                           &
                                reciprocal_of_gravitational_acceleration,              &
                                height_midpoints, height_interfaces )
        call set_height_grid_values( height_grid, height_midpoints, height_interfaces, &
                                     height_deltas, errmsg, errcode )
        if (errcode /= 0) return

        ! surface albedo with respect to direct UV/visible radiation
        call set_surface_albedo_values( surface_albedo_profile, surface_albedo(i_col), &
                                        errmsg, errcode )
        if (errcode /= 0) return

        call set_temperature_values( temperature_profile, temperature(i_col,:), &
                                   surface_temperature(i_col), errmsg, errcode )
        if (errcode /= 0) return

        call set_cloud_optics_values( cloud_optics, cloud_area_fraction(i_col,:), &
              air_pressure_thickness(i_col,:), &
              constituents(i_col,:,index_cloud_liquid_water_content), &
              reciprocal_of_gravitational_acceleration, errmsg, errcode )
        if (errcode /= 0) return

        call set_gas_species_values( dry_air_profile, dry_air_density(i_col,:), &
              constituents(i_col,:,index_dry_air), height_deltas, index_dry_air, &
              errmsg, errcode )
        if (errcode /= 0) return

        call set_gas_species_values( O2_profile, dry_air_density(i_col,:), &
              constituents(i_col,:,index_O2), height_deltas, index_O2, &
              errmsg, errcode )
        if (errcode /= 0) return

        call set_gas_species_values( O3_profile, dry_air_density(i_col,:), &
              constituents(i_col,:,index_O3), height_deltas, index_O3, &
              errmsg, errcode )
        if (errcode /= 0) return

        call set_aerosol_optics_values( aerosol_optics, errmsg, errcode )
        if (errcode /= 0) return

        ! calculate photolysis rate constants and heating rates
        call tuvx%run( solar_zenith_angle(i_col), earth_sun_distance, &
                       rate_constants_edges(:,:), heating_rates(:,:), &
                       error )
        if (has_error_occurred( error, errmsg, errcode )) return

        ! filter out negative photolysis rate constants
        rate_constants_edges(:,:) = &
            max( rate_constants_edges(:,:), 0.0_kind_phys )
      end if ! solar zenith angle check

      ! copy to the host vertical grid, keeping TUV-x's rate-constant
      ! ordering; consumers apply their own name-based mapping
      do i_level = 1, size(photolysis_rates, dim=2)
        index = size(photolysis_rates, dim=2) - i_level + 2
        photolysis_rates(i_col,i_level,:) = rate_constants_edges(index,:)
      end do
    end do

  end subroutine tuvx_run

  !> Finalizes TUV-x
  subroutine tuvx_final(errmsg, errcode)
    use musica_ccpp_tuvx_extraterrestrial_flux, &
      only: cleanup_photolysis_wavelength_grid_interfaces

    character(len=512), intent(out) :: errmsg
    integer,            intent(out) :: errcode

    errmsg = ''
    errcode = 0

    call cleanup_tuvx_resources()
    call cleanup_photolysis_wavelength_grid_interfaces()

    if (associated( tuvx )) then
      deallocate( tuvx )
      tuvx => null()
    end if

  end subroutine tuvx_final

end module musica_ccpp_tuvx
