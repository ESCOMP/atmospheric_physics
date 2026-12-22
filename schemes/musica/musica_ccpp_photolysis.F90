! Copyright (C) 2024-2026 University Corporation for Atmospheric Research
! SPDX-License-Identifier: Apache-2.0

!> Photolysis rate constant calculation using TUV-x.
!! Publishes rate constants and reaction names in TUV-x ordering.
module musica_ccpp_photolysis

  implicit none
  private

  public :: musica_ccpp_photolysis_register, musica_ccpp_photolysis_init, &
            musica_ccpp_photolysis_run, musica_ccpp_photolysis_final

contains

  !> \section arg_table_musica_ccpp_photolysis_register Argument Table
  !! \htmlinclude musica_ccpp_photolysis_register.html
  !!
  !! Must follow musica_ccpp in the suite when MICM is active.
  subroutine musica_ccpp_photolysis_register(constituent_props, &
      number_of_tuvx_photolysis_rate_constants, errmsg, errcode)
    use ccpp_constituent_prop_mod,     only: ccpp_constituent_properties_t
    use musica_ccpp_photolysis_namelist, only: filename_of_tuvx_configuration, &
                                               tuvx_dynamic_constituents
    use musica_ccpp_species,           only: musica_species_t, register_tuvx_species
    use musica_ccpp_tuvx,              only: tuvx_register, &
                                             tuvx_count_photolysis_rate_constants, &
                                             number_of_photolysis_rate_constants
    use musica_ccpp_tuvx_load_species, only: check_tuvx_species_initialization
    use musica_ccpp_util,              only: set_do_tuvx

    type(ccpp_constituent_properties_t), allocatable, intent(out) :: constituent_props(:)
    integer,                                          intent(out) :: number_of_tuvx_photolysis_rate_constants
    character(len=512),                               intent(out) :: errmsg
    integer,                                          intent(out) :: errcode

    ! local variables
    type(musica_species_t), allocatable :: tuvx_species(:)

    errmsg = ''
    errcode = 0

    if (trim(filename_of_tuvx_configuration) == "none") then
      call set_do_tuvx(.false.)
      number_of_tuvx_photolysis_rate_constants = 0
      allocate( constituent_props(0), stat=errcode, errmsg=errmsg )
      return
    end if
    call set_do_tuvx(.true.)

    call tuvx_count_photolysis_rate_constants(errmsg, errcode)
    if (errcode /= 0) return
    number_of_tuvx_photolysis_rate_constants = number_of_photolysis_rate_constants

    call tuvx_register(tuvx_dynamic_constituents, tuvx_species, constituent_props, &
                       errmsg, errcode)
    if (errcode /= 0) return

    call register_tuvx_species(tuvx_species)
    call check_tuvx_species_initialization(errmsg, errcode)
    if (errcode /= 0) return

  end subroutine musica_ccpp_photolysis_register

  !> \section arg_table_musica_ccpp_photolysis_init Argument Table
  !! \htmlinclude musica_ccpp_photolysis_init.html
  subroutine musica_ccpp_photolysis_init(vertical_layer_dimension, &
      vertical_interface_dimension, photolysis_wavelength_grid_interfaces, &
      photolysis_rate_constant_names, errmsg, errcode)
    use ccpp_kinds,          only: kind_phys
    use musica_ccpp_species, only: initialize_tuvx_species_indices, &
                                   check_tuvx_initialization
    use musica_ccpp_tuvx,    only: tuvx_init, photolysis_rate_constants_ordering
    use musica_ccpp_util,    only: do_tuvx, m_to_nm

    integer,            intent(in)  :: vertical_layer_dimension                 ! (count)
    integer,            intent(in)  :: vertical_interface_dimension             ! (count)
    real(kind_phys),    intent(in)  :: photolysis_wavelength_grid_interfaces(:) ! m
    character(len=64),  intent(out) :: photolysis_rate_constant_names(:)        ! TUV-x rate ordering
    character(len=512), intent(out) :: errmsg
    integer,            intent(out) :: errcode

    ! local variables
    real(kind_phys), dimension(size(photolysis_wavelength_grid_interfaces)) &
                                    :: photolysis_wavelength_grid_interfaces_nm ! nm
    integer                         :: i_rate

    errmsg = ''
    errcode = 0
    photolysis_rate_constant_names(:) = ''

    if (.not. do_tuvx) return

    if (size(photolysis_wavelength_grid_interfaces) < 2) then
      errmsg = "MUSICA: Internal error: invalid photolysis_wavelength_grid_interfaces size."
      errcode = 1
      return
    end if
    photolysis_wavelength_grid_interfaces_nm(:) = &
        photolysis_wavelength_grid_interfaces(:) * m_to_nm

    call tuvx_init(vertical_layer_dimension, vertical_interface_dimension, &
                   photolysis_wavelength_grid_interfaces_nm, errmsg, errcode)
    if (errcode /= 0) return

    do i_rate = 1, size(photolysis_rate_constant_names)
      if (len(photolysis_rate_constants_ordering%name(i_rate)) > &
          len(photolysis_rate_constant_names)) then
        errmsg = "[MUSICA Error] TUV-x photolysis reaction name '" // &
                 photolysis_rate_constants_ordering%name(i_rate) // "' is too long."
        errcode = 1
        return
      end if
      photolysis_rate_constant_names(i_rate) = &
          photolysis_rate_constants_ordering%name(i_rate)
    end do

    call initialize_tuvx_species_indices(errmsg, errcode)
    if (errcode /= 0) return

    call check_tuvx_initialization(errmsg, errcode)
    if (errcode /= 0) return

  end subroutine musica_ccpp_photolysis_init

  !> \section arg_table_musica_ccpp_photolysis_run Argument Table
  !! \htmlinclude musica_ccpp_photolysis_run.html
  !!
  !! Surface temperature and albedo use coupler fields ('cam_in%ts', 'cam_in%asdir' in CAM).
  subroutine musica_ccpp_photolysis_run(temperature, dry_air_density, constituents,          &
                                        geopotential_height_wrt_surface_at_midpoint,         &
                                        geopotential_height_wrt_surface_at_interface,        &
                                        surface_geopotential, surface_temperature,           &
                                        surface_albedo, extraterrestrial_flux,               &
                                        standard_gravitational_acceleration,                 &
                                        cloud_area_fraction, air_pressure_thickness,         &
                                        solar_zenith_angle, max_solar_zenith_angle,          &
                                        earth_sun_distance,                                  &
                                        photolysis_rate_constants, errmsg, errcode)
    use ccpp_kinds,          only: kind_phys
    use musica_ccpp_tuvx,    only: tuvx_run
    use musica_ccpp_util,    only: do_tuvx
    use musica_ccpp_species, only: number_of_tuvx_species, tuvx_indices_constituent_props, &
                                   extract_subset_constituents

    real(kind_phys), target, intent(in)  :: temperature(:,:)                                  ! K (column, layer)
    real(kind_phys), target, intent(in)  :: dry_air_density(:,:)                              ! kg m-3 (column, layer)
    real(kind_phys), target, intent(in)  :: constituents(:,:,:)                               ! kg kg-1 (column, layer, constituent)
    real(kind_phys),         intent(in)  :: geopotential_height_wrt_surface_at_midpoint(:,:)  ! m (column, layer)
    real(kind_phys),         intent(in)  :: geopotential_height_wrt_surface_at_interface(:,:) ! m (column, interface)
    real(kind_phys),         intent(in)  :: surface_geopotential(:)                           ! m2 s-2 (column)
    real(kind_phys),         intent(in)  :: surface_temperature(:)                            ! K (column)
    real(kind_phys),         intent(in)  :: surface_albedo(:)                                 ! fraction (column)
    real(kind_phys),         intent(in)  :: extraterrestrial_flux(:)              ! photons cm-2 s-1 nm-1 (wavelength interface)
    real(kind_phys),         intent(in)  :: standard_gravitational_acceleration               ! m s-2
    real(kind_phys),         intent(in)  :: cloud_area_fraction(:,:)                          ! fraction (column, layer)
    real(kind_phys),         intent(in)  :: air_pressure_thickness(:,:)                       ! Pa (column, layer)
    real(kind_phys),         intent(in)  :: solar_zenith_angle(:)                             ! radians (column)
    real(kind_phys),         intent(in)  :: max_solar_zenith_angle                            ! degrees
    real(kind_phys),         intent(in)  :: earth_sun_distance                                ! AU
    real(kind_phys),         intent(out) :: photolysis_rate_constants(:,:,:)      ! s-1 (column, layer, TUV-x rate ordering)
    character(len=*),        intent(out) :: errmsg
    integer,                 intent(out) :: errcode

    ! local variables
    real(kind_phys), dimension(size(constituents, dim=1), &
                               size(constituents, dim=2), &
                               number_of_tuvx_species) :: constituents_tuvx_species ! kg kg-1

    errmsg = ''
    errcode = 0

    photolysis_rate_constants(:,:,:) = 0.0_kind_phys

    if (.not. do_tuvx) return

    call extract_subset_constituents(tuvx_indices_constituent_props, constituents, &
                                     constituents_tuvx_species, errmsg, errcode)
    if (errcode /= 0) return

    call tuvx_run(temperature, dry_air_density,                 &
                  constituents_tuvx_species,                    &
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
                  photolysis_rate_constants,                    &
                  errmsg, errcode)
    if (errcode /= 0) return

  end subroutine musica_ccpp_photolysis_run

  !> \section arg_table_musica_ccpp_photolysis_final Argument Table
  !! \htmlinclude musica_ccpp_photolysis_final.html
  subroutine musica_ccpp_photolysis_final(errmsg, errcode)
    use musica_ccpp_species, only: cleanup_tuvx_species
    use musica_ccpp_tuvx,    only: tuvx_final

    character(len=512), intent(out) :: errmsg
    integer,            intent(out) :: errcode

    call cleanup_tuvx_species()

    call tuvx_final(errmsg, errcode)
    if (errcode /= 0) return

  end subroutine musica_ccpp_photolysis_final

end module musica_ccpp_photolysis
