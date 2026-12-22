! Copyright (C) 2024-2025 University Corporation for Atmospheric Research
! SPDX-License-Identifier: Apache-2.0
program test_tuvx_load_species

  use musica_ccpp_tuvx_load_species

  implicit none

#define ASSERT(x) if (.not.(x)) then; write(*,*) "Assertion failed[", __FILE__, ":", __LINE__, "]: x"; stop 1; endif
#define ASSERT_NEAR( a, b, abs_error ) if( (abs(a - b) >= abs_error) .and. (abs(a - b) /= 0.0) ) then; write(*,*) "Assertion failed[", __FILE__, ":", __LINE__, "]: a, b"; stop 1; endif

  call test_configure_shared_gas_species_tuvx_micm()
  call test_configure_partial_shared_gas_species()
  call test_configure_no_shared_gas_species()
  call test_configure_species_owned_by_other_providers()

contains

  subroutine test_configure_shared_gas_species_tuvx_micm()
    ! There are three gas species required for TUV-x: dry air, O2, and O3.
    ! This test focuses on configuring MUSICA species and constituent properties
    ! when the MICM species include all of these. Cloud liquid water content
    ! is the only component specific to TUVX.
    use ccpp_kinds,                only: kind_phys
    use ccpp_constituent_prop_mod, only: ccpp_constituent_properties_t
    use musica_ccpp_species,       only: musica_species_t, MUSICA_INT_UNASSIGNED, &
                                         register_micm_species, cleanup_micm_species, &
                                         micm_species_set
    use musica_util,               only: error_t

    integer, parameter                               :: NUM_MICM_SPECIES = 6
    integer, parameter                               :: NUM_SHARED_SPECIES_BETWEEN_MICM_TUVX = 3
    integer, parameter                               :: NUM_TUVX_CONSTITUENTS = 4
    type(musica_species_t)                           :: micm_species(NUM_MICM_SPECIES)
    type(musica_species_t),              allocatable :: tuvx_species(:)
    type(ccpp_constituent_properties_t)              :: micm_constituent_props(NUM_MICM_SPECIES)
    type(ccpp_constituent_properties_t), allocatable :: tuvx_constituent_props(:)
    character(len=512)                               :: errmsg
    integer                                          :: errcode
    real(kind_phys)                                  :: molar_mass_group(NUM_MICM_SPECIES) = &
      [0.1_kind_phys, 0.2_kind_phys, 0.3_kind_phys, 0.4_kind_phys, 0.5_kind_phys, 0.6_kind_phys]
    integer                                          :: i_species
    character(len=512)                               :: species_names(NUM_MICM_SPECIES)
    character(len=512)                               :: name, unit, species_name
    real(kind_phys)                                  :: molar_mass   ! kg mol-1
    real(kind_phys)                                  :: scale_height ! km
    integer                                          :: index_musica, index_constituent_props
    logical                                          :: is_advected, tmp_bool, has_profile
    ! Every TUV-x species may be registered as a dynamic constituent,
    ! which is the namelist default (tuvx_dynamic_constituents)
    character(len=32), parameter                     :: ALL_DYNAMIC_SPECIES(4) = &
        [ character(len=32) :: 'CLDLIQ', 'air', 'O2', 'O3' ]

    species_names(1) = 'N2'
    species_names(2) = 'O2'  ! shared species
    species_names(3) = 'FOO'
    species_names(4) = 'O1D'
    species_names(5) = 'air' ! shared species
    species_names(6) = 'O3'  ! shared species

    do i_species = 1, NUM_MICM_SPECIES
      call micm_constituent_props(i_species)%instantiate( &
      std_name = trim(species_names(i_species)), &
      long_name = trim(species_names(i_species)), &
      diag_name = trim(species_names(i_species)), &
      units = 'kg kg-1', &
      vertical_dim = 'vertical_layer_dimension', &
      default_value = 0.0_kind_phys, &
      min_value = 0.0_kind_phys, &
      molar_mass = molar_mass_group(i_species), &
      advected = .true., &
      errcode = errcode, &
      errmsg = errmsg)

      micm_species(i_species) = musica_species_t( &
        name = species_names(i_species), &
        unit = 'kg kg-1', &
        molar_mass = molar_mass_group(i_species), &
        index_musica_species = i_species )
    end do

    ! The MICM register phase runs first and publishes its species set
    call register_micm_species( micm_species )

    call configure_tuvx_species( ALL_DYNAMIC_SPECIES, tuvx_species, tuvx_constituent_props, &
                                 errmsg, errcode )
    ASSERT(errcode == 0)
    ASSERT(allocated(tuvx_constituent_props))
    ASSERT(size(tuvx_constituent_props) == NUM_TUVX_CONSTITUENTS - NUM_SHARED_SPECIES_BETWEEN_MICM_TUVX)
    do i_species = 1, size(tuvx_constituent_props)
      ASSERT(tuvx_constituent_props(i_species)%is_instantiated(errcode, errmsg))
      call tuvx_constituent_props(i_species)%standard_name(species_name, errcode, errmsg)
      ASSERT(errcode == 0)
      call tuvx_constituent_props(i_species)%molar_mass(molar_mass, errcode, errmsg)
      ASSERT(errcode == 0)
      call tuvx_constituent_props(i_species)%is_advected(is_advected, errcode, errmsg)
      ASSERT(errcode == 0)
      tmp_bool = (trim(species_name) == 'cloud_liquid_water_mixing_ratio_wrt_moist_air_and_condensed_water' .and. &
                  molar_mass == 0.018_kind_phys .and. is_advected)
      ASSERT(tmp_bool)
    end do

    ASSERT(allocated(tuvx_species))
    ASSERT(size(tuvx_species) == NUM_TUVX_CONSTITUENTS)
    do i_species = 1, size(tuvx_species)
      name = tuvx_species(i_species)%name
      unit = tuvx_species(i_species)%unit
      molar_mass = tuvx_species(i_species)%molar_mass
      scale_height = tuvx_species(i_species)%scale_height
      index_musica = tuvx_species(i_species)%index_musica_species
      index_constituent_props = tuvx_species(i_species)%index_constituent_props
      has_profile = tuvx_species(i_species)%profiled
      tmp_bool = (trim(name) == 'air' .and. trim(unit) == 'molecule cm-3' .and. molar_mass == 0.0289644_kind_phys .and. &
                scale_height == 8.01_kind_phys .and. index_musica == 2 .and. index_constituent_props == MUSICA_INT_UNASSIGNED &
                .and. has_profile) .or.  &
                (trim(name) == 'O2' .and. trim(unit) == 'molecule cm-3' .and. molar_mass == 0.0319988_kind_phys  .and. &
                scale_height == 7.0_kind_phys .and. index_musica == 3 .and. index_constituent_props == MUSICA_INT_UNASSIGNED &
                .and. has_profile) .or.  &
                (trim(name) == 'O3' .and. trim(unit) == 'molecule cm-3' .and. molar_mass == 0.0479982_kind_phys .and. &
                scale_height == 7.0_kind_phys .and. index_musica == 4 .and. index_constituent_props == MUSICA_INT_UNASSIGNED &
                .and. has_profile) .or.  &
                (trim(name) == 'cloud_liquid_water_mixing_ratio_wrt_moist_air_and_condensed_water' .and. &
                trim(unit) == 'kg kg-1' .and. molar_mass == 0.018_kind_phys .and. &
                scale_height == 0.0_kind_phys .and. index_musica == 1 .and. index_constituent_props == MUSICA_INT_UNASSIGNED &
                .and. .not. has_profile)
      ASSERT(tmp_bool)
    end do

    call check_tuvx_species_initialization( errmsg, errcode )
    ASSERT(errcode == 0)
    ASSERT(index_cloud_liquid_water_content == 1)
    ASSERT(index_dry_air == 2)
    ASSERT(index_O2 == 3)
    ASSERT(index_O3 == 4)

    ! Only the MICM species shared with TUV-x are marked as profiled
    do i_species = 1, size(micm_species_set)
      select case (trim(micm_species_set(i_species)%name))
      case ('air')
        ASSERT(micm_species_set(i_species)%profiled)
        ASSERT(micm_species_set(i_species)%scale_height == 8.01_kind_phys)
      case ('O2')
        ASSERT(micm_species_set(i_species)%profiled)
        ASSERT(micm_species_set(i_species)%scale_height == 7.0_kind_phys)
      case ('O3')
        ASSERT(micm_species_set(i_species)%profiled)
        ASSERT(micm_species_set(i_species)%scale_height == 7.0_kind_phys)
      case default
        ASSERT(.not. micm_species_set(i_species)%profiled)
      end select
    end do

    do i_species = 1, size(micm_species)
      call micm_species(i_species)%deallocate()
    end do
    do i_species = 1, size(tuvx_species)
      call tuvx_species(i_species)%deallocate()
    end do
    deallocate(tuvx_species)
    deallocate(tuvx_constituent_props)
    call cleanup_micm_species()

  end subroutine test_configure_shared_gas_species_tuvx_micm

  subroutine test_configure_partial_shared_gas_species()
    ! This test case applies when some gas species are registered in MICM.
    ! It checks which species are already registered and which are not,
    ! adding only the new species to the constituent properties.
    use ccpp_kinds,                only: kind_phys
    use ccpp_constituent_prop_mod, only: ccpp_constituent_properties_t
    use musica_ccpp_species,       only: musica_species_t, MUSICA_INT_UNASSIGNED, &
                                         register_micm_species, cleanup_micm_species, &
                                         micm_species_set
    use musica_util,               only: error_t

    integer, parameter                               :: NUM_MICM_SPECIES = 6
    integer, parameter                               :: NUM_SHARED_SPECIES_BETWEEN_MICM_TUVX = 2
    integer, parameter                               :: NUM_TUVX_CONSTITUENTS = 4
    type(musica_species_t)                           :: micm_species(NUM_MICM_SPECIES)
    type(musica_species_t),              allocatable :: tuvx_species(:)
    type(ccpp_constituent_properties_t)              :: micm_constituent_props(NUM_MICM_SPECIES)
    type(ccpp_constituent_properties_t), allocatable :: tuvx_constituent_props(:)
    character(len=512)                               :: errmsg
    integer                                          :: errcode
    real(kind_phys)                                  :: molar_mass_group(NUM_MICM_SPECIES) = &
      [0.1_kind_phys, 0.2_kind_phys, 0.3_kind_phys, 0.4_kind_phys, 0.5_kind_phys, 0.6_kind_phys]
    integer                                          :: i_species
    character(len=512)                               :: species_names(NUM_MICM_SPECIES)
    character(len=512)                               :: name, unit, species_name
    real(kind_phys)                                  :: molar_mass   ! kg mol-1
    real(kind_phys)                                  :: scale_height ! km
    integer                                          :: index_musica, index_constituent_props
    logical                                          :: is_advected, tmp_bool, has_profile
    ! Every TUV-x species may be registered as a dynamic constituent,
    ! which is the namelist default (tuvx_dynamic_constituents)
    character(len=32), parameter                     :: ALL_DYNAMIC_SPECIES(4) = &
        [ character(len=32) :: 'CLDLIQ', 'air', 'O2', 'O3' ]

    species_names(1) = 'N2'
    species_names(2) = 'O2' ! shared species
    species_names(3) = 'FOO'
    species_names(4) = 'O1D'
    species_names(5) = 'BAZ'
    species_names(6) = 'O3' ! shared species

    do i_species = 1, NUM_MICM_SPECIES
      call micm_constituent_props(i_species)%instantiate( &
      std_name = trim(species_names(i_species)), &
      long_name = trim(species_names(i_species)), &
      diag_name = trim(species_names(i_species)), &
      units = 'kg kg-1', &
      vertical_dim = 'vertical_layer_dimension', &
      default_value = 0.0_kind_phys, &
      min_value = 0.0_kind_phys, &
      molar_mass = molar_mass_group(i_species), &
      advected = .true., &
      errcode = errcode, &
      errmsg = errmsg)

      micm_species(i_species) = musica_species_t( &
        name = species_names(i_species), &
        unit = 'kg kg-1', &
        molar_mass = molar_mass_group(i_species), &
        index_musica_species = i_species )
    end do

    ! The MICM register phase runs first and publishes its species set
    call register_micm_species( micm_species )

    call configure_tuvx_species( ALL_DYNAMIC_SPECIES, tuvx_species, tuvx_constituent_props, &
                                 errmsg, errcode )
    ASSERT(errcode == 0)
    ASSERT(allocated(tuvx_constituent_props))
    ASSERT(size(tuvx_constituent_props) == NUM_TUVX_CONSTITUENTS - NUM_SHARED_SPECIES_BETWEEN_MICM_TUVX)
    do i_species = 1, size(tuvx_constituent_props)
      ASSERT(tuvx_constituent_props(i_species)%is_instantiated(errcode, errmsg))
      call tuvx_constituent_props(i_species)%standard_name(species_name, errcode, errmsg)
      ASSERT(errcode == 0)
      call tuvx_constituent_props(i_species)%molar_mass(molar_mass, errcode, errmsg)
      ASSERT(errcode == 0)
      call tuvx_constituent_props(i_species)%is_advected(is_advected, errcode, errmsg)
      ASSERT(errcode == 0)
      tmp_bool = (trim(species_name) == 'cloud_liquid_water_mixing_ratio_wrt_moist_air_and_condensed_water' .and. &
                  molar_mass == 0.018_kind_phys .and. is_advected) .or. &
                 (trim(species_name) == 'air' .and. molar_mass == 0.0289644_kind_phys .and. .not. is_advected)
      ASSERT(tmp_bool)
    end do

    ASSERT(allocated(tuvx_species))
    ASSERT(size(tuvx_species) == NUM_TUVX_CONSTITUENTS)
    do i_species = 1, size(tuvx_species)
      name = tuvx_species(i_species)%name
      unit = tuvx_species(i_species)%unit
      molar_mass = tuvx_species(i_species)%molar_mass
      scale_height = tuvx_species(i_species)%scale_height
      index_musica = tuvx_species(i_species)%index_musica_species
      index_constituent_props = tuvx_species(i_species)%index_constituent_props
      has_profile = tuvx_species(i_species)%profiled
      tmp_bool = (trim(name) == 'air' .and. trim(unit) == 'molecule cm-3' .and. molar_mass == 0.0289644_kind_phys .and. &
                scale_height == 8.01_kind_phys .and. index_musica == 2 .and. index_constituent_props == MUSICA_INT_UNASSIGNED &
                .and. has_profile) .or.  &
                (trim(name) == 'O2' .and. trim(unit) == 'molecule cm-3' .and. molar_mass == 0.0319988_kind_phys  .and. &
                scale_height == 7.0_kind_phys .and. index_musica == 3 .and. index_constituent_props == MUSICA_INT_UNASSIGNED &
                .and. has_profile) .or.  &
                (trim(name) == 'O3' .and. trim(unit) == 'molecule cm-3' .and. molar_mass == 0.0479982_kind_phys .and. &
                scale_height == 7.0_kind_phys .and. index_musica == 4 .and. index_constituent_props == MUSICA_INT_UNASSIGNED &
                .and. has_profile) .or.  &
                (trim(name) == 'cloud_liquid_water_mixing_ratio_wrt_moist_air_and_condensed_water' .and. &
                trim(unit) == 'kg kg-1' .and. molar_mass == 0.018_kind_phys .and. &
                scale_height == 0.0_kind_phys .and. index_musica == 1 .and. index_constituent_props == MUSICA_INT_UNASSIGNED &
                .and. .not. has_profile)
      ASSERT(tmp_bool)
    end do

    call check_tuvx_species_initialization( errmsg, errcode )
    ASSERT(errcode == 0)
    ASSERT(index_cloud_liquid_water_content == 1)
    ASSERT(index_dry_air == 2)
    ASSERT(index_O2 == 3)
    ASSERT(index_O3 == 4)

    ! Only the MICM species shared with TUV-x are marked as profiled
    do i_species = 1, size(micm_species_set)
      select case (trim(micm_species_set(i_species)%name))
      case ('O2')
        ASSERT(micm_species_set(i_species)%profiled)
        ASSERT(micm_species_set(i_species)%scale_height == 7.0_kind_phys)
      case ('O3')
        ASSERT(micm_species_set(i_species)%profiled)
        ASSERT(micm_species_set(i_species)%scale_height == 7.0_kind_phys)
      case default
        ASSERT(.not. micm_species_set(i_species)%profiled)
      end select
    end do

    do i_species = 1, size(micm_species)
      call micm_species(i_species)%deallocate()
    end do
    do i_species = 1, size(tuvx_species)
      call tuvx_species(i_species)%deallocate()
    end do
    deallocate(tuvx_species)
    deallocate(tuvx_constituent_props)
    call cleanup_micm_species()

  end subroutine test_configure_partial_shared_gas_species

  subroutine test_configure_no_shared_gas_species()
    ! This test case applies when there are no shared species between MICM and TUV-x.
    ! All configured components are added to the constituent properties.
    use ccpp_kinds,                only: kind_phys
    use ccpp_constituent_prop_mod, only: ccpp_constituent_properties_t
    use ccpp_constituent_prop_mod, only: to_lower
    use musica_ccpp_species,       only: musica_species_t, MUSICA_INT_UNASSIGNED, &
                                         register_micm_species, cleanup_micm_species, &
                                         micm_species_set
    use musica_util,               only: error_t

    integer, parameter                               :: NUM_MICM_SPECIES = 6
    integer, parameter                               :: NUM_SHARED_SPECIES_BETWEEN_MICM_TUVX = 0
    integer, parameter                               :: NUM_TUVX_CONSTITUENTS = 4
    type(musica_species_t)                           :: micm_species(NUM_MICM_SPECIES)
    type(musica_species_t),              allocatable :: tuvx_species(:)
    type(ccpp_constituent_properties_t)              :: micm_constituent_props(NUM_MICM_SPECIES)
    type(ccpp_constituent_properties_t), allocatable :: tuvx_constituent_props(:)
    character(len=512)                               :: errmsg
    integer                                          :: errcode
    real(kind_phys)                                  :: molar_mass_group(NUM_MICM_SPECIES) = &
      [0.1_kind_phys, 0.2_kind_phys, 0.3_kind_phys, 0.4_kind_phys, 0.5_kind_phys, 0.6_kind_phys]
    integer                                          :: i_species
    character(len=512)                               :: species_names(NUM_MICM_SPECIES)
    character(len=512)                               :: name, unit, species_name
    real(kind_phys)                                  :: molar_mass   ! kg mol-1
    real(kind_phys)                                  :: scale_height ! km
    integer                                          :: index_musica, index_constituent_props
    logical                                          :: is_advected, tmp_bool, has_profile
    ! Every TUV-x species may be registered as a dynamic constituent,
    ! which is the namelist default (tuvx_dynamic_constituents)
    character(len=32), parameter                     :: ALL_DYNAMIC_SPECIES(4) = &
        [ character(len=32) :: 'CLDLIQ', 'air', 'O2', 'O3' ]

    species_names(1) = 'N2'
    species_names(2) = 'BAR'
    species_names(3) = 'FOO'
    species_names(4) = 'O1D'
    species_names(5) = 'BAZ'
    species_names(6) = 'BOB'

    do i_species = 1, NUM_MICM_SPECIES
      call micm_constituent_props(i_species)%instantiate( &
      std_name = trim(species_names(i_species)), &
      long_name = trim(species_names(i_species)), &
      diag_name = trim(species_names(i_species)), &
      units = 'kg kg-1', &
      vertical_dim = 'vertical_layer_dimension', &
      default_value = 0.0_kind_phys, &
      min_value = 0.0_kind_phys, &
      molar_mass = molar_mass_group(i_species), &
      advected = .true., &
      errcode = errcode, &
      errmsg = errmsg)

      micm_species(i_species) = musica_species_t( &
        name = species_names(i_species), &
        unit = 'kg kg-1', &
        molar_mass = molar_mass_group(i_species), &
        index_musica_species = i_species )
    end do

    ! The MICM register phase runs first and publishes its species set
    call register_micm_species( micm_species )

    call configure_tuvx_species( ALL_DYNAMIC_SPECIES, tuvx_species, tuvx_constituent_props, &
                                 errmsg, errcode )
    ASSERT(errcode == 0)
    ASSERT(allocated(tuvx_constituent_props))
    ASSERT(size(tuvx_constituent_props) == NUM_TUVX_CONSTITUENTS - NUM_SHARED_SPECIES_BETWEEN_MICM_TUVX)
    do i_species = 1, size(tuvx_constituent_props)
      ASSERT(tuvx_constituent_props(i_species)%is_instantiated(errcode, errmsg))
      call tuvx_constituent_props(i_species)%standard_name(species_name, errcode, errmsg)
      ASSERT(errcode == 0)
      call tuvx_constituent_props(i_species)%molar_mass(molar_mass, errcode, errmsg)
      ASSERT(errcode == 0)
      call tuvx_constituent_props(i_species)%is_advected(is_advected, errcode, errmsg)
      ASSERT(errcode == 0)
      tmp_bool = (to_lower(trim(species_name)) == 'cloud_liquid_water_mixing_ratio_wrt_moist_air_and_condensed_water' .and. &
                  molar_mass == 0.018_kind_phys .and. is_advected) .or. &
                 (to_lower(trim(species_name)) == 'air' .and. molar_mass == 0.0289644_kind_phys .and. .not. is_advected) .or. &
                 (to_lower(trim(species_name)) == 'o2' .and. molar_mass == 0.0319988_kind_phys .and. .not. is_advected) .or. &
                 (to_lower(trim(species_name)) == 'o3' .and. molar_mass == 0.0479982_kind_phys .and. .not. is_advected)
      ASSERT(tmp_bool)
    end do

    ASSERT(allocated(tuvx_species))
    ASSERT(size(tuvx_species) == NUM_TUVX_CONSTITUENTS)
    do i_species = 1, size(tuvx_species)
      name = tuvx_species(i_species)%name
      unit = tuvx_species(i_species)%unit
      molar_mass = tuvx_species(i_species)%molar_mass
      scale_height = tuvx_species(i_species)%scale_height
      index_musica = tuvx_species(i_species)%index_musica_species
      index_constituent_props = tuvx_species(i_species)%index_constituent_props
      has_profile = tuvx_species(i_species)%profiled
      tmp_bool = (trim(name) == 'air' .and. trim(unit) == 'molecule cm-3' .and. molar_mass == 0.0289644_kind_phys .and. &
                scale_height == 8.01_kind_phys .and. index_musica == 2 .and. index_constituent_props == MUSICA_INT_UNASSIGNED &
                .and. has_profile) .or.  &
                (trim(name) == 'O2' .and. trim(unit) == 'molecule cm-3' .and. molar_mass == 0.0319988_kind_phys  .and. &
                scale_height == 7.0_kind_phys .and. index_musica == 3 .and. index_constituent_props == MUSICA_INT_UNASSIGNED &
                .and. has_profile) .or.  &
                (trim(name) == 'O3' .and. trim(unit) == 'molecule cm-3' .and. molar_mass == 0.0479982_kind_phys .and. &
                scale_height == 7.0_kind_phys .and. index_musica == 4 .and. index_constituent_props == MUSICA_INT_UNASSIGNED &
                .and. has_profile) .or.  &
                (trim(name) == 'cloud_liquid_water_mixing_ratio_wrt_moist_air_and_condensed_water' .and. &
                trim(unit) == 'kg kg-1' .and. molar_mass == 0.018_kind_phys .and. &
                scale_height == 0.0_kind_phys .and. index_musica == 1 .and. index_constituent_props == MUSICA_INT_UNASSIGNED &
                .and. .not. has_profile)
      ASSERT(tmp_bool)
    end do

    call check_tuvx_species_initialization( errmsg, errcode )
    ASSERT(errcode == 0)
    ASSERT(index_cloud_liquid_water_content == 1)
    ASSERT(index_dry_air == 2)
    ASSERT(index_O2 == 3)
    ASSERT(index_O3 == 4)

    ! Only the MICM species shared with TUV-x are marked as profiled
    do i_species = 1, size(micm_species_set)
      select case (trim(micm_species_set(i_species)%name))
      case default
        ASSERT(.not. micm_species_set(i_species)%profiled)
      end select
    end do

    do i_species = 1, size(micm_species)
      call micm_species(i_species)%deallocate()
    end do
    do i_species = 1, size(tuvx_species)
      call tuvx_species(i_species)%deallocate()
    end do
    deallocate(tuvx_species)
    deallocate(tuvx_constituent_props)
    call cleanup_micm_species()

  end subroutine test_configure_no_shared_gas_species

  subroutine test_configure_species_owned_by_other_providers()
    ! This test case applies when MICM is not part of the suite and some TUV-x
    ! species are owned by another provider (the host or a chemistry mechanism).
    ! Only the species on the dynamic constituents list are registered,
    ! while the TUV-x species set is always complete.
    use ccpp_kinds,                only: kind_phys
    use ccpp_constituent_prop_mod, only: ccpp_constituent_properties_t
    use ccpp_constituent_prop_mod, only: to_lower
    use musica_ccpp_species,       only: musica_species_t

    integer, parameter                               :: NUM_TUVX_CONSTITUENTS = 4
    ! The list is matched without regard to case
    character(len=32), parameter                     :: DYNAMIC_SPECIES(2) = &
        [ character(len=32) :: 'AIR', 'o2' ]
    character(len=32)                                :: no_dynamic_species(0)
    type(musica_species_t),              allocatable :: tuvx_species(:)
    type(ccpp_constituent_properties_t), allocatable :: tuvx_constituent_props(:)
    character(len=512)                               :: errmsg
    integer                                          :: errcode
    integer                                          :: i_species
    character(len=512)                               :: species_name
    real(kind_phys)                                  :: molar_mass       ! kg mol-1
    real(kind_phys)                                  :: default_value    ! kg kg-1
    real(kind_phys)                                  :: expected_default ! kg kg-1
    logical                                          :: tmp_bool

    call configure_tuvx_species( DYNAMIC_SPECIES, tuvx_species, tuvx_constituent_props, &
                                 errmsg, errcode )
    ASSERT(errcode == 0)
    ASSERT(allocated(tuvx_constituent_props))
    ASSERT(size(tuvx_constituent_props) == size(DYNAMIC_SPECIES))
    do i_species = 1, size(tuvx_constituent_props)
      ASSERT(tuvx_constituent_props(i_species)%is_instantiated(errcode, errmsg))
      call tuvx_constituent_props(i_species)%standard_name(species_name, errcode, errmsg)
      ASSERT(errcode == 0)
      call tuvx_constituent_props(i_species)%molar_mass(molar_mass, errcode, errmsg)
      ASSERT(errcode == 0)
      call tuvx_constituent_props(i_species)%default_value(default_value, errcode, errmsg)
      ASSERT(errcode == 0)
      ! A dynamically registered gas species defaults to a physical dry mixing ratio:
      ! all of the air, and the fixed 0.21 mol mol-1 of O2.
      if (to_lower(trim(species_name)) == 'air') then
        ASSERT(molar_mass == MOLAR_MASS_DRY_AIR)
        ASSERT(default_value == 1.0_kind_phys)
      else
        expected_default = 0.21_kind_phys * MOLAR_MASS_O2 / MOLAR_MASS_DRY_AIR
        tmp_bool = to_lower(trim(species_name)) == 'o2' .and. molar_mass == MOLAR_MASS_O2
        ASSERT(tmp_bool)
        ASSERT_NEAR(default_value, expected_default, 1.0e-12_kind_phys)
      end if
    end do

    ASSERT(allocated(tuvx_species))
    ASSERT(size(tuvx_species) == NUM_TUVX_CONSTITUENTS)
    call check_tuvx_species_initialization( errmsg, errcode )
    ASSERT(errcode == 0)
    ASSERT(trim(tuvx_species(index_cloud_liquid_water_content)%name) == CLOUD_LIQUID_WATER_CONTENT_LABEL)
    ASSERT(trim(tuvx_species(index_dry_air)%name) == DRY_AIR_LABEL)
    ASSERT(trim(tuvx_species(index_O2)%name) == O2_LABEL)
    ASSERT(trim(tuvx_species(index_O3)%name) == O3_LABEL)

    do i_species = 1, size(tuvx_species)
      call tuvx_species(i_species)%deallocate()
    end do
    deallocate(tuvx_species)
    deallocate(tuvx_constituent_props)

    ! With an empty list TUV-x registers no constituent of its own
    call configure_tuvx_species( no_dynamic_species, tuvx_species, tuvx_constituent_props, &
                                 errmsg, errcode )
    ASSERT(errcode == 0)
    ASSERT(allocated(tuvx_constituent_props))
    ASSERT(size(tuvx_constituent_props) == 0)
    ASSERT(size(tuvx_species) == NUM_TUVX_CONSTITUENTS)

    do i_species = 1, size(tuvx_species)
      call tuvx_species(i_species)%deallocate()
    end do
    deallocate(tuvx_species)
    deallocate(tuvx_constituent_props)

  end subroutine test_configure_species_owned_by_other_providers

end program test_tuvx_load_species
