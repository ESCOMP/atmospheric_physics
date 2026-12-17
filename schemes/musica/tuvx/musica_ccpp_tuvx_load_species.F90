! Copyright (C) 2024-2025 University Corporation for Atmospheric Research
! SPDX-License-Identifier: Apache-2.0
module musica_ccpp_tuvx_load_species
  use ccpp_kinds,          only: kind_phys
  use musica_ccpp_species, only: MUSICA_INT_UNASSIGNED

  implicit none
  private

  public :: configure_tuvx_species, check_tuvx_species_initialization

  integer, protected, public :: index_cloud_liquid_water_content = MUSICA_INT_UNASSIGNED
  integer, protected, public :: index_dry_air = MUSICA_INT_UNASSIGNED
  integer, protected, public :: index_O2 = MUSICA_INT_UNASSIGNED
  integer, protected, public :: index_O3 = MUSICA_INT_UNASSIGNED

  ! Constants
  ! Cloud liquid water
  character(len=*), parameter, public :: CLOUD_LIQUID_WATER_CONTENT_LABEL = &
    'cloud_liquid_water_mixing_ratio_wrt_moist_air_and_condensed_water'
  character(len=*), parameter, public :: CLOUD_LIQUID_WATER_CONTENT_LONG_NAME = &
    'cloud water mass mixing ratio with respect to moist air plus all airborne condensates'
  character(len=*), parameter, public :: CLOUD_LIQUID_WATER_CONTENT_UNITS = 'kg kg-1'
  real(kind_phys),  parameter, public :: CLOUD_LIQUID_WATER_CONTENT_MOLAR_MASS = 0.018_kind_phys ! kg mol-1
  ! Gas species - dry air, O2, O3
  character(len=*), parameter, public :: DRY_AIR_LABEL = 'air'
  character(len=*), parameter, public :: O2_LABEL = 'O2'
  character(len=*), parameter, public :: O3_LABEL = 'O3'
  character(len=*), parameter, public :: TUVX_GAS_SPECIES_UNITS = 'molecule cm-3'
  real(kind_phys),  parameter, public :: SCALE_HEIGHT_DRY_AIR = 8.01_kind_phys ! km
  real(kind_phys),  parameter, public :: SCALE_HEIGHT_O2 = 7.0_kind_phys       ! km
  real(kind_phys),  parameter, public :: SCALE_HEIGHT_O3 = 7.0_kind_phys       ! km
  !> Molar mass value of dry air is obtained from 'CAM-SIMA/src/utils/std_atm_profile.F90'
  real(kind_phys),  parameter, public :: MOLAR_MASS_DRY_AIR = 0.0289644_kind_phys ! kg mol-1
  real(kind_phys),  parameter, public :: MOLAR_MASS_O2 = 0.0319988_kind_phys      ! kg mol-1
  real(kind_phys),  parameter, public :: MOLAR_MASS_O3 = 0.0479982_kind_phys      ! kg mol-1
  ! Default dry mass mixing ratios for dynamically registered constituents.
  ! They matter only when nothing in the suite ever writes the constituent:
  ! a chemistry package that owns the species overwrites them at init or run.
  ! O2 is the MOZART fixed-invariant 0.21 mol mol-1 expressed as a dry mmr.
  real(kind_phys),  parameter :: DEFAULT_MMR_DRY_AIR = 1.0_kind_phys
  real(kind_phys),  parameter :: DEFAULT_MMR_O2 = 0.21_kind_phys * MOLAR_MASS_O2 / MOLAR_MASS_DRY_AIR

contains

  !> Configures the TUV-x species and their constituent properties.
  ! The TUV-x species set (cloud liquid water, dry air, O2, O3) is always
  ! built; constituent indices resolve by standard name at init against
  ! whatever the suite provides.
  ! A dynamic constituent is registered here only for species named in
  ! 'dynamic_species_names' (namelist tuvx_dynamic_constituents) that MICM
  ! does not already register; species owned by another provider (a host
  ! constituent, a chemistry mechanism) must be left off that list so no
  ! duplicate constituent is created.
  subroutine configure_tuvx_species(dynamic_species_names, tuvx_species, &
                                    constituent_props, errmsg, errcode)
    use ccpp_constituent_prop_mod, only: ccpp_constituent_properties_t
    use musica_ccpp_species,       only: musica_species_t, mark_micm_species_profiled
    use musica_util,               only: error_t

    character(len=*),                                 intent(in)  :: dynamic_species_names(:)
    type(musica_species_t),              allocatable, intent(out) :: tuvx_species(:)
    type(ccpp_constituent_properties_t), allocatable, intent(out) :: constituent_props(:)
    character(len=512),                               intent(out) :: errmsg
    integer,                                          intent(out) :: errcode

    ! local variables
    integer, parameter                  :: num_new_species = 4
    ! temp_constituents_props stores the TUV-x constituents registered here.
    ! Its fixed array size is the maximum number of possible constituents.
    type(ccpp_constituent_properties_t) :: temp_constituent_props(num_new_species)
    logical                             :: is_dry_air_registered
    logical                             :: is_O2_registered
    logical                             :: is_O3_registered
    integer                             :: i_new, i_tuvx_species

    errmsg = ''
    errcode = 0
    i_new = 0

    ! Register cloud liquid water content needed for cloud optics calculations
    if ( in_list( 'CLDLIQ', dynamic_species_names ) ) then
      i_new = i_new + 1
      call temp_constituent_props(i_new)%instantiate( &
        std_name = CLOUD_LIQUID_WATER_CONTENT_LABEL, &
        long_name = CLOUD_LIQUID_WATER_CONTENT_LONG_NAME, &
        diag_name = CLOUD_LIQUID_WATER_CONTENT_LABEL, &
        units = CLOUD_LIQUID_WATER_CONTENT_UNITS, &
        vertical_dim = "vertical_layer_dimension", &
        default_value = 0.0_kind_phys, &
        min_value = 0.0_kind_phys, &
        molar_mass = CLOUD_LIQUID_WATER_CONTENT_MOLAR_MASS, &
        advected = .true., &
        errcode = errcode, &
        errmsg = errmsg )
      if (errcode /= 0) return
    end if

    ! When MICM registers a TUV-x gas species, mark it profiled with the
    ! TUV-x scale height instead of registering a duplicate constituent.
    ! Without MICM in the suite these all report not-found.
    call mark_micm_species_profiled( DRY_AIR_LABEL, SCALE_HEIGHT_DRY_AIR, is_dry_air_registered )
    call mark_micm_species_profiled( O2_LABEL, SCALE_HEIGHT_O2, is_O2_registered )
    call mark_micm_species_profiled( O3_LABEL, SCALE_HEIGHT_O3, is_O3_registered )

    if (.not. is_dry_air_registered .and. in_list( DRY_AIR_LABEL, dynamic_species_names )) then
      i_new = i_new + 1
      call temp_constituent_props(i_new)%instantiate( &
        std_name = DRY_AIR_LABEL, &
        long_name = DRY_AIR_LABEL, &
        diag_name = DRY_AIR_LABEL, &
        units = 'kg kg-1', &
        vertical_dim = "vertical_layer_dimension", &
        default_value = DEFAULT_MMR_DRY_AIR, &
        min_value = 0.0_kind_phys, &
        molar_mass = MOLAR_MASS_DRY_AIR, &
        advected = .false., &
        errcode = errcode, &
        errmsg = errmsg )
      if (errcode /= 0) return
    end if

    if (.not. is_O2_registered .and. in_list( O2_LABEL, dynamic_species_names )) then
      i_new = i_new + 1
      call temp_constituent_props(i_new)%instantiate( &
        std_name = O2_LABEL, &
        long_name = O2_LABEL, &
        diag_name = O2_LABEL, &
        units = 'kg kg-1', &
        vertical_dim = "vertical_layer_dimension", &
        default_value = DEFAULT_MMR_O2, &
        min_value = 0.0_kind_phys, &
        molar_mass = MOLAR_MASS_O2, &
        advected = .false., &
        errcode = errcode, &
        errmsg = errmsg )
      if (errcode /= 0) return
    end if

    if (.not. is_O3_registered .and. in_list( O3_LABEL, dynamic_species_names )) then
      i_new = i_new + 1
      call temp_constituent_props(i_new)%instantiate( &
        std_name = O3_LABEL, &
        long_name = O3_LABEL, &
        diag_name = O3_LABEL, &
        units = 'kg kg-1', &
        vertical_dim = "vertical_layer_dimension", &
        default_value = 0.0_kind_phys, &
        min_value = 0.0_kind_phys, &
        molar_mass = MOLAR_MASS_O3, &
        advected = .false., &
        errcode = errcode, &
        errmsg = errmsg )
      if (errcode /= 0) return
    end if

    allocate( constituent_props(i_new) )
    constituent_props(:) = temp_constituent_props(1:i_new)

    allocate( tuvx_species(num_new_species) )
    i_tuvx_species = 1
    index_cloud_liquid_water_content = i_tuvx_species
    tuvx_species(i_tuvx_species) = musica_species_t( &
      name = CLOUD_LIQUID_WATER_CONTENT_LABEL, &
      unit = CLOUD_LIQUID_WATER_CONTENT_UNITS, &
      molar_mass = CLOUD_LIQUID_WATER_CONTENT_MOLAR_MASS, &
      index_musica_species = i_tuvx_species )

    i_tuvx_species = i_tuvx_species + 1
    index_dry_air = i_tuvx_species
    tuvx_species(i_tuvx_species) = musica_species_t( &
      name = DRY_AIR_LABEL, &
      unit = TUVX_GAS_SPECIES_UNITS, & ! TUV-x profile unit, different from molar mass unit
      molar_mass = MOLAR_MASS_DRY_AIR, & ! kg mol-1
      index_musica_species = i_tuvx_species, &
      profiled = .true., &
      scale_height = SCALE_HEIGHT_DRY_AIR )

    i_tuvx_species = i_tuvx_species + 1
    index_O2 = i_tuvx_species
    tuvx_species(i_tuvx_species) = musica_species_t( &
      name = O2_LABEL, &
      unit = TUVX_GAS_SPECIES_UNITS, & ! TUV-x profile unit, different from molar mass unit
      molar_mass = MOLAR_MASS_O2, & ! kg mol-1
      index_musica_species = i_tuvx_species, &
      profiled = .true., &
      scale_height = SCALE_HEIGHT_O2 )

    i_tuvx_species = i_tuvx_species + 1
    index_O3 = i_tuvx_species
    tuvx_species(i_tuvx_species) = musica_species_t( &
      name = O3_LABEL, &
      unit = TUVX_GAS_SPECIES_UNITS, & ! TUV-x profile unit, different from molar mass unit
      molar_mass = MOLAR_MASS_O3, & ! kg mol-1
      index_musica_species = i_tuvx_species, &
      profiled = .true., &
      scale_height = SCALE_HEIGHT_O3 )

  end subroutine configure_tuvx_species

  !> Case-insensitive membership test for the dynamic-constituent name list
  function in_list(name, list) result(found)
    character(len=*), intent(in) :: name
    character(len=*), intent(in) :: list(:)
    logical                      :: found

    integer :: i

    found = .false.
    do i = 1, size(list)
      if ( to_lower( trim(list(i)) ) == to_lower( trim(name) ) ) then
        found = .true.
        return
      end if
    end do

  end function in_list

  !> Lower-cases an ASCII string
  pure function to_lower(str) result(lower)
    character(len=*), intent(in) :: str
    character(len=len(str))      :: lower

    integer :: i, code

    do i = 1, len(str)
      code = iachar(str(i:i))
      if (code >= iachar('A') .and. code <= iachar('Z')) then
        lower(i:i) = achar(code + iachar('a') - iachar('A'))
      else
        lower(i:i) = str(i:i)
      end if
    end do

  end function to_lower

  !> Ensures that the indices of all TUV-x species are initialized.
  ! This function is typically called during the initialization phase,
  ! so that the indices can be used during the run phase without the need
  ! for additional checks.
  subroutine check_tuvx_species_initialization(errmsg, errcode)
    character(len=512), intent(out) :: errmsg
    integer,            intent(out) :: errcode

    errmsg = ''
    errcode = 0

    if ((index_cloud_liquid_water_content == MUSICA_INT_UNASSIGNED) .or. &
        (index_dry_air == MUSICA_INT_UNASSIGNED) .or. &
        (index_O2 == MUSICA_INT_UNASSIGNED) .or. &
        (index_O3== MUSICA_INT_UNASSIGNED)) then
      errmsg = "[MUSICA Error] TUV-x species index (or indices) has not been initialized."
      errcode = 1
      return
    end if

  end subroutine check_tuvx_species_initialization

end module musica_ccpp_tuvx_load_species
