! Copyright (C) 2024-2026 University Corporation for Atmospheric Research
! SPDX-License-Identifier: Apache-2.0

!> Register/init/final wrapper for the MICM chemistry solver.
!!
!! TUV-x photolysis is a separate, solver-agnostic scheme
!! (musica_ccpp_photolysis); the mapping of TUV-x rates onto MICM's rate
!! parameters lives in musica_ccpp_tuvx_micm_map. When MICM and TUV-x run
!! together, list this scheme before musica_ccpp_photolysis so the TUV-x
!! species configuration can see which gas species MICM registers.
module musica_ccpp
  use musica_ccpp_micm, only: micm_register, micm_init, micm_final

  implicit none
  private

  public :: musica_ccpp_register, musica_ccpp_init, musica_ccpp_final

contains

  !> \section arg_table_musica_ccpp_register Argument Table
  !! \htmlinclude musica_ccpp_register.html
  subroutine musica_ccpp_register(constituent_props, number_of_micm_rate_parameters, &
                                  errmsg, errcode)
    use ccpp_constituent_prop_mod, only: ccpp_constituent_properties_t
    use musica_ccpp_micm,          only: rate_parameters_ordering
    use musica_ccpp_namelist,      only: micm_solver_type
    use musica_ccpp_species,       only: musica_species_t, register_micm_species

    type(ccpp_constituent_properties_t), allocatable, intent(out) :: constituent_props(:)
    integer,                                          intent(out) :: number_of_micm_rate_parameters
    character(len=512),                               intent(out) :: errmsg
    integer,                                          intent(out) :: errcode

    ! local variables
    type(musica_species_t), allocatable :: micm_species(:)

    call micm_register(micm_solver_type, constituent_props, micm_species, &
                       errmsg, errcode)
    if (errcode /= 0) return

    ! Export the number of MICM rate parameters (photolysis, user-defined,
    ! emission, loss, and surface reaction parameters) so the framework can
    ! size the rate parameter array consumed by the chemistry run scheme
    number_of_micm_rate_parameters = rate_parameters_ordering%size()
    if (number_of_micm_rate_parameters < 0) then
      errmsg = "[MUSICA Error] Internal error: number_of_micm_rate_parameters < 0"
      errcode = 1
      return
    end if

    call register_micm_species(micm_species)

  end subroutine musica_ccpp_register

  !> \section arg_table_musica_ccpp_init Argument Table
  !! \htmlinclude musica_ccpp_init.html
  subroutine musica_ccpp_init(horizontal_dimension, vertical_layer_dimension, &
                              constituent_props_ptr, molar_mass_dry_air__g_mol, &
                              errmsg, errcode)
    use ccpp_constituent_prop_mod, only: ccpp_constituent_prop_ptr_t
    use ccpp_kinds,                only: kind_phys
    use musica_ccpp_util,          only: set_constants
    use musica_ccpp_species,       only: initialize_micm_species_indices, &
                                         initialize_molar_mass_array, &
                                         check_micm_initialization

    integer,                           intent(in)  :: horizontal_dimension      ! (count)
    integer,                           intent(in)  :: vertical_layer_dimension  ! (count)
    type(ccpp_constituent_prop_ptr_t), intent(in)  :: constituent_props_ptr(:)
    real(kind_phys),                   intent(in)  :: molar_mass_dry_air__g_mol ! g mol-1
    character(len=512),                intent(out) :: errmsg
    integer,                           intent(out) :: errcode

    ! local variables
    integer :: number_of_grid_cells

    number_of_grid_cells = horizontal_dimension * vertical_layer_dimension

    call set_constants(molar_mass_dry_air__g_mol * 1.0e-3_kind_phys) ! kg mol-1

    call micm_init(number_of_grid_cells, errmsg, errcode)
    if (errcode /= 0) return

    call initialize_micm_species_indices(errmsg, errcode)
    if (errcode /= 0) return

    call initialize_molar_mass_array(constituent_props_ptr, errmsg, errcode)
    if (errcode /= 0) return

    call check_micm_initialization(errmsg, errcode)
    if (errcode /= 0) return

  end subroutine musica_ccpp_init

  !> \section arg_table_musica_ccpp_final Argument Table
  !! \htmlinclude musica_ccpp_final.html
  subroutine musica_ccpp_final(errmsg, errcode)
    use musica_ccpp_species, only: cleanup_micm_species

    character(len=512), intent(out) :: errmsg
    integer,            intent(out) :: errcode

    call cleanup_micm_species()

    call micm_final(errmsg, errcode)
    if (errcode /= 0) return

  end subroutine musica_ccpp_final

end module musica_ccpp
