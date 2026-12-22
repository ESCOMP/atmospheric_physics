! Copyright (C) 2024-2026 University Corporation for Atmospheric Research
! SPDX-License-Identifier: Apache-2.0

!> Maps TUV-x photolysis rate constants onto MICM rate parameters.
!! Initializes micm_rate_parameters to zero before filling photolysis slots;
!! schemes providing other rate parameters should follow this scheme.
module musica_ccpp_tuvx_micm_map
  use musica_util, only: index_mappings_t

  implicit none
  private

  public :: musica_ccpp_tuvx_micm_map_init, musica_ccpp_tuvx_micm_map_run, &
            musica_ccpp_tuvx_micm_map_final

  type(index_mappings_t), pointer :: photolysis_rate_constants_mapping => null( )

contains

  !> \section arg_table_musica_ccpp_tuvx_micm_map_init Argument Table
  !! \htmlinclude musica_ccpp_tuvx_micm_map_init.html
  !!
  !! Must follow musica_ccpp and musica_ccpp_photolysis in the suite.
  subroutine musica_ccpp_tuvx_micm_map_init(errmsg, errcode)
    use musica_ccpp_micm,     only: rate_parameters_ordering
    use musica_ccpp_tuvx,     only: photolysis_rate_constants_ordering
    use musica_ccpp_tuvx_micm_map_namelist, &
                              only: filename_of_tuvx_micm_mapping_configuration
    use musica_ccpp_util,     only: do_tuvx, has_error_occurred
    use musica_util,          only: error_t, configuration_t, &
                                    MUSICA_INDEX_MAPPINGS_MAP_ANY

    character(len=512), intent(out) :: errmsg
    integer,            intent(out) :: errcode

    ! local variables
    type(configuration_t) :: config
    type(error_t)         :: error

    errmsg = ''
    errcode = 0

    if (.not. do_tuvx) return

    call config%load_from_file( &
        trim(filename_of_tuvx_micm_mapping_configuration), error )
    if (has_error_occurred( error, errmsg, errcode )) return

    photolysis_rate_constants_mapping => &
        index_mappings_t( config, MUSICA_INDEX_MAPPINGS_MAP_ANY, &
        photolysis_rate_constants_ordering, rate_parameters_ordering, error )
    if (has_error_occurred( error, errmsg, errcode )) return

  end subroutine musica_ccpp_tuvx_micm_map_init

  !> \section arg_table_musica_ccpp_tuvx_micm_map_run Argument Table
  !! \htmlinclude musica_ccpp_tuvx_micm_map_run.html
  subroutine musica_ccpp_tuvx_micm_map_run(photolysis_rate_constants, &
      rate_parameters, errmsg, errcode)
    use ccpp_kinds,       only: kind_phys
    use musica_ccpp_util, only: do_tuvx

    real(kind_phys),  intent(in)  :: photolysis_rate_constants(:,:,:) ! s-1 (column, layer, rate constant in TUV-x ordering)
    real(kind_phys),  intent(out) :: rate_parameters(:,:,:)           ! various units (column, layer, parameter)
    character(len=*), intent(out) :: errmsg
    integer,          intent(out) :: errcode

    ! local variables
    integer :: i_col, i_level

    errmsg = ''
    errcode = 0

    ! Zero all slots; mapping fills only photolysis, downstream schemes fill others
    rate_parameters(:,:,:) = 0.0_kind_phys

    if (.not. do_tuvx) return

    do i_col = 1, size(photolysis_rate_constants, dim=1)
      do i_level = 1, size(photolysis_rate_constants, dim=2)
        call photolysis_rate_constants_mapping%copy_data( &
            photolysis_rate_constants(i_col,i_level,:), &
            rate_parameters(i_col,i_level,:) )
      end do
    end do

  end subroutine musica_ccpp_tuvx_micm_map_run

  !> \section arg_table_musica_ccpp_tuvx_micm_map_final Argument Table
  !! \htmlinclude musica_ccpp_tuvx_micm_map_final.html
  subroutine musica_ccpp_tuvx_micm_map_final(errmsg, errcode)
    character(len=512), intent(out) :: errmsg
    integer,            intent(out) :: errcode

    errmsg = ''
    errcode = 0

    if (associated( photolysis_rate_constants_mapping )) then
      deallocate( photolysis_rate_constants_mapping )
      photolysis_rate_constants_mapping => null()
    end if

  end subroutine musica_ccpp_tuvx_micm_map_final

end module musica_ccpp_tuvx_micm_map
