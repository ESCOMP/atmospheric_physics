! Copyright (C) 2024-2026 University Corporation for Atmospheric Research
! SPDX-License-Identifier: Apache-2.0

! Stubs for the auto-generated MUSICA namelist modules.
! The host generates one namelist module per scheme, so the stubs are split the same way.

! Stub for the MICM namelist module
module musica_ccpp_namelist

  implicit none

  private

  character(len=250), public :: micm_solver_type = 'Rosenbrock'
  character(len=250), public :: filename_of_micm_configuration = 'musica_configurations/chapman/micm/config.json'

end module musica_ccpp_namelist

! Stub for the TUV-x photolysis namelist module
module musica_ccpp_photolysis_namelist
  use ccpp_kinds, only: kind_phys

  implicit none

  private

  character(len=250), public :: filename_of_tuvx_configuration = 'musica_configurations/chapman/tuvx/config.json'
  character(len=32),  public :: tuvx_dynamic_constituents(4) = [ character(len=32) :: 'CLDLIQ', 'air', 'O2', 'O3' ]
  real(kind_phys),    public :: tuvx_max_solar_zenith_angle = 110.0_kind_phys ! degrees

end module musica_ccpp_photolysis_namelist

! Stub for the TUV-x to MICM rate mapping namelist module
module musica_ccpp_tuvx_micm_map_namelist

  implicit none

  private

  character(len=250), public :: filename_of_tuvx_micm_mapping_configuration = &
      'musica_configurations/chapman/tuvx_micm_mapping.json'

end module musica_ccpp_tuvx_micm_map_namelist
