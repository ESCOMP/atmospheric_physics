! Copyright (C) 2026 University Corporation for Atmospheric Research
! SPDX-License-Identifier: Apache-2.0

!> Wavelength grid of the photolysis calculation and the extraterrestrial flux on it.
!!
!! The grid comes from the namelist, so any photolysis scheme in the suite
!! (and its cross-section data) sees one host-defined grid.
!! The extraterrestrial flux is the solar_irradiance_data spectrum rebinned
!! onto that grid every timestep, so it follows the solar forcing in time.
!! List solar_irradiance_data before this scheme in the suite.
module photolysis_extraterrestrial_flux

  use ccpp_kinds, only: kind_phys

  implicit none
  private

  public :: photolysis_extraterrestrial_flux_register
  public :: photolysis_extraterrestrial_flux_init
  public :: photolysis_extraterrestrial_flux_timestep_init

  real(kind_phys), parameter :: nm_to_m = 1.0e-9_kind_phys

contains

  !> \section arg_table_photolysis_extraterrestrial_flux_register Argument Table
  !! \htmlinclude photolysis_extraterrestrial_flux_register.html
  !!
  !! The grid dimensions are set here because the framework needs them
  !! before it can allocate the wavelength-resolved fields.
  subroutine photolysis_extraterrestrial_flux_register( wavelength_grid_nl, &
      nsections, ninterfaces, errmsg, errflg )

    real(kind_phys),  intent(in)  :: wavelength_grid_nl(:) ! namelist grid interfaces [nm]
    integer,          intent(out) :: nsections             ! number of wavelength grid sections
    integer,          intent(out) :: ninterfaces           ! number of wavelength grid interfaces
    character(len=*), intent(out) :: errmsg
    integer,          intent(out) :: errflg

    character(len=*), parameter :: subname = 'photolysis_extraterrestrial_flux_register: '
    integer :: i

    errmsg = ''
    errflg = 0

    ! Unset namelist array entries are negative, so the grid is the leading
    ! run of positive entries.
    ninterfaces = 0
    do i = 1, size( wavelength_grid_nl )
       if( wavelength_grid_nl(i) <= 0.0_kind_phys ) exit
       ninterfaces = i
    end do
    nsections = max( ninterfaces - 1, 0 )

    if( ninterfaces < 2 ) then
       errflg = 1
       errmsg = subname // 'photolysis_wavelength_grid needs at least two interfaces'
       return
    end if
    ! A positive entry after the first unset one means the list has a gap,
    ! which would silently truncate the grid.
    if( any( wavelength_grid_nl(ninterfaces+1:) > 0.0_kind_phys ) ) then
       errflg = 1
       errmsg = subname // 'photolysis_wavelength_grid has a non-positive entry inside the list'
       return
    end if
    do i = 2, ninterfaces
       if( wavelength_grid_nl(i) <= wavelength_grid_nl(i-1) ) then
          errflg = 1
          write(errmsg,'(a,i0)') subname // &
               'photolysis_wavelength_grid must be strictly increasing; violated at entry ', i
          return
       end if
    end do

  end subroutine photolysis_extraterrestrial_flux_register

  !> \section arg_table_photolysis_extraterrestrial_flux_init Argument Table
  !! \htmlinclude photolysis_extraterrestrial_flux_init.html
  subroutine photolysis_extraterrestrial_flux_init( wavelength_grid_nl, nsections, &
      ninterfaces, has_spectrum, nbins_solar, wavelength_endpoints, &
      wavelength_grid_interfaces, extraterrestrial_flux, errmsg, errflg )
    use solar_irradiance_data, only: sol_etf

    real(kind_phys),  intent(in)  :: wavelength_grid_nl(:)         ! namelist grid interfaces [nm]
    integer,          intent(in)  :: nsections                     ! number of wavelength grid sections
    integer,          intent(in)  :: ninterfaces                   ! number of wavelength grid interfaces
    logical,          intent(in)  :: has_spectrum                  ! solar data file is spectrally resolved
    integer,          intent(in)  :: nbins_solar                   ! number of solar spectrum bins
    real(kind_phys),  intent(in)  :: wavelength_endpoints(:)       ! solar spectrum bin edges [nm]
    real(kind_phys),  intent(out) :: wavelength_grid_interfaces(:) ! photolysis grid interfaces [m]
    real(kind_phys),  intent(out) :: extraterrestrial_flux(:)      ! [photons cm-2 s-1 nm-1]
    character(len=*), intent(out) :: errmsg
    integer,          intent(out) :: errflg

    character(len=*), parameter :: subname = 'photolysis_extraterrestrial_flux_init: '

    errmsg = ''
    errflg = 0

    wavelength_grid_interfaces(:) = wavelength_grid_nl(1:ninterfaces) * nm_to_m
    extraterrestrial_flux(:) = 0.0_kind_phys

    ! Without a spectrum there is no flux to rebin, and a zero flux would
    ! silently zero every photolysis rate.
    if( .not. has_spectrum .or. .not. allocated( sol_etf ) ) then
       errflg = 1
       errmsg = subname // 'needs spectrally resolved solar irradiance data; ' // &
            'list solar_irradiance_data before this scheme and give it a file with a spectrum'
       return
    end if
    if( size( sol_etf ) /= nbins_solar ) then
       errflg = 1
       errmsg = subname // 'solar_irradiance_data spectrum size does not match its bin count'
       return
    end if

    call rebin_solar_flux( nbins_solar, wavelength_endpoints, nsections, &
         wavelength_grid_nl(1:ninterfaces), extraterrestrial_flux )

  end subroutine photolysis_extraterrestrial_flux_init

  !> \section arg_table_photolysis_extraterrestrial_flux_timestep_init Argument Table
  !! \htmlinclude photolysis_extraterrestrial_flux_timestep_init.html
  subroutine photolysis_extraterrestrial_flux_timestep_init( wavelength_grid_nl, &
      nsections, ninterfaces, nbins_solar, wavelength_endpoints, &
      extraterrestrial_flux, errmsg, errflg )

    real(kind_phys),  intent(in)  :: wavelength_grid_nl(:)    ! namelist grid interfaces [nm]
    integer,          intent(in)  :: nsections                ! number of wavelength grid sections
    integer,          intent(in)  :: ninterfaces              ! number of wavelength grid interfaces
    integer,          intent(in)  :: nbins_solar              ! number of solar spectrum bins
    real(kind_phys),  intent(in)  :: wavelength_endpoints(:)  ! solar spectrum bin edges [nm]
    real(kind_phys),  intent(out) :: extraterrestrial_flux(:) ! [photons cm-2 s-1 nm-1]
    character(len=*), intent(out) :: errmsg
    integer,          intent(out) :: errflg

    errmsg = ''
    errflg = 0

    call rebin_solar_flux( nbins_solar, wavelength_endpoints, nsections, &
         wavelength_grid_nl(1:ninterfaces), extraterrestrial_flux )

  end subroutine photolysis_extraterrestrial_flux_timestep_init

  ! Rebin the current solar spectrum onto the photolysis grid.
  ! The rebin is done in nm on the namelist values, so the flux stays per-nm
  ! and the grid carries no unit round-off.
  subroutine rebin_solar_flux( nbins_solar, solar_edges, nsections, grid_edges, flux )
    use ccpp_tuvx_utils,       only: rebin
    use solar_irradiance_data, only: sol_etf

    integer,         intent(in)  :: nbins_solar
    real(kind_phys), intent(in)  :: solar_edges(:) ! [nm]
    integer,         intent(in)  :: nsections
    real(kind_phys), intent(in)  :: grid_edges(:)  ! [nm]
    real(kind_phys), intent(out) :: flux(:)        ! [photons cm-2 s-1 nm-1]

    call rebin( nbins_solar, nsections, solar_edges, grid_edges, sol_etf, flux )

  end subroutine rebin_solar_flux

end module photolysis_extraterrestrial_flux
