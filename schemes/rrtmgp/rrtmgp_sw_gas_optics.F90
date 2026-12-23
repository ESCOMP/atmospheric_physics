!> \file rrtmgp_sw_gas_optics.F90
!!

!> This module contains an init routine to initialize the shortwave gas optics object
!>  with data read in from file on the host side
module rrtmgp_sw_gas_optics

  implicit none
  private
  public :: rrtmgp_sw_gas_optics_init
  public :: rrtmgp_sw_gas_optics_run

contains
!> \section arg_table_rrtmgp_sw_gas_optics_init Argument Table
!! \htmlinclude rrtmgp_sw_gas_optics_init.html
!!
  subroutine rrtmgp_sw_gas_optics_init(sw_filename, available_gases, kdist, &
                  errmsg, errflg)
    use ccpp_kinds,              only: kind_phys
    use ccpp_gas_optics_rrtmgp,  only: ty_gas_optics_rrtmgp_ccpp
    use ccpp_gas_concentrations, only: ty_gas_concs_ccpp
    use radiation_tools,         only: check_error_msg
    use ccpp_io_reader,          only: abstract_netcdf_reader_t, create_netcdf_reader_t
    use mo_rte_kind,             only: wl

    ! Inputs
    character(len=*),                    intent(in) :: sw_filename                   ! Full path to RRTMGP shortwave coefficients file
    class(ty_gas_concs_ccpp),            intent(in) :: available_gases               ! Gas concentrations object

    ! Outputs
    class(ty_gas_optics_rrtmgp_ccpp),    intent(out) :: kdist                        ! RRTMGP gas optics object
    character(len=*),                    intent(out) :: errmsg                       ! CCPP error message
    integer,                             intent(out) :: errflg                       ! CCPP error code

    ! Local variables
    class(abstract_netcdf_reader_t),   pointer     :: file_reader
    character(len=:),  dimension(:),   allocatable :: gas_names                          ! Names of absorbing gases
    character(len=:),  dimension(:),   allocatable :: gas_minor                          ! Name of absorbing minor gas
    character(len=:),  dimension(:),   allocatable :: identifier_minor                   ! Unique string identifying minor gas
    character(len=:),  dimension(:),   allocatable :: minor_gases_lower                  ! Names of minor absorbing gases in lower atmosphere
    character(len=:),  dimension(:),   allocatable :: minor_gases_upper                  ! Names of minor absorbing gases in upper atmosphere
    character(len=:),  dimension(:),   allocatable :: scaling_gas_lower                  ! Absorption also depends on the concentration of this gas in the lower atmosphere
    character(len=:),  dimension(:),   allocatable :: scaling_gas_upper                  ! Absorption also depends on the concentration of this gas in the upper atmosphere
    integer,        dimension(:,:,:),  allocatable :: key_species                        ! Key species pair for each band
    integer,        dimension(:,:),    allocatable :: band2gpt                           ! Array for converting shortwave band limits to g-points
    integer,        dimension(:,:),    allocatable :: minor_limits_gpt_lower             ! Beginning and ending gpoint for each minor interval in lower atmosphere
    integer,        dimension(:,:),    allocatable :: minor_limits_gpt_upper             ! Beginning and ending gpoint for each minor interval in upper atmosphere
    integer,        dimension(:),      allocatable :: kminor_start_lower                 ! Starting index in the [1,nContributors] vector for a contributor given by "minor_gases_lower"
    integer,        dimension(:),      allocatable :: kminor_start_upper                 ! Starting index in the [1,nContributors] vector for a contributor given by "minor_gases_upper"
    logical(wl),     dimension(:),     allocatable :: minor_scales_with_density_lower    ! Density scaling is applied to minor absorption coefficients in the lower atmosphere
    logical(wl),     dimension(:),     allocatable :: scale_by_complement_lower          ! Absorption is scaled by concentration of scaling_gas (F) or its complement (T) in the lower atmosphere
    logical(wl),     dimension(:),     allocatable :: minor_scales_with_density_upper    ! Density scaling is applied to minor absorption coefficients in the upper atmosphere
    logical(wl),     dimension(:),     allocatable :: scale_by_complement_upper          ! Absorption is scaled by concentration of scaling_gas (F) or its complement (T) in the upper atmosphere
    real(kind_phys), dimension(:,:,:,:), allocatable :: kmajor                      ! Stored absorption coefficients due to major absorbing gases
    real(kind_phys), dimension(:,:,:), allocatable :: kminor_lower                  ! Transformed from [nTemp x nEta x nGpt x nAbsorbers] array to [nTemp x nEta x nContributors] array
    real(kind_phys), dimension(:,:,:), allocatable :: kminor_upper                  ! Transformed from [nTemp x nEta x nGpt x nAbsorbers] array to [nTemp x nEta x nContributors] array
    real(kind_phys), dimension(:,:,:), allocatable :: vmr_ref                       ! Volume mixing ratios for reference atmosphere
    real(kind_phys), dimension(:,:),   allocatable :: band_lims_wavenum             ! Beginning and ending wavenumber for each band [cm-1]
    real(kind_phys), dimension(:),     allocatable :: press_ref                     ! Pressures for reference atmosphere [Pa]
    real(kind_phys), dimension(:),     allocatable :: temp_ref                      ! Temperatures for reference atmosphere [K]
    real(kind_phys), dimension(:),     allocatable :: solar_src_quiet               ! Quiet sun term of incoming solar irradiance [W m-2]
    real(kind_phys), dimension(:),     allocatable :: solar_src_facular             ! Facular brightening term of incoming solar irradiance [W m-2]
    real(kind_phys), dimension(:),     allocatable :: solar_src_sunspot             ! Sunspot dimming term of incoming solar irradiance [W m-2]
    real(kind_phys),                   allocatable :: mg_default                    ! Mean value of Mg2 solar activity index [1]
    real(kind_phys),                   allocatable :: sb_default                    ! Mean value of sunspot index [1]
    real(kind_phys),                   allocatable :: tsi_default                   ! Default total solar irradiance [W m-2]
    real(kind_phys),                   allocatable :: press_ref_trop                ! Reference pressure separating the lower and upper atmosphere [Pa]
    real(kind_phys),                   allocatable :: temp_ref_p                    ! Standard spectroscopic reference pressure [Pa]
    real(kind_phys),                   allocatable :: temp_ref_t                    ! Standard spectroscopic reference temperature [K]
    real(kind_phys), dimension(:,:,:), allocatable :: rayl_lower                    ! Stored coefficients due to rayleigh scattering contribution in lower part of atmosphere
    real(kind_phys), dimension(:,:,:), allocatable :: rayl_upper                    ! Stored coefficients due to rayleigh scattering contribution in upper part of atmosphere
    real(kind_phys), dimension(:,:,:), allocatable :: rayl_lower_allocatable    ! Stored coefficients due to rayleigh scattering contribution in lower part of atmosphere
    real(kind_phys), dimension(:,:,:), allocatable :: rayl_upper_allocatable    ! Stored coefficients due to rayleigh scattering contribution in upper part of atmosphere
    integer,             dimension(:), allocatable :: int2log                       ! use this to convert integer-to-logical.
    integer,                         parameter     :: missing_variable_error_code = 3
    character(len=256)                             :: alloc_errmsg
    integer                                        :: idx
    integer                                        :: istat
    character(len=*),                parameter     :: sub = 'rrtmgp_sw_gas_optics_init'

    ! Initialize error variables
    errmsg = ''
    errflg = 0

    file_reader => create_netcdf_reader_t()

    ! Open the shortwave coefficients file
    call file_reader%open_file(sw_filename, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if

    ! Read the coefficients from the file
    call file_reader%get_var('gas_names', gas_names, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if
    call file_reader%get_var('key_species', key_species, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if
    call file_reader%get_var('bnd_limits_gpt', band2gpt, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if
    call file_reader%get_var('bnd_limits_wavenumber', band_lims_wavenum, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if
    call file_reader%get_var('press_ref', press_ref, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if
    call file_reader%get_var('press_ref_trop', press_ref_trop, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if
    call file_reader%get_var('temp_ref', temp_ref, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if
    call file_reader%get_var('absorption_coefficient_ref_T', temp_ref_t, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if
    call file_reader%get_var('absorption_coefficient_ref_P', temp_ref_p, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if
    call file_reader%get_var('vmr_ref', vmr_ref, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if
    call file_reader%get_var('kmajor', kmajor, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if
    call file_reader%get_var('kminor_lower', kminor_lower, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if
    call file_reader%get_var('kminor_upper', kminor_upper, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if
    call file_reader%get_var('solar_source_quiet', solar_src_quiet, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if
    call file_reader%get_var('solar_source_facular', solar_src_facular, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if
    call file_reader%get_var('solar_source_sunspot', solar_src_sunspot, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if
    call file_reader%get_var('tsi_default', tsi_default, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if
    call file_reader%get_var('mg_default', mg_default, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if
    call file_reader%get_var('sb_default', sb_default, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if
    call file_reader%get_var('rayl_lower', rayl_lower, errmsg, errflg)
    ! OK if variable is not on file
    if (errflg /= 0 .and. errflg /= missing_variable_error_code) then
       return
    end if
    if (errflg /= missing_variable_error_code) then
       allocate(rayl_lower_allocatable(size(rayl_lower,1), size(rayl_lower,2), size(rayl_lower,3)), stat=istat, errmsg=alloc_errmsg)
       if (istat /= 0) then
          write(errmsg, '(a,a,a)') sub, ': ERROR allocating array: rayl_lower_allocatable; message - ', trim(alloc_errmsg)
          errflg = 1
          return
       end if
       rayl_lower_allocatable = rayl_lower
    end if
    call file_reader%get_var('rayl_upper', rayl_upper, errmsg, errflg)
    ! OK if variable is not on file
    if (errflg /= 0 .and. errflg /= missing_variable_error_code) then
       return
    end if
    if (errflg /= missing_variable_error_code) then
       allocate(rayl_upper_allocatable(size(rayl_upper,1), size(rayl_upper,2), size(rayl_upper,3)), stat=istat, errmsg=alloc_errmsg)
       if (istat /= 0) then
          write(errmsg, '(a,a,a)') sub, ': ERROR allocating array: rayl_upper_allocatable; message - ', trim(alloc_errmsg)
          errflg = 1
          return
       end if
       rayl_upper_allocatable = rayl_upper
    end if
    call file_reader%get_var('gas_minor', gas_minor, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if
    call file_reader%get_var('identifier_minor', identifier_minor, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if
    call file_reader%get_var('minor_gases_lower', minor_gases_lower, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if
    call file_reader%get_var('minor_gases_upper', minor_gases_upper, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if
    call file_reader%get_var('minor_limits_gpt_lower', minor_limits_gpt_lower, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if
    call file_reader%get_var('minor_limits_gpt_upper', minor_limits_gpt_upper, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if
    call file_reader%get_var('minor_scales_with_density_lower', int2log, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if
    allocate(minor_scales_with_density_lower(size(int2log)), stat=errflg, errmsg=alloc_errmsg)
    if (errflg /= 0) then
       write(errmsg, '(a,a)') 'Error allocating "minor_scales_with_density_lower" - message: ', alloc_errmsg
       return
    end if
    do idx = 1, size(int2log)
       if (int2log(idx) == 0) then
           minor_scales_with_density_lower(idx) = .false.
       else
           minor_scales_with_density_lower(idx) = .true.
       end if
    end do
    deallocate(int2log)
    call file_reader%get_var('scale_by_complement_lower', int2log, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if
    allocate(scale_by_complement_lower(size(int2log)), stat=errflg, errmsg=alloc_errmsg)
    if (errflg /= 0) then
       write(errmsg, '(a,a)') 'Error allocating "scale_by_complement_lower" - message: ', alloc_errmsg
       return
    end if
    do idx = 1, size(int2log)
       if (int2log(idx) == 0) then
           scale_by_complement_lower(idx) = .false.
       else
           scale_by_complement_lower(idx) = .true.
       end if
    end do
    deallocate(int2log)
    call file_reader%get_var('minor_scales_with_density_upper', int2log, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if
    allocate(minor_scales_with_density_upper(size(int2log)), stat=errflg, errmsg=alloc_errmsg)
    if (errflg /= 0) then
       write(errmsg, '(a,a)') 'Error allocating "minor_scales_with_density_upper" - message: ', alloc_errmsg
       return
    end if
    do idx = 1, size(int2log)
       if (int2log(idx) == 0) then
           minor_scales_with_density_upper(idx) = .false.
       else
           minor_scales_with_density_upper(idx) = .true.
       end if
    end do
    deallocate(int2log)
    call file_reader%get_var('scale_by_complement_upper', int2log, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if
    allocate(scale_by_complement_upper(size(int2log)), stat=errflg, errmsg=alloc_errmsg)
    if (errflg /= 0) then
       write(errmsg, '(a,a)') 'Error allocating "scale_by_complement_upper" - message: ', alloc_errmsg
       return
    end if
    do idx = 1, size(int2log)
       if (int2log(idx) == 0) then
           scale_by_complement_upper(idx) = .false.
       else
           scale_by_complement_upper(idx) = .true.
       end if
    end do
    deallocate(int2log)
    call file_reader%get_var('scaling_gas_lower', scaling_gas_lower, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if
    call file_reader%get_var('scaling_gas_upper', scaling_gas_upper, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if
    call file_reader%get_var('kminor_start_lower', kminor_start_lower, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if
    call file_reader%get_var('kminor_start_upper', kminor_start_upper, errmsg, errflg)
    if (errflg /= 0) then
       return
    end if

    ! Close the shortwave coefficients file
    call file_reader%close_file(errmsg, errflg)
    if (errflg /= 0) then
       return
    end if

    deallocate(file_reader)
    nullify(file_reader)

    ! Initialize the gas optics object with data.
    errmsg = kdist%gas_props%load( &
         available_gases%gas_concs, gas_names, key_species,     &
         band2gpt, band_lims_wavenum,                           &
         press_ref, press_ref_trop, temp_ref,                   &
         temp_ref_p, temp_ref_t, vmr_ref,                       &
         kmajor, kminor_lower, kminor_upper,                    &
         gas_minor, identifier_minor,                           &
         minor_gases_lower, minor_gases_upper,                  &
         minor_limits_gpt_lower, minor_limits_gpt_upper,        &
         minor_scales_with_density_lower,                       &
         minor_scales_with_density_upper,                       &
         scaling_gas_lower, scaling_gas_upper,                  &
         scale_by_complement_lower, scale_by_complement_upper,  &
         kminor_start_lower, kminor_start_upper,                &
         solar_src_quiet, solar_src_facular, solar_src_sunspot, &
         tsi_default, mg_default, sb_default,                   &
         rayl_lower_allocatable, rayl_upper_allocatable)

    call check_error_msg('rrtmgp_sw_gas_optics_init_load', errmsg)
    if (len_trim(errmsg) > 0) then
       errflg = 1
       return
    end if

  end subroutine rrtmgp_sw_gas_optics_init

!> \section arg_table_rrtmgp_sw_gas_optics_run Argument Table
!! \htmlinclude rrtmgp_sw_gas_optics_run.html
!!
  subroutine rrtmgp_sw_gas_optics_run(dosw, iter_num, ncol, rrtmgp_phys_blksz, p_lay, p_lev, t_lay,  &
             gas_concs, sw_optical_props, sw_gas_props, toa_src_sw, errmsg, errflg)
   use ccpp_kinds,              only: kind_phys
   use ccpp_gas_optics_rrtmgp,  only: ty_gas_optics_rrtmgp_ccpp
   use ccpp_gas_concentrations, only: ty_gas_concs_ccpp
   use ccpp_optical_props,      only: ty_optical_props_2str_ccpp
   use radiation_tools,         only: check_error_msg
   ! Inputs
   logical,                           intent(in) :: dosw                        !< Flag for whether to perform shortwave calculation
   integer,                           intent(in) :: iter_num                    !< Subcycle iteration number
   integer,                           intent(in) :: ncol                        !< Daytime points dimension
   integer,                           intent(in) :: rrtmgp_phys_blksz           !< Number of horizontal points to process at once
   real(kind_phys), dimension(:,:),   intent(in) :: p_lay                       !< Air pressure at midpoints [Pa]
   real(kind_phys), dimension(:,:),   intent(in) :: p_lev                       !< Air pressure at interfaces [Pa]
   real(kind_phys), dimension(:,:),   intent(in) :: t_lay                       !< Air temperature at midpoints [K]
   type(ty_gas_concs_ccpp),           intent(in) :: gas_concs                   !< RRTMGP gas concentrations object

   ! Outputs
   type(ty_optical_props_2str_ccpp),  intent(inout) :: sw_optical_props         !< Clearsky optical properties
   type(ty_gas_optics_rrtmgp_ccpp),   intent(inout) :: sw_gas_props             !< RRTMGP gas optics object
   real(kind_phys),      allocatable, intent(out)   :: toa_src_sw(:,:)          !< TOA solar radiation flux on g points [W m-2]
   character(len=*),                  intent(out)   :: errmsg
   integer,                           intent(out)   :: errflg

   ! Local variables
   integer :: iCol, iCol2
   integer :: istat
   integer :: ncol_alloc  ! Columns to allocate for toa_src_sw (0 if no shortwave this timestep)
   character(len=256) :: alloc_errmsg
   character(len=*), parameter :: sub = 'rrtmgp_sw_gas_optics_run'

   ! Set error variables
   errmsg = ''
   errflg = 0

   ! Allocate with zero columns when shortwave is not run this timestep, so the
   ! array does not hold memory between radiation steps.
   !
   ! NOTE: A zero extent in any dimension makes the whole array zero-sized,
   ! even if other dimensions are non-zero.
   if (dosw) then
      ncol_alloc = ncol
   else
      ncol_alloc = 0
   end if

   allocate(toa_src_sw(ncol_alloc, sw_gas_props%gas_props%get_ngpt()), stat=istat, errmsg=alloc_errmsg)
   if (istat /= 0) then
      write(errmsg, '(a,a,a)') sub, ': ERROR allocating array: toa_src_sw; message - ', trim(alloc_errmsg)
      errflg = 1
      return
   end if

   if (.not. dosw .or. ncol == 0) then
      return
   end if

   iCol = ((iter_num - 1) * rrtmgp_phys_blksz) + 1
   iCol2= min(iCol + rrtmgp_phys_blksz - 1, ncol)

   !$acc data copyin(sw_gas_props%gas_props,p_lay,p_lev,t_lay,gas_concs%gas_concs) &
   !$acc     copyout(toa_src_sw)
   errmsg = sw_gas_props%gas_props%gas_optics(&
         p_lay(iCol:iCol2,:),             & ! IN  - Pressure @ layer-centers (Pa)
         p_lev(iCol:iCol2,:),             & ! IN  - Pressure @ layer-interfaces (Pa)
         t_lay(iCol:iCol2,:),             & ! IN  - Temperature @ layer-centers (K)
         gas_concs%gas_concs,             & ! IN  - RRTMGP DDT: trace gas volume mixing-ratios
         sw_optical_props%optical_props,  & ! OUT - RRTMGP DDT: Shortwave optical properties, by
                                            !                   spectral point (tau,ssa,g)
         toa_src_sw)                        ! OUT - TOA incident shortwave radiation (spectral)

   if (len_trim(errmsg) /= 0) then
      errflg = 1
   end if
   !$acc end data

  end subroutine rrtmgp_sw_gas_optics_run

end module rrtmgp_sw_gas_optics
