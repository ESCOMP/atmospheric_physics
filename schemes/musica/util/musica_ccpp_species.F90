! Copyright (C) 2024-2025 University Corporation for Atmospheric Research
! SPDX-License-Identifier: Apache-2.0
module musica_ccpp_species
  use ccpp_kinds, only: kind_phys

  implicit none
  private

  public :: cleanup_micm_species, cleanup_tuvx_species, &
            register_micm_species, register_tuvx_species, &
            mark_micm_species_profiled, &
            initialize_micm_species_indices, initialize_tuvx_species_indices, &
            initialize_molar_mass_array, extract_subset_constituents, update_constituents, &
            check_micm_initialization, check_tuvx_initialization

  integer, parameter, public :: MUSICA_INT_UNASSIGNED = -99999

  !> Definition of musica species object
  type, public :: musica_species_t
    character(len=:), allocatable :: name
    character(len=:), allocatable :: unit
    real(kind_phys)               :: molar_mass = 0.0_kind_phys   ! kg mol-1
    integer                       :: index_musica_species = MUSICA_INT_UNASSIGNED
    integer                       :: index_constituent_props = MUSICA_INT_UNASSIGNED
    logical                       :: profiled = .false.           ! TUV-x gas species optional
    real(kind_phys)               :: scale_height = 0.0_kind_phys ! km, TUV-x gas species optional
  contains
    ! Deallocates memory associated with this musica species object
    procedure :: deallocate => musica_species_t_deallocate
  end type musica_species_t

  interface musica_species_t
    procedure species_t_constructor
  end interface musica_species_t

  ! Species are ordered to match the sequence of the MICM state array
  type(musica_species_t), allocatable, protected, public :: micm_species_set(:)
  type(musica_species_t), allocatable, protected, public :: tuvx_species_set(:)
  integer,                allocatable, protected, public :: micm_indices_constituent_props(:)
  integer,                allocatable, protected, public :: tuvx_indices_constituent_props(:)
  real(kind_phys),        allocatable, protected, public :: micm_molar_mass_array(:) ! kg mol-1
  integer,                             protected, public :: number_of_micm_species = MUSICA_INT_UNASSIGNED
  integer,                             protected, public :: number_of_tuvx_species = MUSICA_INT_UNASSIGNED

contains

  !> Constructor for musica species object
  function species_t_constructor(name, unit, molar_mass, scale_height, &
      index_musica_species, index_constituent_props) result( this )
    character(len=*), intent(in) :: name
    character(len=*), intent(in) :: unit
    real(kind_phys),  intent(in) :: molar_mass   ! kg mol-1
    real(kind_phys),  intent(in) :: scale_height ! km
    integer,          intent(in) :: index_musica_species
    integer,          intent(in) :: index_constituent_props
    type(musica_species_t)       :: this

    this%name = name
    this%unit = unit
    this%molar_mass = molar_mass
    this%scale_height = scale_height
    this%index_musica_species = index_musica_species
    this%index_constituent_props = index_constituent_props

  end function species_t_constructor

  !> Deallocates memory associated with this musica species object
  subroutine musica_species_t_deallocate(this)
    class(musica_species_t), intent(inout) :: this

    if (allocated(this%name)) deallocate(this%name)
    if (allocated(this%unit)) deallocate(this%unit)
    this%molar_mass = 0.0_kind_phys
    this%index_musica_species = MUSICA_INT_UNASSIGNED
    this%index_constituent_props = MUSICA_INT_UNASSIGNED
    this%profiled = .false.
    this%scale_height = 0.0_kind_phys

  end subroutine musica_species_t_deallocate

  !> Deallocates the memory associated with the MICM species objects,
  ! their indices array, and the molar mass array
  subroutine cleanup_micm_species()
    integer :: i

    if (allocated( micm_species_set )) then
      do i = 1, size(micm_species_set)
        call micm_species_set(i)%deallocate()
      end do
      deallocate( micm_species_set )
    end if

    if (allocated( micm_indices_constituent_props )) deallocate( micm_indices_constituent_props )
    if (allocated( micm_molar_mass_array )) deallocate( micm_molar_mass_array )

  end subroutine cleanup_micm_species

  !> Deallocates the memory associated with the TUV-x species objects
  ! and their indices array
  subroutine cleanup_tuvx_species()
    integer :: i

    if (allocated( tuvx_species_set )) then
      do i = 1, size(tuvx_species_set)
        call tuvx_species_set(i)%deallocate()
      end do
      deallocate( tuvx_species_set )
    end if

    if (allocated( tuvx_indices_constituent_props )) deallocate( tuvx_indices_constituent_props )

  end subroutine cleanup_tuvx_species

  !> Allocates memory and initializes the species array for MICM
  subroutine register_micm_species(micm_species)
    type(musica_species_t), intent(in)  :: micm_species(:)

    number_of_micm_species = size(micm_species)
    allocate( micm_species_set( number_of_micm_species ) )
    micm_species_set = micm_species

  end subroutine register_micm_species

  !> Allocates memory and initializes the species array for TUV-x
  subroutine register_tuvx_species(tuvx_species)
    type(musica_species_t), intent(in)  :: tuvx_species(:)

    number_of_tuvx_species = size(tuvx_species)
    allocate( tuvx_species_set( number_of_tuvx_species ) )
    tuvx_species_set = tuvx_species

  end subroutine register_tuvx_species

  !> Marks a MICM species as profiled for TUV-x and sets its scale height.
  ! 'found' reports whether MICM registered the species, so the TUV-x side
  ! can decide whether it must register its own dynamic constituent.
  ! When MICM is not part of the suite, the species set is unallocated and
  ! 'found' is always false.
  subroutine mark_micm_species_profiled(name, scale_height, found)
    character(len=*), intent(in)  :: name
    real(kind_phys),  intent(in)  :: scale_height ! km
    logical,          intent(out) :: found

    integer :: i

    found = .false.
    if (.not. allocated( micm_species_set )) return

    do i = 1, size(micm_species_set)
      if ( micm_species_set(i)%name == name ) then
        micm_species_set(i)%profiled = .true.
        micm_species_set(i)%scale_height = scale_height
        found = .true.
        return
      end if
    end do

  end subroutine mark_micm_species_profiled

  !> Retrieves the species indices from the constituents array and store them
  subroutine find_musica_species_indices(musica_species_set, indices_constituent_props, &
      errmsg, errcode)
    use ccpp_constituent_prop_mod, only: int_unassigned
    use ccpp_scheme_utils,         only: ccpp_constituent_index

    type(musica_species_t), intent(inout) :: musica_species_set(:)
    integer,                intent(inout) :: indices_constituent_props(:)
    character(len=512),     intent(out)   :: errmsg
    integer,                intent(out)   :: errcode

    ! local variables
    integer :: i_elem, index_species

    do i_elem = 1, size(musica_species_set)
      call ccpp_constituent_index( musica_species_set(i_elem)%name, &
          musica_species_set(i_elem)%index_constituent_props, errcode, errmsg )
      if (errcode /= 0) return

      index_species = musica_species_set(i_elem)%index_constituent_props
      if (index_species == int_unassigned) then
        musica_species_set(i_elem)%index_constituent_props = MUSICA_INT_UNASSIGNED
        errmsg = "[MUSICA Error] Unable to find index for " // musica_species_set(i_elem)%name
        errcode = 1
        return
      end if
      indices_constituent_props(i_elem) = index_species
    end do

  end subroutine find_musica_species_indices

  !> Initializes the array holding the CCPP constituent indices of the MICM species
  subroutine initialize_micm_species_indices(errmsg, errcode)
    character(len=512), intent(out) :: errmsg
    integer,            intent(out) :: errcode

    if (.not. allocated( micm_species_set )) then
      errmsg = "[MUSICA Error] The MICM species set is not allocated."
      errcode = 1
      return
    end if

    allocate( micm_indices_constituent_props( size(micm_species_set) ) )
    call find_musica_species_indices( micm_species_set, micm_indices_constituent_props, &
                                      errmsg, errcode )
    if (errcode /= 0) return

  end subroutine initialize_micm_species_indices

  !> Initializes the array holding the CCPP constituent indices of the TUV-x species.
  ! The constituents may come from any registering scheme in the suite (MICM,
  ! a chemistry mechanism, the host) or from TUV-x's own dynamic constituents;
  ! resolution is by constituent standard name.
  subroutine initialize_tuvx_species_indices(errmsg, errcode)
    character(len=512), intent(out) :: errmsg
    integer,            intent(out) :: errcode

    if (.not. allocated( tuvx_species_set )) then
      errmsg = "[MUSICA Error] The TUV-x species set is not allocated."
      errcode = 1
      return
    end if

    allocate( tuvx_indices_constituent_props( size(tuvx_species_set) ) )
    call find_musica_species_indices( tuvx_species_set, tuvx_indices_constituent_props, &
                                      errmsg, errcode )
    if (errcode /= 0) return

  end subroutine initialize_tuvx_species_indices

  !> Iterates through the constituent property pointer array to populate the molar mass array,
  ! storing molar mass values in a sequence that matches the order of the MICM state array
  subroutine initialize_molar_mass_array(constituent_props, errmsg, errcode)
    use ccpp_constituent_prop_mod, only: ccpp_constituent_prop_ptr_t

    type(ccpp_constituent_prop_ptr_t), intent(in)  :: constituent_props(:)
    character(len=512),                intent(out) :: errmsg
    integer,                           intent(out) :: errcode

    ! local variables
    integer :: i_elem, index_species

    if (.not. allocated( micm_species_set )) then
      errmsg = "[MUSICA Error] The MICM species set is not allocated."
      errcode = 1
      return
    end if

    allocate( micm_molar_mass_array( size(micm_species_set) ) )
    do i_elem = 1, size(micm_species_set)
      call constituent_props( micm_species_set(i_elem)%index_constituent_props ) &
                            %molar_mass( micm_molar_mass_array(i_elem), errcode, errmsg )
      if (errcode /= 0) then
        errmsg = "[MUSICA Error] Unable to get molar mass for " // micm_species_set(i_elem)%name
        return
      end if
    end do

    ! TODO(jiwon) - This code block can be removed once the CCPP framework handles
    ! the check for non-zero molar mass
    do i_elem = 1, size(micm_molar_mass_array)
      if (micm_molar_mass_array(i_elem) <= 0) then
        errcode = 1
        errmsg = "[MUSICA Error] Molar mass must be greater than zero for " &
                  // micm_species_set(i_elem)%name
        return
      end if
    end do

  end subroutine initialize_molar_mass_array

  !> Extracts sub-constituents array using the indices from constituents array
  subroutine extract_subset_constituents(indices_constituent_props, constituents, &
                                         subset_constituents, errmsg, errcode)
    integer,            intent(in)    :: indices_constituent_props(:)
    real(kind_phys),    intent(in)    :: constituents(:,:,:)        ! kg kg-1
    real(kind_phys),    intent(inout) :: subset_constituents(:,:,:) ! kg kg-1
    character(len=512), intent(out)   :: errmsg
    integer,            intent(out)   :: errcode

    ! local variables
    integer :: i

    errmsg = ''
    errcode = 0

    if (size(subset_constituents, dim=3) /= size(indices_constituent_props)) then
      errmsg = "[MUSICA Error] The given dimension for the constituents &
                doesn't match the size of species indices array."
      errcode = 1
      return
    end if

    do i = 1, size(indices_constituent_props)
      subset_constituents(:,:,i) = constituents(:,:,indices_constituent_props(i))
    end do

  end subroutine extract_subset_constituents

  !> The updated subset of constituents is added back to the constituents array
  ! using the indices array to specify where the updates should occur
  subroutine update_constituents(indices_constituent_props, subset_constituents, &
                                 constituents, errmsg, errcode)
    integer,            intent(in)    :: indices_constituent_props(:)
    real(kind_phys),    intent(in)    :: subset_constituents(:,:,:) ! kg kg-1
    real(kind_phys),    intent(inout) :: constituents(:,:,:)        ! kg kg-1
    character(len=512), intent(out)   :: errmsg
    integer,            intent(out)   :: errcode

    ! local variables
    integer :: i

    errmsg = ''
    errcode = 0

    if (size(subset_constituents, dim=3) /= size(indices_constituent_props)) then
      errmsg = "[MUSICA Error] The given dimension for the constituents &
                doesn't match the size of species indices array."
      errcode = 1
      return
    end if

    do i= 1, size(indices_constituent_props)
      constituents(:,:,indices_constituent_props(i)) = subset_constituents(:,:,i)
    end do

  end subroutine update_constituents

  !> Checks that the MICM species-related objects are initialized, including
  ! the species set, its constituent property indices, and the molar masses.
  ! Run once at init so the run phase needs no further checks.
  subroutine check_micm_initialization(errmsg, errcode)
    character(len=512), intent(out) :: errmsg
    integer,            intent(out) :: errcode

    errmsg = ''
    errcode = 0

    if (.not. allocated( micm_species_set )) then
      errmsg = "[MUSICA Error] MICM species set has not been allocated."
      errcode = 1
      return
    end if
    if (.not. allocated( micm_indices_constituent_props )) then
      errmsg = "[MUSICA Error] MICM species indices array has not been allocated."
      errcode = 1
      return
    end if
    if (.not. allocated( micm_molar_mass_array )) then
      errmsg = "[MUSICA Error] MICM molar mass array has not been allocated."
      errcode = 1
      return
    end if
    if (number_of_micm_species == MUSICA_INT_UNASSIGNED) then
      errmsg = "[MUSICA Error] The 'number_of_micm_species' variable has not been initialized."
      errcode = 1
      return
    end if

  end subroutine check_micm_initialization

  !> Checks that the TUV-x species-related objects are initialized, including
  ! the species set and its constituent property indices.
  ! Run once at init so the run phase needs no further checks.
  subroutine check_tuvx_initialization(errmsg, errcode)
    character(len=512), intent(out) :: errmsg
    integer,            intent(out) :: errcode

    errmsg = ''
    errcode = 0

    if (.not. allocated( tuvx_species_set )) then
      errmsg = "[MUSICA Error] TUV-X species set has not been allocated."
      errcode = 1
      return
    end if
    if (.not. allocated( tuvx_indices_constituent_props )) then
      errmsg = "[MUSICA Error] TUV-X species indices array has not been allocated."
      errcode = 1
      return
    end if
    if (number_of_tuvx_species == MUSICA_INT_UNASSIGNED) then
      errmsg = "[MUSICA Error] The 'number_of_tuvx_species' variable has not been initialized."
      errcode = 1
      return
    end if

  end subroutine check_tuvx_initialization

end module musica_ccpp_species
