! CFC11-equivalent halogen radiation surrogate (CFC11STAR).
!
! Sums up to 14 minor halogen constituents weighted by their radiative forcing
! relative to CFC11 into the non-advected CFC11STAR constituent for radiation.
! When CFC11eq is provided by prescribe_lower_boundary_conditions, the column
! is rescaled to match the CFC11eq surface mixing ratio. Runs after
! prescribe_lower_boundary_conditions and prescribed_oxidants; idles if none
! of the halogen species are present.
module chem_cfc11star
  use ccpp_kinds, only: kind_phys

  implicit none
  private

  public :: chem_cfc11star_register
  public :: chem_cfc11star_init
  public :: chem_cfc11star_run

  character(len=16), parameter :: star_name = 'CFC11STAR'

  integer, parameter :: ncfcs = 14
  character(len=8), parameter :: species(ncfcs) = &
    [  'CFC11   ','CFC113  ','CFC114  ','CFC115  ','CCL4    ','CH3CCL3 ','CH3CL   ','HCFC22  ',&
       'HCFC141B','HCFC142B','CF2CLBR ','CF3BR   ','H2402   ','HALONS  ' ]

  logical :: do_cfc11star = .false.
  logical :: has_cfc11eq  = .false. ! CFC11eq is in flbc_list: rescale to its surface value
  integer :: star_idx     = 0       ! CFC11STAR constituent index
  integer :: eq_handle    = 0       ! CFC11eq handle of the lbc provider
  integer :: indices(ncfcs) = 0     ! constituent index per species (0 = not present)

  real(kind_phys) :: rel_rf(ncfcs)  ! radiative forcing relative to CFC11 [1]

contains

!> \section arg_table_chem_cfc11star_register Argument Table
!! \htmlinclude chem_cfc11star_register.html
  subroutine chem_cfc11star_register(cfc11star_constituents, errmsg, errflg)
    use ccpp_constituent_prop_mod, only: ccpp_constituent_properties_t
    use ccpp_chem_utils,           only: chem_constituent_qmin, chem_molar_mass_kgmol

    type(ccpp_constituent_properties_t), allocatable, intent(out) :: cfc11star_constituents(:)
    character(len=*),                                 intent(out) :: errmsg
    integer,                                          intent(out) :: errflg

    errmsg = ''
    errflg = 0

    allocate(cfc11star_constituents(1), stat=errflg, errmsg=errmsg)
    if (errflg /= 0) return

    ! Uses CFC11's molar mass since CFC11STAR stands in for CFC11 in radiation.
    call cfc11star_constituents(1)%instantiate( &
         std_name          = trim(star_name), &
         long_name         = 'CFC11-equivalent halogen sum for radiation', &
         diag_name         = trim(star_name), &
         units             = 'kg kg-1', &
         vertical_dim      = 'vertical_layer_dimension', &
         advected          = .false., &
         min_value         = chem_constituent_qmin(trim(star_name)), &
         molar_mass        = chem_molar_mass_kgmol(137.367503_kind_phys), &
         mixing_ratio_type = 'dry', &
         errcode           = errflg, &
         errmsg            = errmsg)

  end subroutine chem_cfc11star_register

!> \section arg_table_chem_cfc11star_init Argument Table
!! \htmlinclude chem_cfc11star_init.html
  subroutine chem_cfc11star_init(amIRoot, iulog, errmsg, errflg)
    use ccpp_scheme_utils, only: ccpp_constituent_index
    use cam_history,       only: history_add_field
    use cam_history_support, only: horiz_only
    use prescribe_lower_boundary_conditions, only: lbc_initialized, lbc_activate_species

    logical,          intent(in)  :: amIRoot
    integer,          intent(in)  :: iulog
    character(len=*), intent(out) :: errmsg
    integer,          intent(out) :: errflg

    ! radiative forcing per species [W m-2 ppb-1], relative to CFC11's 0.25
    real(kind_phys), parameter :: cfc_rf(ncfcs) = &
      [   0.25_kind_phys,   0.30_kind_phys,   0.31_kind_phys,   0.18_kind_phys,   0.13_kind_phys, &
          0.06_kind_phys,   0.01_kind_phys,   0.20_kind_phys,   0.14_kind_phys,   0.20_kind_phys, &
          0.30_kind_phys,   0.32_kind_phys,   0.33_kind_phys,   0.25_kind_phys ]

    integer :: m
    character(len=*), parameter :: subname = 'chem_cfc11star_init: '

    errmsg = ''
    errflg = 0
    do_cfc11star = .false.
    has_cfc11eq = .false.

    do m = 1, ncfcs
      call ccpp_constituent_index(trim(species(m)), indices(m), errflg, errmsg)
      if (errflg /= 0) return
      if (indices(m) < 0) indices(m) = 0
    end do

    do_cfc11star = any(indices(:) > 0)
    if (.not. do_cfc11star) then
      if (amIRoot) then
        write(iulog,*) subname, 'no halogen species in this configuration; CFC11STAR stays zero'
      end if
      return
    end if

    call ccpp_constituent_index(trim(star_name), star_idx, errflg, errmsg)
    if (errflg /= 0) return
    if (star_idx < 1) then
      errmsg = subname // 'the CFC11STAR constituent is not registered'
      errflg = 1
      return
    end if

    rel_rf(:) = cfc_rf(:) / cfc_rf(1)

    ! Optional CFC11eq surface anchor for rescaling.
    if (.not. lbc_initialized) then
      errmsg = subname // 'prescribe_lower_boundary_conditions must precede ' // &
               'chem_cfc11star in the suite'
      errflg = 1
      return
    end if
    call lbc_activate_species('CFC11eq', eq_handle)
    has_cfc11eq = eq_handle > 0

    ! CFC11STAR is a constituent (history handled by sima_state_diagnostics)
    if (has_cfc11eq) then
      call history_add_field('CFC11STAR0', 'cfc11star_before_cfc11eq_scaling', 'lev', 'avg', 'kg/kg')
      call history_add_field('CFC11EQ_LBC', 'cfc11eq_lower_boundary_mixing_ratio', horiz_only, 'avg', 'mole/mole')
    end if

    if (amIRoot) then
      write(iulog,*) subname, 'CFC11STAR sums the following species for radiation:'
      do m = 1, ncfcs
        if (indices(m) > 0) then
          write(iulog,*) '  ', trim(species(m)), ' (relative forcing ', rel_rf(m), ')'
        end if
      end do
      if (has_cfc11eq) then
        write(iulog,*) '  rescaled to the CFC11eq lower boundary surface value'
      end if
    end if

  end subroutine chem_cfc11star_init

!> \section arg_table_chem_cfc11star_run Argument Table
!! \htmlinclude chem_cfc11star_run.html
  subroutine chem_cfc11star_run(ncol, pver, constituents, errmsg, errflg)
    use cam_history, only: history_out_field
    use prescribe_lower_boundary_conditions, only: lbc_column_vmr

    integer,          intent(in)    :: ncol
    integer,          intent(in)    :: pver
    real(kind_phys),  intent(inout) :: constituents(:,:,:) ! constituent array [kg kg-1]
    character(len=*), intent(out)   :: errmsg
    integer,          intent(out)   :: errflg

    real(kind_phys) :: cf11star(ncol, pver)  ! CFC11-equivalent halogen sum [kg kg-1]
    real(kind_phys) :: cfc11eq_vmr(ncol)     ! CFC11eq lower boundary value [mol mol-1]
    real(kind_phys) :: scale_factor(ncol)
    integer         :: m, k

    ! Fixed CFC11eq VMR-to-MMR ratio (MW_CFC11 / MW_dryair)
    real(kind_phys), parameter :: vmr2mmr = 137.35_kind_phys/28.97_kind_phys

    errmsg = ''
    errflg = 0

    if (.not. do_cfc11star) return

    cf11star(:ncol,:) = 0._kind_phys
    do m = 1, ncfcs
      if (indices(m) > 0) then
        cf11star(:ncol,:) = cf11star(:ncol,:) &
                          + constituents(:ncol,:,indices(m)) * rel_rf(m)
      end if
    end do

    if (has_cfc11eq) then
      call lbc_column_vmr(eq_handle, ncol, cfc11eq_vmr, errmsg, errflg)
      if (errflg /= 0) return

      call history_out_field('CFC11EQ_LBC', cfc11eq_vmr(:ncol))
      call history_out_field('CFC11STAR0', cf11star(:ncol,:))

      ! Rescale column to match CFC11eq at the surface.
      scale_factor(:ncol) = (vmr2mmr*cfc11eq_vmr(:ncol))/cf11star(:ncol,pver)
      do k = 1,pver
        cf11star(:ncol,k) = scale_factor(:ncol)*cf11star(:ncol,k)
      end do
    end if

    constituents(:ncol,:,star_idx) = cf11star(:ncol,:)

  end subroutine chem_cfc11star_run

end module chem_cfc11star
