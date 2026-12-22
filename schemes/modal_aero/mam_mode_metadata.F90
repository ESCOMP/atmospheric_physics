! Shared MAM modal aerosol mode configuration and species index mapping
! used by the CCPP schemes.
! This is the successor of CAM's modal_aero_data in CAM-SIMA/CCPP.
!
! Despite modal_aero_data being such an attractive target for refactoring,
! it is unwieldy to try to thread through offset indices and physical property
! values through standard names for indices that are solely consumed within MAM.
! And thus, this module was created.
! It is a centralized location where host-model aerosol metadata is resolved:
!  - constituent indices (for both interstitial and cloud-borne species)
!  - mode geometry and species properties from physprop
!    (via radiative_aerosol)
! Only this module and the register-phase mam_constituents scheme call
! radiative_aerosol; other MAM schemes read the exported arrays here.
!
! ---------------------------------------------------------------------------
!                      What do all these indices mean?
! ---------------------------------------------------------------------------
! (1) Every index stored here is a CCPP constituent index.
!     Unlike in CAM(-chem), where chemistry and aerosol are solved in "VMR" space
! which is an array only containing chemistry and aerosol tracers (as defined
! in mo_sim_dat for each chemical mechanism and determined at compile time),
! the CCPP implementation of MAM uses the chem_vmr_pack to pack constituents
! (ordinarily in MMR units) to a VMR array of the *same size and shape* as
! the normal constituents array, only opting to poison the non-chemistry/aer
! constituent data with signaling NaNs.
!     This means that the loffset which in CAM served as the "offset" between
! other constituents and chemistry/aerosol tracers is always 0 here.
! ==> tl;dr: CCPP constituent indices here apply to both the regular q array
!            and the packed VMR array. There is no distinction in CAM-SIMA.
! (2) Cloud-borne species are also constituents in CCPP, just non-advected.
!     This means that there is no longer a separate qqcw indexing into the
! CAM pbuf, because everything is a constituent. Thus many underlying MAM
! portable subroutines receive the same packed VMR array into q and qqcw.
!     Interstitial entries are addressed with     lmassptr/numptr
!     Cloud-borne  entries are addressed with   lmassptrcw/numptrcw.
!
! Index maps are dimensioned (nspec_max, ntot_amode) or (ntot_amode);
! slots beyond nspec_amode(m) hold -1:
!   lmassptr_amode_arr  (l,m)  l-th mass species of mode m, interstitial
!   lmassptrcw_amode_arr(l,m)  ..., cloud-borne partner
!   numptr_amode_arr(m)        mode-m number, interstitial (num_aN)
!   numptrcw_amode_arr(m)      ..., cloud-borne  (num_cN)
! Per-species property arrays share lmassptr's (l,m) alignment:
!   specdens_amode_arr         density [kg m-3]        (physprop)
!   spechygro_arr              hygroscopicity          (physprop)
!   specmw_amode_arr           molar mass [g mol-1], read back from the
!                              registered constituent molar_mass so that one
!                              registration serves both specmw and the
!                              mmr<->vmr conversion*
!    * because of this, its value is b4b-critical and requires
!      a preimage tweak to the 'true' mw to ensure the round-trip is bfb.
!      see mam_constituents and chem_molar_mass_kgmol in ccpp_chem_utils.
!
! Worked example (trop_mam4; l = species slot within the mode):
!   m=1 accum   nspec=6  so4/pom/soa/bc/dst/ncl _a1    num_a1 num_c1
!   m=2 aitken  nspec=3  so4/soa/ncl _a2               num_a2 num_c2
!   m=3 coarse  nspec=3  dst/ncl/so4 _a3               num_a3 num_c3
!   m=4 pcarbon nspec=2  pom/bc _a4                    num_a4 num_c4
! so e.g. lmassptr_amode_arr(2,3) is the constituent index of the 2nd coarse
! species and lmassptrcw_amode_arr(2,3) that of its cloud-borne partner.
!
! ---------------------------------------------------------------------------
!                  Rename (mode-merging) transfer tables
! ---------------------------------------------------------------------------
! These tables identify which constituents exchange number or mass between modes.
! The "rename" (mode merging) scheme computes how much to transfer at each timestep.
! resolve_renamexf_pairs builds the tables during initialization.
!
! Each ipair identifies a directed transfer
! from modefrm_renamexf_arr(ipair)
! to   modetoo_renamexf_arr(ipair):
!   ipair    source -> destination     igrow_shrink    strat_only
!     1      aitken -> accum                +1          false
!     2      accum  -> coarse               +1          true
!     3      coarse -> accum                -1          true
! Here +1 selects growing-particle renaming; -1 selects shrinking-particle
! renaming.
!  * strat_only restricts renaming to levels above troplev.
!
! Pair 1 is built when both aitken and accum modes exist; otherwise there
! are no pairs.
! Pairs 2-3 are built only when modal_accum_coarse_exch is true:
!   MAM4: accum -> coarse       and coarse       -> accum
!   MAM5: accum -> coarse_strat and coarse_strat -> accum
! Selection depends on whether a coarse_strat mode exists.
!   * In MAM5 the ordinary coarse mode remains present but is not part of these pairs.
! In both MAM4/5, pairs 2-3 operate only above the tropopause (k < troplev).
!   * modal_strat_sulfate controls neither the selection of renaming pairs
!     nor their restriction to levels above the tropopause.
!
! For each pair, the four lspec arrays store CCPP constituent indices:
!
!              from                                 to
!   lspecfrma_renamexf_arr(j,ipair) -> lspectooa_renamexf_arr(j,ipair)      interstitial.
!   lspecfrmc_renamexf_arr(j,ipair) -> lspectooc_renamexf_arr(j,ipair)      cloud-borne.
!
! Entry   j=1 maps the source mode's particle number to the destination's.
! Entries j=2..nspecfrm_renamexf_arr(ipair) map mass species matched
! across modes by constituent name with the trailing mode index
! stripped, as CAM does, in source-mode order. Unmatched species are omitted.
! Thus nspecfrm counts matched mass species PLUS the number entry.
!
! The ixferable_a/c_renamexf_arr(l,ipair) flags instead use the original
! source-mode MASS-species slot l, as in lmassptr_amode_arr(l,mfrm):
! 1 means a destination partner exists; 0 means it does not.
! There is no number entry in these flags.
! Rename uses them to calculate transferable dry volume when only
! some source species can transfer.
! ixferable_all_renamexf_arr(ipair)=1 means all source species have partners.
! Pair 1 requires this. Missing partners are fatal at initialization.
!
! Example: trop_mam4 accum -> coarse (pair 2).
!   Source mass slots l:   1=so4  2=pom  3=soa  4=bc  5=dst  6=ncl
!   ixferable_a/c(l,2):      1      0      0     0      1      1
!   Transfer entries j:    1=number  2=so4  3=dst  4=ncl
! Hence nspecfrm(2)=4 and ixferable_all(2)=0.
! The table entries contain constituent indices, not the mass-slot numbers.
module mam_mode_metadata
  use ccpp_kinds, only: kind_phys

  implicit none
  private

  public :: mam_mode_metadata_init
  public :: mam_find_mode_partner
  public :: soa_bin_info

  ! Maximum dimensions (set at init, read at run)
  integer, public, protected :: ntot_amode_val   = 0
  integer, public, protected :: nspec_max_val    = 0
  integer, public, protected :: npair_renamexf_val = 0

  ! Mode metadata arrays (allocated at init)
  integer,  allocatable, public, protected :: nspec_amode_arr(:)
  real(kind_phys), allocatable, public, protected :: dgnum_amode_arr(:)
  real(kind_phys), allocatable, public, protected :: dgnumlo_amode_arr(:)
  real(kind_phys), allocatable, public, protected :: dgnumhi_amode_arr(:)
  real(kind_phys), allocatable, public, protected :: alnsg_amode_arr(:)
  real(kind_phys), allocatable, public, protected :: voltonumb_amode_arr(:)
  real(kind_phys), allocatable, public, protected :: voltonumblo_amode_arr(:)
  real(kind_phys), allocatable, public, protected :: voltonumbhi_amode_arr(:)
  real(kind_phys), allocatable, public, protected :: specdens_amode_arr(:,:)
  integer,  allocatable, public, protected :: mprognum_amode_arr(:)

  ! Shared per-species / per-mode properties resolved once here and reused across
  ! the whole MAM VMR cluster (gasaerexch, rename, newnuc, coag).
  real(kind_phys), allocatable, public, protected :: sigmag_amode_arr(:)    ! geometric std dev of each mode
  real(kind_phys), allocatable, public, protected :: specmw_amode_arr(:,:)  ! species molar mass [g mol-1]
  real(kind_phys), allocatable, public, protected :: spechygro_arr(:,:)     ! species hygroscopicity

  ! Per-mode and per-species physprop identifiers
  character(len=32), allocatable, public, protected :: mode_type_amode_arr(:)   ! mode type ('accum', 'coarse', ...)
  character(len=32), allocatable, public, protected :: spec_type_amode_arr(:,:) ! species type ('sulfate', 's-organic', ...)
  character(len=32), allocatable, public, protected :: spec_name_amode_arr(:,:) ! interstitial species name ('so4_a1', ...)
  character(len=32), allocatable                    :: spec_name_cw_amode_arr(:,:) ! cloud-borne species name ('so4_c1', ...)

  ! Mode type pointers
  integer, public, protected :: modeptr_accum_val    = -1
  integer, public, protected :: modeptr_aitken_val   = -1
  integer, public, protected :: modeptr_coarse_val   = -1
  integer, public, protected :: modeptr_pcarbon_val  = -1
  integer, public, protected :: modeptr_stracoar_val = -1  ! stratospheric coarse

  ! Maximum number of mode-renaming pairs.
  integer, parameter, public :: maxpair_renamexf = 3

  ! Species index arrays: map (species, mode) -> constituent index
  integer, allocatable, public, protected :: lmassptr_amode_arr(:,:)
  integer, allocatable, public, protected :: numptr_amode_arr(:)
  integer, allocatable, public, protected :: lmassptrcw_amode_arr(:,:)
  integer, allocatable, public, protected :: numptrcw_amode_arr(:)

  ! Rename transfer tables. Pair 1 is aitken->accum; pairs 2-3 are
  ! accum<->coarse or accum<->stratospheric-coarse.
  integer, allocatable, public, protected :: nspecfrm_renamexf_arr(:)
  integer, allocatable, public, protected :: modefrm_renamexf_arr(:)
  integer, allocatable, public, protected :: modetoo_renamexf_arr(:)
  integer, allocatable, public, protected :: lspecfrma_renamexf_arr(:,:)
  integer, allocatable, public, protected :: lspectooa_renamexf_arr(:,:)
  integer, allocatable, public, protected :: lspecfrmc_renamexf_arr(:,:)
  integer, allocatable, public, protected :: lspectooc_renamexf_arr(:,:)

  ! Accum-coarse-exchange per-pair flags (rename scheme only)
  ! igrow_shrink: +1 growing / -1 shrinking; ixferable_all: all species transferable;
  ! ixferable_a/c: per-(mode species, pair) transferable flag;
  ! strat_only: restrict to stratosphere (via troplev).
  integer, allocatable, public, protected :: igrow_shrink_renamexf_arr(:)
  integer, allocatable, public, protected :: ixferable_all_renamexf_arr(:)
  integer, allocatable, public, protected :: ixferable_a_renamexf_arr(:,:)
  integer, allocatable, public, protected :: ixferable_c_renamexf_arr(:,:)
  logical, allocatable, public, protected :: strat_only_renamexf_arr(:)

  ! Total number of MAM constituents (interstitial + cloud-borne, for array sizing)
  integer, public, protected :: num_mam_constituents = 0

contains

!> \section arg_table_mam_mode_metadata_init Argument Table
!! \htmlinclude arg_table_mam_mode_metadata_init.html
  subroutine mam_mode_metadata_init(const_props, modal_accum_coarse_exch,      &
                                    pi, vmr_slot_kind, loffset, errmsg, errflg)
    use radiative_aerosol,  only: rad_aer_get_info, &
                                  rad_aer_get_info_by_mode, &
                                  rad_aer_get_info_by_mode_spec, &
                                  rad_aer_get_mode_props, &
                                  rad_aer_get_props
    use ccpp_scheme_utils,  only: ccpp_constituent_index
    use ccpp_constituent_prop_mod, only: ccpp_constituent_prop_ptr_t
    use chem_vmr_workspace, only: chem_vmr_mark_slot, CHEM_VMR_SLOT_SOLVED

    type(ccpp_constituent_prop_ptr_t), intent(in)  :: const_props(:)   ! (num_q)
    logical,          intent(in)  :: modal_accum_coarse_exch
    real(kind_phys),  intent(in)  :: pi
    integer,          intent(inout) :: vmr_slot_kind(:)   ! (num_q) chemistry VMR workspace role
    integer,          intent(out) :: loffset
    character(len=*), intent(out) :: errmsg
    integer,          intent(out) :: errflg

    integer :: m, l, nmodes, nspec, idx
    real(kind_phys) :: sigmag, dgnum, dgnumlo, dgnumhi
    real(kind_phys) :: density, hygro, molar_mass
    character(len=32) :: mode_type, spec_name, spec_name_cw, num_name, num_name_cw
    character(len=32) :: spec_type

    errmsg = ''
    errflg = 0

    ! MMR and packed VMR arrays share CCPP constituent indices (see module header).
    loffset = 0

    ! Get mode count
    call rad_aer_get_info(0, nmodes=nmodes)
    ntot_amode_val = nmodes

    if (nmodes < 1) return

    ! Determine nspec_max
    nspec_max_val = 0
    do m = 1, nmodes
      call rad_aer_get_info_by_mode(0, m, nspec=nspec)
      if (nspec > nspec_max_val) nspec_max_val = nspec
    end do

    ! Allocate arrays
    allocate(nspec_amode_arr(nmodes), &
             dgnum_amode_arr(nmodes), &
             dgnumlo_amode_arr(nmodes), &
             dgnumhi_amode_arr(nmodes), &
             alnsg_amode_arr(nmodes), &
             voltonumb_amode_arr(nmodes), &
             voltonumblo_amode_arr(nmodes), &
             voltonumbhi_amode_arr(nmodes), &
             specdens_amode_arr(nspec_max_val, nmodes), &
             mprognum_amode_arr(nmodes), &
             lmassptr_amode_arr(nspec_max_val, nmodes), &
             numptr_amode_arr(nmodes), &
             lmassptrcw_amode_arr(nspec_max_val, nmodes), &
             numptrcw_amode_arr(nmodes), &
             sigmag_amode_arr(nmodes), &
             specmw_amode_arr(nspec_max_val, nmodes), &
             spechygro_arr(nspec_max_val, nmodes), &
             mode_type_amode_arr(nmodes), &
             spec_type_amode_arr(nspec_max_val, nmodes), &
             spec_name_amode_arr(nspec_max_val, nmodes), &
             spec_name_cw_amode_arr(nspec_max_val, nmodes), &
             stat=errflg, errmsg=errmsg)
    if (errflg /= 0) return

    specdens_amode_arr(:,:) = 0.0_kind_phys
    lmassptr_amode_arr(:,:) = -1
    lmassptrcw_amode_arr(:,:) = -1
    mprognum_amode_arr(:) = 1
    sigmag_amode_arr(:)   = 0.0_kind_phys
    specmw_amode_arr(:,:) = 0.0_kind_phys
    spechygro_arr(:,:)    = 0.0_kind_phys
    mode_type_amode_arr(:)    = ''
    spec_type_amode_arr(:,:)  = ''
    spec_name_amode_arr(:,:)  = ''
    spec_name_cw_amode_arr(:,:) = ''

    ! Populate mode metadata
    do m = 1, nmodes
      call rad_aer_get_info_by_mode(0, m, mode_type=mode_type, nspec=nspec, &
                                    num_name=num_name, num_name_cw=num_name_cw)
      nspec_amode_arr(m) = nspec
      mode_type_amode_arr(m) = mode_type

      ! Mode type pointers
      select case (trim(mode_type))
      case ('accum')
        modeptr_accum_val   = m
      case ('aitken')
        modeptr_aitken_val  = m
      case ('coarse')
        modeptr_coarse_val  = m
      case ('primary_carbon')
        modeptr_pcarbon_val = m
      case ('coarse_strat')
        modeptr_stracoar_val = m
      end select

      ! Mode geometry from physprop
      call rad_aer_get_mode_props(0, m, sigmag=sigmag, dgnum=dgnum, &
                                  dgnumlo=dgnumlo, dgnumhi=dgnumhi)
      dgnum_amode_arr(m) = dgnum
      dgnumlo_amode_arr(m) = dgnumlo
      dgnumhi_amode_arr(m) = dgnumhi
      alnsg_amode_arr(m) = log(sigmag)
      sigmag_amode_arr(m) = sigmag

      ! Derived volume-to-number factors.
      !REMOVECAM:
      ! REAL exponents (**3._kind_phys) are required for b4b with CAM,
      ! which uses **3._r8 / **2._r8 here; integer exponents round differently
      ! and will cause answer differences.
      ! Integer exponents should replace these once CAM is retired, as
      ! **3._kind_phys may invoke a transcendental pow() call.
      !REMOVECAM_END
      voltonumb_amode_arr(m) = 1.0_kind_phys / ( (pi/6.0_kind_phys) * &
         (dgnum**3._kind_phys) * exp(4.5_kind_phys * alnsg_amode_arr(m)**2._kind_phys) )
      voltonumblo_amode_arr(m) = 1.0_kind_phys / ( (pi/6.0_kind_phys) * &
         (dgnumlo**3._kind_phys) * exp(4.5_kind_phys * alnsg_amode_arr(m)**2._kind_phys) )
      voltonumbhi_amode_arr(m) = 1.0_kind_phys / ( (pi/6.0_kind_phys) * &
         (dgnumhi**3._kind_phys) * exp(4.5_kind_phys * alnsg_amode_arr(m)**2._kind_phys) )

      ! Resolve number species constituent indices and declare them as
      ! solved members of the chemistry-aerosol VMR workspace.
      call ccpp_constituent_index(trim(num_name), idx, errflg, errmsg)
      if (errflg /= 0) return
      numptr_amode_arr(m) = idx
      call chem_vmr_mark_slot(vmr_slot_kind, idx, CHEM_VMR_SLOT_SOLVED, &
           'mam_mode_metadata_init', errmsg, errflg)
      if (errflg /= 0) return

      call ccpp_constituent_index(trim(num_name_cw), idx, errflg, errmsg)
      if (errflg /= 0) return
      numptrcw_amode_arr(m) = idx
      call chem_vmr_mark_slot(vmr_slot_kind, idx, CHEM_VMR_SLOT_SOLVED, &
           'mam_mode_metadata_init', errmsg, errflg)
      if (errflg /= 0) return

      ! Resolve mass species constituent indices, densities, hygroscopicity,
      ! and per-species molar mass [g mol-1].
      do l = 1, nspec
        call rad_aer_get_info_by_mode_spec(0, m, l, &
             spec_name=spec_name, spec_name_cw=spec_name_cw, spec_type=spec_type)
        spec_type_amode_arr(l, m)    = spec_type
        spec_name_amode_arr(l, m)    = spec_name
        spec_name_cw_amode_arr(l, m) = spec_name_cw

        call rad_aer_get_props(0, m, l, density_aer=density, hygro_aer=hygro)
        specdens_amode_arr(l, m) = density
        spechygro_arr(l, m)      = hygro

        call ccpp_constituent_index(trim(spec_name), idx, errflg, errmsg)
        if (errflg /= 0) return
        lmassptr_amode_arr(l, m) = idx
        call chem_vmr_mark_slot(vmr_slot_kind, idx, CHEM_VMR_SLOT_SOLVED, &
             'mam_mode_metadata_init', errmsg, errflg)
        if (errflg /= 0) return

        ! Read registered constituent molar_mass [kg mol-1] and convert to
        ! specmw [g mol-1]; unset molar_mass returns the framework huge() sentinel.
        call const_props(idx)%molar_mass(molar_mass, errflg, errmsg)
        if (errflg /= 0) return
        if (molar_mass > 1.0e30_kind_phys) then
          errflg = 1
          errmsg = 'mam_mode_metadata_init: aerosol species '//trim(spec_name)// &
               ' was registered without a molar_mass'
          return
        end if
        specmw_amode_arr(l, m) = molar_mass * 1.0e3_kind_phys

        call ccpp_constituent_index(trim(spec_name_cw), idx, errflg, errmsg)
        if (errflg /= 0) return
        lmassptrcw_amode_arr(l, m) = idx
        call chem_vmr_mark_slot(vmr_slot_kind, idx, CHEM_VMR_SLOT_SOLVED, &
             'mam_mode_metadata_init', errmsg, errflg)
        if (errflg /= 0) return
      end do
    end do

    ! Count total MAM constituents (interstitial + cloud-borne, mass + number)
    num_mam_constituents = 0
    do m = 1, nmodes
      num_mam_constituents = num_mam_constituents + 2*(nspec_amode_arr(m) + 1)
    end do

    ! Rename transfer pairs. They are allocated to the maximum pair count
    ! and resolved below in resolve_renamexf_pairs.
    allocate(nspecfrm_renamexf_arr(maxpair_renamexf), &
             modefrm_renamexf_arr(maxpair_renamexf), &
             modetoo_renamexf_arr(maxpair_renamexf), &
             igrow_shrink_renamexf_arr(maxpair_renamexf), &
             ixferable_all_renamexf_arr(maxpair_renamexf), &
             strat_only_renamexf_arr(maxpair_renamexf), &
             lspecfrma_renamexf_arr(nspec_max_val+1, maxpair_renamexf), &
             lspectooa_renamexf_arr(nspec_max_val+1, maxpair_renamexf), &
             lspecfrmc_renamexf_arr(nspec_max_val+1, maxpair_renamexf), &
             lspectooc_renamexf_arr(nspec_max_val+1, maxpair_renamexf), &
             ixferable_a_renamexf_arr(nspec_max_val, maxpair_renamexf), &
             ixferable_c_renamexf_arr(nspec_max_val, maxpair_renamexf), &
             stat=errflg, errmsg=errmsg)
    if (errflg /= 0) return

    nspecfrm_renamexf_arr(:)      = 0
    modefrm_renamexf_arr(:)       = -1
    modetoo_renamexf_arr(:)       = -1
    igrow_shrink_renamexf_arr(:)  = 0
    ixferable_all_renamexf_arr(:) = 0
    strat_only_renamexf_arr(:)    = .false.
    lspecfrma_renamexf_arr(:,:)   = -1
    lspectooa_renamexf_arr(:,:)   = -1
    lspecfrmc_renamexf_arr(:,:)   = -1
    lspectooc_renamexf_arr(:,:)   = -1
    ixferable_a_renamexf_arr(:,:) = 0
    ixferable_c_renamexf_arr(:,:) = 0

    npair_renamexf_val = 0
    if (modeptr_aitken_val > 0 .and. modeptr_accum_val > 0) then
      call resolve_renamexf_pairs(modal_accum_coarse_exch, errmsg, errflg)
      if (errflg /= 0) return
    end if

  end subroutine mam_mode_metadata_init

  ! Resolve the mode-renaming transfer pairs.
  !
  ! When modal_accum_coarse_exch = .true., use accum-coarse exchange path:
  ! Up to 3 pairs are built from ipair_select:
  ! (1 = accum, 2 = aitken, 3 = coarse, 5 = strato)
  !   aitken -> accum  (2001)
  !   accum  -> coarse (1003)
  !   coarse -> accum  (3001)
  !
  ! When modal_accum_coarse_exch = .false., only aitken -> accum is built:
  ! the accum-coarse pairs exist solely to exchange with the coarse mode,
  ! and modal_aero_rename's no_acc_crs path handles that single pair only.
  !
  ! In CAM, the flag resolves the pairs in two separate subroutines instead:
  ! - modal_aero_rename_acc_crs_init
  ! - modal_aero_rename_no_acc_crs_init
  !
  ! Within each pair, entry 1 is the number species and the subsequent entries
  ! are mass species matched by constituent name with the mode index stripped.
  !
  ! A source species without a destination partner is flagged non-transferable
  ! (ixferable_a/c = 0), which also clears ixferable_all for the pair.
  ! the aitken->accum pair requires all species transferable.
  subroutine resolve_renamexf_pairs(modal_accum_coarse_exch, errmsg, errflg)
    logical, intent(in) :: modal_accum_coarse_exch
    character(len=*), intent(out) :: errmsg
    integer, intent(out) :: errflg

    integer :: npair_max
    integer :: ipair_select(maxpair_renamexf), itmpa
    integer :: ipair, mfrm, mtoo, npair, iqfrm, iqtoo, nspec
    integer :: lsfrma, lsfrmc, lstooa, lstooc
    integer :: ixferable_all_needed(maxpair_renamexf)

    errmsg = ''
    errflg = 0

    ! Mode-pair sequence (CAM ipair_select_renamexf).
    ! MAM5: A stratospheric coarse mode ('coarse_strat', MAM5) swaps in accum<->stracoar (1005/5001);
    ! MAM4: otherwise accum<->coarse is used.
    if (modeptr_stracoar_val > 0) then
      ipair_select = [2001, 1005, 5001]
    else
      ipair_select = [2001, 1003, 3001]
    end if

    if (modal_accum_coarse_exch) then
      npair_max = maxpair_renamexf
    else
      ! Only resolve the leading aitken <-> accum pair
      ! Remaining entries of ipair_select are the accum-coarse exchange itself.
      npair_max = 1
    end if

    ixferable_all_needed(:) = 0

    ! Mode indices + growth/strat flags per pair.
    npair = 0
    do ipair = 1, npair_max
      itmpa = ipair_select(ipair)
      select case (itmpa)
      case (2001)   ! aitken -> accum
        mfrm = modeptr_aitken_val
        mtoo = modeptr_accum_val
        igrow_shrink_renamexf_arr(ipair) =  1
        ixferable_all_needed(ipair) = 1
        strat_only_renamexf_arr(ipair)   = .false.
      case (1003)   ! accum -> coarse
        mfrm = modeptr_accum_val
        mtoo = modeptr_coarse_val
        igrow_shrink_renamexf_arr(ipair) =  1
        ixferable_all_needed(ipair) = 0
        strat_only_renamexf_arr(ipair)   = .true.
      case (1005)   ! accum -> stratospheric coarse
        mfrm = modeptr_accum_val
        mtoo = modeptr_stracoar_val
        igrow_shrink_renamexf_arr(ipair) =  1
        ixferable_all_needed(ipair) = 0
        strat_only_renamexf_arr(ipair)   = .true.
      case (3001)   ! coarse -> accum
        mfrm = modeptr_coarse_val
        mtoo = modeptr_accum_val
        igrow_shrink_renamexf_arr(ipair) = -1
        ixferable_all_needed(ipair) = 0
        strat_only_renamexf_arr(ipair)   = .true.
      case (5001)   ! stratospheric coarse -> accum
        mfrm = modeptr_stracoar_val
        mtoo = modeptr_accum_val
        igrow_shrink_renamexf_arr(ipair) = -1
        ixferable_all_needed(ipair) = 0
        strat_only_renamexf_arr(ipair)   = .true.
      case default
        cycle
      end select

      if (mfrm >= 1 .and. mfrm <= ntot_amode_val .and. &
          mtoo >= 1 .and. mtoo <= ntot_amode_val) then
        npair = ipair
        modefrm_renamexf_arr(ipair) = mfrm
        modetoo_renamexf_arr(ipair) = mtoo
      else
        errflg = 1
        write(errmsg, '(a,i0)') 'mam_mode_metadata: renaming pair has an ' // &
             'out-of-range mode, ipair_select = ', itmpa
        return
      end if
    end do
    npair_renamexf_val = npair

    ! Species transferred within each pair (number first, then mass by name).
    do ipair = 1, npair
      mfrm = modefrm_renamexf_arr(ipair)
      mtoo = modetoo_renamexf_arr(ipair)
      ixferable_all_renamexf_arr(ipair) = 1
      nspec = 0
      do iqfrm = -1, nspec_amode_arr(mfrm)
        if (iqfrm == 0) cycle    ! bypass aerosol water
        if (iqfrm == -1) then
          ! number species: partner is directly the destination-mode number
          lsfrma = numptr_amode_arr(mfrm)
          lstooa = numptr_amode_arr(mtoo)
          lsfrmc = numptrcw_amode_arr(mfrm)
          lstooc = numptrcw_amode_arr(mtoo)
        else
          lsfrma = lmassptr_amode_arr(iqfrm, mfrm)
          lsfrmc = lmassptrcw_amode_arr(iqfrm, mfrm)
          lstooa = -1
          lstooc = -1
          ! Match destination species by constituent name with the trailing mode
          ! index stripped, separately for interstitial and cloud-borne names
          ! (spec_type is ambiguous when a mode holds multiple SOA bins).
          iqtoo = mam_find_mode_partner(mfrm, iqfrm, mtoo)
          if (iqtoo > 0) lstooa = lmassptr_amode_arr(iqtoo, mtoo)
          iqtoo = mam_find_mode_partner(mfrm, iqfrm, mtoo, cloud_borne=.true.)
          if (iqtoo > 0) lstooc = lmassptrcw_amode_arr(iqtoo, mtoo)
        end if

        if (lstooa <= 0 .or. lstooc <= 0) then
          ! no transfer partner in the destination mode
          if (ixferable_all_needed(ipair) > 0) then
            errflg = 1
            errmsg = 'mam_mode_metadata: aitken->accum renaming requires all ' // &
                 'species transferable, but a destination partner is missing'
            return
          end if
          ixferable_all_renamexf_arr(ipair) = 0
          if (iqfrm > 0) then
            ixferable_a_renamexf_arr(iqfrm, ipair) = 0
            ixferable_c_renamexf_arr(iqfrm, ipair) = 0
          end if
        else
          nspec = nspec + 1
          lspecfrma_renamexf_arr(nspec, ipair) = lsfrma
          lspectooa_renamexf_arr(nspec, ipair) = lstooa
          lspecfrmc_renamexf_arr(nspec, ipair) = lsfrmc
          lspectooc_renamexf_arr(nspec, ipair) = lstooc
          if (iqfrm > 0) then
            ixferable_a_renamexf_arr(iqfrm, ipair) = 1
            ixferable_c_renamexf_arr(iqfrm, ipair) = 1
          end if
        end if
      end do
      nspecfrm_renamexf_arr(ipair) = nspec
    end do

  end subroutine resolve_renamexf_pairs

  ! Match mass-species slot `iqfrm` of mode `mfrm` to its partner slot in mode
  ! `mtoo` by comparing constituent names with trailing mode-index digits
  ! stripped (CAM's nchfrmskip/nchtooskip matching, shared by rename, pcage,
  ! coagulation, and coagulation diagnostics). Returns 0 when unmatched.
  pure function mam_find_mode_partner(mfrm, iqfrm, mtoo, cloud_borne) result(iqtoo)
    integer,           intent(in) :: mfrm
    integer,           intent(in) :: iqfrm
    integer,           intent(in) :: mtoo
    logical, optional, intent(in) :: cloud_borne
    integer :: iqtoo

    logical :: use_cw
    integer :: l, nchfrm, nchtoo, nchfrmskip, nchtooskip
    character(len=32) :: name_frm, name_too

    iqtoo = 0
    if (mfrm < 1 .or. mfrm > ntot_amode_val .or. &
        mtoo < 1 .or. mtoo > ntot_amode_val) return
    if (iqfrm < 1 .or. iqfrm > nspec_amode_arr(mfrm)) return

    use_cw = .false.
    if (present(cloud_borne)) use_cw = cloud_borne

    if (use_cw) then
      name_frm = spec_name_cw_amode_arr(iqfrm, mfrm)
    else
      name_frm = spec_name_amode_arr(iqfrm, mfrm)
    end if

    nchfrmskip = mode_index_suffix_len(mfrm)
    nchtooskip = mode_index_suffix_len(mtoo)
    nchfrm = len_trim(name_frm) - nchfrmskip
    if (nchfrm < 1) return

    do l = 1, nspec_amode_arr(mtoo)
      if (use_cw) then
        name_too = spec_name_cw_amode_arr(l, mtoo)
      else
        name_too = spec_name_amode_arr(l, mtoo)
      end if
      nchtoo = len_trim(name_too) - nchtooskip
      if (nchtoo < 1) cycle
      if (name_frm(1:nchfrm) == name_too(1:nchtoo)) then
        iqtoo = l
        exit
      end if
    end do

  end function mam_find_mode_partner

  ! Number of trailing characters a mode index contributes to a constituent
  ! name (so4_a1 -> 1, mode 12 -> 2, ...).
  pure function mode_index_suffix_len(m) result(n)
    integer, intent(in) :: m
    integer :: n

    if (m < 10) then
      n = 1
    else if (m < 100) then
      n = 2
    else
      n = 3
    end if

  end function mode_index_suffix_len

  ! Resolve the canonical 1-based SOA volatility-bin slot `jsoa` (1..nsoa) and
  ! gas-phase partner constituent name `gas_name` from an SOA aerosol species
  ! name (independent of species registration or mode-definition order):
  !   1-bin simple SOA:  'soa_a<m>'       -> jsoa = 1,       gas_name = 'SOAG'
  !   VBS SOA:           'soa<i>_a<m>'    -> jsoa = i,       gas_name = 'SOAG<i-1>'
  !   15-bin VBS SOA:    'soaff<i>_a<m>'  -> jsoa = i,       gas_name = 'SOAGff<i-1>'
  !                      'soabb<i>_a<m>'  -> jsoa = 5 + i,   gas_name = 'SOAGbb<i-1>'
  !                      'soabg<i>_a<m>'  -> jsoa = 10 + i,  gas_name = 'SOAGbg<i-1>'
  subroutine soa_bin_info(aer_name, nsoa, jsoa, gas_name, errmsg, errflg)
    character(len=*), intent(in)  :: aer_name
    integer,          intent(in)  :: nsoa
    integer,          intent(out) :: jsoa
    character(len=*), intent(out) :: gas_name
    character(len=*), intent(out) :: errmsg
    integer,          intent(out) :: errflg

    integer :: iund, nroot, ndig, ibin, ios
    character(len=len(aer_name)) :: root

    errmsg   = ''
    errflg   = 0
    jsoa     = 0
    gas_name = ''

    iund = index(aer_name, '_')
    if (iund > 1) then
      root = aer_name(1:iund-1)
    else
      root = aer_name
    end if
    nroot = len_trim(root)

    ndig = nroot
    do while (ndig > 0)
      if (scan(root(ndig:ndig), '0123456789') == 0) exit
      ndig = ndig - 1
    end do

    if (ndig == nroot) then
      if (root(1:nroot) /= 'soa') then
        errmsg = 'soa_bin_info: unrecognized unnumbered SOA species ' // trim(aer_name)
        errflg = 1
        return
      end if
      if (nsoa /= 1) then
        errmsg = 'soa_bin_info: multiple SOA bins, but aerosol species ' // &
                 trim(aer_name) // ' carries no bin number'
        errflg = 1
        return
      end if
      jsoa     = 1
      gas_name = 'SOAG'
      return
    end if

    read(root(ndig+1:nroot), *, iostat=ios, iomsg=errmsg) ibin
    if ((ios /= 0) .or. (ibin < 1)) then
      errmsg = 'soa_bin_info: cannot parse SOA bin number from aerosol species ' // &
               trim(aer_name)
      errflg = 1
      return
    end if

    select case (root(1:ndig))
    case ('soa')
      jsoa = ibin
      write(gas_name, '(a,i0)') 'SOAG', ibin - 1
    case ('soaff')
      if (ibin > 5) then
        errmsg = 'soa_bin_info: fossil-fuel VBS SOA bin exceeds 5 for ' // trim(aer_name)
        errflg = 1
        return
      end if
      jsoa = ibin
      write(gas_name, '(a,i0)') 'SOAGff', ibin - 1
    case ('soabb')
      if (ibin > 5) then
        errmsg = 'soa_bin_info: biomass-burning VBS SOA bin exceeds 5 for ' // trim(aer_name)
        errflg = 1
        return
      end if
      jsoa = 5 + ibin
      write(gas_name, '(a,i0)') 'SOAGbb', ibin - 1
    case ('soabg')
      if (ibin > 5) then
        errmsg = 'soa_bin_info: biogenic VBS SOA bin exceeds 5 for ' // trim(aer_name)
        errflg = 1
        return
      end if
      jsoa = 10 + ibin
      write(gas_name, '(a,i0)') 'SOAGbg', ibin - 1
    case default
      errmsg = 'soa_bin_info: unrecognized SOA species prefix in ' // trim(aer_name)
      errflg = 1
      return
    end select

    if ((jsoa < 1) .or. (jsoa > nsoa)) then
      write(errmsg, '(3a,i0,a,i0)') 'soa_bin_info: aerosol species ', trim(aer_name), &
           ' maps to SOA bin ', jsoa, ' outside 1..', nsoa
      errflg = 1
      return
    end if

  end subroutine soa_bin_info

end module mam_mode_metadata
