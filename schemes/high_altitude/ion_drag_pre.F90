module ion_drag_pre
   implicit none
   private

   public :: ion_drag_pre_init
   public :: ion_drag_pre_run

   contains

      !> \section arg_table_ion_drag_pre_init Argument Table
      !! \htmlinclude arg_table_ion_drag_pre_init.html
      subroutine ion_drag_pre_init(pver, pref_mid, masterproc, iulog, nbot_lev, do_ion_drag, do_waccm_ions, errmsg, errflg)
         use ccpp_scheme_utils, only: ccpp_constituent_index
         use ccpp_kinds,        only: kind_phys
         integer,             intent(in) :: pver
         real(kind_phys),     intent(in) :: pref_mid(:)
         logical,             intent(in) :: masterproc
         integer,             intent(in) :: iulog
         integer,            intent(out) :: nbot_lev
         logical,            intent(out) :: do_ion_drag
         logical,            intent(out) :: do_waccm_ions
         character(len=*),   intent(out) :: errmsg
         integer,            intent(out) :: errflg

         ! Local variables
         integer :: n_ions_found, mdx, kdx, const_idx, ierr
         ! Ion species whose joint presence selects the ions path of CAM's iondrag module
         integer,          parameter :: num_ion_species = 7
         character(len=*), parameter :: ion_species(num_ion_species) = ['e  ', 'Op ', 'O2p', 'NOp', 'O  ', 'O2 ', 'N  ']

         errflg = 0
         errmsg = ''

         do_waccm_ions = .false.
         do_ion_drag = .false.
         nbot_lev = 0

         !-------------------------------------------------------------------------------
         ! find lower bnd for iondrag
         !-------------------------------------------------------------------------------
         if (pref_mid(1) < 0.1_kind_phys) then
            do kdx = 1, pver
               if (pref_mid(kdx) < 50._kind_phys) then
                  nbot_lev = kdx
               end if
            end do
         end if

         if (nbot_lev > 0) then
            do_ion_drag = .true.
         end if

         if (.not. do_ion_drag) then
            if (masterproc) then
               write(iulog,*) ' '
               write(iulog,*) 'iondrag_init: Does not have waccm level. Ion drag does not apply. '
               write(iulog,*) ' '
            end if
            return
         end if

         if (masterproc) then
            write(iulog,*) ' '
            write(iulog,*) 'iondrag_init: nbot_lev,press = ', nbot_lev, pref_mid(nbot_lev)
            write(iulog,*) ' '
         end if

         ! CAM uses the ions path, not this tensor, when all seven ion species are
         ! present. Short-lived species are not constituents and are not seen here.
         ! CAM reports a missing constituent as an error code (its unassigned index
         ! is positive), CAM-SIMA as a negative index with no error; both tests are
         ! needed.
         n_ions_found = 0
         do mdx = 1, size(ion_species)
            call ccpp_constituent_index(trim(ion_species(mdx)), const_idx, errcode=ierr)
            if (ierr == 0 .and. const_idx > 0) n_ions_found = n_ions_found + 1
         end do

         if (n_ions_found == size(ion_species)) then
            ! Set do_waccm_ions to true - we will not be using the GHG path
            do_waccm_ions = .true.
         end if

      end subroutine ion_drag_pre_init

      !> \section arg_table_ion_drag_pre_run Argument Table
      !! \htmlinclude arg_table_ion_drag_pre_run.html
      subroutine ion_drag_pre_run(ncol, dudt, dvdt, errmsg, errflg)
         use ccpp_kinds, only: kind_phys
         integer,             intent(in) :: ncol
         real(kind_phys),    intent(out) :: dudt(:,:)
         real(kind_phys),    intent(out) :: dvdt(:,:)
         character(len=*),   intent(out) :: errmsg
         integer,            intent(out) :: errflg

         errmsg = ''
         errflg = 0

         ! Reset tendencies
         dudt = 0._kind_phys
         dvdt = 0._kind_phys

      end subroutine ion_drag_pre_run

end module ion_drag_pre
