! Locate the active aerosol model's properties and state objects from the
! host's aerosol instances, for CCPP schemes that consume aerosols through
! the abstract aerosol_properties / aerosol_state interface instead of
! model-specific metadata modules.
!
! One lookup for every consumer (the surface-area, wetdep, convproc and
! coupler-deposition schemes). MAM is the only aerosol model CAM-SIMA
! instantiates today; when a second model (CARMA) arrives, the selection
! becomes a scheme choice and this helper grows an argument for it.
module aerosol_model_instance
  use aerosol_properties_mod, only: aerosol_properties
  use aerosol_state_mod,      only: aerosol_state

  implicit none
  private

  public :: get_aerosol_model_instance
  public :: get_aerosol_model_props

contains

  ! Return the MAM instance's properties alone (the climate list), for
  ! consumers that do not touch the state.
  subroutine get_aerosol_model_props( caller, props, errmsg, errflg )
    use aerosol_instances_mod, only: aerosol_instances_get_num_models, &
                                     aerosol_instances_get_props

    character(len=*),                   intent(in)  :: caller  ! scheme name for error messages
    class(aerosol_properties), pointer, intent(out) :: props
    character(len=*),                   intent(out) :: errmsg
    integer,                            intent(out) :: errflg

    integer :: iaermod

    errmsg = ''
    errflg = 0

    props => null()
    do iaermod = 1, aerosol_instances_get_num_models()
       props => aerosol_instances_get_props(iaermod, 0)
       if( associated(props) ) then
          if( props%model_is('MAM') ) return
       end if
       props => null()
    end do

    errflg = 1
    errmsg = trim(caller)//': no MAM aerosol instance found'

  end subroutine get_aerosol_model_props

  ! Return the MAM instance's properties and state (the climate list).
  subroutine get_aerosol_model_instance( caller, props, state, errmsg, errflg )
    use aerosol_instances_mod, only: aerosol_instances_get_num_models, &
                                     aerosol_instances_get_props, &
                                     aerosol_instances_get_state

    character(len=*),                   intent(in)  :: caller  ! scheme name for error messages
    class(aerosol_properties), pointer, intent(out) :: props
    class(aerosol_state),      pointer, intent(out) :: state
    character(len=*),                   intent(out) :: errmsg
    integer,                            intent(out) :: errflg

    integer :: iaermod

    errmsg = ''
    errflg = 0

    props => null()
    state => null()
    do iaermod = 1, aerosol_instances_get_num_models()
       props => aerosol_instances_get_props(iaermod, 0)
       if( associated(props) ) then
          if( props%model_is('MAM') ) then
             state => aerosol_instances_get_state(iaermod, list_idx=0)
             exit
          end if
       end if
       props => null()
    end do

    if( .not. associated(props) .or. .not. associated(state) ) then
       errflg = 1
       errmsg = trim(caller)//': no MAM aerosol instance found'
    end if

  end subroutine get_aerosol_model_instance

end module aerosol_model_instance
