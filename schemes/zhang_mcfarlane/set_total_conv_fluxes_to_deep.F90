module set_total_conv_fluxes_to_deep

   use ccpp_kinds, only:  kind_phys

   implicit none

contains

!===============================================================================
!> \section arg_table_set_total_conv_fluxes_to_deep_run Argument Table
!! \htmlinclude set_total_conv_fluxes_to_deep_run.html
!!
!! When deep convection (ZM) is the only convection scheme, as in CAM7 where
!! CLUBB handles shallow convection, the all-convection mass flux and
!! detrainment are the deep-convection values (CAM7 physpkg: cmfmc = CMFMC_DP,
!! dlf = DLFZM before clubb_tend_cam).
!!
   subroutine set_total_conv_fluxes_to_deep_run(ncol, cmfmc_dp, dlf_dp, cmfmc, dlf)

   integer,         intent(in)  :: ncol
   real(kind_phys), intent(in)  :: cmfmc_dp(:,:) ! deep convective mass flux [kg m-2 s-1]
   real(kind_phys), intent(in)  :: dlf_dp(:,:)   ! deep convective detrainment of cloud water [kg kg-1 s-1]
   real(kind_phys), intent(out) :: cmfmc(:,:)    ! total convective mass flux [kg m-2 s-1]
   real(kind_phys), intent(out) :: dlf(:,:)      ! total convective detrainment of cloud water [kg kg-1 s-1]

   cmfmc(:ncol,:) = cmfmc_dp(:ncol,:)
   dlf(:ncol,:)   = dlf_dp(:ncol,:)

   end subroutine set_total_conv_fluxes_to_deep_run

end module set_total_conv_fluxes_to_deep
