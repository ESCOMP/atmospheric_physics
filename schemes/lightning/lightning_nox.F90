! Lightning flash rates and resulting NO production.
!
! Parameterizations:
!   - Flash frequency from convective cloud top height over land and ocean
!     (Price, Penner & Prather 1997)
!   - Cloud-to-ground fraction from discharge-zone depth (Price & Rind 1993)
!   - Vertical NO distribution up to cloud top (Pickering et al. 1998)
!
! Shared science core: CAM wraps lightning_nox_core_init,
! lightning_flash_rates, and lightning_no_vertical_dist per chunk; CCPP hosts
! call lightning_nox_init and lightning_nox_run.
module lightning_nox

   use ccpp_kinds, only: kind_phys

   implicit none
   private

   ! CCPP entry points
   public :: lightning_nox_init
   public :: lightning_nox_run

   ! Shared science core (also called per chunk by CAM)
   public :: lightning_nox_core_init
   public :: lightning_flash_rates
   public :: lightning_no_vertical_dist

   ! Active when lght_no_prd_factor > 0; flash-rate diagnostics run either way.
   logical, public, protected :: calc_nox_prod = .false.

   ! Configuration set by lightning_nox_core_init
   real(kind_phys) :: factor     = 0.1_kind_phys        ! NO production scaling, 0.1 * lght_no_prd_factor [1]
   real(kind_phys) :: geo_factor = -huge(1.0_kind_phys) ! grid cell area factor, ngcols / (4 * pi) [1]
   real(kind_phys) :: rearth     = -huge(1.0_kind_phys) ! radius of earth [m]
   real(kind_phys) :: lat25      = -huge(1.0_kind_phys) ! 25 degrees latitude [rad]
   real(kind_phys) :: vdist(16, 3)                      ! vertical distribution of lightning NO [% per km]

   real(kind_phys), parameter :: secpyr = 365.0_kind_phys * 8.64e4_kind_phys ! seconds per year [s]
   integer,         parameter :: land   = 1
   real(kind_phys), parameter :: t0     = 273.0_kind_phys ! discharge-zone temperature threshold [K]
   real(kind_phys), parameter :: m2km   = 1.0e-3_kind_phys
   real(kind_phys), parameter :: km2cm  = 1.0e5_kind_phys

   ! Cloud-to-ground / intracloud ratio polynomial coefficients (Price & Rind 1993)
   real(kind_phys), parameter :: ca =  0.021_kind_phys
   real(kind_phys), parameter :: cb = -0.648_kind_phys
   real(kind_phys), parameter :: cc =  7.49_kind_phys
   real(kind_phys), parameter :: cd = -36.54_kind_phys
   real(kind_phys), parameter :: ce =  64.09_kind_phys

contains

   subroutine lightning_nox_core_init(amIRoot, iulog, lght_no_prd_factor, &
        num_global_cols, pi, rearth_in, errmsg, errflg)

      logical,          intent(in)  :: amIRoot
      integer,          intent(in)  :: iulog
      real(kind_phys),  intent(in)  :: lght_no_prd_factor ! NO production scaling factor from namelist [1]
      integer,          intent(in)  :: num_global_cols    ! global physics column count [count]
      real(kind_phys),  intent(in)  :: pi                 ! pi constant [1]
      real(kind_phys),  intent(in)  :: rearth_in          ! radius of earth [m]
      character(len=*), intent(out) :: errmsg
      integer,          intent(out) :: errflg

      errmsg = ''
      errflg = 0

      factor = 0.1_kind_phys
      if (lght_no_prd_factor /= 1.0_kind_phys) then
         factor = factor * lght_no_prd_factor
      end if
      calc_nox_prod = lght_no_prd_factor > 0.0_kind_phys

      geo_factor = num_global_cols / (4.0_kind_phys * pi)
      rearth     = rearth_in
      lat25      = 25.0_kind_phys * (pi / 180.0_kind_phys)

      ! vdist(kk, itype) = % of lightning NOx between (kk - 1) and kk km for profile itype
      vdist(:, 1) = [  3.0_kind_phys,  3.0_kind_phys,  3.0_kind_phys,  3.0_kind_phys, & ! midlat cont
                       3.4_kind_phys,  3.5_kind_phys,  3.6_kind_phys,  4.0_kind_phys, &
                       5.0_kind_phys,  7.0_kind_phys,  9.0_kind_phys, 14.0_kind_phys, &
                      16.0_kind_phys, 14.0_kind_phys,  8.0_kind_phys,  0.5_kind_phys ]
      vdist(:, 2) = [  2.5_kind_phys,  2.5_kind_phys,  2.5_kind_phys,  2.5_kind_phys, & ! trop marine
                       2.5_kind_phys,  2.5_kind_phys,  2.5_kind_phys,  6.1_kind_phys, &
                      17.0_kind_phys, 15.4_kind_phys, 14.5_kind_phys, 13.0_kind_phys, &
                      12.5_kind_phys,  2.8_kind_phys,  0.9_kind_phys,  0.3_kind_phys ]
      vdist(:, 3) = [  2.0_kind_phys,  2.0_kind_phys,  2.0_kind_phys,  1.5_kind_phys, & ! trop cont
                       1.5_kind_phys,  1.5_kind_phys,  3.0_kind_phys,  5.8_kind_phys, &
                       7.6_kind_phys,  9.6_kind_phys, 11.0_kind_phys, 14.0_kind_phys, &
                      14.0_kind_phys, 14.0_kind_phys,  8.2_kind_phys,  2.3_kind_phys ]

      if (amIRoot .and. calc_nox_prod) then
         write(iulog, *) 'lightning_nox_core_init: lightning no production scaling factor = ', factor
      end if

   end subroutine lightning_nox_core_init

   ! Per-column flash frequencies, discharge diagnostics, and column NO production.
   ! NO production outputs stay zero unless calc_nox_prod is true.
   pure subroutine lightning_flash_rates(ncol, pver, tfld, zmid_abs, zint_abs, &
        cldtop, cldbot, landfrac, ocnfrac, wght, &
        flash_freq, cld2grnd_flash_freq, cldhgt, dchgzone, cgic, &
        flash_energy, prod_no_col, glob_prod_no_col)

      integer,         intent(in)  :: ncol
      integer,         intent(in)  :: pver
      real(kind_phys), intent(in)  :: tfld(:, :)              ! air temperature [K]
      real(kind_phys), intent(in)  :: zmid_abs(:, :)          ! geopotential height above sea level [m] (layer centers)
      real(kind_phys), intent(in)  :: zint_abs(:, :)          ! geopotential height above sea level [m] (interfaces)
      real(kind_phys), intent(in)  :: cldtop(:)               ! vertical index of cloud top [index]
      real(kind_phys), intent(in)  :: cldbot(:)               ! vertical index of cloud base [index]
      real(kind_phys), intent(in)  :: landfrac(:)             ! land area fraction [fraction]
      real(kind_phys), intent(in)  :: ocnfrac(:)              ! ocean area fraction [fraction]
      real(kind_phys), intent(in)  :: wght(:)                 ! column integration weight [1]
      real(kind_phys), intent(out) :: flash_freq(:)           ! lightning flash frequency [min-1]
      real(kind_phys), intent(out) :: cld2grnd_flash_freq(:)  ! cloud-to-ground flash frequency [min-1]
      real(kind_phys), intent(out) :: cldhgt(:)               ! convective cloud top height [km]
      real(kind_phys), intent(out) :: dchgzone(:)             ! depth of discharge zone [km]
      real(kind_phys), intent(out) :: cgic(:)                 ! cloud-to-ground / intracloud discharge ratio [1]
      real(kind_phys), intent(out) :: flash_energy(:)         ! energy of flashes per second [J s-1]
      real(kind_phys), intent(out) :: prod_no_col(:)          ! column NO production [N atoms cm-2 s-1]
      real(kind_phys), intent(out) :: glob_prod_no_col(:)     ! column contribution to global NO production [Tg N yr-1]

      integer         :: icol
      integer         :: cldtind    ! level index for cloud top
      integer         :: cldbind    ! level index for cloud base > 273 K
      real(kind_phys) :: dchgz
      real(kind_phys) :: flash_freq_land
      real(kind_phys) :: flash_freq_ocn

      flash_freq(:)          = 0.0_kind_phys
      cld2grnd_flash_freq(:) = 0.0_kind_phys
      cldhgt(:)              = 0.0_kind_phys
      dchgzone(:)            = 0.0_kind_phys
      cgic(:)                = 0.0_kind_phys
      flash_energy(:)        = 0.0_kind_phys
      prod_no_col(:)         = 0.0_kind_phys
      glob_prod_no_col(:)    = 0.0_kind_phys

      ! Estimate flash frequency and NO emissions (Price, Penner & Prather 1997).
      ! Lightning occurs in convective clouds with a charging zone where liquid
      ! water, ice, and graupel coexist (cloud base searched upward to T < 273 K).
      ! Average CG flash energy is 6.7e9 J (1e17 N atoms per J).
      col_loop: do icol = 1, ncol
         cldtind = nint(cldtop(icol))
         cldbind = nint(cldbot(icol))
         do
            if (cldbind <= cldtind .or. tfld(icol, cldbind) < t0) then
               exit
            end if
            cldbind = cldbind - 1
         end do

         cloud_layer: if (cldtind < pver .and. cldtind > 0 .and. cldtind < cldbind) then
            ! Cloud top height and depth of charging zone [km]
            cldhgt(icol)   = m2km * max(0.0_kind_phys, zint_abs(icol, cldtind))
            dchgz          = cldhgt(icol) - m2km * zmid_abs(icol, cldbind)
            dchgzone(icol) = dchgz

            ! Flash frequency for given cloud top height [flashes storm-1 min-1]
            flash_freq_land  = 3.44e-5_kind_phys * cldhgt(icol)**4.9_kind_phys
            flash_freq_ocn   = 6.40e-4_kind_phys * cldhgt(icol)**1.7_kind_phys
            flash_freq(icol) = landfrac(icol) * flash_freq_land + &
                               ocnfrac(icol)  * flash_freq_ocn

            ! Proportion of cloud-to-ground flashes (Price et al. 1997, eq. 14)
            cgic(icol) = 1.0_kind_phys / ((((ca * dchgz + cb) * dchgz + cc) * dchgz + cd) * dchgz + ce)
            if (dchgz < 5.5_kind_phys) then
               cgic(icol) = 0.0_kind_phys
            else if (dchgz > 14.0_kind_phys) then
               cgic(icol) = 0.02_kind_phys
            end if

            cld2grnd_flash_freq(icol) = landfrac(icol) * flash_freq_land * cgic(icol)

            if (calc_nox_prod) then
               ! Flash energy [J s-1], scaled by grid box area (wght * geo_factor)
               flash_energy(icol) = 6.7e9_kind_phys * flash_freq(icol) / 60.0_kind_phys
               flash_energy(icol) = flash_energy(icol) * wght(icol) * geo_factor

               ! Column NO production [N atoms cm-2 s-1]
               prod_no_col(icol) = 1.0e17_kind_phys * flash_energy(icol) / &
                                   (1.0e4_kind_phys * rearth * rearth * wght(icol)) * factor

               ! Global NO production contribution [Tg N yr-1]; 1.65979e-24 = 1 / Avogadro
               glob_prod_no_col(icol) = 1.0e17_kind_phys * flash_energy(icol) &
                    * 14.00674_kind_phys * 1.65979e-24_kind_phys * 1.0e-12_kind_phys * secpyr * factor
            end if
         end if cloud_layer
      end do col_loop

   end subroutine lightning_flash_rates

   ! Distribute column NO production vertically up to cloud top (Pickering et al. 1998).
   pure subroutine lightning_no_vertical_dist(ncol, pver, cldtop, &
        cldhgt, rlats, landfrac, prod_no_col, zint_abs, prod_no)

      integer,         intent(in)  :: ncol
      integer,         intent(in)  :: pver
      real(kind_phys), intent(in)  :: cldtop(:)         ! vertical index of cloud top [index]
      real(kind_phys), intent(in)  :: cldhgt(:)         ! convective cloud top height [km]
      real(kind_phys), intent(in)  :: rlats(:)          ! column latitudes [rad]
      real(kind_phys), intent(in)  :: landfrac(:)       ! land area fraction [fraction]
      real(kind_phys), intent(in)  :: prod_no_col(:)    ! column NO production [N atoms cm-2 s-1]
      real(kind_phys), intent(in)  :: zint_abs(:, :)    ! geopotential height above sea level [m] (interfaces)
      real(kind_phys), intent(out) :: prod_no(:, :)     ! NO production rate [molecules cm-3 s-1]

      integer         :: icol
      integer         :: cldtind
      integer         :: itype
      integer         :: k
      integer         :: kk
      integer         :: zlow_ind
      integer         :: zhigh_ind
      real(kind_phys) :: zlow
      real(kind_phys) :: zhigh
      real(kind_phys) :: zlow_scal
      real(kind_phys) :: zhigh_scal
      real(kind_phys) :: fraction
      real(kind_phys) :: wrk
      real(kind_phys) :: wrk1

      prod_no(:, :) = 0.0_kind_phys

      if (.not. calc_nox_prod) then
         return
      end if

      do icol = 1, ncol
         cldtind = nint(cldtop(icol))
         if (prod_no_col(icol) > 0.0_kind_phys) then
            if (cldhgt(icol) > 0.0_kind_phys) then
               if (abs(rlats(icol)) > lat25) then
                  itype = 1 ! midlatitude continental
               else if (nint(landfrac(icol)) == land) then
                  itype = 3 ! tropical continental
               else
                  itype = 2 ! tropical marine
               end if
               do k = cldtind, pver
                  zlow       = zint_abs(icol, k + 1) * m2km                   ! lower interface height [km]
                  zlow_scal  = zlow * 16.0_kind_phys / cldhgt(icol)           ! scale to 16 km convection height
                  zlow_ind   = max(1, int(zlow_scal) + 1)                     ! lowest vdist index in layer
                  zhigh      = zint_abs(icol, k) * m2km                       ! upper interface height [km]
                  zhigh_scal = zhigh * 16.0_kind_phys / cldhgt(icol)          ! scale to 16 km convection height
                  zhigh_ind  = max(1, min(16, int(zhigh_scal) + 1))           ! highest vdist index in layer
                  do kk = zlow_ind, zhigh_ind
                     wrk      = kk
                     wrk1     = kk - 1
                     fraction = min(zhigh_scal, wrk) - max(zlow_scal, wrk1)
                     fraction = max(0.0_kind_phys, min(1.0_kind_phys, fraction))
                     prod_no(icol, k) = prod_no(icol, k) &
                          + fraction * vdist(kk, itype) * 0.01_kind_phys
                  end do
                  prod_no(icol, k) = prod_no_col(icol) * prod_no(icol, k) &
                                     / (km2cm * (zhigh - zlow))
               end do
            end if
         end if
      end do

   end subroutine lightning_no_vertical_dist

!> \section arg_table_lightning_nox_init Argument Table
!! \htmlinclude arg_table_lightning_nox_init.html
   subroutine lightning_nox_init(amIRoot, iulog, lght_no_prd_factor, &
        num_global_cols, pi, rearth_in, errmsg, errflg)

      logical,          intent(in)  :: amIRoot
      integer,          intent(in)  :: iulog
      real(kind_phys),  intent(in)  :: lght_no_prd_factor ! NO production scaling factor from namelist [1]
      integer,          intent(in)  :: num_global_cols    ! global physics column count [count]
      real(kind_phys),  intent(in)  :: pi                 ! pi constant [1]
      real(kind_phys),  intent(in)  :: rearth_in          ! radius of earth [m]
      character(len=*), intent(out) :: errmsg
      integer,          intent(out) :: errflg

      call lightning_nox_core_init(amIRoot, iulog, lght_no_prd_factor, &
           num_global_cols, pi, rearth_in, errmsg, errflg)

   end subroutine lightning_nox_init

!> \section arg_table_lightning_nox_run Argument Table
!! \htmlinclude arg_table_lightning_nox_run.html
   pure subroutine lightning_nox_run(ncol, pver, rga, &
        phis, zm, zi, t, cldtop, cldbot, landfrac, ocnfrac, lat, wght, &
        prod_no, flash_freq, cld2grnd_flash_freq, cldhgt, dchgzone, cgic, &
        flash_energy, glob_prod_no_col, errmsg, errflg)

      integer,          intent(in)  :: ncol
      integer,          intent(in)  :: pver
      real(kind_phys),  intent(in)  :: rga                     ! reciprocal of gravitational acceleration [s2 m-1]
      real(kind_phys),  intent(in)  :: phis(:)                 ! surface geopotential [m2 s-2]
      real(kind_phys),  intent(in)  :: zm(:, :)                ! geopotential height wrt surface [m] (layer centers)
      real(kind_phys),  intent(in)  :: zi(:, :)                ! geopotential height wrt surface [m] (interfaces)
      real(kind_phys),  intent(in)  :: t(:, :)                 ! air temperature [K]
      integer,          intent(in)  :: cldtop(:)               ! vertical index of cloud top [index]
      integer,          intent(in)  :: cldbot(:)               ! vertical index of cloud base [index]
      real(kind_phys),  intent(in)  :: landfrac(:)             ! land area fraction [fraction]
      real(kind_phys),  intent(in)  :: ocnfrac(:)              ! ocean area fraction [fraction]
      real(kind_phys),  intent(in)  :: lat(:)                  ! column latitudes [rad]
      real(kind_phys),  intent(in)  :: wght(:)                 ! column integration weight [1]
      real(kind_phys),  intent(out) :: prod_no(:, :)           ! NO production rate [molecules cm-3 s-1]
      real(kind_phys),  intent(out) :: flash_freq(:)           ! lightning flash frequency [min-1]
      real(kind_phys),  intent(out) :: cld2grnd_flash_freq(:)  ! cloud-to-ground flash frequency [min-1]
      real(kind_phys),  intent(out) :: cldhgt(:)               ! convective cloud top height [km]
      real(kind_phys),  intent(out) :: dchgzone(:)             ! depth of discharge zone [km]
      real(kind_phys),  intent(out) :: cgic(:)                 ! cloud-to-ground / intracloud discharge ratio [1]
      real(kind_phys),  intent(out) :: flash_energy(:)         ! energy of flashes per second [J s-1]
      real(kind_phys),  intent(out) :: glob_prod_no_col(:)     ! column contribution to global NO production [Tg N yr-1]
      character(len=*), intent(out) :: errmsg
      integer,          intent(out) :: errflg

      real(kind_phys) :: zsurf(ncol)             ! surface geopotential height [m]
      real(kind_phys) :: zmid_abs(ncol, pver)    ! geopotential height above sea level [m] (layer centers)
      real(kind_phys) :: zint_abs(ncol, pver+1)  ! geopotential height above sea level [m] (interfaces)
      real(kind_phys) :: cldtop_r(ncol)          ! vertical index of cloud top [index]
      real(kind_phys) :: cldbot_r(ncol)          ! vertical index of cloud base [index]
      real(kind_phys) :: prod_no_col(ncol)       ! column NO production [N atoms cm-2 s-1]
      integer         :: k

      errmsg = ''
      errflg = 0

      ! Core accepts real-valued cloud indices for compatibility with CAM pbuf.
      cldtop_r(:ncol) = real(cldtop(:ncol), kind_phys)
      cldbot_r(:ncol) = real(cldbot(:ncol), kind_phys)

      ! Geopotential heights above sea level [m]
      zsurf(:ncol) = phis(:ncol) * rga
      do k = 1, pver
         zmid_abs(:ncol, k) = zm(:ncol, k) + zsurf(:ncol)
         zint_abs(:ncol, k) = zi(:ncol, k) + zsurf(:ncol)
      end do
      zint_abs(:ncol, pver + 1) = zi(:ncol, pver + 1) + zsurf(:ncol)

      call lightning_flash_rates(ncol, pver, t, zmid_abs, zint_abs, &
           cldtop_r, cldbot_r, landfrac, ocnfrac, wght, &
           flash_freq, cld2grnd_flash_freq, cldhgt, dchgzone, cgic, &
           flash_energy, prod_no_col, glob_prod_no_col)

      call lightning_no_vertical_dist(ncol, pver, cldtop_r, &
           cldhgt, lat, landfrac, prod_no_col, zint_abs, prod_no)

   end subroutine lightning_nox_run

end module lightning_nox
