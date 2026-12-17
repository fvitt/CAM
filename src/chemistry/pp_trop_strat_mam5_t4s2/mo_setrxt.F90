
      module mo_setrxt

      use shr_kind_mod, only : r8 => shr_kind_r8

      private
      public :: setrxt
      public :: setrxt_hrates

      contains

      subroutine setrxt( rate, temp, m, ncol )
 
      use ppgrid, only : pcols, pver


      use chem_mods, only : rxntot
      use mo_jpl,    only : jpl

      implicit none

!-------------------------------------------------------
!       ... dummy arguments
!-------------------------------------------------------
      integer, intent(in) :: ncol
      real(r8), intent(in)    :: temp(pcols,pver)
      real(r8), intent(in)    :: m(ncol*pver)
      real(r8), intent(inout) :: rate(ncol*pver,max(1,rxntot))

!-------------------------------------------------------
!       ... local variables
!-------------------------------------------------------
      integer   ::  n
      integer   ::  offset
      real(r8)  :: itemp(ncol*pver)
      real(r8)  :: exp_fac(ncol*pver)
      real(r8)  :: ko(ncol*pver)
      real(r8)  :: kinf(ncol*pver)

      rate(:,85) = 1.29e-07_r8
      rate(:,86) = 0.000258_r8
      rate(:,87) = 0.085_r8
      rate(:,88) = 1.2e-10_r8
      rate(:,93) = 1.2e-10_r8
      rate(:,94) = 1.2e-10_r8
      rate(:,95) = 1e-20_r8
      rate(:,96) = 1.3e-16_r8
      rate(:,98) = 4.2e-13_r8
      rate(:,100) = 8e-14_r8
      rate(:,101) = 3.9e-17_r8
      rate(:,108) = 6.9e-12_r8
      rate(:,109) = 7.2e-11_r8
      rate(:,110) = 1.6e-12_r8
      rate(:,116) = 1.8e-12_r8
      rate(:,120) = 1.8e-12_r8
      rate(:,132) = 3.5e-12_r8
      rate(:,134) = 1.3e-11_r8
      rate(:,135) = 2e-11_r8
      rate(:,136) = 5e-11_r8
      rate(:,171) = 1.7e-13_r8
      rate(:,173) = 2.607e-10_r8
      rate(:,174) = 9.75e-11_r8
      rate(:,175) = 2.07e-10_r8
      rate(:,176) = 2.088e-10_r8
      rate(:,180) = 1.02e-10_r8
      rate(:,181) = 3e-11_r8
      rate(:,200) = 4.5e-11_r8
      rate(:,201) = 4.62e-10_r8
      rate(:,202) = 1.2e-10_r8
      rate(:,203) = 9e-11_r8
      rate(:,204) = 3e-11_r8
      rate(:,217) = 2.57e-10_r8
      rate(:,218) = 1.8e-10_r8
      rate(:,219) = 1.794e-10_r8
      rate(:,220) = 1.3e-10_r8
      rate(:,221) = 7.65e-11_r8
      rate(:,230) = 1.2e-10_r8
      rate(:,234) = 1.31e-10_r8
      rate(:,235) = 3.5e-11_r8
      rate(:,236) = 9e-12_r8
      rate(:,240) = 6.8e-14_r8
      rate(:,241) = 2e-13_r8
      rate(:,245) = 3.35e-12_r8
      rate(:,257) = 1e-12_r8
      rate(:,261) = 1e-14_r8
      rate(:,262) = 9.9e-12_r8
      rate(:,263) = 1.15e-11_r8
      rate(:,264) = 4e-14_r8
      rate(:,277) = 3e-12_r8
      rate(:,278) = 6.7e-13_r8
      rate(:,288) = 1.4e-11_r8
      rate(:,291) = 2.4e-12_r8
      rate(:,302) = 5e-12_r8
      rate(:,308) = 3.5e-12_r8
      rate(:,313) = 2.4e-12_r8
      rate(:,314) = 1.4e-11_r8
      rate(:,318) = 2.4e-12_r8
      rate(:,323) = 4.5e-11_r8
      rate(:,328) = 2.4e-12_r8
      rate(:,339) = 1.2e-11_r8
      rate(:,340) = 5.7e-11_r8
      rate(:,341) = 2.8e-11_r8
      rate(:,342) = 6.6e-11_r8
      rate(:,343) = 1.4e-11_r8
      rate(:,346) = 1.9e-12_r8
      rate(:,353) = 6.34e-08_r8
      rate(:,357) = 1.157e-05_r8
      rate(:,375) = 2.31e-07_r8
      rate(:,376) = 2.31e-06_r8
      rate(:,377) = 4.63e-07_r8
 
      do n = 1,pver
        offset = (n-1)*ncol
        itemp(offset+1:offset+ncol) = 1._r8 / temp(:ncol,n)
      end do

      exp_fac(:) = exp( 45._r8 * itemp(:) )
      rate(:,89) = 1.74e-10_r8 * exp_fac(:)
      rate(:,99) = 1.8e-15_r8 * exp_fac(:)
      rate(:,90) = 2.15e-11_r8 * exp( 110._r8 * itemp(:) )
      exp_fac(:) = exp( 55._r8 * itemp(:) )
      rate(:,91) = 2.64e-11_r8 * exp_fac(:)
      rate(:,92) = 6.6e-12_r8 * exp_fac(:)
      rate(:,97) = 3.6e-18_r8 * exp( -220._r8 * itemp(:) )
      rate(:,102) = 3.5e-11_r8 * exp( -135._r8 * itemp(:) )
      rate(:,103) = 8e-12_r8 * exp( -2060._r8 * itemp(:) )
      rate(:,106) = 1.6e-11_r8 * exp( -4570._r8 * itemp(:) )
      exp_fac(:) = exp( -2000._r8 * itemp(:) )
      rate(:,107) = 1.4e-12_r8 * exp_fac(:)
      rate(:,319) = 1.1e-14_r8 * exp_fac(:)
      exp_fac(:) = exp( 200._r8 * itemp(:) )
      rate(:,112) = 3e-11_r8 * exp_fac(:)
      rate(:,129) = 5.3e-12_r8 * exp_fac(:)
      rate(:,232) = 3.8e-12_r8 * exp_fac(:)
      rate(:,246) = 3.8e-12_r8 * exp_fac(:)
      rate(:,273) = 3.8e-12_r8 * exp_fac(:)
      rate(:,281) = 3.8e-12_r8 * exp_fac(:)
      rate(:,285) = 3.8e-12_r8 * exp_fac(:)
      rate(:,296) = 2.3e-11_r8 * exp_fac(:)
      rate(:,321) = 1.52e-11_r8 * exp_fac(:)
      rate(:,329) = 1.52e-12_r8 * exp_fac(:)
      rate(:,113) = 1e-14_r8 * exp( -490._r8 * itemp(:) )
      rate(:,114) = 1.4e-10_r8 * exp( -470._r8 * itemp(:) )
      rate(:,115) = 2.8e-12_r8 * exp( -1800._r8 * itemp(:) )
      exp_fac(:) = exp( 250._r8 * itemp(:) )
      rate(:,117) = 4.8e-11_r8 * exp_fac(:)
      rate(:,196) = 1.7e-11_r8 * exp_fac(:)
      exp_fac(:) = exp( 180._r8 * itemp(:) )
      rate(:,118) = 1.8e-11_r8 * exp_fac(:)
      rate(:,259) = 4.2e-12_r8 * exp_fac(:)
      rate(:,280) = 4.2e-12_r8 * exp_fac(:)
      rate(:,317) = 4.4e-12_r8 * exp_fac(:)
      rate(:,119) = 1.7e-12_r8 * exp( -940._r8 * itemp(:) )
      rate(:,123) = 4.5e-13_r8 * exp( 610._r8 * itemp(:) )
      rate(:,124) = 2e-11_r8 * exp( 165._r8 * itemp(:) )
      exp_fac(:) = exp( 220._r8 * itemp(:) )
      rate(:,125) = 2.9e-12_r8 * exp_fac(:)
      rate(:,126) = 1.45e-12_r8 * exp_fac(:)
      rate(:,127) = 1.45e-12_r8 * exp_fac(:)
      rate(:,128) = 3.3e-12_r8 * exp( -3150._r8 * itemp(:) )
      exp_fac(:) = exp( -2450._r8 * itemp(:) )
      rate(:,130) = 1.2e-13_r8 * exp_fac(:)
      rate(:,156) = 3e-11_r8 * exp_fac(:)
      exp_fac(:) = exp( 125._r8 * itemp(:) )
      rate(:,133) = 1.7e-11_r8 * exp_fac(:)
      rate(:,224) = 5.5e-12_r8 * exp_fac(:)
      exp_fac(:) = exp( 260._r8 * itemp(:) )
      rate(:,137) = 3.44e-12_r8 * exp_fac(:)
      rate(:,189) = 2.3e-12_r8 * exp_fac(:)
      rate(:,192) = 8.8e-12_r8 * exp_fac(:)
      exp_fac(:) = exp( -1500._r8 * itemp(:) )
      rate(:,138) = 3e-12_r8 * exp_fac(:)
      rate(:,197) = 5.8e-12_r8 * exp_fac(:)
      exp_fac(:) = exp( 20._r8 * itemp(:) )
      rate(:,140) = 7.26e-11_r8 * exp_fac(:)
      rate(:,141) = 4.64e-11_r8 * exp_fac(:)
      rate(:,148) = 8.1e-11_r8 * exp( -30._r8 * itemp(:) )
      rate(:,149) = 7.1e-12_r8 * exp( -1270._r8 * itemp(:) )
      rate(:,150) = 3.05e-11_r8 * exp( -2270._r8 * itemp(:) )
      rate(:,151) = 1.1e-11_r8 * exp( -980._r8 * itemp(:) )
      exp_fac(:) = exp( 270._r8 * itemp(:) )
      rate(:,152) = 1.4e-11_r8 * exp_fac(:)
      rate(:,166) = 7.4e-12_r8 * exp_fac(:)
      rate(:,254) = 8.1e-12_r8 * exp_fac(:)
      rate(:,153) = 3.6e-11_r8 * exp( -375._r8 * itemp(:) )
      rate(:,154) = 2.3e-11_r8 * exp( -200._r8 * itemp(:) )
      exp_fac(:) = exp( -600._r8 * itemp(:) )
      rate(:,155) = 1.8e-11_r8 * exp_fac(:)
      rate(:,229) = 8.9e-12_r8 * exp_fac(:)
      rate(:,157) = 1e-12_r8 * exp( -1590._r8 * itemp(:) )
      rate(:,158) = 3.5e-13_r8 * exp( -1370._r8 * itemp(:) )
      exp_fac(:) = exp( 290._r8 * itemp(:) )
      rate(:,159) = 2.6e-12_r8 * exp_fac(:)
      rate(:,160) = 6.4e-12_r8 * exp_fac(:)
      rate(:,190) = 4.1e-13_r8 * exp_fac(:)
      rate(:,161) = 6.5e-12_r8 * exp( 135._r8 * itemp(:) )
      exp_fac(:) = exp( -840._r8 * itemp(:) )
      rate(:,163) = 3.6e-12_r8 * exp_fac(:)
      rate(:,206) = 2e-12_r8 * exp_fac(:)
      rate(:,164) = 1.2e-12_r8 * exp( -330._r8 * itemp(:) )
      rate(:,165) = 2.8e-11_r8 * exp( 85._r8 * itemp(:) )
      exp_fac(:) = exp( 230._r8 * itemp(:) )
      rate(:,167) = 6e-13_r8 * exp_fac(:)
      rate(:,187) = 1.5e-12_r8 * exp_fac(:)
      rate(:,195) = 1.9e-11_r8 * exp_fac(:)
      rate(:,168) = 1e-11_r8 * exp( -3300._r8 * itemp(:) )
      rate(:,169) = 1.8e-12_r8 * exp( -250._r8 * itemp(:) )
      rate(:,170) = 3.4e-12_r8 * exp( -130._r8 * itemp(:) )
      rate(:,172) = 3e-12_r8 * exp( -500._r8 * itemp(:) )
      exp_fac(:) = exp( 25._r8 * itemp(:) )
      rate(:,177) = 1.17e-10_r8 * exp_fac(:)
      rate(:,179) = 1.064e-10_r8 * exp_fac(:)
      rate(:,178) = 4.644e-11_r8 * exp( 30._r8 * itemp(:) )
      rate(:,184) = 1.7e-11_r8 * exp( -800._r8 * itemp(:) )
      rate(:,185) = 4.8e-12_r8 * exp( -310._r8 * itemp(:) )
      rate(:,186) = 1.6e-11_r8 * exp( -780._r8 * itemp(:) )
      rate(:,188) = 9.5e-13_r8 * exp( 550._r8 * itemp(:) )
      rate(:,191) = 4.5e-12_r8 * exp( 460._r8 * itemp(:) )
      rate(:,194) = 1.9e-11_r8 * exp( 215._r8 * itemp(:) )
      rate(:,198) = 6.2e-12_r8 * exp( 170._r8 * itemp(:) )
      rate(:,199) = 1.2e-10_r8 * exp( -430._r8 * itemp(:) )
      rate(:,205) = 6.8e-12_r8 * exp( -830._r8 * itemp(:) )
      rate(:,207) = 1.46e-11_r8 * exp( -1040._r8 * itemp(:) )
      rate(:,208) = 1.42e-12_r8 * exp( -1150._r8 * itemp(:) )
      exp_fac(:) = exp( -1520._r8 * itemp(:) )
      rate(:,209) = 1.64e-12_r8 * exp_fac(:)
      rate(:,304) = 8.5e-16_r8 * exp_fac(:)
      rate(:,210) = 2.03e-11_r8 * exp( -1110._r8 * itemp(:) )
      rate(:,211) = 1.96e-12_r8 * exp( -1200._r8 * itemp(:) )
      rate(:,212) = 4.85e-12_r8 * exp( -850._r8 * itemp(:) )
      rate(:,213) = 9e-13_r8 * exp( -360._r8 * itemp(:) )
      exp_fac(:) = exp( -1600._r8 * itemp(:) )
      rate(:,214) = 1.25e-12_r8 * exp_fac(:)
      rate(:,223) = 3.4e-11_r8 * exp_fac(:)
      rate(:,215) = 1.3e-12_r8 * exp( -1770._r8 * itemp(:) )
      rate(:,216) = 9.2e-13_r8 * exp( -1560._r8 * itemp(:) )
      rate(:,222) = 6e-13_r8 * exp( -2058._r8 * itemp(:) )
      rate(:,225) = 5e-13_r8 * exp( -424._r8 * itemp(:) )
      rate(:,226) = 1.9e-14_r8 * exp( 706._r8 * itemp(:) )
      rate(:,227) = 4.1e-13_r8 * exp( 750._r8 * itemp(:) )
      exp_fac(:) = exp( 300._r8 * itemp(:) )
      rate(:,228) = 2.8e-12_r8 * exp_fac(:)
      rate(:,284) = 2.9e-12_r8 * exp_fac(:)
      rate(:,231) = 2.9e-12_r8 * exp( -345._r8 * itemp(:) )
      rate(:,233) = 2.45e-12_r8 * exp( -1775._r8 * itemp(:) )
      rate(:,239) = 1.2e-14_r8 * exp( -2630._r8 * itemp(:) )
      exp_fac(:) = exp( 700._r8 * itemp(:) )
      rate(:,242) = 7.5e-13_r8 * exp_fac(:)
      rate(:,258) = 7.5e-13_r8 * exp_fac(:)
      rate(:,279) = 7.5e-13_r8 * exp_fac(:)
      rate(:,283) = 8.6e-13_r8 * exp_fac(:)
      rate(:,290) = 8e-13_r8 * exp_fac(:)
      rate(:,311) = 8e-13_r8 * exp_fac(:)
      rate(:,316) = 8e-13_r8 * exp_fac(:)
      rate(:,326) = 8e-13_r8 * exp_fac(:)
      rate(:,243) = 2.6e-12_r8 * exp( 365._r8 * itemp(:) )
      rate(:,244) = 8.9e-12_r8 * exp( -390._r8 * itemp(:) )
      rate(:,247) = 7.2e-11_r8 * exp( -70._r8 * itemp(:) )
      rate(:,248) = 7.66e-12_r8 * exp( -1020._r8 * itemp(:) )
      exp_fac(:) = exp( -1900._r8 * itemp(:) )
      rate(:,249) = 1.4e-12_r8 * exp_fac(:)
      rate(:,269) = 6.5e-15_r8 * exp_fac(:)
      rate(:,250) = 4.63e-12_r8 * exp( 350._r8 * itemp(:) )
      rate(:,251) = 2.55e-12_r8 * exp( 535._r8 * itemp(:) )
      exp_fac(:) = exp( 500._r8 * itemp(:) )
      rate(:,252) = 2e-12_r8 * exp_fac(:)
      rate(:,282) = 7.1e-13_r8 * exp_fac(:)
      rate(:,298) = 2e-12_r8 * exp_fac(:)
      exp_fac(:) = exp( 1040._r8 * itemp(:) )
      rate(:,253) = 4.3e-13_r8 * exp_fac(:)
      rate(:,299) = 4.3e-13_r8 * exp_fac(:)
      rate(:,255) = 8.9e-12_r8 * exp( -305._r8 * itemp(:) )
      rate(:,256) = 3.15e-14_r8 * exp( 920._r8 * itemp(:) )
      rate(:,260) = 1.6e+11_r8 * exp( -4150._r8 * itemp(:) )
      rate(:,268) = 4.6e-13_r8 * exp( -1156._r8 * itemp(:) )
      rate(:,270) = 1e-13_r8 * exp( 557._r8 * itemp(:) )
      rate(:,271) = 1.41e-13_r8 * exp( 1300._r8 * itemp(:) )
      exp_fac(:) = exp( 360._r8 * itemp(:) )
      rate(:,272) = 2.7e-12_r8 * exp_fac(:)
      rate(:,292) = 2.7e-12_r8 * exp_fac(:)
      rate(:,293) = 1.3e-13_r8 * exp_fac(:)
      rate(:,295) = 9.6e-12_r8 * exp_fac(:)
      rate(:,301) = 5.3e-12_r8 * exp_fac(:)
      rate(:,312) = 2.7e-12_r8 * exp_fac(:)
      rate(:,320) = 3e-11_r8 * exp_fac(:)
      rate(:,327) = 2.7e-12_r8 * exp_fac(:)
      rate(:,274) = 9.19e-12_r8 * exp( -630._r8 * itemp(:) )
      exp_fac(:) = exp( -1860._r8 * itemp(:) )
      rate(:,275) = 1.4e-12_r8 * exp_fac(:)
      rate(:,322) = 1.4e-12_r8 * exp_fac(:)
      rate(:,276) = 8.4e-13_r8 * exp( 830._r8 * itemp(:) )
      exp_fac(:) = exp( 400._r8 * itemp(:) )
      rate(:,289) = 5e-13_r8 * exp_fac(:)
      rate(:,315) = 5e-13_r8 * exp_fac(:)
      rate(:,325) = 5e-13_r8 * exp_fac(:)
      rate(:,294) = 1.5e-15_r8 * exp( -2110._r8 * itemp(:) )
      exp_fac(:) = exp( 530._r8 * itemp(:) )
      rate(:,297) = 4.6e-12_r8 * exp_fac(:)
      rate(:,300) = 2.3e-12_r8 * exp_fac(:)
      rate(:,333) = 1.9e-13_r8 * exp_fac(:)
      rate(:,305) = 2.7e-12_r8 * exp( 580._r8 * itemp(:) )
      rate(:,309) = 1.86e-11_r8 * exp( 175._r8 * itemp(:) )
      rate(:,310) = 3.03e-12_r8 * exp( -446._r8 * itemp(:) )
      rate(:,324) = 1.3e-12_r8 * exp( 640._r8 * itemp(:) )
      rate(:,330) = 1.2e-12_r8 * exp( 490._r8 * itemp(:) )
      rate(:,331) = 6.3e-16_r8 * exp( -580._r8 * itemp(:) )
      rate(:,332) = 1.2e-11_r8 * exp( 440._r8 * itemp(:) )
      rate(:,334) = 1.1e-11_r8 * exp( -280._r8 * itemp(:) )
      rate(:,335) = 2.1e-11_r8 * exp( -2200._r8 * itemp(:) )
      rate(:,336) = 7.2e-14_r8 * exp( -1070._r8 * itemp(:) )
      rate(:,337) = 1.6e-12_r8 * exp( 100._r8 * itemp(:) )
      rate(:,344) = 1.6e-13_r8 * exp( -2280._r8 * itemp(:) )
      rate(:,345) = 3.4e-12_r8 * exp( -1100._r8 * itemp(:) )
      rate(:,347) = 2.6e-11_r8 * exp( 330._r8 * itemp(:) )
      rate(:,350) = 1.7e-12_r8 * exp( -710._r8 * itemp(:) )

      itemp(:) = 300._r8 * itemp(:)
 
      n = ncol*pver

      ko(:) = 5.3e-32_r8 * itemp(:)**1.8_r8
      kinf(:) = 9.5e-11_r8 * itemp(:)**(-0.4_r8)
      call jpl( rate(:,111), m, 0.6_r8, ko, kinf, n )

      ko(:) = 6.9e-31_r8 * itemp(:)**1._r8
      kinf(:) = 2.6e-11_r8
      call jpl( rate(:,121), m, 0.6_r8, ko, kinf, n )

      ko(:) = 3.4e-31_r8 * itemp(:)**1.6_r8
      kinf(:) = 2.3e-11_r8 * itemp(:)**0.2_r8
      call jpl( rate(:,131), m, 0.6_r8, ko, kinf, n )

      ko(:) = 9.1e-32_r8 * itemp(:)**1.5_r8
      kinf(:) = 3e-11_r8
      call jpl( rate(:,139), m, 0.6_r8, ko, kinf, n )

      ko(:) = 1.9e-31_r8 * itemp(:)**3.4_r8
      kinf(:) = 4e-12_r8 * itemp(:)**0.3_r8
      call jpl( rate(:,142), m, 0.6_r8, ko, kinf, n )

      ko(:) = 2.4e-30_r8 * itemp(:)**3._r8
      kinf(:) = 1.6e-12_r8 * itemp(:)**(-0.1_r8)
      call jpl( rate(:,143), m, 0.6_r8, ko, kinf, n )

      ko(:) = 1.8e-30_r8 * itemp(:)**3._r8
      kinf(:) = 2.8e-11_r8
      call jpl( rate(:,144), m, 0.6_r8, ko, kinf, n )

      ko(:) = 1.8e-31_r8 * itemp(:)**3.4_r8
      kinf(:) = 1.5e-11_r8 * itemp(:)**1.9_r8
      call jpl( rate(:,162), m, 0.6_r8, ko, kinf, n )

      ko(:) = 1.9e-32_r8 * itemp(:)**3.6_r8
      kinf(:) = 3.7e-12_r8 * itemp(:)**1.6_r8
      call jpl( rate(:,182), m, 0.6_r8, ko, kinf, n )

      ko(:) = 5.5e-31_r8 * itemp(:)**3.1_r8
      kinf(:) = 6.6e-12_r8 * itemp(:)**2.9_r8
      call jpl( rate(:,193), m, 0.6_r8, ko, kinf, n )

      ko(:) = 1.6e-29_r8 * itemp(:)**3.3_r8
      kinf(:) = 3.1e-10_r8 * itemp(:)
      call jpl( rate(:,238), m, 0.6_r8, ko, kinf, n )

      ko(:) = 1.1e-28_r8 * itemp(:)**3.5_r8
      kinf(:) = 8.5e-12_r8 * itemp(:)**1.75_r8
      call jpl( rate(:,265), m, 0.6_r8, ko, kinf, n )

      ko(:) = 7.3e-29_r8 * itemp(:)**4.1_r8
      kinf(:) = 9.5e-12_r8 * itemp(:)**1.6_r8
      call jpl( rate(:,266), m, 0.6_r8, ko, kinf, n )

      ko(:) = 4.7e-27_r8 * itemp(:)**4._r8
      kinf(:) = 2.6e-11_r8 * itemp(:)**1.3_r8
      call jpl( rate(:,286), m, 0.6_r8, ko, kinf, n )

      ko(:) = 8e-27_r8 * itemp(:)**3.5_r8
      kinf(:) = 3e-11_r8
      call jpl( rate(:,303), m, 0.6_r8, ko, kinf, n )

      ko(:) = 9.7e-29_r8 * itemp(:)**5.6_r8
      kinf(:) = 9.3e-12_r8 * itemp(:)**1.5_r8
      call jpl( rate(:,306), m, 0.6_r8, ko, kinf, n )

      ko(:) = 2.9e-31_r8 * itemp(:)**4.1_r8
      kinf(:) = 1.7e-12_r8 * itemp(:)**(-0.2_r8)
      call jpl( rate(:,338), m, 0.6_r8, ko, kinf, n )

      end subroutine setrxt


      subroutine setrxt_hrates( rate, temp, m, ncol, kbot )
 
      use ppgrid, only : pcols, pver


      use chem_mods, only : rxntot
      use mo_jpl,    only : jpl

      implicit none

!-------------------------------------------------------
!       ... dummy arguments
!-------------------------------------------------------
      integer, intent(in) :: ncol
      integer, intent(in) :: kbot
      real(r8), intent(in)    :: temp(pcols,pver)
      real(r8), intent(in)    :: m(ncol*pver)
      real(r8), intent(inout) :: rate(ncol*pver,max(1,rxntot))

!-------------------------------------------------------
!       ... local variables
!-------------------------------------------------------
      integer   ::  n
      integer   ::  offset
      integer   ::  k
      real(r8)  :: itemp(ncol*kbot)
      real(r8)  :: exp_fac(ncol*kbot)
      real(r8)  :: ko(ncol*kbot)
      real(r8)  :: kinf(ncol*kbot)
      real(r8)  :: wrk(ncol*kbot)
 
      n = ncol*kbot

      rate(:n,95) = 1e-20_r8
      rate(:n,96) = 1.3e-16_r8
      rate(:n,100) = 8e-14_r8
      rate(:n,101) = 3.9e-17_r8
      rate(:n,108) = 6.9e-12_r8
 
      do k = 1,kbot
        offset = (k-1)*ncol
        itemp(offset+1:offset+ncol) = 1._r8 / temp(:ncol,k)
      end do

      rate(:n,90) = 2.15e-11_r8 * exp( 110._r8 * itemp(:) )
      exp_fac(:) = exp( 55._r8 * itemp(:) )
      rate(:n,91) = 2.64e-11_r8 * exp_fac(:)
      rate(:n,92) = 6.6e-12_r8 * exp_fac(:)
      rate(:n,97) = 3.6e-18_r8 * exp( -220._r8 * itemp(:) )
      rate(:n,99) = 1.8e-15_r8 * exp( 45._r8 * itemp(:) )
      rate(:n,102) = 3.5e-11_r8 * exp( -135._r8 * itemp(:) )
      rate(:n,103) = 8e-12_r8 * exp( -2060._r8 * itemp(:) )
      exp_fac(:) = exp( 200._r8 * itemp(:) )
      rate(:n,112) = 3e-11_r8 * exp_fac(:)
      rate(:n,129) = 5.3e-12_r8 * exp_fac(:)
      rate(:n,113) = 1e-14_r8 * exp( -490._r8 * itemp(:) )
      rate(:n,114) = 1.4e-10_r8 * exp( -470._r8 * itemp(:) )
      rate(:n,117) = 4.8e-11_r8 * exp( 250._r8 * itemp(:) )
      rate(:n,118) = 1.8e-11_r8 * exp( 180._r8 * itemp(:) )
      rate(:n,119) = 1.7e-12_r8 * exp( -940._r8 * itemp(:) )
      rate(:n,124) = 2e-11_r8 * exp( 165._r8 * itemp(:) )
      rate(:n,128) = 3.3e-12_r8 * exp( -3150._r8 * itemp(:) )
      rate(:n,137) = 3.44e-12_r8 * exp( 260._r8 * itemp(:) )
      rate(:n,138) = 3e-12_r8 * exp( -1500._r8 * itemp(:) )

      itemp(:) = 300._r8 * itemp(:)

      ko(:) = 5.3e-32_r8 * itemp(:)**1.8_r8
      kinf(:) = 9.5e-11_r8 * itemp(:)**(-0.4_r8)
      call jpl( wrk, m, 0.6_r8, ko, kinf, n )
      rate(:n,111) = wrk(:)

















      end subroutine setrxt_hrates

      end module mo_setrxt
