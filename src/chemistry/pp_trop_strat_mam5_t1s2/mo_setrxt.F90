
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

      rate(:,124) = 1.29e-07_r8
      rate(:,125) = 0.000258_r8
      rate(:,126) = 0.085_r8
      rate(:,127) = 1.2e-10_r8
      rate(:,132) = 1.2e-10_r8
      rate(:,133) = 1.2e-10_r8
      rate(:,134) = 1e-20_r8
      rate(:,135) = 1.3e-16_r8
      rate(:,137) = 4.2e-13_r8
      rate(:,139) = 8e-14_r8
      rate(:,140) = 3.9e-17_r8
      rate(:,147) = 6.9e-12_r8
      rate(:,148) = 7.2e-11_r8
      rate(:,149) = 1.6e-12_r8
      rate(:,155) = 1.8e-12_r8
      rate(:,159) = 1.8e-12_r8
      rate(:,171) = 3.5e-12_r8
      rate(:,173) = 1.3e-11_r8
      rate(:,174) = 2e-11_r8
      rate(:,175) = 5e-11_r8
      rate(:,210) = 1.7e-13_r8
      rate(:,212) = 2.607e-10_r8
      rate(:,213) = 9.75e-11_r8
      rate(:,214) = 2.07e-10_r8
      rate(:,215) = 2.088e-10_r8
      rate(:,219) = 1.02e-10_r8
      rate(:,220) = 3e-11_r8
      rate(:,239) = 4.5e-11_r8
      rate(:,240) = 4.62e-10_r8
      rate(:,241) = 1.2e-10_r8
      rate(:,242) = 9e-11_r8
      rate(:,243) = 3e-11_r8
      rate(:,248) = 4.8e-11_r8
      rate(:,249) = 1.52e-10_r8
      rate(:,262) = 2.57e-10_r8
      rate(:,263) = 1.8e-10_r8
      rate(:,264) = 1.794e-10_r8
      rate(:,265) = 1.3e-10_r8
      rate(:,266) = 7.65e-11_r8
      rate(:,276) = 1.2e-10_r8
      rate(:,281) = 4e-13_r8
      rate(:,285) = 1.31e-10_r8
      rate(:,286) = 3.5e-11_r8
      rate(:,287) = 9e-12_r8
      rate(:,294) = 6.8e-14_r8
      rate(:,295) = 2e-13_r8
      rate(:,298) = 3.35e-12_r8
      rate(:,311) = 1e-12_r8
      rate(:,315) = 1e-14_r8
      rate(:,316) = 9.9e-12_r8
      rate(:,317) = 1.15e-11_r8
      rate(:,318) = 4e-14_r8
      rate(:,333) = 3e-12_r8
      rate(:,334) = 6.7e-13_r8
      rate(:,344) = 3.5e-13_r8
      rate(:,345) = 5.4e-11_r8
      rate(:,348) = 2e-12_r8
      rate(:,349) = 1.4e-11_r8
      rate(:,352) = 2.4e-12_r8
      rate(:,363) = 5e-12_r8
      rate(:,373) = 2.2e-12_r8
      rate(:,375) = 6.7e-12_r8
      rate(:,378) = 3.5e-12_r8
      rate(:,381) = 1.3e-11_r8
      rate(:,382) = 1.4e-11_r8
      rate(:,386) = 2.4e-12_r8
      rate(:,387) = 1.4e-11_r8
      rate(:,392) = 2.4e-12_r8
      rate(:,393) = 4e-11_r8
      rate(:,394) = 4e-11_r8
      rate(:,396) = 1.4e-11_r8
      rate(:,400) = 2.4e-12_r8
      rate(:,401) = 4e-11_r8
      rate(:,405) = 7e-11_r8
      rate(:,406) = 1e-10_r8
      rate(:,411) = 2.4e-12_r8
      rate(:,426) = 4.7e-11_r8
      rate(:,439) = 2.1e-12_r8
      rate(:,440) = 2.8e-13_r8
      rate(:,448) = 1.7e-11_r8
      rate(:,454) = 8.4e-11_r8
      rate(:,456) = 1.9e-11_r8
      rate(:,457) = 1.2e-14_r8
      rate(:,458) = 2e-10_r8
      rate(:,465) = 2.4e-12_r8
      rate(:,466) = 2e-11_r8
      rate(:,470) = 2.3e-11_r8
      rate(:,471) = 2e-11_r8
      rate(:,475) = 3.3e-11_r8
      rate(:,476) = 1e-12_r8
      rate(:,477) = 5.7e-11_r8
      rate(:,478) = 3.4e-11_r8
      rate(:,485) = 1.2e-11_r8
      rate(:,486) = 5.7e-11_r8
      rate(:,487) = 2.8e-11_r8
      rate(:,488) = 6.6e-11_r8
      rate(:,489) = 1.4e-11_r8
      rate(:,492) = 1.9e-12_r8
      rate(:,504) = 6.34e-08_r8
      rate(:,510) = 1.9e-11_r8
      rate(:,513) = 1.2e-14_r8
      rate(:,514) = 2e-10_r8
      rate(:,525) = 1.34e-11_r8
      rate(:,531) = 1.34e-11_r8
      rate(:,536) = 1.7e-11_r8
      rate(:,556) = 2.31e-07_r8
      rate(:,557) = 2.31e-06_r8
      rate(:,558) = 4.63e-07_r8
 
      do n = 1,pver
        offset = (n-1)*ncol
        itemp(offset+1:offset+ncol) = 1._r8 / temp(:ncol,n)
      end do

      exp_fac(:) = exp( 45._r8 * itemp(:) )
      rate(:,128) = 1.74e-10_r8 * exp_fac(:)
      rate(:,138) = 1.8e-15_r8 * exp_fac(:)
      rate(:,129) = 2.15e-11_r8 * exp( 110._r8 * itemp(:) )
      exp_fac(:) = exp( 55._r8 * itemp(:) )
      rate(:,130) = 2.64e-11_r8 * exp_fac(:)
      rate(:,131) = 6.6e-12_r8 * exp_fac(:)
      rate(:,136) = 3.6e-18_r8 * exp( -220._r8 * itemp(:) )
      rate(:,141) = 3.5e-11_r8 * exp( -135._r8 * itemp(:) )
      rate(:,142) = 8e-12_r8 * exp( -2060._r8 * itemp(:) )
      rate(:,145) = 1.6e-11_r8 * exp( -4570._r8 * itemp(:) )
      exp_fac(:) = exp( -2000._r8 * itemp(:) )
      rate(:,146) = 1.4e-12_r8 * exp_fac(:)
      rate(:,402) = 1.1e-14_r8 * exp_fac(:)
      rate(:,521) = 1.05e-14_r8 * exp_fac(:)
      exp_fac(:) = exp( 200._r8 * itemp(:) )
      rate(:,151) = 3e-11_r8 * exp_fac(:)
      rate(:,168) = 5.3e-12_r8 * exp_fac(:)
      rate(:,278) = 3.8e-12_r8 * exp_fac(:)
      rate(:,299) = 3.8e-12_r8 * exp_fac(:)
      rate(:,329) = 3.8e-12_r8 * exp_fac(:)
      rate(:,337) = 3.8e-12_r8 * exp_fac(:)
      rate(:,341) = 3.8e-12_r8 * exp_fac(:)
      rate(:,357) = 2.3e-11_r8 * exp_fac(:)
      rate(:,367) = 3.8e-12_r8 * exp_fac(:)
      rate(:,377) = 3.8e-12_r8 * exp_fac(:)
      rate(:,404) = 1.52e-11_r8 * exp_fac(:)
      rate(:,412) = 1.52e-12_r8 * exp_fac(:)
      rate(:,418) = 3.8e-12_r8 * exp_fac(:)
      rate(:,421) = 3.8e-12_r8 * exp_fac(:)
      rate(:,425) = 3.8e-12_r8 * exp_fac(:)
      rate(:,441) = 3.8e-12_r8 * exp_fac(:)
      rate(:,445) = 3.8e-12_r8 * exp_fac(:)
      rate(:,451) = 3.8e-12_r8 * exp_fac(:)
      rate(:,455) = 3.8e-12_r8 * exp_fac(:)
      rate(:,152) = 1e-14_r8 * exp( -490._r8 * itemp(:) )
      rate(:,153) = 1.4e-10_r8 * exp( -470._r8 * itemp(:) )
      rate(:,154) = 2.8e-12_r8 * exp( -1800._r8 * itemp(:) )
      exp_fac(:) = exp( 250._r8 * itemp(:) )
      rate(:,156) = 4.8e-11_r8 * exp_fac(:)
      rate(:,235) = 1.7e-11_r8 * exp_fac(:)
      exp_fac(:) = exp( 180._r8 * itemp(:) )
      rate(:,157) = 1.8e-11_r8 * exp_fac(:)
      rate(:,313) = 4.2e-12_r8 * exp_fac(:)
      rate(:,336) = 4.2e-12_r8 * exp_fac(:)
      rate(:,365) = 4.2e-12_r8 * exp_fac(:)
      rate(:,385) = 4.4e-12_r8 * exp_fac(:)
      rate(:,391) = 4.4e-12_r8 * exp_fac(:)
      rate(:,464) = 4.2e-12_r8 * exp_fac(:)
      rate(:,469) = 4.2e-12_r8 * exp_fac(:)
      rate(:,474) = 4.2e-12_r8 * exp_fac(:)
      rate(:,158) = 1.7e-12_r8 * exp( -940._r8 * itemp(:) )
      rate(:,162) = 4.5e-13_r8 * exp( 610._r8 * itemp(:) )
      rate(:,163) = 2e-11_r8 * exp( 165._r8 * itemp(:) )
      exp_fac(:) = exp( 220._r8 * itemp(:) )
      rate(:,164) = 2.9e-12_r8 * exp_fac(:)
      rate(:,165) = 1.45e-12_r8 * exp_fac(:)
      rate(:,166) = 1.45e-12_r8 * exp_fac(:)
      rate(:,167) = 3.3e-12_r8 * exp( -3150._r8 * itemp(:) )
      exp_fac(:) = exp( -2450._r8 * itemp(:) )
      rate(:,169) = 1.2e-13_r8 * exp_fac(:)
      rate(:,195) = 3e-11_r8 * exp_fac(:)
      exp_fac(:) = exp( 125._r8 * itemp(:) )
      rate(:,172) = 1.7e-11_r8 * exp_fac(:)
      rate(:,270) = 5.5e-12_r8 * exp_fac(:)
      exp_fac(:) = exp( 260._r8 * itemp(:) )
      rate(:,176) = 3.44e-12_r8 * exp_fac(:)
      rate(:,228) = 2.3e-12_r8 * exp_fac(:)
      rate(:,231) = 8.8e-12_r8 * exp_fac(:)
      exp_fac(:) = exp( -1500._r8 * itemp(:) )
      rate(:,177) = 3e-12_r8 * exp_fac(:)
      rate(:,236) = 5.8e-12_r8 * exp_fac(:)
      exp_fac(:) = exp( 20._r8 * itemp(:) )
      rate(:,179) = 7.26e-11_r8 * exp_fac(:)
      rate(:,180) = 4.64e-11_r8 * exp_fac(:)
      rate(:,187) = 8.1e-11_r8 * exp( -30._r8 * itemp(:) )
      rate(:,188) = 7.1e-12_r8 * exp( -1270._r8 * itemp(:) )
      rate(:,189) = 3.05e-11_r8 * exp( -2270._r8 * itemp(:) )
      rate(:,190) = 1.1e-11_r8 * exp( -980._r8 * itemp(:) )
      exp_fac(:) = exp( 270._r8 * itemp(:) )
      rate(:,191) = 1.4e-11_r8 * exp_fac(:)
      rate(:,205) = 7.4e-12_r8 * exp_fac(:)
      rate(:,308) = 8.1e-12_r8 * exp_fac(:)
      rate(:,192) = 3.6e-11_r8 * exp( -375._r8 * itemp(:) )
      rate(:,193) = 2.3e-11_r8 * exp( -200._r8 * itemp(:) )
      exp_fac(:) = exp( -600._r8 * itemp(:) )
      rate(:,194) = 1.8e-11_r8 * exp_fac(:)
      rate(:,275) = 8.9e-12_r8 * exp_fac(:)
      rate(:,196) = 1e-12_r8 * exp( -1590._r8 * itemp(:) )
      rate(:,197) = 3.5e-13_r8 * exp( -1370._r8 * itemp(:) )
      exp_fac(:) = exp( 290._r8 * itemp(:) )
      rate(:,198) = 2.6e-12_r8 * exp_fac(:)
      rate(:,199) = 6.4e-12_r8 * exp_fac(:)
      rate(:,229) = 4.1e-13_r8 * exp_fac(:)
      rate(:,414) = 7.5e-12_r8 * exp_fac(:)
      rate(:,428) = 7.5e-12_r8 * exp_fac(:)
      rate(:,431) = 7.5e-12_r8 * exp_fac(:)
      rate(:,434) = 7.5e-12_r8 * exp_fac(:)
      rate(:,200) = 6.5e-12_r8 * exp( 135._r8 * itemp(:) )
      exp_fac(:) = exp( -840._r8 * itemp(:) )
      rate(:,202) = 3.6e-12_r8 * exp_fac(:)
      rate(:,251) = 2e-12_r8 * exp_fac(:)
      rate(:,203) = 1.2e-12_r8 * exp( -330._r8 * itemp(:) )
      rate(:,204) = 2.8e-11_r8 * exp( 85._r8 * itemp(:) )
      exp_fac(:) = exp( 230._r8 * itemp(:) )
      rate(:,206) = 6e-13_r8 * exp_fac(:)
      rate(:,226) = 1.5e-12_r8 * exp_fac(:)
      rate(:,234) = 1.9e-11_r8 * exp_fac(:)
      rate(:,207) = 1e-11_r8 * exp( -3300._r8 * itemp(:) )
      rate(:,208) = 1.8e-12_r8 * exp( -250._r8 * itemp(:) )
      rate(:,209) = 3.4e-12_r8 * exp( -130._r8 * itemp(:) )
      exp_fac(:) = exp( -500._r8 * itemp(:) )
      rate(:,211) = 3e-12_r8 * exp_fac(:)
      rate(:,245) = 1.4e-10_r8 * exp_fac(:)
      exp_fac(:) = exp( 25._r8 * itemp(:) )
      rate(:,216) = 1.17e-10_r8 * exp_fac(:)
      rate(:,218) = 1.064e-10_r8 * exp_fac(:)
      rate(:,217) = 4.644e-11_r8 * exp( 30._r8 * itemp(:) )
      rate(:,223) = 1.7e-11_r8 * exp( -800._r8 * itemp(:) )
      rate(:,224) = 4.8e-12_r8 * exp( -310._r8 * itemp(:) )
      rate(:,225) = 1.6e-11_r8 * exp( -780._r8 * itemp(:) )
      rate(:,227) = 9.5e-13_r8 * exp( 550._r8 * itemp(:) )
      rate(:,230) = 4.5e-12_r8 * exp( 460._r8 * itemp(:) )
      rate(:,233) = 1.9e-11_r8 * exp( 215._r8 * itemp(:) )
      rate(:,237) = 6.2e-12_r8 * exp( 170._r8 * itemp(:) )
      rate(:,238) = 1.2e-10_r8 * exp( -430._r8 * itemp(:) )
      rate(:,244) = 1.6e-10_r8 * exp( -260._r8 * itemp(:) )
      exp_fac(:) = exp( 0._r8 * itemp(:) )
      rate(:,246) = 1.4e-11_r8 * exp_fac(:)
      rate(:,248) = 4.8e-11_r8 * exp_fac(:)
      rate(:,249) = 1.52e-10_r8 * exp_fac(:)
      rate(:,262) = 2.57e-10_r8 * exp_fac(:)
      rate(:,263) = 1.8e-10_r8 * exp_fac(:)
      rate(:,264) = 1.794e-10_r8 * exp_fac(:)
      rate(:,265) = 1.3e-10_r8 * exp_fac(:)
      rate(:,266) = 7.65e-11_r8 * exp_fac(:)
      rate(:,276) = 1.2e-10_r8 * exp_fac(:)
      rate(:,281) = 4e-13_r8 * exp_fac(:)
      rate(:,285) = 1.31e-10_r8 * exp_fac(:)
      rate(:,286) = 3.5e-11_r8 * exp_fac(:)
      rate(:,287) = 9e-12_r8 * exp_fac(:)
      rate(:,294) = 6.8e-14_r8 * exp_fac(:)
      rate(:,295) = 2e-13_r8 * exp_fac(:)
      rate(:,298) = 3.35e-12_r8 * exp_fac(:)
      rate(:,311) = 1e-12_r8 * exp_fac(:)
      rate(:,315) = 1e-14_r8 * exp_fac(:)
      rate(:,316) = 9.9e-12_r8 * exp_fac(:)
      rate(:,317) = 1.15e-11_r8 * exp_fac(:)
      rate(:,318) = 4e-14_r8 * exp_fac(:)
      rate(:,333) = 3e-12_r8 * exp_fac(:)
      rate(:,334) = 6.7e-13_r8 * exp_fac(:)
      rate(:,344) = 3.5e-13_r8 * exp_fac(:)
      rate(:,345) = 5.4e-11_r8 * exp_fac(:)
      rate(:,348) = 2e-12_r8 * exp_fac(:)
      rate(:,349) = 1.4e-11_r8 * exp_fac(:)
      rate(:,352) = 2.4e-12_r8 * exp_fac(:)
      rate(:,363) = 5e-12_r8 * exp_fac(:)
      rate(:,373) = 2.2e-12_r8 * exp_fac(:)
      rate(:,375) = 6.7e-12_r8 * exp_fac(:)
      rate(:,378) = 3.5e-12_r8 * exp_fac(:)
      rate(:,381) = 1.3e-11_r8 * exp_fac(:)
      rate(:,382) = 1.4e-11_r8 * exp_fac(:)
      rate(:,386) = 2.4e-12_r8 * exp_fac(:)
      rate(:,387) = 1.4e-11_r8 * exp_fac(:)
      rate(:,392) = 2.4e-12_r8 * exp_fac(:)
      rate(:,393) = 4e-11_r8 * exp_fac(:)
      rate(:,394) = 4e-11_r8 * exp_fac(:)
      rate(:,396) = 1.4e-11_r8 * exp_fac(:)
      rate(:,400) = 2.4e-12_r8 * exp_fac(:)
      rate(:,401) = 4e-11_r8 * exp_fac(:)
      rate(:,405) = 7e-11_r8 * exp_fac(:)
      rate(:,406) = 1e-10_r8 * exp_fac(:)
      rate(:,411) = 2.4e-12_r8 * exp_fac(:)
      rate(:,426) = 4.7e-11_r8 * exp_fac(:)
      rate(:,439) = 2.1e-12_r8 * exp_fac(:)
      rate(:,440) = 2.8e-13_r8 * exp_fac(:)
      rate(:,448) = 1.7e-11_r8 * exp_fac(:)
      rate(:,454) = 8.4e-11_r8 * exp_fac(:)
      rate(:,456) = 1.9e-11_r8 * exp_fac(:)
      rate(:,457) = 1.2e-14_r8 * exp_fac(:)
      rate(:,458) = 2e-10_r8 * exp_fac(:)
      rate(:,465) = 2.4e-12_r8 * exp_fac(:)
      rate(:,466) = 2e-11_r8 * exp_fac(:)
      rate(:,470) = 2.3e-11_r8 * exp_fac(:)
      rate(:,471) = 2e-11_r8 * exp_fac(:)
      rate(:,475) = 3.3e-11_r8 * exp_fac(:)
      rate(:,476) = 1e-12_r8 * exp_fac(:)
      rate(:,477) = 5.7e-11_r8 * exp_fac(:)
      rate(:,478) = 3.4e-11_r8 * exp_fac(:)
      rate(:,485) = 1.2e-11_r8 * exp_fac(:)
      rate(:,486) = 5.7e-11_r8 * exp_fac(:)
      rate(:,487) = 2.8e-11_r8 * exp_fac(:)
      rate(:,488) = 6.6e-11_r8 * exp_fac(:)
      rate(:,489) = 1.4e-11_r8 * exp_fac(:)
      rate(:,492) = 1.9e-12_r8 * exp_fac(:)
      rate(:,504) = 6.34e-08_r8 * exp_fac(:)
      rate(:,510) = 1.9e-11_r8 * exp_fac(:)
      rate(:,513) = 1.2e-14_r8 * exp_fac(:)
      rate(:,514) = 2e-10_r8 * exp_fac(:)
      rate(:,525) = 1.34e-11_r8 * exp_fac(:)
      rate(:,531) = 1.34e-11_r8 * exp_fac(:)
      rate(:,536) = 1.7e-11_r8 * exp_fac(:)
      rate(:,556) = 2.31e-07_r8 * exp_fac(:)
      rate(:,557) = 2.31e-06_r8 * exp_fac(:)
      rate(:,558) = 4.63e-07_r8 * exp_fac(:)
      exp_fac(:) = exp( 400._r8 * itemp(:) )
      rate(:,247) = 6e-12_r8 * exp_fac(:)
      rate(:,350) = 5e-13_r8 * exp_fac(:)
      rate(:,383) = 5e-13_r8 * exp_fac(:)
      rate(:,388) = 5e-13_r8 * exp_fac(:)
      rate(:,397) = 5e-13_r8 * exp_fac(:)
      rate(:,408) = 5e-13_r8 * exp_fac(:)
      rate(:,250) = 6.8e-12_r8 * exp( -830._r8 * itemp(:) )
      rate(:,252) = 1.46e-11_r8 * exp( -1040._r8 * itemp(:) )
      rate(:,253) = 1.42e-12_r8 * exp( -1150._r8 * itemp(:) )
      exp_fac(:) = exp( -1520._r8 * itemp(:) )
      rate(:,254) = 1.64e-12_r8 * exp_fac(:)
      rate(:,369) = 8.5e-16_r8 * exp_fac(:)
      rate(:,255) = 2.03e-11_r8 * exp( -1110._r8 * itemp(:) )
      rate(:,256) = 1.96e-12_r8 * exp( -1200._r8 * itemp(:) )
      rate(:,257) = 4.85e-12_r8 * exp( -850._r8 * itemp(:) )
      rate(:,258) = 9e-13_r8 * exp( -360._r8 * itemp(:) )
      exp_fac(:) = exp( -1600._r8 * itemp(:) )
      rate(:,259) = 1.25e-12_r8 * exp_fac(:)
      rate(:,269) = 3.4e-11_r8 * exp_fac(:)
      rate(:,260) = 1.3e-12_r8 * exp( -1770._r8 * itemp(:) )
      rate(:,261) = 9.2e-13_r8 * exp( -1560._r8 * itemp(:) )
      rate(:,267) = 6.7e-15_r8 * exp( 600._r8 * itemp(:) )
      rate(:,268) = 6e-13_r8 * exp( -2058._r8 * itemp(:) )
      rate(:,271) = 5e-13_r8 * exp( -424._r8 * itemp(:) )
      rate(:,272) = 1.9e-14_r8 * exp( 706._r8 * itemp(:) )
      rate(:,273) = 4.1e-13_r8 * exp( 750._r8 * itemp(:) )
      exp_fac(:) = exp( 300._r8 * itemp(:) )
      rate(:,274) = 2.8e-12_r8 * exp_fac(:)
      rate(:,340) = 2.9e-12_r8 * exp_fac(:)
      rate(:,277) = 2.9e-12_r8 * exp( -345._r8 * itemp(:) )
      rate(:,279) = 2.45e-12_r8 * exp( -1775._r8 * itemp(:) )
      exp_fac(:) = exp( 700._r8 * itemp(:) )
      rate(:,282) = 7.5e-13_r8 * exp_fac(:)
      rate(:,296) = 7.5e-13_r8 * exp_fac(:)
      rate(:,312) = 7.5e-13_r8 * exp_fac(:)
      rate(:,335) = 7.5e-13_r8 * exp_fac(:)
      rate(:,339) = 8.6e-13_r8 * exp_fac(:)
      rate(:,351) = 8e-13_r8 * exp_fac(:)
      rate(:,364) = 7.5e-13_r8 * exp_fac(:)
      rate(:,374) = 7.5e-13_r8 * exp_fac(:)
      rate(:,384) = 8e-13_r8 * exp_fac(:)
      rate(:,389) = 8e-13_r8 * exp_fac(:)
      rate(:,398) = 8e-13_r8 * exp_fac(:)
      rate(:,409) = 8e-13_r8 * exp_fac(:)
      rate(:,416) = 7.5e-13_r8 * exp_fac(:)
      rate(:,420) = 7.5e-13_r8 * exp_fac(:)
      rate(:,423) = 7.5e-13_r8 * exp_fac(:)
      rate(:,436) = 7.5e-13_r8 * exp_fac(:)
      rate(:,443) = 7.5e-13_r8 * exp_fac(:)
      rate(:,449) = 7.5e-13_r8 * exp_fac(:)
      rate(:,452) = 7.5e-13_r8 * exp_fac(:)
      rate(:,463) = 7.5e-13_r8 * exp_fac(:)
      rate(:,468) = 7.5e-13_r8 * exp_fac(:)
      rate(:,473) = 7.5e-13_r8 * exp_fac(:)
      rate(:,516) = 7.5e-13_r8 * exp_fac(:)
      rate(:,523) = 7.5e-13_r8 * exp_fac(:)
      rate(:,533) = 7.5e-13_r8 * exp_fac(:)
      rate(:,537) = 7.5e-13_r8 * exp_fac(:)
      rate(:,283) = 2.4e+12_r8 * exp( -7000._r8 * itemp(:) )
      rate(:,284) = 2.6e-12_r8 * exp( 265._r8 * itemp(:) )
      rate(:,288) = 1.08e-10_r8 * exp( 105._r8 * itemp(:) )
      rate(:,293) = 1.2e-14_r8 * exp( -2630._r8 * itemp(:) )
      rate(:,297) = 8.9e-12_r8 * exp( -390._r8 * itemp(:) )
      rate(:,300) = 7.2e-11_r8 * exp( -70._r8 * itemp(:) )
      rate(:,301) = 7.66e-12_r8 * exp( -1020._r8 * itemp(:) )
      exp_fac(:) = exp( -1900._r8 * itemp(:) )
      rate(:,302) = 1.4e-12_r8 * exp_fac(:)
      rate(:,325) = 6.5e-15_r8 * exp_fac(:)
      exp_fac(:) = exp( 350._r8 * itemp(:) )
      rate(:,303) = 4.63e-12_r8 * exp_fac(:)
      rate(:,520) = 2.7e-12_r8 * exp_fac(:)
      rate(:,304) = 7.8e-13_r8 * exp( -1050._r8 * itemp(:) )
      rate(:,305) = 2.55e-12_r8 * exp( 535._r8 * itemp(:) )
      exp_fac(:) = exp( 500._r8 * itemp(:) )
      rate(:,306) = 2e-12_r8 * exp_fac(:)
      rate(:,338) = 7.1e-13_r8 * exp_fac(:)
      rate(:,359) = 2e-12_r8 * exp_fac(:)
      rate(:,462) = 2e-12_r8 * exp_fac(:)
      rate(:,467) = 2e-12_r8 * exp_fac(:)
      rate(:,472) = 2e-12_r8 * exp_fac(:)
      exp_fac(:) = exp( 1040._r8 * itemp(:) )
      rate(:,307) = 4.3e-13_r8 * exp_fac(:)
      rate(:,360) = 4.3e-13_r8 * exp_fac(:)
      rate(:,413) = 4.3e-13_r8 * exp_fac(:)
      rate(:,427) = 4.3e-13_r8 * exp_fac(:)
      rate(:,430) = 4.3e-13_r8 * exp_fac(:)
      rate(:,433) = 4.3e-13_r8 * exp_fac(:)
      rate(:,309) = 8.9e-12_r8 * exp( -305._r8 * itemp(:) )
      rate(:,310) = 3.15e-14_r8 * exp( 920._r8 * itemp(:) )
      rate(:,314) = 1.6e+11_r8 * exp( -4150._r8 * itemp(:) )
      rate(:,324) = 4.6e-13_r8 * exp( -1156._r8 * itemp(:) )
      rate(:,326) = 1e-13_r8 * exp( 557._r8 * itemp(:) )
      exp_fac(:) = exp( 1300._r8 * itemp(:) )
      rate(:,327) = 1.41e-13_r8 * exp_fac(:)
      rate(:,511) = 2.75e-13_r8 * exp_fac(:)
      rate(:,519) = 2.12e-13_r8 * exp_fac(:)
      rate(:,527) = 2.6e-13_r8 * exp_fac(:)
      exp_fac(:) = exp( 360._r8 * itemp(:) )
      rate(:,328) = 2.7e-12_r8 * exp_fac(:)
      rate(:,353) = 2.7e-12_r8 * exp_fac(:)
      rate(:,354) = 1.3e-13_r8 * exp_fac(:)
      rate(:,356) = 9.6e-12_r8 * exp_fac(:)
      rate(:,362) = 5.3e-12_r8 * exp_fac(:)
      rate(:,399) = 2.7e-12_r8 * exp_fac(:)
      rate(:,403) = 3e-11_r8 * exp_fac(:)
      rate(:,410) = 2.7e-12_r8 * exp_fac(:)
      rate(:,512) = 2.7e-12_r8 * exp_fac(:)
      rate(:,528) = 2.7e-12_r8 * exp_fac(:)
      rate(:,330) = 9.19e-12_r8 * exp( -630._r8 * itemp(:) )
      rate(:,331) = 1.4e-12_r8 * exp( -1860._r8 * itemp(:) )
      rate(:,332) = 8.4e-13_r8 * exp( 830._r8 * itemp(:) )
      rate(:,346) = 4.8e-12_r8 * exp( 120._r8 * itemp(:) )
      rate(:,347) = 5.1e-14_r8 * exp( 693._r8 * itemp(:) )
      rate(:,355) = 1.5e-15_r8 * exp( -2110._r8 * itemp(:) )
      exp_fac(:) = exp( 530._r8 * itemp(:) )
      rate(:,358) = 4.6e-12_r8 * exp_fac(:)
      rate(:,361) = 2.3e-12_r8 * exp_fac(:)
      rate(:,479) = 1.9e-13_r8 * exp_fac(:)
      rate(:,366) = 2.3e-12_r8 * exp( -170._r8 * itemp(:) )
      rate(:,370) = 2.7e-12_r8 * exp( 580._r8 * itemp(:) )
      rate(:,376) = 5.4e-14_r8 * exp( 870._r8 * itemp(:) )
      exp_fac(:) = exp( 175._r8 * itemp(:) )
      rate(:,379) = 1.86e-11_r8 * exp_fac(:)
      rate(:,380) = 1.86e-11_r8 * exp_fac(:)
      rate(:,390) = 1.6e+09_r8 * exp( -8300._r8 * itemp(:) )
      exp_fac(:) = exp( -446._r8 * itemp(:) )
      rate(:,395) = 3.03e-12_r8 * exp_fac(:)
      rate(:,518) = 3.03e-12_r8 * exp_fac(:)
      rate(:,407) = 1.3e-12_r8 * exp( 640._r8 * itemp(:) )
      exp_fac(:) = exp( -193._r8 * itemp(:) )
      rate(:,415) = 2.3e-12_r8 * exp_fac(:)
      rate(:,515) = 2.3e-12_r8 * exp_fac(:)
      exp_fac(:) = exp( 365._r8 * itemp(:) )
      rate(:,417) = 2.6e-12_r8 * exp_fac(:)
      rate(:,422) = 2.6e-12_r8 * exp_fac(:)
      rate(:,424) = 2.6e-12_r8 * exp_fac(:)
      rate(:,437) = 2.6e-12_r8 * exp_fac(:)
      rate(:,444) = 2.6e-12_r8 * exp_fac(:)
      rate(:,450) = 2.6e-12_r8 * exp_fac(:)
      rate(:,453) = 2.6e-12_r8 * exp_fac(:)
      rate(:,517) = 2.6e-12_r8 * exp_fac(:)
      rate(:,524) = 2.6e-12_r8 * exp_fac(:)
      rate(:,534) = 2.6e-12_r8 * exp_fac(:)
      rate(:,538) = 2.6e-12_r8 * exp_fac(:)
      rate(:,419) = 5.9e-12_r8 * exp( 225._r8 * itemp(:) )
      rate(:,438) = 4.7e-13_r8 * exp( 1220._r8 * itemp(:) )
      exp_fac(:) = exp( 352._r8 * itemp(:) )
      rate(:,446) = 1.7e-12_r8 * exp_fac(:)
      rate(:,532) = 1.7e-12_r8 * exp_fac(:)
      exp_fac(:) = exp( 490._r8 * itemp(:) )
      rate(:,459) = 1.2e-12_r8 * exp_fac(:)
      rate(:,526) = 1.2e-12_r8 * exp_fac(:)
      exp_fac(:) = exp( -580._r8 * itemp(:) )
      rate(:,460) = 6.3e-16_r8 * exp_fac(:)
      rate(:,529) = 6.3e-16_r8 * exp_fac(:)
      exp_fac(:) = exp( 440._r8 * itemp(:) )
      rate(:,461) = 1.2e-11_r8 * exp_fac(:)
      rate(:,530) = 1.2e-11_r8 * exp_fac(:)
      rate(:,480) = 1.1e-11_r8 * exp( -280._r8 * itemp(:) )
      rate(:,481) = 2.1e-11_r8 * exp( -2200._r8 * itemp(:) )
      rate(:,482) = 7.2e-14_r8 * exp( -1070._r8 * itemp(:) )
      rate(:,483) = 1.6e-12_r8 * exp( 100._r8 * itemp(:) )
      rate(:,490) = 1.6e-13_r8 * exp( -2280._r8 * itemp(:) )
      rate(:,491) = 3.4e-12_r8 * exp( -1100._r8 * itemp(:) )
      rate(:,493) = 2.6e-11_r8 * exp( 330._r8 * itemp(:) )
      rate(:,496) = 1.7e-12_r8 * exp( -710._r8 * itemp(:) )
      rate(:,522) = 2.54e-11_r8 * exp( 410._r8 * itemp(:) )

      itemp(:) = 300._r8 * itemp(:)
 
      n = ncol*pver

      ko(:) = 5.3e-32_r8 * itemp(:)**1.8_r8
      kinf(:) = 9.5e-11_r8 * itemp(:)**(-0.4_r8)
      call jpl( rate(:,150), m, 0.6_r8, ko, kinf, n )

      ko(:) = 6.9e-31_r8 * itemp(:)**1._r8
      kinf(:) = 2.6e-11_r8
      call jpl( rate(:,160), m, 0.6_r8, ko, kinf, n )

      ko(:) = 3.4e-31_r8 * itemp(:)**1.6_r8
      kinf(:) = 2.3e-11_r8 * itemp(:)**0.2_r8
      call jpl( rate(:,170), m, 0.6_r8, ko, kinf, n )

      ko(:) = 9.1e-32_r8 * itemp(:)**1.5_r8
      kinf(:) = 3e-11_r8
      call jpl( rate(:,178), m, 0.6_r8, ko, kinf, n )

      ko(:) = 1.9e-31_r8 * itemp(:)**3.4_r8
      kinf(:) = 4e-12_r8 * itemp(:)**0.3_r8
      call jpl( rate(:,181), m, 0.6_r8, ko, kinf, n )

      ko(:) = 2.4e-30_r8 * itemp(:)**3._r8
      kinf(:) = 1.6e-12_r8 * itemp(:)**(-0.1_r8)
      call jpl( rate(:,182), m, 0.6_r8, ko, kinf, n )

      ko(:) = 1.8e-30_r8 * itemp(:)**3._r8
      kinf(:) = 2.8e-11_r8
      call jpl( rate(:,183), m, 0.6_r8, ko, kinf, n )

      ko(:) = 1.8e-31_r8 * itemp(:)**3.4_r8
      kinf(:) = 1.5e-11_r8 * itemp(:)**1.9_r8
      call jpl( rate(:,201), m, 0.6_r8, ko, kinf, n )

      ko(:) = 1.9e-32_r8 * itemp(:)**3.6_r8
      kinf(:) = 3.7e-12_r8 * itemp(:)**1.6_r8
      call jpl( rate(:,221), m, 0.6_r8, ko, kinf, n )

      ko(:) = 5.5e-31_r8 * itemp(:)**3.1_r8
      kinf(:) = 6.6e-12_r8 * itemp(:)**2.9_r8
      call jpl( rate(:,232), m, 0.6_r8, ko, kinf, n )

      ko(:) = 6.1e-33_r8 * itemp(:)**1.5_r8
      kinf(:) = 9.8e-15_r8 * itemp(:)**(-4.6_r8)
      call jpl( rate(:,280), m, 0.6_r8, ko, kinf, n )

      ko(:) = 5.3e-30_r8 * itemp(:)**2.4_r8
      kinf(:) = 2.2e-10_r8 * itemp(:)**0.7_r8
      call jpl( rate(:,290), m, 0.6_r8, ko, kinf, n )

      ko(:) = 5.5e-30_r8
      kinf(:) = 8.3e-13_r8 * itemp(:)**(-2._r8)
      call jpl( rate(:,291), m, 0.6_r8, ko, kinf, n )

      ko(:) = 1.6e-29_r8 * itemp(:)**3.3_r8
      kinf(:) = 3.1e-10_r8 * itemp(:)
      call jpl( rate(:,292), m, 0.6_r8, ko, kinf, n )

      ko(:) = 1.1e-28_r8 * itemp(:)**3.5_r8
      kinf(:) = 8.5e-12_r8 * itemp(:)**1.75_r8
      call jpl( rate(:,319), m, 0.6_r8, ko, kinf, n )

      ko(:) = 7.3e-29_r8 * itemp(:)**4.1_r8
      kinf(:) = 9.5e-12_r8 * itemp(:)**1.6_r8
      call jpl( rate(:,320), m, 0.6_r8, ko, kinf, n )

      ko(:) = 4.7e-27_r8 * itemp(:)**4._r8
      kinf(:) = 2.6e-11_r8 * itemp(:)**1.3_r8
      call jpl( rate(:,342), m, 0.6_r8, ko, kinf, n )

      ko(:) = 8e-27_r8 * itemp(:)**3.5_r8
      kinf(:) = 3e-11_r8
      call jpl( rate(:,368), m, 0.6_r8, ko, kinf, n )

      ko(:) = 9.7e-29_r8 * itemp(:)**5.6_r8
      kinf(:) = 9.3e-12_r8 * itemp(:)**1.5_r8
      call jpl( rate(:,371), m, 0.6_r8, ko, kinf, n )

      ko(:) = 9.7e-29_r8 * itemp(:)**5.6_r8
      kinf(:) = 9.3e-12_r8 * itemp(:)**1.5_r8
      call jpl( rate(:,429), m, 0.6_r8, ko, kinf, n )

      ko(:) = 9.7e-29_r8 * itemp(:)**5.6_r8
      kinf(:) = 9.3e-12_r8 * itemp(:)**1.5_r8
      call jpl( rate(:,432), m, 0.6_r8, ko, kinf, n )

      ko(:) = 9.7e-29_r8 * itemp(:)**5.6_r8
      kinf(:) = 9.3e-12_r8 * itemp(:)**1.5_r8
      call jpl( rate(:,435), m, 0.6_r8, ko, kinf, n )

      ko(:) = 9.7e-29_r8 * itemp(:)**5.6_r8
      kinf(:) = 9.3e-12_r8 * itemp(:)**1.5_r8
      call jpl( rate(:,442), m, 0.6_r8, ko, kinf, n )

      ko(:) = 2.9e-31_r8 * itemp(:)**4.1_r8
      kinf(:) = 1.7e-12_r8 * itemp(:)**(-0.2_r8)
      call jpl( rate(:,484), m, 0.6_r8, ko, kinf, n )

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

      rate(:n,134) = 1e-20_r8
      rate(:n,135) = 1.3e-16_r8
      rate(:n,139) = 8e-14_r8
      rate(:n,140) = 3.9e-17_r8
      rate(:n,147) = 6.9e-12_r8
 
      do k = 1,kbot
        offset = (k-1)*ncol
        itemp(offset+1:offset+ncol) = 1._r8 / temp(:ncol,k)
      end do

      rate(:n,129) = 2.15e-11_r8 * exp( 110._r8 * itemp(:) )
      exp_fac(:) = exp( 55._r8 * itemp(:) )
      rate(:n,130) = 2.64e-11_r8 * exp_fac(:)
      rate(:n,131) = 6.6e-12_r8 * exp_fac(:)
      rate(:n,136) = 3.6e-18_r8 * exp( -220._r8 * itemp(:) )
      rate(:n,138) = 1.8e-15_r8 * exp( 45._r8 * itemp(:) )
      rate(:n,141) = 3.5e-11_r8 * exp( -135._r8 * itemp(:) )
      rate(:n,142) = 8e-12_r8 * exp( -2060._r8 * itemp(:) )
      exp_fac(:) = exp( 200._r8 * itemp(:) )
      rate(:n,151) = 3e-11_r8 * exp_fac(:)
      rate(:n,168) = 5.3e-12_r8 * exp_fac(:)
      rate(:n,152) = 1e-14_r8 * exp( -490._r8 * itemp(:) )
      rate(:n,153) = 1.4e-10_r8 * exp( -470._r8 * itemp(:) )
      rate(:n,156) = 4.8e-11_r8 * exp( 250._r8 * itemp(:) )
      rate(:n,157) = 1.8e-11_r8 * exp( 180._r8 * itemp(:) )
      rate(:n,158) = 1.7e-12_r8 * exp( -940._r8 * itemp(:) )
      rate(:n,163) = 2e-11_r8 * exp( 165._r8 * itemp(:) )
      rate(:n,167) = 3.3e-12_r8 * exp( -3150._r8 * itemp(:) )
      rate(:n,176) = 3.44e-12_r8 * exp( 260._r8 * itemp(:) )
      rate(:n,177) = 3e-12_r8 * exp( -1500._r8 * itemp(:) )

      itemp(:) = 300._r8 * itemp(:)

      ko(:) = 5.3e-32_r8 * itemp(:)**1.8_r8
      kinf(:) = 9.5e-11_r8 * itemp(:)**(-0.4_r8)
      call jpl( wrk, m, 0.6_r8, ko, kinf, n )
      rate(:n,150) = wrk(:)
























      end subroutine setrxt_hrates

      end module mo_setrxt
