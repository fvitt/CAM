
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
      rate(:,125) = 1.2e-10_r8
      rate(:,129) = 1.2e-10_r8
      rate(:,130) = 1.2e-10_r8
      rate(:,136) = 6.9e-12_r8
      rate(:,137) = 7.2e-11_r8
      rate(:,138) = 1.6e-12_r8
      rate(:,144) = 1.8e-12_r8
      rate(:,148) = 1.8e-12_r8
      rate(:,160) = 3.5e-12_r8
      rate(:,162) = 1.3e-11_r8
      rate(:,163) = 2e-11_r8
      rate(:,164) = 5e-11_r8
      rate(:,199) = 1.7e-13_r8
      rate(:,201) = 2.607e-10_r8
      rate(:,202) = 9.75e-11_r8
      rate(:,203) = 2.07e-10_r8
      rate(:,204) = 2.088e-10_r8
      rate(:,208) = 1.02e-10_r8
      rate(:,209) = 3e-11_r8
      rate(:,228) = 4.5e-11_r8
      rate(:,229) = 4.62e-10_r8
      rate(:,230) = 1.2e-10_r8
      rate(:,231) = 9e-11_r8
      rate(:,232) = 3e-11_r8
      rate(:,237) = 4.8e-11_r8
      rate(:,238) = 1.52e-10_r8
      rate(:,251) = 2.57e-10_r8
      rate(:,252) = 1.8e-10_r8
      rate(:,253) = 1.794e-10_r8
      rate(:,254) = 1.3e-10_r8
      rate(:,255) = 7.65e-11_r8
      rate(:,265) = 1.2e-10_r8
      rate(:,270) = 4e-13_r8
      rate(:,274) = 1.31e-10_r8
      rate(:,275) = 3.5e-11_r8
      rate(:,276) = 9e-12_r8
      rate(:,283) = 6.8e-14_r8
      rate(:,284) = 2e-13_r8
      rate(:,287) = 3.35e-12_r8
      rate(:,300) = 1e-12_r8
      rate(:,304) = 1e-14_r8
      rate(:,305) = 9.9e-12_r8
      rate(:,306) = 1.15e-11_r8
      rate(:,307) = 4e-14_r8
      rate(:,322) = 3e-12_r8
      rate(:,323) = 6.7e-13_r8
      rate(:,333) = 3.5e-13_r8
      rate(:,334) = 5.4e-11_r8
      rate(:,337) = 2e-12_r8
      rate(:,338) = 1.4e-11_r8
      rate(:,341) = 2.4e-12_r8
      rate(:,352) = 5e-12_r8
      rate(:,362) = 2.2e-12_r8
      rate(:,364) = 6.7e-12_r8
      rate(:,367) = 3.5e-12_r8
      rate(:,370) = 1.3e-11_r8
      rate(:,371) = 1.4e-11_r8
      rate(:,375) = 2.4e-12_r8
      rate(:,376) = 1.4e-11_r8
      rate(:,381) = 2.4e-12_r8
      rate(:,382) = 4e-11_r8
      rate(:,383) = 4e-11_r8
      rate(:,385) = 1.4e-11_r8
      rate(:,389) = 2.4e-12_r8
      rate(:,390) = 4e-11_r8
      rate(:,394) = 7e-11_r8
      rate(:,395) = 1e-10_r8
      rate(:,400) = 2.4e-12_r8
      rate(:,415) = 4.7e-11_r8
      rate(:,428) = 2.1e-12_r8
      rate(:,429) = 2.8e-13_r8
      rate(:,437) = 1.7e-11_r8
      rate(:,443) = 8.4e-11_r8
      rate(:,445) = 1.9e-11_r8
      rate(:,446) = 1.2e-14_r8
      rate(:,447) = 2e-10_r8
      rate(:,454) = 2.4e-12_r8
      rate(:,455) = 2e-11_r8
      rate(:,459) = 2.3e-11_r8
      rate(:,460) = 2e-11_r8
      rate(:,464) = 3.3e-11_r8
      rate(:,465) = 1e-12_r8
      rate(:,466) = 5.7e-11_r8
      rate(:,467) = 3.4e-11_r8
      rate(:,474) = 1.2e-11_r8
      rate(:,475) = 5.7e-11_r8
      rate(:,476) = 2.8e-11_r8
      rate(:,477) = 6.6e-11_r8
      rate(:,478) = 1.4e-11_r8
      rate(:,481) = 1.9e-12_r8
      rate(:,493) = 6.34e-08_r8
      rate(:,499) = 1.9e-11_r8
      rate(:,502) = 1.2e-14_r8
      rate(:,503) = 2e-10_r8
      rate(:,514) = 1.34e-11_r8
      rate(:,520) = 1.34e-11_r8
      rate(:,525) = 1.7e-11_r8
      rate(:,545) = 2.31e-07_r8
      rate(:,546) = 2.31e-06_r8
      rate(:,547) = 4.63e-07_r8
 
      do n = 1,pver
        offset = (n-1)*ncol
        itemp(offset+1:offset+ncol) = 1._r8 / temp(:ncol,n)
      end do

      rate(:,126) = 1.74e-10_r8 * exp( 45._r8 * itemp(:) )
      rate(:,127) = 2.15e-11_r8 * exp( 110._r8 * itemp(:) )
      rate(:,128) = 3.3e-11_r8 * exp( 55._r8 * itemp(:) )
      rate(:,131) = 8e-12_r8 * exp( -2060._r8 * itemp(:) )
      rate(:,134) = 1.6e-11_r8 * exp( -4570._r8 * itemp(:) )
      exp_fac(:) = exp( -2000._r8 * itemp(:) )
      rate(:,135) = 1.4e-12_r8 * exp_fac(:)
      rate(:,391) = 1.1e-14_r8 * exp_fac(:)
      rate(:,510) = 1.05e-14_r8 * exp_fac(:)
      exp_fac(:) = exp( 200._r8 * itemp(:) )
      rate(:,140) = 3e-11_r8 * exp_fac(:)
      rate(:,157) = 5.3e-12_r8 * exp_fac(:)
      rate(:,267) = 3.8e-12_r8 * exp_fac(:)
      rate(:,288) = 3.8e-12_r8 * exp_fac(:)
      rate(:,318) = 3.8e-12_r8 * exp_fac(:)
      rate(:,326) = 3.8e-12_r8 * exp_fac(:)
      rate(:,330) = 3.8e-12_r8 * exp_fac(:)
      rate(:,346) = 2.3e-11_r8 * exp_fac(:)
      rate(:,356) = 3.8e-12_r8 * exp_fac(:)
      rate(:,366) = 3.8e-12_r8 * exp_fac(:)
      rate(:,393) = 1.52e-11_r8 * exp_fac(:)
      rate(:,401) = 1.52e-12_r8 * exp_fac(:)
      rate(:,407) = 3.8e-12_r8 * exp_fac(:)
      rate(:,410) = 3.8e-12_r8 * exp_fac(:)
      rate(:,414) = 3.8e-12_r8 * exp_fac(:)
      rate(:,430) = 3.8e-12_r8 * exp_fac(:)
      rate(:,434) = 3.8e-12_r8 * exp_fac(:)
      rate(:,440) = 3.8e-12_r8 * exp_fac(:)
      rate(:,444) = 3.8e-12_r8 * exp_fac(:)
      rate(:,141) = 1e-14_r8 * exp( -490._r8 * itemp(:) )
      rate(:,142) = 1.4e-10_r8 * exp( -470._r8 * itemp(:) )
      rate(:,143) = 2.8e-12_r8 * exp( -1800._r8 * itemp(:) )
      exp_fac(:) = exp( 250._r8 * itemp(:) )
      rate(:,145) = 4.8e-11_r8 * exp_fac(:)
      rate(:,224) = 1.7e-11_r8 * exp_fac(:)
      exp_fac(:) = exp( 180._r8 * itemp(:) )
      rate(:,146) = 1.8e-11_r8 * exp_fac(:)
      rate(:,302) = 4.2e-12_r8 * exp_fac(:)
      rate(:,325) = 4.2e-12_r8 * exp_fac(:)
      rate(:,354) = 4.2e-12_r8 * exp_fac(:)
      rate(:,374) = 4.4e-12_r8 * exp_fac(:)
      rate(:,380) = 4.4e-12_r8 * exp_fac(:)
      rate(:,453) = 4.2e-12_r8 * exp_fac(:)
      rate(:,458) = 4.2e-12_r8 * exp_fac(:)
      rate(:,463) = 4.2e-12_r8 * exp_fac(:)
      rate(:,147) = 1.7e-12_r8 * exp( -940._r8 * itemp(:) )
      rate(:,151) = 4.5e-13_r8 * exp( 610._r8 * itemp(:) )
      rate(:,152) = 2e-11_r8 * exp( 165._r8 * itemp(:) )
      exp_fac(:) = exp( 220._r8 * itemp(:) )
      rate(:,153) = 2.9e-12_r8 * exp_fac(:)
      rate(:,154) = 1.45e-12_r8 * exp_fac(:)
      rate(:,155) = 1.45e-12_r8 * exp_fac(:)
      rate(:,156) = 3.3e-12_r8 * exp( -3150._r8 * itemp(:) )
      exp_fac(:) = exp( -2450._r8 * itemp(:) )
      rate(:,158) = 1.2e-13_r8 * exp_fac(:)
      rate(:,184) = 3e-11_r8 * exp_fac(:)
      exp_fac(:) = exp( 125._r8 * itemp(:) )
      rate(:,161) = 1.7e-11_r8 * exp_fac(:)
      rate(:,259) = 5.5e-12_r8 * exp_fac(:)
      exp_fac(:) = exp( 260._r8 * itemp(:) )
      rate(:,165) = 3.44e-12_r8 * exp_fac(:)
      rate(:,217) = 2.3e-12_r8 * exp_fac(:)
      rate(:,220) = 8.8e-12_r8 * exp_fac(:)
      exp_fac(:) = exp( -1500._r8 * itemp(:) )
      rate(:,166) = 3e-12_r8 * exp_fac(:)
      rate(:,225) = 5.8e-12_r8 * exp_fac(:)
      exp_fac(:) = exp( 20._r8 * itemp(:) )
      rate(:,168) = 7.26e-11_r8 * exp_fac(:)
      rate(:,169) = 4.64e-11_r8 * exp_fac(:)
      rate(:,176) = 8.1e-11_r8 * exp( -30._r8 * itemp(:) )
      rate(:,177) = 7.1e-12_r8 * exp( -1270._r8 * itemp(:) )
      rate(:,178) = 3.05e-11_r8 * exp( -2270._r8 * itemp(:) )
      rate(:,179) = 1.1e-11_r8 * exp( -980._r8 * itemp(:) )
      exp_fac(:) = exp( 270._r8 * itemp(:) )
      rate(:,180) = 1.4e-11_r8 * exp_fac(:)
      rate(:,194) = 7.4e-12_r8 * exp_fac(:)
      rate(:,297) = 8.1e-12_r8 * exp_fac(:)
      rate(:,181) = 3.6e-11_r8 * exp( -375._r8 * itemp(:) )
      rate(:,182) = 2.3e-11_r8 * exp( -200._r8 * itemp(:) )
      exp_fac(:) = exp( -600._r8 * itemp(:) )
      rate(:,183) = 1.8e-11_r8 * exp_fac(:)
      rate(:,264) = 8.9e-12_r8 * exp_fac(:)
      rate(:,185) = 1e-12_r8 * exp( -1590._r8 * itemp(:) )
      rate(:,186) = 3.5e-13_r8 * exp( -1370._r8 * itemp(:) )
      exp_fac(:) = exp( 290._r8 * itemp(:) )
      rate(:,187) = 2.6e-12_r8 * exp_fac(:)
      rate(:,188) = 6.4e-12_r8 * exp_fac(:)
      rate(:,218) = 4.1e-13_r8 * exp_fac(:)
      rate(:,403) = 7.5e-12_r8 * exp_fac(:)
      rate(:,417) = 7.5e-12_r8 * exp_fac(:)
      rate(:,420) = 7.5e-12_r8 * exp_fac(:)
      rate(:,423) = 7.5e-12_r8 * exp_fac(:)
      rate(:,189) = 6.5e-12_r8 * exp( 135._r8 * itemp(:) )
      exp_fac(:) = exp( -840._r8 * itemp(:) )
      rate(:,191) = 3.6e-12_r8 * exp_fac(:)
      rate(:,240) = 2e-12_r8 * exp_fac(:)
      rate(:,192) = 1.2e-12_r8 * exp( -330._r8 * itemp(:) )
      rate(:,193) = 2.8e-11_r8 * exp( 85._r8 * itemp(:) )
      exp_fac(:) = exp( 230._r8 * itemp(:) )
      rate(:,195) = 6e-13_r8 * exp_fac(:)
      rate(:,215) = 1.5e-12_r8 * exp_fac(:)
      rate(:,223) = 1.9e-11_r8 * exp_fac(:)
      rate(:,196) = 1e-11_r8 * exp( -3300._r8 * itemp(:) )
      rate(:,197) = 1.8e-12_r8 * exp( -250._r8 * itemp(:) )
      rate(:,198) = 3.4e-12_r8 * exp( -130._r8 * itemp(:) )
      exp_fac(:) = exp( -500._r8 * itemp(:) )
      rate(:,200) = 3e-12_r8 * exp_fac(:)
      rate(:,234) = 1.4e-10_r8 * exp_fac(:)
      exp_fac(:) = exp( 25._r8 * itemp(:) )
      rate(:,205) = 1.17e-10_r8 * exp_fac(:)
      rate(:,207) = 1.064e-10_r8 * exp_fac(:)
      rate(:,206) = 4.644e-11_r8 * exp( 30._r8 * itemp(:) )
      rate(:,212) = 1.7e-11_r8 * exp( -800._r8 * itemp(:) )
      rate(:,213) = 4.8e-12_r8 * exp( -310._r8 * itemp(:) )
      rate(:,214) = 1.6e-11_r8 * exp( -780._r8 * itemp(:) )
      rate(:,216) = 9.5e-13_r8 * exp( 550._r8 * itemp(:) )
      rate(:,219) = 4.5e-12_r8 * exp( 460._r8 * itemp(:) )
      rate(:,222) = 1.9e-11_r8 * exp( 215._r8 * itemp(:) )
      rate(:,226) = 6.2e-12_r8 * exp( 170._r8 * itemp(:) )
      rate(:,227) = 1.2e-10_r8 * exp( -430._r8 * itemp(:) )
      rate(:,233) = 1.6e-10_r8 * exp( -260._r8 * itemp(:) )
      exp_fac(:) = exp( 0._r8 * itemp(:) )
      rate(:,235) = 1.4e-11_r8 * exp_fac(:)
      rate(:,237) = 4.8e-11_r8 * exp_fac(:)
      rate(:,238) = 1.52e-10_r8 * exp_fac(:)
      rate(:,251) = 2.57e-10_r8 * exp_fac(:)
      rate(:,252) = 1.8e-10_r8 * exp_fac(:)
      rate(:,253) = 1.794e-10_r8 * exp_fac(:)
      rate(:,254) = 1.3e-10_r8 * exp_fac(:)
      rate(:,255) = 7.65e-11_r8 * exp_fac(:)
      rate(:,265) = 1.2e-10_r8 * exp_fac(:)
      rate(:,270) = 4e-13_r8 * exp_fac(:)
      rate(:,274) = 1.31e-10_r8 * exp_fac(:)
      rate(:,275) = 3.5e-11_r8 * exp_fac(:)
      rate(:,276) = 9e-12_r8 * exp_fac(:)
      rate(:,283) = 6.8e-14_r8 * exp_fac(:)
      rate(:,284) = 2e-13_r8 * exp_fac(:)
      rate(:,287) = 3.35e-12_r8 * exp_fac(:)
      rate(:,300) = 1e-12_r8 * exp_fac(:)
      rate(:,304) = 1e-14_r8 * exp_fac(:)
      rate(:,305) = 9.9e-12_r8 * exp_fac(:)
      rate(:,306) = 1.15e-11_r8 * exp_fac(:)
      rate(:,307) = 4e-14_r8 * exp_fac(:)
      rate(:,322) = 3e-12_r8 * exp_fac(:)
      rate(:,323) = 6.7e-13_r8 * exp_fac(:)
      rate(:,333) = 3.5e-13_r8 * exp_fac(:)
      rate(:,334) = 5.4e-11_r8 * exp_fac(:)
      rate(:,337) = 2e-12_r8 * exp_fac(:)
      rate(:,338) = 1.4e-11_r8 * exp_fac(:)
      rate(:,341) = 2.4e-12_r8 * exp_fac(:)
      rate(:,352) = 5e-12_r8 * exp_fac(:)
      rate(:,362) = 2.2e-12_r8 * exp_fac(:)
      rate(:,364) = 6.7e-12_r8 * exp_fac(:)
      rate(:,367) = 3.5e-12_r8 * exp_fac(:)
      rate(:,370) = 1.3e-11_r8 * exp_fac(:)
      rate(:,371) = 1.4e-11_r8 * exp_fac(:)
      rate(:,375) = 2.4e-12_r8 * exp_fac(:)
      rate(:,376) = 1.4e-11_r8 * exp_fac(:)
      rate(:,381) = 2.4e-12_r8 * exp_fac(:)
      rate(:,382) = 4e-11_r8 * exp_fac(:)
      rate(:,383) = 4e-11_r8 * exp_fac(:)
      rate(:,385) = 1.4e-11_r8 * exp_fac(:)
      rate(:,389) = 2.4e-12_r8 * exp_fac(:)
      rate(:,390) = 4e-11_r8 * exp_fac(:)
      rate(:,394) = 7e-11_r8 * exp_fac(:)
      rate(:,395) = 1e-10_r8 * exp_fac(:)
      rate(:,400) = 2.4e-12_r8 * exp_fac(:)
      rate(:,415) = 4.7e-11_r8 * exp_fac(:)
      rate(:,428) = 2.1e-12_r8 * exp_fac(:)
      rate(:,429) = 2.8e-13_r8 * exp_fac(:)
      rate(:,437) = 1.7e-11_r8 * exp_fac(:)
      rate(:,443) = 8.4e-11_r8 * exp_fac(:)
      rate(:,445) = 1.9e-11_r8 * exp_fac(:)
      rate(:,446) = 1.2e-14_r8 * exp_fac(:)
      rate(:,447) = 2e-10_r8 * exp_fac(:)
      rate(:,454) = 2.4e-12_r8 * exp_fac(:)
      rate(:,455) = 2e-11_r8 * exp_fac(:)
      rate(:,459) = 2.3e-11_r8 * exp_fac(:)
      rate(:,460) = 2e-11_r8 * exp_fac(:)
      rate(:,464) = 3.3e-11_r8 * exp_fac(:)
      rate(:,465) = 1e-12_r8 * exp_fac(:)
      rate(:,466) = 5.7e-11_r8 * exp_fac(:)
      rate(:,467) = 3.4e-11_r8 * exp_fac(:)
      rate(:,474) = 1.2e-11_r8 * exp_fac(:)
      rate(:,475) = 5.7e-11_r8 * exp_fac(:)
      rate(:,476) = 2.8e-11_r8 * exp_fac(:)
      rate(:,477) = 6.6e-11_r8 * exp_fac(:)
      rate(:,478) = 1.4e-11_r8 * exp_fac(:)
      rate(:,481) = 1.9e-12_r8 * exp_fac(:)
      rate(:,493) = 6.34e-08_r8 * exp_fac(:)
      rate(:,499) = 1.9e-11_r8 * exp_fac(:)
      rate(:,502) = 1.2e-14_r8 * exp_fac(:)
      rate(:,503) = 2e-10_r8 * exp_fac(:)
      rate(:,514) = 1.34e-11_r8 * exp_fac(:)
      rate(:,520) = 1.34e-11_r8 * exp_fac(:)
      rate(:,525) = 1.7e-11_r8 * exp_fac(:)
      rate(:,545) = 2.31e-07_r8 * exp_fac(:)
      rate(:,546) = 2.31e-06_r8 * exp_fac(:)
      rate(:,547) = 4.63e-07_r8 * exp_fac(:)
      exp_fac(:) = exp( 400._r8 * itemp(:) )
      rate(:,236) = 6e-12_r8 * exp_fac(:)
      rate(:,339) = 5e-13_r8 * exp_fac(:)
      rate(:,372) = 5e-13_r8 * exp_fac(:)
      rate(:,377) = 5e-13_r8 * exp_fac(:)
      rate(:,386) = 5e-13_r8 * exp_fac(:)
      rate(:,397) = 5e-13_r8 * exp_fac(:)
      rate(:,239) = 6.8e-12_r8 * exp( -830._r8 * itemp(:) )
      rate(:,241) = 1.46e-11_r8 * exp( -1040._r8 * itemp(:) )
      rate(:,242) = 1.42e-12_r8 * exp( -1150._r8 * itemp(:) )
      exp_fac(:) = exp( -1520._r8 * itemp(:) )
      rate(:,243) = 1.64e-12_r8 * exp_fac(:)
      rate(:,358) = 8.5e-16_r8 * exp_fac(:)
      rate(:,244) = 2.03e-11_r8 * exp( -1110._r8 * itemp(:) )
      rate(:,245) = 1.96e-12_r8 * exp( -1200._r8 * itemp(:) )
      rate(:,246) = 4.85e-12_r8 * exp( -850._r8 * itemp(:) )
      rate(:,247) = 9e-13_r8 * exp( -360._r8 * itemp(:) )
      exp_fac(:) = exp( -1600._r8 * itemp(:) )
      rate(:,248) = 1.25e-12_r8 * exp_fac(:)
      rate(:,258) = 3.4e-11_r8 * exp_fac(:)
      rate(:,249) = 1.3e-12_r8 * exp( -1770._r8 * itemp(:) )
      rate(:,250) = 9.2e-13_r8 * exp( -1560._r8 * itemp(:) )
      rate(:,256) = 6.7e-15_r8 * exp( 600._r8 * itemp(:) )
      rate(:,257) = 6e-13_r8 * exp( -2058._r8 * itemp(:) )
      rate(:,260) = 5e-13_r8 * exp( -424._r8 * itemp(:) )
      rate(:,261) = 1.9e-14_r8 * exp( 706._r8 * itemp(:) )
      rate(:,262) = 4.1e-13_r8 * exp( 750._r8 * itemp(:) )
      exp_fac(:) = exp( 300._r8 * itemp(:) )
      rate(:,263) = 2.8e-12_r8 * exp_fac(:)
      rate(:,329) = 2.9e-12_r8 * exp_fac(:)
      rate(:,266) = 2.9e-12_r8 * exp( -345._r8 * itemp(:) )
      rate(:,268) = 2.45e-12_r8 * exp( -1775._r8 * itemp(:) )
      exp_fac(:) = exp( 700._r8 * itemp(:) )
      rate(:,271) = 7.5e-13_r8 * exp_fac(:)
      rate(:,285) = 7.5e-13_r8 * exp_fac(:)
      rate(:,301) = 7.5e-13_r8 * exp_fac(:)
      rate(:,324) = 7.5e-13_r8 * exp_fac(:)
      rate(:,328) = 8.6e-13_r8 * exp_fac(:)
      rate(:,340) = 8e-13_r8 * exp_fac(:)
      rate(:,353) = 7.5e-13_r8 * exp_fac(:)
      rate(:,363) = 7.5e-13_r8 * exp_fac(:)
      rate(:,373) = 8e-13_r8 * exp_fac(:)
      rate(:,378) = 8e-13_r8 * exp_fac(:)
      rate(:,387) = 8e-13_r8 * exp_fac(:)
      rate(:,398) = 8e-13_r8 * exp_fac(:)
      rate(:,405) = 7.5e-13_r8 * exp_fac(:)
      rate(:,409) = 7.5e-13_r8 * exp_fac(:)
      rate(:,412) = 7.5e-13_r8 * exp_fac(:)
      rate(:,425) = 7.5e-13_r8 * exp_fac(:)
      rate(:,432) = 7.5e-13_r8 * exp_fac(:)
      rate(:,438) = 7.5e-13_r8 * exp_fac(:)
      rate(:,441) = 7.5e-13_r8 * exp_fac(:)
      rate(:,452) = 7.5e-13_r8 * exp_fac(:)
      rate(:,457) = 7.5e-13_r8 * exp_fac(:)
      rate(:,462) = 7.5e-13_r8 * exp_fac(:)
      rate(:,505) = 7.5e-13_r8 * exp_fac(:)
      rate(:,512) = 7.5e-13_r8 * exp_fac(:)
      rate(:,522) = 7.5e-13_r8 * exp_fac(:)
      rate(:,526) = 7.5e-13_r8 * exp_fac(:)
      rate(:,272) = 2.4e+12_r8 * exp( -7000._r8 * itemp(:) )
      rate(:,273) = 2.6e-12_r8 * exp( 265._r8 * itemp(:) )
      rate(:,277) = 1.08e-10_r8 * exp( 105._r8 * itemp(:) )
      rate(:,282) = 1.2e-14_r8 * exp( -2630._r8 * itemp(:) )
      rate(:,286) = 8.9e-12_r8 * exp( -390._r8 * itemp(:) )
      rate(:,289) = 7.2e-11_r8 * exp( -70._r8 * itemp(:) )
      rate(:,290) = 7.66e-12_r8 * exp( -1020._r8 * itemp(:) )
      exp_fac(:) = exp( -1900._r8 * itemp(:) )
      rate(:,291) = 1.4e-12_r8 * exp_fac(:)
      rate(:,314) = 6.5e-15_r8 * exp_fac(:)
      exp_fac(:) = exp( 350._r8 * itemp(:) )
      rate(:,292) = 4.63e-12_r8 * exp_fac(:)
      rate(:,509) = 2.7e-12_r8 * exp_fac(:)
      rate(:,293) = 7.8e-13_r8 * exp( -1050._r8 * itemp(:) )
      rate(:,294) = 2.55e-12_r8 * exp( 535._r8 * itemp(:) )
      exp_fac(:) = exp( 500._r8 * itemp(:) )
      rate(:,295) = 2e-12_r8 * exp_fac(:)
      rate(:,327) = 7.1e-13_r8 * exp_fac(:)
      rate(:,348) = 2e-12_r8 * exp_fac(:)
      rate(:,451) = 2e-12_r8 * exp_fac(:)
      rate(:,456) = 2e-12_r8 * exp_fac(:)
      rate(:,461) = 2e-12_r8 * exp_fac(:)
      exp_fac(:) = exp( 1040._r8 * itemp(:) )
      rate(:,296) = 4.3e-13_r8 * exp_fac(:)
      rate(:,349) = 4.3e-13_r8 * exp_fac(:)
      rate(:,402) = 4.3e-13_r8 * exp_fac(:)
      rate(:,416) = 4.3e-13_r8 * exp_fac(:)
      rate(:,419) = 4.3e-13_r8 * exp_fac(:)
      rate(:,422) = 4.3e-13_r8 * exp_fac(:)
      rate(:,298) = 8.9e-12_r8 * exp( -305._r8 * itemp(:) )
      rate(:,299) = 3.15e-14_r8 * exp( 920._r8 * itemp(:) )
      rate(:,303) = 1.6e+11_r8 * exp( -4150._r8 * itemp(:) )
      rate(:,313) = 4.6e-13_r8 * exp( -1156._r8 * itemp(:) )
      rate(:,315) = 1e-13_r8 * exp( 557._r8 * itemp(:) )
      exp_fac(:) = exp( 1300._r8 * itemp(:) )
      rate(:,316) = 1.41e-13_r8 * exp_fac(:)
      rate(:,500) = 2.75e-13_r8 * exp_fac(:)
      rate(:,508) = 2.12e-13_r8 * exp_fac(:)
      rate(:,516) = 2.6e-13_r8 * exp_fac(:)
      exp_fac(:) = exp( 360._r8 * itemp(:) )
      rate(:,317) = 2.7e-12_r8 * exp_fac(:)
      rate(:,342) = 2.7e-12_r8 * exp_fac(:)
      rate(:,343) = 1.3e-13_r8 * exp_fac(:)
      rate(:,345) = 9.6e-12_r8 * exp_fac(:)
      rate(:,351) = 5.3e-12_r8 * exp_fac(:)
      rate(:,388) = 2.7e-12_r8 * exp_fac(:)
      rate(:,392) = 3e-11_r8 * exp_fac(:)
      rate(:,399) = 2.7e-12_r8 * exp_fac(:)
      rate(:,501) = 2.7e-12_r8 * exp_fac(:)
      rate(:,517) = 2.7e-12_r8 * exp_fac(:)
      rate(:,319) = 9.19e-12_r8 * exp( -630._r8 * itemp(:) )
      rate(:,320) = 1.4e-12_r8 * exp( -1860._r8 * itemp(:) )
      rate(:,321) = 8.4e-13_r8 * exp( 830._r8 * itemp(:) )
      rate(:,335) = 4.8e-12_r8 * exp( 120._r8 * itemp(:) )
      rate(:,336) = 5.1e-14_r8 * exp( 693._r8 * itemp(:) )
      rate(:,344) = 1.5e-15_r8 * exp( -2110._r8 * itemp(:) )
      exp_fac(:) = exp( 530._r8 * itemp(:) )
      rate(:,347) = 4.6e-12_r8 * exp_fac(:)
      rate(:,350) = 2.3e-12_r8 * exp_fac(:)
      rate(:,468) = 1.9e-13_r8 * exp_fac(:)
      rate(:,355) = 2.3e-12_r8 * exp( -170._r8 * itemp(:) )
      rate(:,359) = 2.7e-12_r8 * exp( 580._r8 * itemp(:) )
      rate(:,365) = 5.4e-14_r8 * exp( 870._r8 * itemp(:) )
      exp_fac(:) = exp( 175._r8 * itemp(:) )
      rate(:,368) = 1.86e-11_r8 * exp_fac(:)
      rate(:,369) = 1.86e-11_r8 * exp_fac(:)
      rate(:,379) = 1.6e+09_r8 * exp( -8300._r8 * itemp(:) )
      exp_fac(:) = exp( -446._r8 * itemp(:) )
      rate(:,384) = 3.03e-12_r8 * exp_fac(:)
      rate(:,507) = 3.03e-12_r8 * exp_fac(:)
      rate(:,396) = 1.3e-12_r8 * exp( 640._r8 * itemp(:) )
      exp_fac(:) = exp( -193._r8 * itemp(:) )
      rate(:,404) = 2.3e-12_r8 * exp_fac(:)
      rate(:,504) = 2.3e-12_r8 * exp_fac(:)
      exp_fac(:) = exp( 365._r8 * itemp(:) )
      rate(:,406) = 2.6e-12_r8 * exp_fac(:)
      rate(:,411) = 2.6e-12_r8 * exp_fac(:)
      rate(:,413) = 2.6e-12_r8 * exp_fac(:)
      rate(:,426) = 2.6e-12_r8 * exp_fac(:)
      rate(:,433) = 2.6e-12_r8 * exp_fac(:)
      rate(:,439) = 2.6e-12_r8 * exp_fac(:)
      rate(:,442) = 2.6e-12_r8 * exp_fac(:)
      rate(:,506) = 2.6e-12_r8 * exp_fac(:)
      rate(:,513) = 2.6e-12_r8 * exp_fac(:)
      rate(:,523) = 2.6e-12_r8 * exp_fac(:)
      rate(:,527) = 2.6e-12_r8 * exp_fac(:)
      rate(:,408) = 5.9e-12_r8 * exp( 225._r8 * itemp(:) )
      rate(:,427) = 4.7e-13_r8 * exp( 1220._r8 * itemp(:) )
      exp_fac(:) = exp( 352._r8 * itemp(:) )
      rate(:,435) = 1.7e-12_r8 * exp_fac(:)
      rate(:,521) = 1.7e-12_r8 * exp_fac(:)
      exp_fac(:) = exp( 490._r8 * itemp(:) )
      rate(:,448) = 1.2e-12_r8 * exp_fac(:)
      rate(:,515) = 1.2e-12_r8 * exp_fac(:)
      exp_fac(:) = exp( -580._r8 * itemp(:) )
      rate(:,449) = 6.3e-16_r8 * exp_fac(:)
      rate(:,518) = 6.3e-16_r8 * exp_fac(:)
      exp_fac(:) = exp( 440._r8 * itemp(:) )
      rate(:,450) = 1.2e-11_r8 * exp_fac(:)
      rate(:,519) = 1.2e-11_r8 * exp_fac(:)
      rate(:,469) = 1.1e-11_r8 * exp( -280._r8 * itemp(:) )
      rate(:,470) = 2.1e-11_r8 * exp( -2200._r8 * itemp(:) )
      rate(:,471) = 7.2e-14_r8 * exp( -1070._r8 * itemp(:) )
      rate(:,472) = 1.6e-12_r8 * exp( 100._r8 * itemp(:) )
      rate(:,479) = 1.6e-13_r8 * exp( -2280._r8 * itemp(:) )
      rate(:,480) = 3.4e-12_r8 * exp( -1100._r8 * itemp(:) )
      rate(:,482) = 2.6e-11_r8 * exp( 330._r8 * itemp(:) )
      rate(:,485) = 1.7e-12_r8 * exp( -710._r8 * itemp(:) )
      rate(:,511) = 2.54e-11_r8 * exp( 410._r8 * itemp(:) )

      itemp(:) = 300._r8 * itemp(:)
 
      n = ncol*pver

      ko(:) = 5.3e-32_r8 * itemp(:)**1.8_r8
      kinf(:) = 9.5e-11_r8 * itemp(:)**(-0.4_r8)
      call jpl( rate(:,139), m, 0.6_r8, ko, kinf, n )

      ko(:) = 6.9e-31_r8 * itemp(:)**1._r8
      kinf(:) = 2.6e-11_r8
      call jpl( rate(:,149), m, 0.6_r8, ko, kinf, n )

      ko(:) = 3.4e-31_r8 * itemp(:)**1.6_r8
      kinf(:) = 2.3e-11_r8 * itemp(:)**0.2_r8
      call jpl( rate(:,159), m, 0.6_r8, ko, kinf, n )

      ko(:) = 9.1e-32_r8 * itemp(:)**1.5_r8
      kinf(:) = 3e-11_r8
      call jpl( rate(:,167), m, 0.6_r8, ko, kinf, n )

      ko(:) = 1.9e-31_r8 * itemp(:)**3.4_r8
      kinf(:) = 4e-12_r8 * itemp(:)**0.3_r8
      call jpl( rate(:,170), m, 0.6_r8, ko, kinf, n )

      ko(:) = 2.4e-30_r8 * itemp(:)**3._r8
      kinf(:) = 1.6e-12_r8 * itemp(:)**(-0.1_r8)
      call jpl( rate(:,171), m, 0.6_r8, ko, kinf, n )

      ko(:) = 1.8e-30_r8 * itemp(:)**3._r8
      kinf(:) = 2.8e-11_r8
      call jpl( rate(:,172), m, 0.6_r8, ko, kinf, n )

      ko(:) = 1.8e-31_r8 * itemp(:)**3.4_r8
      kinf(:) = 1.5e-11_r8 * itemp(:)**1.9_r8
      call jpl( rate(:,190), m, 0.6_r8, ko, kinf, n )

      ko(:) = 1.9e-32_r8 * itemp(:)**3.6_r8
      kinf(:) = 3.7e-12_r8 * itemp(:)**1.6_r8
      call jpl( rate(:,210), m, 0.6_r8, ko, kinf, n )

      ko(:) = 5.5e-31_r8 * itemp(:)**3.1_r8
      kinf(:) = 6.6e-12_r8 * itemp(:)**2.9_r8
      call jpl( rate(:,221), m, 0.6_r8, ko, kinf, n )

      ko(:) = 6.1e-33_r8 * itemp(:)**1.5_r8
      kinf(:) = 9.8e-15_r8 * itemp(:)**(-4.6_r8)
      call jpl( rate(:,269), m, 0.6_r8, ko, kinf, n )

      ko(:) = 5.3e-30_r8 * itemp(:)**2.4_r8
      kinf(:) = 2.2e-10_r8 * itemp(:)**0.7_r8
      call jpl( rate(:,279), m, 0.6_r8, ko, kinf, n )

      ko(:) = 5.5e-30_r8
      kinf(:) = 8.3e-13_r8 * itemp(:)**(-2._r8)
      call jpl( rate(:,280), m, 0.6_r8, ko, kinf, n )

      ko(:) = 1.6e-29_r8 * itemp(:)**3.3_r8
      kinf(:) = 3.1e-10_r8 * itemp(:)
      call jpl( rate(:,281), m, 0.6_r8, ko, kinf, n )

      ko(:) = 1.1e-28_r8 * itemp(:)**3.5_r8
      kinf(:) = 8.5e-12_r8 * itemp(:)**1.75_r8
      call jpl( rate(:,308), m, 0.6_r8, ko, kinf, n )

      ko(:) = 7.3e-29_r8 * itemp(:)**4.1_r8
      kinf(:) = 9.5e-12_r8 * itemp(:)**1.6_r8
      call jpl( rate(:,309), m, 0.6_r8, ko, kinf, n )

      ko(:) = 4.7e-27_r8 * itemp(:)**4._r8
      kinf(:) = 2.6e-11_r8 * itemp(:)**1.3_r8
      call jpl( rate(:,331), m, 0.6_r8, ko, kinf, n )

      ko(:) = 8e-27_r8 * itemp(:)**3.5_r8
      kinf(:) = 3e-11_r8
      call jpl( rate(:,357), m, 0.6_r8, ko, kinf, n )

      ko(:) = 9.7e-29_r8 * itemp(:)**5.6_r8
      kinf(:) = 9.3e-12_r8 * itemp(:)**1.5_r8
      call jpl( rate(:,360), m, 0.6_r8, ko, kinf, n )

      ko(:) = 9.7e-29_r8 * itemp(:)**5.6_r8
      kinf(:) = 9.3e-12_r8 * itemp(:)**1.5_r8
      call jpl( rate(:,418), m, 0.6_r8, ko, kinf, n )

      ko(:) = 9.7e-29_r8 * itemp(:)**5.6_r8
      kinf(:) = 9.3e-12_r8 * itemp(:)**1.5_r8
      call jpl( rate(:,421), m, 0.6_r8, ko, kinf, n )

      ko(:) = 9.7e-29_r8 * itemp(:)**5.6_r8
      kinf(:) = 9.3e-12_r8 * itemp(:)**1.5_r8
      call jpl( rate(:,424), m, 0.6_r8, ko, kinf, n )

      ko(:) = 9.7e-29_r8 * itemp(:)**5.6_r8
      kinf(:) = 9.3e-12_r8 * itemp(:)**1.5_r8
      call jpl( rate(:,431), m, 0.6_r8, ko, kinf, n )

      ko(:) = 2.9e-31_r8 * itemp(:)**4.1_r8
      kinf(:) = 1.7e-12_r8 * itemp(:)**(-0.2_r8)
      call jpl( rate(:,473), m, 0.6_r8, ko, kinf, n )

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

      rate(:n,136) = 6.9e-12_r8
 
      do k = 1,kbot
        offset = (k-1)*ncol
        itemp(offset+1:offset+ncol) = 1._r8 / temp(:ncol,k)
      end do

      rate(:n,127) = 2.15e-11_r8 * exp( 110._r8 * itemp(:) )
      rate(:n,131) = 8e-12_r8 * exp( -2060._r8 * itemp(:) )
      exp_fac(:) = exp( 200._r8 * itemp(:) )
      rate(:n,140) = 3e-11_r8 * exp_fac(:)
      rate(:n,157) = 5.3e-12_r8 * exp_fac(:)
      rate(:n,141) = 1e-14_r8 * exp( -490._r8 * itemp(:) )
      rate(:n,142) = 1.4e-10_r8 * exp( -470._r8 * itemp(:) )
      rate(:n,145) = 4.8e-11_r8 * exp( 250._r8 * itemp(:) )
      rate(:n,146) = 1.8e-11_r8 * exp( 180._r8 * itemp(:) )
      rate(:n,147) = 1.7e-12_r8 * exp( -940._r8 * itemp(:) )
      rate(:n,152) = 2e-11_r8 * exp( 165._r8 * itemp(:) )
      rate(:n,156) = 3.3e-12_r8 * exp( -3150._r8 * itemp(:) )
      rate(:n,165) = 3.44e-12_r8 * exp( 260._r8 * itemp(:) )
      rate(:n,166) = 3e-12_r8 * exp( -1500._r8 * itemp(:) )

      itemp(:) = 300._r8 * itemp(:)

      ko(:) = 5.3e-32_r8 * itemp(:)**1.8_r8
      kinf(:) = 9.5e-11_r8 * itemp(:)**(-0.4_r8)
      call jpl( wrk, m, 0.6_r8, ko, kinf, n )
      rate(:n,139) = wrk(:)
























      end subroutine setrxt_hrates

      end module mo_setrxt
