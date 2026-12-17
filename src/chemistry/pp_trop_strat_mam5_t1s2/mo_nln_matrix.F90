      module mo_nln_matrix
      use shr_kind_mod, only : r8 => shr_kind_r8
      use chem_mods, only: veclen
      private
      public :: nlnmat
      contains
      subroutine nlnmat01( avec_len, mat, y, rxt )
      use chem_mods, only : gas_pcnst, rxntot, nzcnt
      implicit none
!----------------------------------------------
! ... dummy arguments
!----------------------------------------------
      integer, intent(in) :: avec_len
      real(r8), intent(in) :: y(veclen,gas_pcnst)
      real(r8), intent(in) :: rxt(veclen,rxntot)
      real(r8), intent(inout) :: mat(veclen,nzcnt)
!----------------------------------------------
! ... local variables
!----------------------------------------------
      integer :: k
!----------------------------------------------
! ... complete matrix entries implicit species
!----------------------------------------------
      do k = 1,avec_len
         mat(k,776) = -(rxt(k,373)*y(k,221))
         mat(k,1713) = -rxt(k,373)*y(k,1)
         mat(k,2249) = rxt(k,376)*y(k,193) + rxt(k,322)*y(k,198)
         mat(k,916) = rxt(k,376)*y(k,123)
         mat(k,1153) = rxt(k,322)*y(k,123)
         mat(k,624) = -(rxt(k,377)*y(k,221))
         mat(k,1699) = -rxt(k,377)*y(k,2)
         mat(k,914) = rxt(k,374)*y(k,207)
         mat(k,1861) = rxt(k,374)*y(k,193)
         mat(k,894) = -(rxt(k,456)*y(k,125) + rxt(k,457)*y(k,137) + rxt(k,458) &
                      *y(k,221))
         mat(k,1963) = -rxt(k,456)*y(k,5)
         mat(k,2084) = -rxt(k,457)*y(k,5)
         mat(k,1725) = -rxt(k,458)*y(k,5)
         mat(k,169) = -(rxt(k,415)*y(k,221))
         mat(k,1632) = -rxt(k,415)*y(k,6)
         mat(k,417) = -(rxt(k,418)*y(k,221))
         mat(k,1672) = -rxt(k,418)*y(k,7)
         mat(k,496) = rxt(k,416)*y(k,207)
         mat(k,1844) = rxt(k,416)*y(k,195)
         mat(k,170) = .120_r8*rxt(k,415)*y(k,221)
         mat(k,1633) = .120_r8*rxt(k,415)*y(k,6)
         mat(k,892) = .100_r8*rxt(k,457)*y(k,137)
         mat(k,952) = .100_r8*rxt(k,460)*y(k,137)
         mat(k,2074) = .100_r8*rxt(k,457)*y(k,5) + .100_r8*rxt(k,460)*y(k,109)
         mat(k,2229) = .500_r8*rxt(k,417)*y(k,195) + .200_r8*rxt(k,444)*y(k,227) &
                      + .060_r8*rxt(k,450)*y(k,230)
         mat(k,497) = .500_r8*rxt(k,417)*y(k,123)
         mat(k,708) = .200_r8*rxt(k,444)*y(k,123)
         mat(k,732) = .060_r8*rxt(k,450)*y(k,123)
         mat(k,2223) = .200_r8*rxt(k,444)*y(k,227) + .200_r8*rxt(k,450)*y(k,230)
         mat(k,707) = .200_r8*rxt(k,444)*y(k,123)
         mat(k,730) = .200_r8*rxt(k,450)*y(k,123)
         mat(k,2239) = .200_r8*rxt(k,444)*y(k,227) + .150_r8*rxt(k,450)*y(k,230)
         mat(k,709) = .200_r8*rxt(k,444)*y(k,123)
         mat(k,733) = .150_r8*rxt(k,450)*y(k,123)
         mat(k,2224) = .210_r8*rxt(k,450)*y(k,230)
         mat(k,731) = .210_r8*rxt(k,450)*y(k,123)
         mat(k,228) = -(rxt(k,378)*y(k,221))
         mat(k,1643) = -rxt(k,378)*y(k,14)
         mat(k,891) = .050_r8*rxt(k,457)*y(k,137)
         mat(k,951) = .050_r8*rxt(k,460)*y(k,137)
         mat(k,2073) = .050_r8*rxt(k,457)*y(k,5) + .050_r8*rxt(k,460)*y(k,109)
         mat(k,351) = -(rxt(k,344)*y(k,125) + rxt(k,345)*y(k,221))
         mat(k,1957) = -rxt(k,344)*y(k,15)
         mat(k,1663) = -rxt(k,345)*y(k,15)
         mat(k,1444) = -(rxt(k,223)*y(k,41) + rxt(k,224)*y(k,207) + rxt(k,225) &
                      *y(k,137))
         mat(k,1933) = -rxt(k,223)*y(k,16)
         mat(k,1907) = -rxt(k,224)*y(k,16)
         mat(k,2112) = -rxt(k,225)*y(k,16)
         mat(k,2020) = 4.000_r8*rxt(k,226)*y(k,18) + (rxt(k,227)+rxt(k,228))*y(k,58) &
                      + rxt(k,231)*y(k,123) + rxt(k,234)*y(k,133) + rxt(k,486) &
                      *y(k,153) + rxt(k,235)*y(k,221)
         mat(k,143) = rxt(k,213)*y(k,220)
         mat(k,149) = rxt(k,239)*y(k,220)
         mat(k,483) = 2.000_r8*rxt(k,250)*y(k,55) + 2.000_r8*rxt(k,262)*y(k,220) &
                      + 2.000_r8*rxt(k,251)*y(k,221)
         mat(k,587) = rxt(k,252)*y(k,55) + rxt(k,263)*y(k,220) + rxt(k,253)*y(k,221)
         mat(k,412) = 3.000_r8*rxt(k,257)*y(k,55) + 3.000_r8*rxt(k,240)*y(k,220) &
                      + 3.000_r8*rxt(k,258)*y(k,221)
         mat(k,1799) = 2.000_r8*rxt(k,250)*y(k,40) + rxt(k,252)*y(k,42) &
                      + 3.000_r8*rxt(k,257)*y(k,54)
         mat(k,1517) = (rxt(k,227)+rxt(k,228))*y(k,18)
         mat(k,107) = 2.000_r8*rxt(k,241)*y(k,220)
         mat(k,814) = rxt(k,236)*y(k,133) + rxt(k,242)*y(k,220) + rxt(k,237)*y(k,221)
         mat(k,2282) = rxt(k,231)*y(k,18)
         mat(k,1550) = rxt(k,234)*y(k,18) + rxt(k,236)*y(k,80)
         mat(k,1429) = rxt(k,486)*y(k,18)
         mat(k,1593) = rxt(k,213)*y(k,33) + rxt(k,239)*y(k,34) + 2.000_r8*rxt(k,262) &
                      *y(k,40) + rxt(k,263)*y(k,42) + 3.000_r8*rxt(k,240)*y(k,54) &
                      + 2.000_r8*rxt(k,241)*y(k,77) + rxt(k,242)*y(k,80)
         mat(k,1758) = rxt(k,235)*y(k,18) + 2.000_r8*rxt(k,251)*y(k,40) + rxt(k,253) &
                      *y(k,42) + 3.000_r8*rxt(k,258)*y(k,54) + rxt(k,237)*y(k,80)
         mat(k,2014) = rxt(k,229)*y(k,58)
         mat(k,1511) = rxt(k,229)*y(k,18)
         mat(k,2186) = (rxt(k,547)+rxt(k,552))*y(k,90)
         mat(k,755) = (rxt(k,547)+rxt(k,552))*y(k,84)
         mat(k,2031) = -(4._r8*rxt(k,226)*y(k,18) + (rxt(k,227) + rxt(k,228) + rxt(k,229) &
                      ) * y(k,58) + rxt(k,230)*y(k,207) + rxt(k,231)*y(k,123) &
                      + rxt(k,232)*y(k,124) + rxt(k,234)*y(k,133) + rxt(k,235) &
                      *y(k,221) + rxt(k,486)*y(k,153))
         mat(k,1528) = -(rxt(k,227) + rxt(k,228) + rxt(k,229)) * y(k,18)
         mat(k,1919) = -rxt(k,230)*y(k,18)
         mat(k,2294) = -rxt(k,231)*y(k,18)
         mat(k,2339) = -rxt(k,232)*y(k,18)
         mat(k,1562) = -rxt(k,234)*y(k,18)
         mat(k,1770) = -rxt(k,235)*y(k,18)
         mat(k,1436) = -rxt(k,486)*y(k,18)
         mat(k,1451) = rxt(k,225)*y(k,137)
         mat(k,563) = rxt(k,233)*y(k,133)
         mat(k,819) = rxt(k,243)*y(k,220)
         mat(k,761) = rxt(k,238)*y(k,133)
         mat(k,1562) = mat(k,1562) + rxt(k,233)*y(k,19) + rxt(k,238)*y(k,90)
         mat(k,2124) = rxt(k,225)*y(k,16)
         mat(k,1605) = rxt(k,243)*y(k,80)
         mat(k,557) = -(rxt(k,233)*y(k,133))
         mat(k,1539) = -rxt(k,233)*y(k,19)
         mat(k,2016) = rxt(k,232)*y(k,124)
         mat(k,2310) = rxt(k,232)*y(k,18)
         mat(k,240) = -(rxt(k,419)*y(k,221))
         mat(k,1646) = -rxt(k,419)*y(k,21)
         mat(k,2222) = rxt(k,422)*y(k,197)
         mat(k,435) = rxt(k,422)*y(k,123)
         mat(k,338) = -(rxt(k,421)*y(k,221))
         mat(k,1660) = -rxt(k,421)*y(k,22)
         mat(k,436) = rxt(k,420)*y(k,207)
         mat(k,1837) = rxt(k,420)*y(k,197)
         mat(k,287) = -(rxt(k,290)*y(k,55) + rxt(k,291)*y(k,221))
         mat(k,1779) = -rxt(k,290)*y(k,23)
         mat(k,1653) = -rxt(k,291)*y(k,23)
         mat(k,549) = -(rxt(k,292)*y(k,55) + rxt(k,293)*y(k,137) + rxt(k,319)*y(k,221))
         mat(k,1784) = -rxt(k,292)*y(k,24)
         mat(k,2076) = -rxt(k,293)*y(k,24)
         mat(k,1690) = -rxt(k,319)*y(k,24)
         mat(k,267) = -(rxt(k,298)*y(k,221))
         mat(k,1651) = -rxt(k,298)*y(k,25)
         mat(k,1151) = .800_r8*rxt(k,294)*y(k,198) + .200_r8*rxt(k,295)*y(k,202)
         mat(k,2132) = .200_r8*rxt(k,295)*y(k,198)
         mat(k,346) = -(rxt(k,299)*y(k,221))
         mat(k,1662) = -rxt(k,299)*y(k,26)
         mat(k,1152) = rxt(k,296)*y(k,207)
         mat(k,1838) = rxt(k,296)*y(k,198)
         mat(k,293) = -(rxt(k,300)*y(k,55) + rxt(k,301)*y(k,221))
         mat(k,1780) = -rxt(k,300)*y(k,27)
         mat(k,1654) = -rxt(k,301)*y(k,27)
         mat(k,1058) = -(rxt(k,324)*y(k,125) + rxt(k,325)*y(k,137) + rxt(k,342) &
                      *y(k,221))
         mat(k,1974) = -rxt(k,324)*y(k,28)
         mat(k,2094) = -rxt(k,325)*y(k,28)
         mat(k,1737) = -rxt(k,342)*y(k,28)
         mat(k,834) = .130_r8*rxt(k,402)*y(k,137)
         mat(k,2094) = mat(k,2094) + .130_r8*rxt(k,402)*y(k,97)
         mat(k,399) = -(rxt(k,329)*y(k,221))
         mat(k,1669) = -rxt(k,329)*y(k,29)
         mat(k,801) = rxt(k,327)*y(k,207)
         mat(k,1842) = rxt(k,327)*y(k,199)
         mat(k,109) = -(rxt(k,330)*y(k,221))
         mat(k,1629) = -rxt(k,330)*y(k,30)
         mat(k,271) = -(rxt(k,425)*y(k,221))
         mat(k,1652) = -rxt(k,425)*y(k,31)
         mat(k,615) = rxt(k,423)*y(k,207)
         mat(k,1833) = rxt(k,423)*y(k,200)
         mat(k,99) = -(rxt(k,212)*y(k,220))
         mat(k,1570) = -rxt(k,212)*y(k,32)
         mat(k,141) = -(rxt(k,213)*y(k,220))
         mat(k,1575) = -rxt(k,213)*y(k,33)
         mat(k,146) = -(rxt(k,239)*y(k,220))
         mat(k,1576) = -rxt(k,239)*y(k,34)
         mat(k,113) = -(rxt(k,214)*y(k,220))
         mat(k,1572) = -rxt(k,214)*y(k,35)
         mat(k,151) = -(rxt(k,215)*y(k,220))
         mat(k,1577) = -rxt(k,215)*y(k,36)
         mat(k,117) = -(rxt(k,216)*y(k,220))
         mat(k,1573) = -rxt(k,216)*y(k,37)
         mat(k,156) = -(rxt(k,217)*y(k,220))
         mat(k,1578) = -rxt(k,217)*y(k,38)
         mat(k,121) = -(rxt(k,218)*y(k,220))
         mat(k,1574) = -rxt(k,218)*y(k,39)
         mat(k,482) = -(rxt(k,250)*y(k,55) + rxt(k,251)*y(k,221) + rxt(k,262)*y(k,220))
         mat(k,1783) = -rxt(k,250)*y(k,40)
         mat(k,1681) = -rxt(k,251)*y(k,40)
         mat(k,1588) = -rxt(k,262)*y(k,40)
         mat(k,1942) = -(rxt(k,187)*y(k,55) + rxt(k,223)*y(k,16) + rxt(k,267)*y(k,207) &
                      + rxt(k,268)*y(k,125) + rxt(k,269)*y(k,133) + rxt(k,270) &
                      *y(k,221))
         mat(k,1809) = -rxt(k,187)*y(k,41)
         mat(k,1450) = -rxt(k,223)*y(k,41)
         mat(k,1917) = -rxt(k,267)*y(k,41)
         mat(k,2004) = -rxt(k,268)*y(k,41)
         mat(k,1560) = -rxt(k,269)*y(k,41)
         mat(k,1768) = -rxt(k,270)*y(k,41)
         mat(k,783) = .400_r8*rxt(k,373)*y(k,221)
         mat(k,909) = .340_r8*rxt(k,457)*y(k,137)
         mat(k,356) = .500_r8*rxt(k,344)*y(k,125)
         mat(k,555) = rxt(k,293)*y(k,137)
         mat(k,1068) = .500_r8*rxt(k,325)*y(k,137)
         mat(k,606) = .500_r8*rxt(k,311)*y(k,221)
         mat(k,800) = rxt(k,277)*y(k,221)
         mat(k,408) = .300_r8*rxt(k,278)*y(k,221)
         mat(k,1468) = (rxt(k,286)+rxt(k,287))*y(k,220)
         mat(k,1526) = rxt(k,194)*y(k,202)
         mat(k,1136) = .800_r8*rxt(k,316)*y(k,221)
         mat(k,844) = .910_r8*rxt(k,402)*y(k,137)
         mat(k,580) = .300_r8*rxt(k,393)*y(k,221)
         mat(k,1216) = .800_r8*rxt(k,397)*y(k,202)
         mat(k,1233) = .120_r8*rxt(k,355)*y(k,137)
         mat(k,971) = .340_r8*rxt(k,460)*y(k,137)
         mat(k,1363) = .600_r8*rxt(k,369)*y(k,137)
         mat(k,2292) = .100_r8*rxt(k,375)*y(k,193) + rxt(k,274)*y(k,202) &
                      + .500_r8*rxt(k,346)*y(k,204) + .500_r8*rxt(k,313)*y(k,206) &
                      + .920_r8*rxt(k,385)*y(k,209) + .250_r8*rxt(k,353)*y(k,213) &
                      + rxt(k,362)*y(k,215) + rxt(k,336)*y(k,223) + rxt(k,340) &
                      *y(k,224) + .340_r8*rxt(k,469)*y(k,225) + .320_r8*rxt(k,474) &
                      *y(k,226) + .250_r8*rxt(k,410)*y(k,229)
         mat(k,2004) = mat(k,2004) + .500_r8*rxt(k,344)*y(k,15) + rxt(k,275)*y(k,202) &
                      + rxt(k,386)*y(k,209) + .250_r8*rxt(k,352)*y(k,213) + rxt(k,363) &
                      *y(k,215)
         mat(k,2122) = .340_r8*rxt(k,457)*y(k,5) + rxt(k,293)*y(k,24) &
                      + .500_r8*rxt(k,325)*y(k,28) + .910_r8*rxt(k,402)*y(k,97) &
                      + .120_r8*rxt(k,355)*y(k,104) + .340_r8*rxt(k,460)*y(k,109) &
                      + .600_r8*rxt(k,369)*y(k,110)
         mat(k,537) = rxt(k,318)*y(k,221)
         mat(k,1044) = .680_r8*rxt(k,478)*y(k,221)
         mat(k,924) = .100_r8*rxt(k,375)*y(k,123)
         mat(k,1165) = .700_r8*rxt(k,295)*y(k,202)
         mat(k,807) = rxt(k,326)*y(k,202)
         mat(k,1417) = rxt(k,306)*y(k,202) + rxt(k,382)*y(k,209) + .250_r8*rxt(k,349) &
                      *y(k,213) + rxt(k,358)*y(k,215) + .250_r8*rxt(k,407)*y(k,229)
         mat(k,2175) = rxt(k,194)*y(k,58) + .800_r8*rxt(k,397)*y(k,100) + rxt(k,274) &
                      *y(k,123) + rxt(k,275)*y(k,125) + .700_r8*rxt(k,295)*y(k,198) &
                      + rxt(k,326)*y(k,199) + rxt(k,306)*y(k,201) + ( &
                      + 4.000_r8*rxt(k,271)+2.000_r8*rxt(k,272))*y(k,202) &
                      + 1.500_r8*rxt(k,383)*y(k,209) + .750_r8*rxt(k,388)*y(k,210) &
                      + .880_r8*rxt(k,350)*y(k,213) + 2.000_r8*rxt(k,359)*y(k,215) &
                      + .750_r8*rxt(k,462)*y(k,219) + .890_r8*rxt(k,276)*y(k,221) &
                      + .800_r8*rxt(k,338)*y(k,224) + .930_r8*rxt(k,467)*y(k,225) &
                      + .950_r8*rxt(k,472)*y(k,226) + .800_r8*rxt(k,408)*y(k,229)
         mat(k,570) = .500_r8*rxt(k,346)*y(k,123)
         mat(k,770) = .500_r8*rxt(k,313)*y(k,123)
         mat(k,1917) = mat(k,1917) + .450_r8*rxt(k,360)*y(k,215) + .150_r8*rxt(k,339) &
                      *y(k,224)
         mat(k,1282) = .920_r8*rxt(k,385)*y(k,123) + rxt(k,386)*y(k,125) + rxt(k,382) &
                      *y(k,201) + 1.500_r8*rxt(k,383)*y(k,202)
         mat(k,1317) = .750_r8*rxt(k,388)*y(k,202)
         mat(k,1340) = .250_r8*rxt(k,353)*y(k,123) + .250_r8*rxt(k,352)*y(k,125) &
                      + .250_r8*rxt(k,349)*y(k,201) + .880_r8*rxt(k,350)*y(k,202)
         mat(k,1384) = rxt(k,362)*y(k,123) + rxt(k,363)*y(k,125) + rxt(k,358)*y(k,201) &
                      + 2.000_r8*rxt(k,359)*y(k,202) + .450_r8*rxt(k,360)*y(k,207) &
                      + 4.000_r8*rxt(k,361)*y(k,215)
         mat(k,1031) = .750_r8*rxt(k,462)*y(k,202)
         mat(k,1603) = (rxt(k,286)+rxt(k,287))*y(k,53)
         mat(k,1768) = mat(k,1768) + .400_r8*rxt(k,373)*y(k,1) + .500_r8*rxt(k,311) &
                      *y(k,50) + rxt(k,277)*y(k,51) + .300_r8*rxt(k,278)*y(k,52) &
                      + .800_r8*rxt(k,316)*y(k,73) + .300_r8*rxt(k,393)*y(k,98) &
                      + rxt(k,318)*y(k,142) + .680_r8*rxt(k,478)*y(k,182) &
                      + .890_r8*rxt(k,276)*y(k,202)
         mat(k,792) = rxt(k,336)*y(k,123)
         mat(k,1146) = rxt(k,340)*y(k,123) + .800_r8*rxt(k,338)*y(k,202) &
                      + .150_r8*rxt(k,339)*y(k,207)
         mat(k,1123) = .340_r8*rxt(k,469)*y(k,123) + .930_r8*rxt(k,467)*y(k,202)
         mat(k,986) = .320_r8*rxt(k,474)*y(k,123) + .950_r8*rxt(k,472)*y(k,202)
         mat(k,1191) = .250_r8*rxt(k,410)*y(k,123) + .250_r8*rxt(k,407)*y(k,201) &
                      + .800_r8*rxt(k,408)*y(k,202)
      end do
      end subroutine nlnmat01
      subroutine nlnmat02( avec_len, mat, y, rxt )
      use chem_mods, only : gas_pcnst, rxntot, nzcnt
      implicit none
!----------------------------------------------
! ... dummy arguments
!----------------------------------------------
      integer, intent(in) :: avec_len
      real(r8), intent(in) :: y(veclen,gas_pcnst)
      real(r8), intent(in) :: rxt(veclen,rxntot)
      real(r8), intent(inout) :: mat(veclen,nzcnt)
!----------------------------------------------
! ... local variables
!----------------------------------------------
      integer :: k
!----------------------------------------------
! ... complete matrix entries implicit species
!----------------------------------------------
      do k = 1,avec_len
         mat(k,586) = -(rxt(k,252)*y(k,55) + rxt(k,253)*y(k,221) + rxt(k,263)*y(k,220))
         mat(k,1785) = -rxt(k,252)*y(k,42)
         mat(k,1694) = -rxt(k,253)*y(k,42)
         mat(k,1589) = -rxt(k,263)*y(k,42)
         mat(k,125) = -(rxt(k,254)*y(k,221))
         mat(k,1630) = -rxt(k,254)*y(k,43)
         mat(k,1076) = -(rxt(k,302)*y(k,125) + rxt(k,303)*y(k,221))
         mat(k,1975) = -rxt(k,302)*y(k,44)
         mat(k,1738) = -rxt(k,303)*y(k,44)
         mat(k,778) = .800_r8*rxt(k,373)*y(k,221)
         mat(k,354) = rxt(k,344)*y(k,125)
         mat(k,268) = rxt(k,298)*y(k,221)
         mat(k,347) = .500_r8*rxt(k,299)*y(k,221)
         mat(k,1059) = .500_r8*rxt(k,325)*y(k,137)
         mat(k,1350) = .100_r8*rxt(k,369)*y(k,137)
         mat(k,2264) = .400_r8*rxt(k,375)*y(k,193) + rxt(k,321)*y(k,198) &
                      + .270_r8*rxt(k,328)*y(k,199) + rxt(k,346)*y(k,204) + rxt(k,365) &
                      *y(k,217) + rxt(k,336)*y(k,223)
         mat(k,1975) = mat(k,1975) + rxt(k,344)*y(k,15) + rxt(k,297)*y(k,198)
         mat(k,2095) = .500_r8*rxt(k,325)*y(k,28) + .100_r8*rxt(k,369)*y(k,110)
         mat(k,919) = .400_r8*rxt(k,375)*y(k,123)
         mat(k,1156) = rxt(k,321)*y(k,123) + rxt(k,297)*y(k,125) + 3.200_r8*rxt(k,294) &
                      *y(k,198) + .800_r8*rxt(k,295)*y(k,202)
         mat(k,804) = .270_r8*rxt(k,328)*y(k,123)
         mat(k,2149) = .800_r8*rxt(k,295)*y(k,198)
         mat(k,567) = rxt(k,346)*y(k,123)
         mat(k,1889) = .200_r8*rxt(k,364)*y(k,217)
         mat(k,724) = rxt(k,365)*y(k,123) + .200_r8*rxt(k,364)*y(k,207)
         mat(k,1738) = mat(k,1738) + .800_r8*rxt(k,373)*y(k,1) + rxt(k,298)*y(k,25) &
                      + .500_r8*rxt(k,299)*y(k,26)
         mat(k,788) = rxt(k,336)*y(k,123)
         mat(k,367) = -(rxt(k,255)*y(k,55) + rxt(k,256)*y(k,221))
         mat(k,1781) = -rxt(k,255)*y(k,45)
         mat(k,1665) = -rxt(k,256)*y(k,45)
         mat(k,102) = -(rxt(k,304)*y(k,221))
         mat(k,1628) = -rxt(k,304)*y(k,46)
         mat(k,998) = -(rxt(k,343)*y(k,221))
         mat(k,1732) = -rxt(k,343)*y(k,47)
         mat(k,777) = .800_r8*rxt(k,373)*y(k,221)
         mat(k,899) = .520_r8*rxt(k,457)*y(k,137)
         mat(k,353) = .500_r8*rxt(k,344)*y(k,125)
         mat(k,959) = .520_r8*rxt(k,460)*y(k,137)
         mat(k,2259) = .250_r8*rxt(k,375)*y(k,193) + .820_r8*rxt(k,328)*y(k,199) &
                      + .500_r8*rxt(k,346)*y(k,204) + .270_r8*rxt(k,469)*y(k,225) &
                      + .040_r8*rxt(k,474)*y(k,226)
         mat(k,1969) = .500_r8*rxt(k,344)*y(k,15)
         mat(k,2090) = .520_r8*rxt(k,457)*y(k,5) + .520_r8*rxt(k,460)*y(k,109)
         mat(k,1036) = .500_r8*rxt(k,478)*y(k,221)
         mat(k,918) = .250_r8*rxt(k,375)*y(k,123)
         mat(k,803) = .820_r8*rxt(k,328)*y(k,123) + .820_r8*rxt(k,326)*y(k,202)
         mat(k,2144) = .820_r8*rxt(k,326)*y(k,199) + .150_r8*rxt(k,467)*y(k,225) &
                      + .025_r8*rxt(k,472)*y(k,226)
         mat(k,566) = .500_r8*rxt(k,346)*y(k,123)
         mat(k,1732) = mat(k,1732) + .800_r8*rxt(k,373)*y(k,1) + .500_r8*rxt(k,478) &
                      *y(k,182)
         mat(k,1111) = .270_r8*rxt(k,469)*y(k,123) + .150_r8*rxt(k,467)*y(k,202)
         mat(k,982) = .040_r8*rxt(k,474)*y(k,123) + .025_r8*rxt(k,472)*y(k,202)
         mat(k,1252) = -(rxt(k,331)*y(k,125) + rxt(k,332)*y(k,221))
         mat(k,1986) = -rxt(k,331)*y(k,48)
         mat(k,1750) = -rxt(k,332)*y(k,48)
         mat(k,1103) = rxt(k,333)*y(k,221)
         mat(k,1226) = .880_r8*rxt(k,355)*y(k,137)
         mat(k,1353) = .500_r8*rxt(k,369)*y(k,137)
         mat(k,2275) = .170_r8*rxt(k,428)*y(k,203) + .050_r8*rxt(k,391)*y(k,210) &
                      + .250_r8*rxt(k,353)*y(k,213) + .170_r8*rxt(k,434)*y(k,216) &
                      + .400_r8*rxt(k,444)*y(k,227) + .250_r8*rxt(k,410)*y(k,229) &
                      + .540_r8*rxt(k,450)*y(k,230) + .510_r8*rxt(k,453)*y(k,232)
         mat(k,1986) = mat(k,1986) + .050_r8*rxt(k,392)*y(k,210) + .250_r8*rxt(k,352) &
                      *y(k,213) + .250_r8*rxt(k,411)*y(k,229)
         mat(k,849) = rxt(k,334)*y(k,221)
         mat(k,2104) = .880_r8*rxt(k,355)*y(k,104) + .500_r8*rxt(k,369)*y(k,110)
         mat(k,1405) = .250_r8*rxt(k,349)*y(k,213) + .250_r8*rxt(k,407)*y(k,229)
         mat(k,2159) = .240_r8*rxt(k,350)*y(k,213) + .500_r8*rxt(k,338)*y(k,224) &
                      + .100_r8*rxt(k,408)*y(k,229)
         mat(k,749) = .170_r8*rxt(k,428)*y(k,123) + .070_r8*rxt(k,427)*y(k,207)
         mat(k,1900) = .070_r8*rxt(k,427)*y(k,203) + .070_r8*rxt(k,433)*y(k,216)
         mat(k,1307) = .050_r8*rxt(k,391)*y(k,123) + .050_r8*rxt(k,392)*y(k,125)
         mat(k,1332) = .250_r8*rxt(k,353)*y(k,123) + .250_r8*rxt(k,352)*y(k,125) &
                      + .250_r8*rxt(k,349)*y(k,201) + .240_r8*rxt(k,350)*y(k,202)
         mat(k,872) = .170_r8*rxt(k,434)*y(k,123) + .070_r8*rxt(k,433)*y(k,207)
         mat(k,1750) = mat(k,1750) + rxt(k,333)*y(k,94) + rxt(k,334)*y(k,126)
         mat(k,1142) = .500_r8*rxt(k,338)*y(k,202)
         mat(k,717) = .400_r8*rxt(k,444)*y(k,123)
         mat(k,1186) = .250_r8*rxt(k,410)*y(k,123) + .250_r8*rxt(k,411)*y(k,125) &
                      + .250_r8*rxt(k,407)*y(k,201) + .100_r8*rxt(k,408)*y(k,202)
         mat(k,741) = .540_r8*rxt(k,450)*y(k,123)
         mat(k,508) = .510_r8*rxt(k,453)*y(k,123)
         mat(k,666) = -(rxt(k,310)*y(k,221))
         mat(k,1703) = -rxt(k,310)*y(k,49)
         mat(k,1053) = .120_r8*rxt(k,325)*y(k,137)
         mat(k,2078) = .120_r8*rxt(k,325)*y(k,28)
         mat(k,1395) = .100_r8*rxt(k,306)*y(k,202) + .150_r8*rxt(k,307)*y(k,207)
         mat(k,2137) = .100_r8*rxt(k,306)*y(k,201)
         mat(k,1864) = .150_r8*rxt(k,307)*y(k,201) + .150_r8*rxt(k,360)*y(k,215)
         mat(k,1373) = .150_r8*rxt(k,360)*y(k,207)
         mat(k,602) = -(rxt(k,311)*y(k,221))
         mat(k,1696) = -rxt(k,311)*y(k,50)
         mat(k,1394) = .360_r8*rxt(k,307)*y(k,207)
         mat(k,1859) = .360_r8*rxt(k,307)*y(k,201) + .400_r8*rxt(k,360)*y(k,215)
         mat(k,1372) = .400_r8*rxt(k,360)*y(k,207)
         mat(k,797) = -(rxt(k,277)*y(k,221))
         mat(k,1715) = -rxt(k,277)*y(k,51)
         mat(k,1200) = .200_r8*rxt(k,397)*y(k,202)
         mat(k,1154) = .300_r8*rxt(k,295)*y(k,202)
         mat(k,2138) = .200_r8*rxt(k,397)*y(k,100) + .300_r8*rxt(k,295)*y(k,198) &
                      + 2.000_r8*rxt(k,272)*y(k,202) + .250_r8*rxt(k,383)*y(k,209) &
                      + .250_r8*rxt(k,388)*y(k,210) + .250_r8*rxt(k,350)*y(k,213) &
                      + .250_r8*rxt(k,462)*y(k,219) + .110_r8*rxt(k,276)*y(k,221) &
                      + .500_r8*rxt(k,338)*y(k,224) + .250_r8*rxt(k,467)*y(k,225) &
                      + .250_r8*rxt(k,472)*y(k,226) + .300_r8*rxt(k,408)*y(k,229)
         mat(k,1263) = .250_r8*rxt(k,383)*y(k,202)
         mat(k,1295) = .250_r8*rxt(k,388)*y(k,202)
         mat(k,1326) = .250_r8*rxt(k,350)*y(k,202)
         mat(k,1022) = .250_r8*rxt(k,462)*y(k,202)
         mat(k,1715) = mat(k,1715) + .110_r8*rxt(k,276)*y(k,202)
         mat(k,1139) = .500_r8*rxt(k,338)*y(k,202)
         mat(k,1110) = .250_r8*rxt(k,467)*y(k,202)
         mat(k,979) = .250_r8*rxt(k,472)*y(k,202)
         mat(k,1179) = .300_r8*rxt(k,408)*y(k,202)
         mat(k,405) = -(rxt(k,278)*y(k,221))
         mat(k,1670) = -rxt(k,278)*y(k,52)
         mat(k,2134) = rxt(k,273)*y(k,207)
         mat(k,1843) = rxt(k,273)*y(k,202)
         mat(k,1460) = -(rxt(k,188)*y(k,55) + rxt(k,244)*y(k,72) + rxt(k,279)*y(k,221) &
                      + (rxt(k,285) + rxt(k,286) + rxt(k,287)) * y(k,220))
         mat(k,1800) = -rxt(k,188)*y(k,53)
         mat(k,862) = -rxt(k,244)*y(k,53)
         mat(k,1759) = -rxt(k,279)*y(k,53)
         mat(k,1594) = -(rxt(k,285) + rxt(k,286) + rxt(k,287)) * y(k,53)
         mat(k,1064) = .100_r8*rxt(k,325)*y(k,137)
         mat(k,2113) = .100_r8*rxt(k,325)*y(k,28)
         mat(k,411) = -(rxt(k,240)*y(k,220) + rxt(k,257)*y(k,55) + rxt(k,258)*y(k,221))
         mat(k,1587) = -rxt(k,240)*y(k,54)
         mat(k,1782) = -rxt(k,257)*y(k,54)
         mat(k,1671) = -rxt(k,258)*y(k,54)
         mat(k,1807) = -(rxt(k,187)*y(k,41) + rxt(k,188)*y(k,53) + rxt(k,189)*y(k,76) &
                      + rxt(k,190)*y(k,78) + (rxt(k,191) + rxt(k,192)) * y(k,207) &
                      + rxt(k,193)*y(k,137) + rxt(k,200)*y(k,59) + rxt(k,209)*y(k,91) &
                      + rxt(k,250)*y(k,40) + rxt(k,252)*y(k,42) + rxt(k,255)*y(k,45) &
                      + rxt(k,257)*y(k,54) + rxt(k,300)*y(k,27))
         mat(k,1940) = -rxt(k,187)*y(k,55)
         mat(k,1466) = -rxt(k,188)*y(k,55)
         mat(k,1246) = -rxt(k,189)*y(k,55)
         mat(k,598) = -rxt(k,190)*y(k,55)
         mat(k,1915) = -(rxt(k,191) + rxt(k,192)) * y(k,55)
         mat(k,2120) = -rxt(k,193)*y(k,55)
         mat(k,934) = -rxt(k,200)*y(k,55)
         mat(k,826) = -rxt(k,209)*y(k,55)
         mat(k,486) = -rxt(k,250)*y(k,55)
         mat(k,590) = -rxt(k,252)*y(k,55)
         mat(k,370) = -rxt(k,255)*y(k,55)
         mat(k,415) = -rxt(k,257)*y(k,55)
         mat(k,296) = -rxt(k,300)*y(k,55)
         mat(k,2027) = rxt(k,228)*y(k,58)
         mat(k,101) = 4.000_r8*rxt(k,212)*y(k,220)
         mat(k,145) = rxt(k,213)*y(k,220)
         mat(k,116) = 2.000_r8*rxt(k,214)*y(k,220)
         mat(k,155) = 2.000_r8*rxt(k,215)*y(k,220)
         mat(k,120) = 2.000_r8*rxt(k,216)*y(k,220)
         mat(k,160) = rxt(k,217)*y(k,220)
         mat(k,124) = 2.000_r8*rxt(k,218)*y(k,220)
         mat(k,127) = 3.000_r8*rxt(k,254)*y(k,221)
         mat(k,370) = mat(k,370) + rxt(k,256)*y(k,221)
         mat(k,1524) = rxt(k,228)*y(k,18) + (4.000_r8*rxt(k,195)+2.000_r8*rxt(k,197)) &
                      *y(k,58) + rxt(k,199)*y(k,123) + rxt(k,204)*y(k,133) &
                      + rxt(k,487)*y(k,153) + rxt(k,194)*y(k,202) + rxt(k,205) &
                      *y(k,221)
         mat(k,251) = rxt(k,249)*y(k,220)
         mat(k,247) = rxt(k,264)*y(k,220) + rxt(k,259)*y(k,221)
         mat(k,257) = rxt(k,265)*y(k,220) + rxt(k,260)*y(k,221)
         mat(k,310) = rxt(k,266)*y(k,220) + rxt(k,261)*y(k,221)
         mat(k,2197) = rxt(k,207)*y(k,133) + rxt(k,219)*y(k,220) + rxt(k,208)*y(k,221)
         mat(k,2290) = rxt(k,199)*y(k,58)
         mat(k,1558) = rxt(k,204)*y(k,58) + rxt(k,207)*y(k,84)
         mat(k,1434) = rxt(k,487)*y(k,58)
         mat(k,2173) = rxt(k,194)*y(k,58)
         mat(k,1601) = 4.000_r8*rxt(k,212)*y(k,32) + rxt(k,213)*y(k,33) &
                      + 2.000_r8*rxt(k,214)*y(k,35) + 2.000_r8*rxt(k,215)*y(k,36) &
                      + 2.000_r8*rxt(k,216)*y(k,37) + rxt(k,217)*y(k,38) &
                      + 2.000_r8*rxt(k,218)*y(k,39) + rxt(k,249)*y(k,64) + rxt(k,264) &
                      *y(k,81) + rxt(k,265)*y(k,82) + rxt(k,266)*y(k,83) + rxt(k,219) &
                      *y(k,84)
         mat(k,1766) = 3.000_r8*rxt(k,254)*y(k,43) + rxt(k,256)*y(k,45) + rxt(k,205) &
                      *y(k,58) + rxt(k,259)*y(k,81) + rxt(k,260)*y(k,82) + rxt(k,261) &
                      *y(k,83) + rxt(k,208)*y(k,84)
         mat(k,1778) = rxt(k,200)*y(k,59)
         mat(k,1510) = 2.000_r8*rxt(k,196)*y(k,58)
         mat(k,927) = rxt(k,200)*y(k,55) + (rxt(k,545)+rxt(k,550)+rxt(k,555))*y(k,84)
         mat(k,2185) = (rxt(k,545)+rxt(k,550)+rxt(k,555))*y(k,59) + (rxt(k,540) &
                       +rxt(k,546)+rxt(k,551))*y(k,91)
         mat(k,821) = (rxt(k,540)+rxt(k,546)+rxt(k,551))*y(k,84)
         mat(k,1509) = 2.000_r8*rxt(k,221)*y(k,58)
         mat(k,1520) = -(rxt(k,194)*y(k,202) + (4._r8*rxt(k,195) + 4._r8*rxt(k,196) &
                      + 4._r8*rxt(k,197) + 4._r8*rxt(k,221)) * y(k,58) + rxt(k,198) &
                      *y(k,207) + rxt(k,199)*y(k,123) + rxt(k,201)*y(k,124) + rxt(k,204) &
                      *y(k,133) + (rxt(k,205) + rxt(k,206)) * y(k,221) + (rxt(k,227) &
                      + rxt(k,228) + rxt(k,229)) * y(k,18) + rxt(k,487)*y(k,153))
         mat(k,2169) = -rxt(k,194)*y(k,58)
         mat(k,1911) = -rxt(k,198)*y(k,58)
         mat(k,2286) = -rxt(k,199)*y(k,58)
         mat(k,2331) = -rxt(k,201)*y(k,58)
         mat(k,1554) = -rxt(k,204)*y(k,58)
         mat(k,1762) = -(rxt(k,205) + rxt(k,206)) * y(k,58)
         mat(k,2023) = -(rxt(k,227) + rxt(k,228) + rxt(k,229)) * y(k,58)
         mat(k,1431) = -rxt(k,487)*y(k,58)
         mat(k,1803) = rxt(k,209)*y(k,91) + rxt(k,193)*y(k,137) + rxt(k,192)*y(k,207)
         mat(k,931) = rxt(k,202)*y(k,133)
         mat(k,2193) = rxt(k,220)*y(k,220)
         mat(k,823) = rxt(k,209)*y(k,55) + rxt(k,210)*y(k,133) + rxt(k,211)*y(k,221)
         mat(k,1554) = mat(k,1554) + rxt(k,202)*y(k,59) + rxt(k,210)*y(k,91)
         mat(k,2116) = rxt(k,193)*y(k,55)
         mat(k,330) = rxt(k,492)*y(k,153)
         mat(k,1431) = mat(k,1431) + rxt(k,492)*y(k,139)
         mat(k,1911) = mat(k,1911) + rxt(k,192)*y(k,55)
         mat(k,1597) = rxt(k,220)*y(k,84)
         mat(k,1762) = mat(k,1762) + rxt(k,211)*y(k,91)
      end do
      end subroutine nlnmat02
      subroutine nlnmat03( avec_len, mat, y, rxt )
      use chem_mods, only : gas_pcnst, rxntot, nzcnt
      implicit none
!----------------------------------------------
! ... dummy arguments
!----------------------------------------------
      integer, intent(in) :: avec_len
      real(r8), intent(in) :: y(veclen,gas_pcnst)
      real(r8), intent(in) :: rxt(veclen,rxntot)
      real(r8), intent(inout) :: mat(veclen,nzcnt)
!----------------------------------------------
! ... local variables
!----------------------------------------------
      integer :: k
!----------------------------------------------
! ... complete matrix entries implicit species
!----------------------------------------------
      do k = 1,avec_len
         mat(k,929) = -(rxt(k,200)*y(k,55) + rxt(k,202)*y(k,133) + rxt(k,203)*y(k,221) &
                      + (rxt(k,545) + rxt(k,550) + rxt(k,555)) * y(k,84))
         mat(k,1790) = -rxt(k,200)*y(k,59)
         mat(k,1546) = -rxt(k,202)*y(k,59)
         mat(k,1727) = -rxt(k,203)*y(k,59)
         mat(k,2189) = -(rxt(k,545) + rxt(k,550) + rxt(k,555)) * y(k,59)
         mat(k,1515) = rxt(k,201)*y(k,124)
         mat(k,2318) = rxt(k,201)*y(k,58)
         mat(k,1173) = -(rxt(k,289)*y(k,221))
         mat(k,1745) = -rxt(k,289)*y(k,61)
         mat(k,904) = .230_r8*rxt(k,457)*y(k,137)
         mat(k,1443) = rxt(k,223)*y(k,41)
         mat(k,290) = .350_r8*rxt(k,291)*y(k,221)
         mat(k,552) = .630_r8*rxt(k,293)*y(k,137)
         mat(k,1061) = .560_r8*rxt(k,325)*y(k,137)
         mat(k,1931) = rxt(k,223)*y(k,16) + rxt(k,187)*y(k,55) + rxt(k,268)*y(k,125) &
                      + rxt(k,269)*y(k,133) + rxt(k,270)*y(k,221)
         mat(k,368) = rxt(k,255)*y(k,55)
         mat(k,1251) = rxt(k,331)*y(k,125) + rxt(k,332)*y(k,221)
         mat(k,1795) = rxt(k,187)*y(k,41) + rxt(k,255)*y(k,45)
         mat(k,942) = rxt(k,317)*y(k,221)
         mat(k,835) = .620_r8*rxt(k,402)*y(k,137)
         mat(k,1224) = .650_r8*rxt(k,355)*y(k,137)
         mat(k,470) = .250_r8*rxt(k,368)*y(k,221)
         mat(k,966) = .230_r8*rxt(k,460)*y(k,137)
         mat(k,1352) = .560_r8*rxt(k,369)*y(k,137)
         mat(k,2271) = .170_r8*rxt(k,428)*y(k,203) + .220_r8*rxt(k,353)*y(k,213) &
                      + .400_r8*rxt(k,431)*y(k,214) + .350_r8*rxt(k,434)*y(k,216) &
                      + .225_r8*rxt(k,469)*y(k,225) + .250_r8*rxt(k,410)*y(k,229)
         mat(k,1982) = rxt(k,268)*y(k,41) + rxt(k,331)*y(k,48) + .220_r8*rxt(k,352) &
                      *y(k,213) + .500_r8*rxt(k,411)*y(k,229)
         mat(k,1547) = rxt(k,269)*y(k,41) + rxt(k,481)*y(k,140)
         mat(k,2101) = .230_r8*rxt(k,457)*y(k,5) + .630_r8*rxt(k,293)*y(k,24) &
                      + .560_r8*rxt(k,325)*y(k,28) + .620_r8*rxt(k,402)*y(k,97) &
                      + .650_r8*rxt(k,355)*y(k,104) + .230_r8*rxt(k,460)*y(k,109) &
                      + .560_r8*rxt(k,369)*y(k,110)
         mat(k,362) = rxt(k,481)*y(k,133) + rxt(k,482)*y(k,221)
         mat(k,1040) = .700_r8*rxt(k,478)*y(k,221)
         mat(k,1401) = .220_r8*rxt(k,349)*y(k,213) + .250_r8*rxt(k,407)*y(k,229)
         mat(k,2155) = .110_r8*rxt(k,350)*y(k,213) + .125_r8*rxt(k,467)*y(k,225) &
                      + .200_r8*rxt(k,408)*y(k,229)
         mat(k,748) = .170_r8*rxt(k,428)*y(k,123) + .070_r8*rxt(k,427)*y(k,207)
         mat(k,1895) = .070_r8*rxt(k,427)*y(k,203) + .160_r8*rxt(k,430)*y(k,214) &
                      + .140_r8*rxt(k,433)*y(k,216)
         mat(k,1331) = .220_r8*rxt(k,353)*y(k,123) + .220_r8*rxt(k,352)*y(k,125) &
                      + .220_r8*rxt(k,349)*y(k,201) + .110_r8*rxt(k,350)*y(k,202)
         mat(k,703) = .400_r8*rxt(k,431)*y(k,123) + .160_r8*rxt(k,430)*y(k,207)
         mat(k,871) = .350_r8*rxt(k,434)*y(k,123) + .140_r8*rxt(k,433)*y(k,207)
         mat(k,1745) = mat(k,1745) + .350_r8*rxt(k,291)*y(k,23) + rxt(k,270)*y(k,41) &
                      + rxt(k,332)*y(k,48) + rxt(k,317)*y(k,74) + .250_r8*rxt(k,368) &
                      *y(k,108) + rxt(k,482)*y(k,140) + .700_r8*rxt(k,478)*y(k,182)
         mat(k,1117) = .225_r8*rxt(k,469)*y(k,123) + .125_r8*rxt(k,467)*y(k,202)
         mat(k,1184) = .250_r8*rxt(k,410)*y(k,123) + .500_r8*rxt(k,411)*y(k,125) &
                      + .250_r8*rxt(k,407)*y(k,201) + .200_r8*rxt(k,408)*y(k,202)
         mat(k,902) = .270_r8*rxt(k,457)*y(k,137)
         mat(k,1057) = .200_r8*rxt(k,325)*y(k,137)
         mat(k,667) = rxt(k,310)*y(k,221)
         mat(k,603) = .500_r8*rxt(k,311)*y(k,221)
         mat(k,1172) = rxt(k,289)*y(k,221)
         mat(k,1130) = .800_r8*rxt(k,316)*y(k,221)
         mat(k,941) = rxt(k,317)*y(k,221)
         mat(k,855) = rxt(k,281)*y(k,221)
         mat(k,962) = .270_r8*rxt(k,460)*y(k,137)
         mat(k,1348) = .100_r8*rxt(k,369)*y(k,137)
         mat(k,2263) = rxt(k,308)*y(k,201) + .900_r8*rxt(k,469)*y(k,225)
         mat(k,1973) = rxt(k,309)*y(k,201)
         mat(k,2093) = .270_r8*rxt(k,457)*y(k,5) + .200_r8*rxt(k,325)*y(k,28) &
                      + .270_r8*rxt(k,460)*y(k,109) + .100_r8*rxt(k,369)*y(k,110)
         mat(k,1038) = 1.800_r8*rxt(k,478)*y(k,221)
         mat(k,1398) = rxt(k,308)*y(k,123) + rxt(k,309)*y(k,125) + 4.000_r8*rxt(k,305) &
                      *y(k,201) + .900_r8*rxt(k,306)*y(k,202) + .490_r8*rxt(k,307) &
                      *y(k,207) + rxt(k,382)*y(k,209) + 2.000_r8*rxt(k,358)*y(k,215) &
                      + rxt(k,407)*y(k,229)
         mat(k,2148) = .900_r8*rxt(k,306)*y(k,201) + rxt(k,359)*y(k,215) &
                      + .500_r8*rxt(k,467)*y(k,225)
         mat(k,1888) = .490_r8*rxt(k,307)*y(k,201) + .450_r8*rxt(k,360)*y(k,215)
         mat(k,1264) = rxt(k,382)*y(k,201)
         mat(k,1374) = 2.000_r8*rxt(k,358)*y(k,201) + rxt(k,359)*y(k,202) &
                      + .450_r8*rxt(k,360)*y(k,207) + 4.000_r8*rxt(k,361)*y(k,215)
         mat(k,1736) = rxt(k,310)*y(k,49) + .500_r8*rxt(k,311)*y(k,50) + rxt(k,289) &
                      *y(k,61) + .800_r8*rxt(k,316)*y(k,73) + rxt(k,317)*y(k,74) &
                      + rxt(k,281)*y(k,86) + 1.800_r8*rxt(k,478)*y(k,182)
         mat(k,1113) = .900_r8*rxt(k,469)*y(k,123) + .500_r8*rxt(k,467)*y(k,202)
         mat(k,1181) = rxt(k,407)*y(k,201)
         mat(k,237) = -(rxt(k,248)*y(k,220))
         mat(k,1581) = -rxt(k,248)*y(k,63)
         mat(k,142) = rxt(k,213)*y(k,220)
         mat(k,147) = rxt(k,239)*y(k,220)
         mat(k,152) = rxt(k,215)*y(k,220)
         mat(k,118) = 2.000_r8*rxt(k,216)*y(k,220)
         mat(k,157) = 2.000_r8*rxt(k,217)*y(k,220)
         mat(k,122) = rxt(k,218)*y(k,220)
         mat(k,106) = 2.000_r8*rxt(k,241)*y(k,220)
         mat(k,252) = rxt(k,265)*y(k,220) + rxt(k,260)*y(k,221)
         mat(k,305) = rxt(k,266)*y(k,220) + rxt(k,261)*y(k,221)
         mat(k,1581) = mat(k,1581) + rxt(k,213)*y(k,33) + rxt(k,239)*y(k,34) &
                      + rxt(k,215)*y(k,36) + 2.000_r8*rxt(k,216)*y(k,37) &
                      + 2.000_r8*rxt(k,217)*y(k,38) + rxt(k,218)*y(k,39) &
                      + 2.000_r8*rxt(k,241)*y(k,77) + rxt(k,265)*y(k,82) + rxt(k,266) &
                      *y(k,83)
         mat(k,1645) = rxt(k,260)*y(k,82) + rxt(k,261)*y(k,83)
         mat(k,248) = -(rxt(k,249)*y(k,220))
         mat(k,1583) = -rxt(k,249)*y(k,64)
         mat(k,114) = rxt(k,214)*y(k,220)
         mat(k,153) = rxt(k,215)*y(k,220)
         mat(k,244) = rxt(k,264)*y(k,220) + rxt(k,259)*y(k,221)
         mat(k,1583) = mat(k,1583) + rxt(k,214)*y(k,35) + rxt(k,215)*y(k,36) &
                      + rxt(k,264)*y(k,81)
         mat(k,1648) = rxt(k,259)*y(k,81)
         mat(k,196) = -(rxt(k,426)*y(k,221))
         mat(k,1637) = -rxt(k,426)*y(k,65)
         mat(k,190) = .180_r8*rxt(k,446)*y(k,221)
         mat(k,1637) = mat(k,1637) + .180_r8*rxt(k,446)*y(k,184)
         mat(k,299) = -(rxt(k,479)*y(k,125) + (rxt(k,480) + rxt(k,494)) * y(k,221))
         mat(k,1955) = -rxt(k,479)*y(k,66)
         mat(k,1655) = -(rxt(k,480) + rxt(k,494)) * y(k,66)
         mat(k,764) = rxt(k,312)*y(k,207)
         mat(k,1831) = rxt(k,312)*y(k,206)
         mat(k,860) = -(rxt(k,244)*y(k,53) + rxt(k,245)*y(k,76) + rxt(k,246)*y(k,233) &
                      + rxt(k,247)*y(k,88))
         mat(k,1456) = -rxt(k,244)*y(k,72)
         mat(k,1238) = -rxt(k,245)*y(k,72)
         mat(k,2350) = -rxt(k,246)*y(k,72)
         mat(k,1475) = -rxt(k,247)*y(k,72)
         mat(k,148) = rxt(k,239)*y(k,220)
         mat(k,158) = rxt(k,217)*y(k,220)
         mat(k,238) = 2.000_r8*rxt(k,248)*y(k,220)
         mat(k,249) = rxt(k,249)*y(k,220)
         mat(k,1591) = rxt(k,239)*y(k,34) + rxt(k,217)*y(k,38) + 2.000_r8*rxt(k,248) &
                      *y(k,63) + rxt(k,249)*y(k,64)
         mat(k,1131) = -(rxt(k,316)*y(k,221))
         mat(k,1742) = -rxt(k,316)*y(k,73)
         mat(k,576) = .700_r8*rxt(k,393)*y(k,221)
         mat(k,529) = .500_r8*rxt(k,394)*y(k,221)
         mat(k,431) = rxt(k,405)*y(k,221)
         mat(k,2268) = .050_r8*rxt(k,391)*y(k,210) + .530_r8*rxt(k,353)*y(k,213) &
                      + .225_r8*rxt(k,469)*y(k,225) + .250_r8*rxt(k,410)*y(k,229)
         mat(k,1979) = .050_r8*rxt(k,392)*y(k,210) + .530_r8*rxt(k,352)*y(k,213) &
                      + .250_r8*rxt(k,411)*y(k,229)
         mat(k,2045) = rxt(k,315)*y(k,205)
         mat(k,1400) = .530_r8*rxt(k,349)*y(k,213) + .250_r8*rxt(k,407)*y(k,229)
         mat(k,2152) = .260_r8*rxt(k,350)*y(k,213) + .125_r8*rxt(k,467)*y(k,225) &
                      + .100_r8*rxt(k,408)*y(k,229)
         mat(k,460) = rxt(k,315)*y(k,134)
         mat(k,1302) = .050_r8*rxt(k,391)*y(k,123) + .050_r8*rxt(k,392)*y(k,125)
         mat(k,1329) = .530_r8*rxt(k,353)*y(k,123) + .530_r8*rxt(k,352)*y(k,125) &
                      + .530_r8*rxt(k,349)*y(k,201) + .260_r8*rxt(k,350)*y(k,202)
         mat(k,1742) = mat(k,1742) + .700_r8*rxt(k,393)*y(k,98) + .500_r8*rxt(k,394) &
                      *y(k,99) + rxt(k,405)*y(k,114)
         mat(k,1115) = .225_r8*rxt(k,469)*y(k,123) + .125_r8*rxt(k,467)*y(k,202)
         mat(k,1183) = .250_r8*rxt(k,410)*y(k,123) + .250_r8*rxt(k,411)*y(k,125) &
                      + .250_r8*rxt(k,407)*y(k,201) + .100_r8*rxt(k,408)*y(k,202)
         mat(k,940) = -(rxt(k,317)*y(k,221))
         mat(k,1728) = -rxt(k,317)*y(k,74)
         mat(k,289) = .650_r8*rxt(k,291)*y(k,221)
         mat(k,1129) = .200_r8*rxt(k,316)*y(k,221)
         mat(k,1007) = rxt(k,406)*y(k,221)
         mat(k,2256) = rxt(k,417)*y(k,195) + .050_r8*rxt(k,391)*y(k,210) &
                      + .400_r8*rxt(k,431)*y(k,214) + .170_r8*rxt(k,434)*y(k,216) &
                      + .700_r8*rxt(k,437)*y(k,222) + .600_r8*rxt(k,444)*y(k,227) &
                      + .250_r8*rxt(k,410)*y(k,229) + .340_r8*rxt(k,450)*y(k,230) &
                      + .170_r8*rxt(k,453)*y(k,232)
         mat(k,1965) = .050_r8*rxt(k,392)*y(k,210) + .250_r8*rxt(k,411)*y(k,229)
         mat(k,500) = rxt(k,417)*y(k,123)
         mat(k,1396) = .250_r8*rxt(k,407)*y(k,229)
         mat(k,2141) = .100_r8*rxt(k,408)*y(k,229)
         mat(k,1882) = .160_r8*rxt(k,430)*y(k,214) + .070_r8*rxt(k,433)*y(k,216)
         mat(k,1298) = .050_r8*rxt(k,391)*y(k,123) + .050_r8*rxt(k,392)*y(k,125)
         mat(k,702) = .400_r8*rxt(k,431)*y(k,123) + .160_r8*rxt(k,430)*y(k,207)
         mat(k,870) = .170_r8*rxt(k,434)*y(k,123) + .070_r8*rxt(k,433)*y(k,207)
         mat(k,1728) = mat(k,1728) + .650_r8*rxt(k,291)*y(k,23) + .200_r8*rxt(k,316) &
                      *y(k,73) + rxt(k,406)*y(k,115)
         mat(k,451) = .700_r8*rxt(k,437)*y(k,123)
         mat(k,715) = .600_r8*rxt(k,444)*y(k,123)
         mat(k,1180) = .250_r8*rxt(k,410)*y(k,123) + .250_r8*rxt(k,411)*y(k,125) &
                      + .250_r8*rxt(k,407)*y(k,201) + .100_r8*rxt(k,408)*y(k,202)
         mat(k,739) = .340_r8*rxt(k,450)*y(k,123)
         mat(k,507) = .170_r8*rxt(k,453)*y(k,123)
         mat(k,1495) = -((rxt(k,147) + rxt(k,148) + rxt(k,149)) * y(k,207) + rxt(k,150) &
                      *y(k,134) + rxt(k,153)*y(k,137))
         mat(k,1910) = -(rxt(k,147) + rxt(k,148) + rxt(k,149)) * y(k,75)
         mat(k,2049) = -rxt(k,150)*y(k,75)
         mat(k,2115) = -rxt(k,153)*y(k,75)
         mat(k,1936) = rxt(k,270)*y(k,221)
         mat(k,1462) = rxt(k,286)*y(k,220)
         mat(k,1802) = rxt(k,189)*y(k,76)
         mat(k,864) = rxt(k,245)*y(k,76)
         mat(k,1242) = rxt(k,189)*y(k,55) + rxt(k,245)*y(k,72) + rxt(k,145)*y(k,133) &
                      + rxt(k,127)*y(k,220) + rxt(k,154)*y(k,221)
         mat(k,815) = rxt(k,243)*y(k,220)
         mat(k,2192) = rxt(k,220)*y(k,220)
         mat(k,659) = rxt(k,175)*y(k,221)
         mat(k,1553) = rxt(k,145)*y(k,76) + rxt(k,157)*y(k,221)
         mat(k,364) = rxt(k,482)*y(k,221)
         mat(k,696) = rxt(k,488)*y(k,221)
         mat(k,1430) = rxt(k,493)*y(k,221)
         mat(k,1596) = rxt(k,286)*y(k,53) + rxt(k,127)*y(k,76) + rxt(k,243)*y(k,80) &
                      + rxt(k,220)*y(k,84)
         mat(k,1761) = rxt(k,270)*y(k,41) + rxt(k,154)*y(k,76) + rxt(k,175)*y(k,111) &
                      + rxt(k,157)*y(k,133) + rxt(k,482)*y(k,140) + rxt(k,488) &
                      *y(k,151) + rxt(k,493)*y(k,153)
      end do
      end subroutine nlnmat03
      subroutine nlnmat04( avec_len, mat, y, rxt )
      use chem_mods, only : gas_pcnst, rxntot, nzcnt
      implicit none
!----------------------------------------------
! ... dummy arguments
!----------------------------------------------
      integer, intent(in) :: avec_len
      real(r8), intent(in) :: y(veclen,gas_pcnst)
      real(r8), intent(in) :: rxt(veclen,rxntot)
      real(r8), intent(inout) :: mat(veclen,nzcnt)
!----------------------------------------------
! ... local variables
!----------------------------------------------
      integer :: k
!----------------------------------------------
! ... complete matrix entries implicit species
!----------------------------------------------
      do k = 1,avec_len
         mat(k,1239) = -(rxt(k,127)*y(k,220) + rxt(k,145)*y(k,133) + rxt(k,154) &
                      *y(k,221) + rxt(k,189)*y(k,55) + rxt(k,245)*y(k,72))
         mat(k,1592) = -rxt(k,127)*y(k,76)
         mat(k,1548) = -rxt(k,145)*y(k,76)
         mat(k,1749) = -rxt(k,154)*y(k,76)
         mat(k,1796) = -rxt(k,189)*y(k,76)
         mat(k,861) = -rxt(k,245)*y(k,76)
         mat(k,1459) = rxt(k,287)*y(k,220)
         mat(k,1492) = rxt(k,147)*y(k,207)
         mat(k,1899) = rxt(k,147)*y(k,75)
         mat(k,1592) = mat(k,1592) + rxt(k,287)*y(k,53)
         mat(k,105) = -(rxt(k,241)*y(k,220))
         mat(k,1571) = -rxt(k,241)*y(k,77)
         mat(k,595) = -(rxt(k,146)*y(k,133) + rxt(k,155)*y(k,221) + rxt(k,190)*y(k,55))
         mat(k,1540) = -rxt(k,146)*y(k,78)
         mat(k,1695) = -rxt(k,155)*y(k,78)
         mat(k,1786) = -rxt(k,190)*y(k,78)
         mat(k,1858) = 2.000_r8*rxt(k,161)*y(k,207)
         mat(k,1695) = mat(k,1695) + 2.000_r8*rxt(k,160)*y(k,221)
         mat(k,262) = rxt(k,495)*y(k,233)
         mat(k,2347) = rxt(k,495)*y(k,155)
         mat(k,813) = -(rxt(k,236)*y(k,133) + rxt(k,237)*y(k,221) + (rxt(k,242) &
                      + rxt(k,243)) * y(k,220))
         mat(k,1543) = -rxt(k,236)*y(k,80)
         mat(k,1717) = -rxt(k,237)*y(k,80)
         mat(k,1590) = -(rxt(k,242) + rxt(k,243)) * y(k,80)
         mat(k,1442) = rxt(k,223)*y(k,41) + rxt(k,224)*y(k,207)
         mat(k,1928) = rxt(k,223)*y(k,16)
         mat(k,1876) = rxt(k,224)*y(k,16)
         mat(k,243) = -(rxt(k,259)*y(k,221) + rxt(k,264)*y(k,220))
         mat(k,1647) = -rxt(k,259)*y(k,81)
         mat(k,1582) = -rxt(k,264)*y(k,81)
         mat(k,253) = -(rxt(k,260)*y(k,221) + rxt(k,265)*y(k,220))
         mat(k,1649) = -rxt(k,260)*y(k,82)
         mat(k,1584) = -rxt(k,265)*y(k,82)
         mat(k,306) = -(rxt(k,261)*y(k,221) + rxt(k,266)*y(k,220))
         mat(k,1656) = -rxt(k,261)*y(k,83)
         mat(k,1586) = -rxt(k,266)*y(k,83)
         mat(k,2205) = -(rxt(k,207)*y(k,133) + rxt(k,208)*y(k,221) + (rxt(k,219) &
                      + rxt(k,220)) * y(k,220) + (rxt(k,540) + rxt(k,546) + rxt(k,551) &
                      ) * y(k,91) + (rxt(k,545) + rxt(k,550) + rxt(k,555)) * y(k,59) &
                      + (rxt(k,547) + rxt(k,552)) * y(k,90))
         mat(k,1566) = -rxt(k,207)*y(k,84)
         mat(k,1774) = -rxt(k,208)*y(k,84)
         mat(k,1609) = -(rxt(k,219) + rxt(k,220)) * y(k,84)
         mat(k,827) = -(rxt(k,540) + rxt(k,546) + rxt(k,551)) * y(k,84)
         mat(k,936) = -(rxt(k,545) + rxt(k,550) + rxt(k,555)) * y(k,84)
         mat(k,762) = -(rxt(k,547) + rxt(k,552)) * y(k,84)
         mat(k,297) = rxt(k,300)*y(k,55)
         mat(k,487) = rxt(k,250)*y(k,55)
         mat(k,1948) = rxt(k,187)*y(k,55)
         mat(k,593) = rxt(k,252)*y(k,55)
         mat(k,373) = 2.000_r8*rxt(k,255)*y(k,55)
         mat(k,1472) = rxt(k,188)*y(k,55)
         mat(k,416) = rxt(k,257)*y(k,55)
         mat(k,1815) = rxt(k,300)*y(k,27) + rxt(k,250)*y(k,40) + rxt(k,187)*y(k,41) &
                      + rxt(k,252)*y(k,42) + 2.000_r8*rxt(k,255)*y(k,45) + rxt(k,188) &
                      *y(k,53) + rxt(k,257)*y(k,54) + rxt(k,189)*y(k,76) + rxt(k,190) &
                      *y(k,78) + rxt(k,209)*y(k,91) + rxt(k,191)*y(k,207)
         mat(k,1532) = rxt(k,206)*y(k,221)
         mat(k,1249) = rxt(k,189)*y(k,55)
         mat(k,600) = rxt(k,190)*y(k,55)
         mat(k,827) = mat(k,827) + rxt(k,209)*y(k,55)
         mat(k,1923) = rxt(k,191)*y(k,55)
         mat(k,1774) = mat(k,1774) + rxt(k,206)*y(k,58)
         mat(k,184) = -(rxt(k,280)*y(k,221) + rxt(k,288)*y(k,220))
         mat(k,1635) = -rxt(k,280)*y(k,85)
         mat(k,1580) = -rxt(k,288)*y(k,85)
         mat(k,854) = -(rxt(k,281)*y(k,221))
         mat(k,1721) = -rxt(k,281)*y(k,86)
         mat(k,893) = .050_r8*rxt(k,457)*y(k,137)
         mat(k,288) = .350_r8*rxt(k,291)*y(k,221)
         mat(k,551) = .370_r8*rxt(k,293)*y(k,137)
         mat(k,1056) = .120_r8*rxt(k,325)*y(k,137)
         mat(k,833) = .110_r8*rxt(k,402)*y(k,137)
         mat(k,1222) = .330_r8*rxt(k,355)*y(k,137)
         mat(k,953) = .050_r8*rxt(k,460)*y(k,137)
         mat(k,1347) = .120_r8*rxt(k,369)*y(k,137)
         mat(k,2253) = rxt(k,284)*y(k,208)
         mat(k,2082) = .050_r8*rxt(k,457)*y(k,5) + .370_r8*rxt(k,293)*y(k,24) &
                      + .120_r8*rxt(k,325)*y(k,28) + .110_r8*rxt(k,402)*y(k,97) &
                      + .330_r8*rxt(k,355)*y(k,104) + .050_r8*rxt(k,460)*y(k,109) &
                      + .120_r8*rxt(k,369)*y(k,110)
         mat(k,1879) = rxt(k,282)*y(k,208)
         mat(k,444) = rxt(k,284)*y(k,123) + rxt(k,282)*y(k,207)
         mat(k,1721) = mat(k,1721) + .350_r8*rxt(k,291)*y(k,23)
         mat(k,1455) = rxt(k,244)*y(k,72)
         mat(k,859) = rxt(k,244)*y(k,53) + rxt(k,245)*y(k,76) + rxt(k,247)*y(k,88) &
                      + rxt(k,246)*y(k,233)
         mat(k,1237) = rxt(k,245)*y(k,72)
         mat(k,1474) = rxt(k,247)*y(k,72)
         mat(k,2349) = rxt(k,246)*y(k,72)
         mat(k,1478) = -(rxt(k,184)*y(k,221) + rxt(k,247)*y(k,72))
         mat(k,1760) = -rxt(k,184)*y(k,88)
         mat(k,863) = -rxt(k,247)*y(k,88)
         mat(k,1935) = rxt(k,268)*y(k,125)
         mat(k,1079) = rxt(k,302)*y(k,125)
         mat(k,1254) = rxt(k,331)*y(k,125)
         mat(k,930) = (rxt(k,545)+rxt(k,550)+rxt(k,555))*y(k,84)
         mat(k,301) = rxt(k,479)*y(k,125)
         mat(k,2191) = (rxt(k,545)+rxt(k,550)+rxt(k,555))*y(k,59)
         mat(k,2329) = rxt(k,183)*y(k,221)
         mat(k,1996) = rxt(k,268)*y(k,41) + rxt(k,302)*y(k,44) + rxt(k,331)*y(k,48) &
                      + rxt(k,479)*y(k,66)
         mat(k,1760) = mat(k,1760) + rxt(k,183)*y(k,124)
         mat(k,475) = -(rxt(k,162)*y(k,221))
         mat(k,1680) = -rxt(k,162)*y(k,89)
         mat(k,2307) = rxt(k,181)*y(k,207)
         mat(k,1852) = rxt(k,181)*y(k,124)
         mat(k,756) = -(rxt(k,238)*y(k,133) + (rxt(k,547) + rxt(k,552)) * y(k,84))
         mat(k,1542) = -rxt(k,238)*y(k,90)
         mat(k,2187) = -(rxt(k,547) + rxt(k,552)) * y(k,90)
         mat(k,2017) = rxt(k,230)*y(k,207)
         mat(k,1872) = rxt(k,230)*y(k,18)
         mat(k,822) = -(rxt(k,209)*y(k,55) + rxt(k,210)*y(k,133) + rxt(k,211)*y(k,221) &
                      + (rxt(k,540) + rxt(k,546) + rxt(k,551)) * y(k,84))
         mat(k,1788) = -rxt(k,209)*y(k,91)
         mat(k,1544) = -rxt(k,210)*y(k,91)
         mat(k,1718) = -rxt(k,211)*y(k,91)
         mat(k,2188) = -(rxt(k,540) + rxt(k,546) + rxt(k,551)) * y(k,91)
         mat(k,1513) = rxt(k,198)*y(k,207)
         mat(k,928) = rxt(k,203)*y(k,221)
         mat(k,1877) = rxt(k,198)*y(k,58)
         mat(k,1718) = mat(k,1718) + rxt(k,203)*y(k,59)
         mat(k,1088) = -(rxt(k,348)*y(k,221))
         mat(k,1739) = -rxt(k,348)*y(k,92)
         mat(k,574) = .300_r8*rxt(k,393)*y(k,221)
         mat(k,527) = .500_r8*rxt(k,394)*y(k,221)
         mat(k,2265) = rxt(k,347)*y(k,204) + rxt(k,354)*y(k,213)
         mat(k,568) = rxt(k,347)*y(k,123)
         mat(k,1327) = rxt(k,354)*y(k,123)
         mat(k,1739) = mat(k,1739) + .300_r8*rxt(k,393)*y(k,98) + .500_r8*rxt(k,394) &
                      *y(k,99)
         mat(k,223) = -(rxt(k,379)*y(k,221))
         mat(k,1642) = -rxt(k,379)*y(k,93)
         mat(k,1102) = -(rxt(k,333)*y(k,221))
         mat(k,1740) = -rxt(k,333)*y(k,94)
         mat(k,575) = .700_r8*rxt(k,393)*y(k,221)
         mat(k,528) = .500_r8*rxt(k,394)*y(k,221)
         mat(k,469) = .250_r8*rxt(k,368)*y(k,221)
         mat(k,2266) = .050_r8*rxt(k,391)*y(k,210) + .220_r8*rxt(k,353)*y(k,213) &
                      + .250_r8*rxt(k,410)*y(k,229)
         mat(k,1977) = .050_r8*rxt(k,392)*y(k,210) + .220_r8*rxt(k,352)*y(k,213) &
                      + .250_r8*rxt(k,411)*y(k,229)
         mat(k,544) = .500_r8*rxt(k,337)*y(k,221)
         mat(k,1399) = .220_r8*rxt(k,349)*y(k,213) + .250_r8*rxt(k,407)*y(k,229)
         mat(k,2150) = .230_r8*rxt(k,350)*y(k,213) + .200_r8*rxt(k,338)*y(k,224) &
                      + .100_r8*rxt(k,408)*y(k,229)
         mat(k,1301) = .050_r8*rxt(k,391)*y(k,123) + .050_r8*rxt(k,392)*y(k,125)
         mat(k,1328) = .220_r8*rxt(k,353)*y(k,123) + .220_r8*rxt(k,352)*y(k,125) &
                      + .220_r8*rxt(k,349)*y(k,201) + .230_r8*rxt(k,350)*y(k,202)
         mat(k,1740) = mat(k,1740) + .700_r8*rxt(k,393)*y(k,98) + .500_r8*rxt(k,394) &
                      *y(k,99) + .250_r8*rxt(k,368)*y(k,108) + .500_r8*rxt(k,337) &
                      *y(k,149)
         mat(k,1140) = .200_r8*rxt(k,338)*y(k,202)
         mat(k,1182) = .250_r8*rxt(k,410)*y(k,123) + .250_r8*rxt(k,411)*y(k,125) &
                      + .250_r8*rxt(k,407)*y(k,201) + .100_r8*rxt(k,408)*y(k,202)
         mat(k,343) = -(rxt(k,380)*y(k,221))
         mat(k,1661) = -rxt(k,380)*y(k,95)
         mat(k,2225) = .870_r8*rxt(k,391)*y(k,210)
         mat(k,1956) = .950_r8*rxt(k,392)*y(k,210)
         mat(k,1392) = rxt(k,387)*y(k,210)
         mat(k,2133) = .750_r8*rxt(k,388)*y(k,210)
         mat(k,1291) = .870_r8*rxt(k,391)*y(k,123) + .950_r8*rxt(k,392)*y(k,125) &
                      + rxt(k,387)*y(k,201) + .750_r8*rxt(k,388)*y(k,202)
         mat(k,135) = -(rxt(k,381)*y(k,221))
         mat(k,1631) = -rxt(k,381)*y(k,96)
         mat(k,671) = .600_r8*rxt(k,404)*y(k,221)
         mat(k,1631) = mat(k,1631) + .600_r8*rxt(k,404)*y(k,102)
         mat(k,832) = -(rxt(k,395)*y(k,125) + rxt(k,402)*y(k,137) + rxt(k,403) &
                      *y(k,221))
         mat(k,1959) = -rxt(k,395)*y(k,97)
         mat(k,2081) = -rxt(k,402)*y(k,97)
         mat(k,1719) = -rxt(k,403)*y(k,97)
         mat(k,573) = -(rxt(k,393)*y(k,221))
         mat(k,1692) = -rxt(k,393)*y(k,98)
         mat(k,2238) = .080_r8*rxt(k,385)*y(k,209)
         mat(k,1261) = .080_r8*rxt(k,385)*y(k,123)
         mat(k,525) = -(rxt(k,394)*y(k,221))
         mat(k,1687) = -rxt(k,394)*y(k,99)
         mat(k,2236) = .080_r8*rxt(k,391)*y(k,210)
         mat(k,1292) = .080_r8*rxt(k,391)*y(k,123)
         mat(k,1207) = -(rxt(k,396)*y(k,201) + rxt(k,397)*y(k,202) + rxt(k,398) &
                      *y(k,207) + rxt(k,399)*y(k,123) + rxt(k,400)*y(k,125))
         mat(k,1403) = -rxt(k,396)*y(k,100)
         mat(k,2157) = -rxt(k,397)*y(k,100)
         mat(k,1897) = -rxt(k,398)*y(k,100)
         mat(k,2273) = -rxt(k,399)*y(k,100)
         mat(k,1984) = -rxt(k,400)*y(k,100)
         mat(k,836) = rxt(k,395)*y(k,125)
         mat(k,1984) = mat(k,1984) + rxt(k,395)*y(k,97)
         mat(k,393) = -(rxt(k,401)*y(k,221))
         mat(k,1668) = -rxt(k,401)*y(k,101)
         mat(k,1197) = rxt(k,398)*y(k,207)
         mat(k,1841) = rxt(k,398)*y(k,100)
         mat(k,672) = -(rxt(k,404)*y(k,221))
         mat(k,1704) = -rxt(k,404)*y(k,102)
         mat(k,1865) = rxt(k,384)*y(k,209) + rxt(k,389)*y(k,210)
         mat(k,1262) = rxt(k,384)*y(k,207)
         mat(k,1294) = rxt(k,389)*y(k,207)
         mat(k,74) = -(rxt(k,525)*y(k,221))
         mat(k,1623) = -rxt(k,525)*y(k,103)
         mat(k,1225) = -(rxt(k,355)*y(k,137) + rxt(k,356)*y(k,221))
         mat(k,2103) = -rxt(k,355)*y(k,104)
         mat(k,1748) = -rxt(k,356)*y(k,104)
         mat(k,837) = .300_r8*rxt(k,402)*y(k,137)
         mat(k,2274) = .360_r8*rxt(k,385)*y(k,209)
         mat(k,1985) = .400_r8*rxt(k,386)*y(k,209)
         mat(k,2103) = mat(k,2103) + .300_r8*rxt(k,402)*y(k,97)
         mat(k,1404) = .390_r8*rxt(k,382)*y(k,209)
         mat(k,2158) = .310_r8*rxt(k,383)*y(k,209)
         mat(k,1271) = .360_r8*rxt(k,385)*y(k,123) + .400_r8*rxt(k,386)*y(k,125) &
                      + .390_r8*rxt(k,382)*y(k,201) + .310_r8*rxt(k,383)*y(k,202)
      end do
      end subroutine nlnmat04
      subroutine nlnmat05( avec_len, mat, y, rxt )
      use chem_mods, only : gas_pcnst, rxntot, nzcnt
      implicit none
!----------------------------------------------
! ... dummy arguments
!----------------------------------------------
      integer, intent(in) :: avec_len
      real(r8), intent(in) :: y(veclen,gas_pcnst)
      real(r8), intent(in) :: rxt(veclen,rxntot)
      real(r8), intent(inout) :: mat(veclen,nzcnt)
!----------------------------------------------
! ... local variables
!----------------------------------------------
      integer :: k
!----------------------------------------------
! ... complete matrix entries implicit species
!----------------------------------------------
      do k = 1,avec_len
         mat(k,312) = -(rxt(k,357)*y(k,221))
         mat(k,1657) = -rxt(k,357)*y(k,105)
         mat(k,1834) = rxt(k,351)*y(k,213)
         mat(k,1325) = rxt(k,351)*y(k,207)
         mat(k,513) = -(rxt(k,366)*y(k,221))
         mat(k,1685) = -rxt(k,366)*y(k,106)
         mat(k,2234) = .800_r8*rxt(k,375)*y(k,193)
         mat(k,913) = .800_r8*rxt(k,375)*y(k,123)
         mat(k,317) = -(rxt(k,367)*y(k,221))
         mat(k,1658) = -rxt(k,367)*y(k,107)
         mat(k,1835) = .800_r8*rxt(k,364)*y(k,217)
         mat(k,722) = .800_r8*rxt(k,364)*y(k,207)
         mat(k,468) = -(rxt(k,368)*y(k,221))
         mat(k,1679) = -rxt(k,368)*y(k,108)
         mat(k,2306) = rxt(k,371)*y(k,215)
         mat(k,1371) = rxt(k,371)*y(k,124)
         mat(k,956) = -(rxt(k,459)*y(k,125) + rxt(k,460)*y(k,137) + rxt(k,461) &
                      *y(k,221))
         mat(k,1966) = -rxt(k,459)*y(k,109)
         mat(k,2087) = -rxt(k,460)*y(k,109)
         mat(k,1729) = -rxt(k,461)*y(k,109)
         mat(k,1355) = -(rxt(k,369)*y(k,137) + rxt(k,370)*y(k,221))
         mat(k,2108) = -rxt(k,369)*y(k,110)
         mat(k,1754) = -rxt(k,370)*y(k,110)
         mat(k,840) = .200_r8*rxt(k,402)*y(k,137)
         mat(k,2279) = .560_r8*rxt(k,385)*y(k,209)
         mat(k,1990) = .600_r8*rxt(k,386)*y(k,209)
         mat(k,2108) = mat(k,2108) + .200_r8*rxt(k,402)*y(k,97)
         mat(k,1409) = .610_r8*rxt(k,382)*y(k,209)
         mat(k,2163) = .440_r8*rxt(k,383)*y(k,209)
         mat(k,1275) = .560_r8*rxt(k,385)*y(k,123) + .600_r8*rxt(k,386)*y(k,125) &
                      + .610_r8*rxt(k,382)*y(k,201) + .440_r8*rxt(k,383)*y(k,202)
         mat(k,658) = -(rxt(k,163)*y(k,123) + (rxt(k,164) + rxt(k,165) + rxt(k,166) &
                      ) * y(k,124) + rxt(k,167)*y(k,134) + rxt(k,175)*y(k,221))
         mat(k,2242) = -rxt(k,163)*y(k,111)
         mat(k,2312) = -(rxt(k,164) + rxt(k,165) + rxt(k,166)) * y(k,111)
         mat(k,2042) = -rxt(k,167)*y(k,111)
         mat(k,1702) = -rxt(k,175)*y(k,111)
         mat(k,258) = -((rxt(k,179) + rxt(k,180)) * y(k,220))
         mat(k,1585) = -(rxt(k,179) + rxt(k,180)) * y(k,112)
         mat(k,657) = rxt(k,164)*y(k,124)
         mat(k,2303) = rxt(k,164)*y(k,111)
         mat(k,2304) = rxt(k,182)*y(k,125)
         mat(k,1954) = rxt(k,182)*y(k,124)
         mat(k,429) = -(rxt(k,405)*y(k,221))
         mat(k,1674) = -rxt(k,405)*y(k,114)
         mat(k,1198) = .200_r8*rxt(k,397)*y(k,202)
         mat(k,2135) = .200_r8*rxt(k,397)*y(k,100)
         mat(k,1008) = -(rxt(k,406)*y(k,221))
         mat(k,1733) = -rxt(k,406)*y(k,115)
         mat(k,1202) = rxt(k,399)*y(k,123) + rxt(k,400)*y(k,125) + rxt(k,396)*y(k,201) &
                      + .800_r8*rxt(k,397)*y(k,202)
         mat(k,2260) = rxt(k,399)*y(k,100)
         mat(k,1970) = rxt(k,400)*y(k,100)
         mat(k,1397) = rxt(k,396)*y(k,100)
         mat(k,2145) = .800_r8*rxt(k,397)*y(k,100)
         mat(k,96) = -(rxt(k,496)*y(k,221))
         mat(k,1627) = -rxt(k,496)*y(k,119)
         mat(k,2299) = -(rxt(k,163)*y(k,111) + rxt(k,172)*y(k,125) + rxt(k,176) &
                      *y(k,207) + rxt(k,177)*y(k,137) + rxt(k,178)*y(k,133) + rxt(k,199) &
                      *y(k,58) + rxt(k,231)*y(k,18) + rxt(k,274)*y(k,202) + rxt(k,284) &
                      *y(k,208) + rxt(k,308)*y(k,201) + rxt(k,313)*y(k,206) + (rxt(k,321) &
                      + rxt(k,322)) * y(k,198) + rxt(k,328)*y(k,199) + rxt(k,336) &
                      *y(k,223) + rxt(k,340)*y(k,224) + (rxt(k,346) + rxt(k,347) &
                      ) * y(k,204) + (rxt(k,353) + rxt(k,354)) * y(k,213) + rxt(k,362) &
                      *y(k,215) + rxt(k,365)*y(k,217) + (rxt(k,375) + rxt(k,376) &
                      ) * y(k,193) + rxt(k,385)*y(k,209) + rxt(k,391)*y(k,210) &
                      + rxt(k,399)*y(k,100) + rxt(k,410)*y(k,229) + rxt(k,414) &
                      *y(k,192) + rxt(k,417)*y(k,195) + rxt(k,422)*y(k,197) + rxt(k,424) &
                      *y(k,200) + rxt(k,428)*y(k,203) + rxt(k,431)*y(k,214) + rxt(k,434) &
                      *y(k,216) + rxt(k,437)*y(k,222) + rxt(k,444)*y(k,227) + rxt(k,450) &
                      *y(k,230) + rxt(k,453)*y(k,232) + rxt(k,464)*y(k,219) + rxt(k,469) &
                      *y(k,225) + rxt(k,474)*y(k,226))
         mat(k,664) = -rxt(k,163)*y(k,123)
         mat(k,2011) = -rxt(k,172)*y(k,123)
         mat(k,1924) = -rxt(k,176)*y(k,123)
         mat(k,2129) = -rxt(k,177)*y(k,123)
         mat(k,1567) = -rxt(k,178)*y(k,123)
         mat(k,1533) = -rxt(k,199)*y(k,123)
         mat(k,2036) = -rxt(k,231)*y(k,123)
         mat(k,2182) = -rxt(k,274)*y(k,123)
         mat(k,447) = -rxt(k,284)*y(k,123)
         mat(k,1422) = -rxt(k,308)*y(k,123)
         mat(k,772) = -rxt(k,313)*y(k,123)
         mat(k,1169) = -(rxt(k,321) + rxt(k,322)) * y(k,123)
         mat(k,810) = -rxt(k,328)*y(k,123)
         mat(k,794) = -rxt(k,336)*y(k,123)
         mat(k,1148) = -rxt(k,340)*y(k,123)
         mat(k,571) = -(rxt(k,346) + rxt(k,347)) * y(k,123)
         mat(k,1344) = -(rxt(k,353) + rxt(k,354)) * y(k,123)
         mat(k,1389) = -rxt(k,362)*y(k,123)
         mat(k,728) = -rxt(k,365)*y(k,123)
         mat(k,925) = -(rxt(k,375) + rxt(k,376)) * y(k,123)
         mat(k,1287) = -rxt(k,385)*y(k,123)
         mat(k,1322) = -rxt(k,391)*y(k,123)
         mat(k,1220) = -rxt(k,399)*y(k,123)
         mat(k,1195) = -rxt(k,410)*y(k,123)
         mat(k,523) = -rxt(k,414)*y(k,123)
         mat(k,503) = -rxt(k,417)*y(k,123)
         mat(k,441) = -rxt(k,422)*y(k,123)
         mat(k,621) = -rxt(k,424)*y(k,123)
         mat(k,753) = -rxt(k,428)*y(k,123)
         mat(k,705) = -rxt(k,431)*y(k,123)
         mat(k,876) = -rxt(k,434)*y(k,123)
         mat(k,454) = -rxt(k,437)*y(k,123)
         mat(k,720) = -rxt(k,444)*y(k,123)
         mat(k,745) = -rxt(k,450)*y(k,123)
         mat(k,511) = -rxt(k,453)*y(k,123)
         mat(k,1034) = -rxt(k,464)*y(k,123)
         mat(k,1126) = -rxt(k,469)*y(k,123)
         mat(k,988) = -rxt(k,474)*y(k,123)
         mat(k,664) = mat(k,664) + 2.000_r8*rxt(k,165)*y(k,124) + rxt(k,167)*y(k,134) &
                      + rxt(k,175)*y(k,221)
         mat(k,261) = 2.000_r8*rxt(k,179)*y(k,220)
         mat(k,2344) = 2.000_r8*rxt(k,165)*y(k,111) + rxt(k,168)*y(k,133) + rxt(k,489) &
                      *y(k,153)
         mat(k,1567) = mat(k,1567) + rxt(k,168)*y(k,124)
         mat(k,2063) = rxt(k,167)*y(k,111)
         mat(k,1439) = rxt(k,489)*y(k,124)
         mat(k,1610) = 2.000_r8*rxt(k,179)*y(k,112)
         mat(k,1775) = rxt(k,175)*y(k,111)
         mat(k,2345) = -((rxt(k,164) + rxt(k,165) + rxt(k,166)) * y(k,111) + (rxt(k,168) &
                      + rxt(k,170)) * y(k,133) + rxt(k,169)*y(k,137) + rxt(k,181) &
                      *y(k,207) + rxt(k,182)*y(k,125) + rxt(k,183)*y(k,221) + rxt(k,201) &
                      *y(k,58) + rxt(k,232)*y(k,18) + rxt(k,320)*y(k,201) + rxt(k,371) &
                      *y(k,215) + rxt(k,429)*y(k,203) + rxt(k,432)*y(k,214) + rxt(k,435) &
                      *y(k,216) + rxt(k,439)*y(k,144) + rxt(k,442)*y(k,192) + rxt(k,489) &
                      *y(k,153))
         mat(k,665) = -(rxt(k,164) + rxt(k,165) + rxt(k,166)) * y(k,124)
         mat(k,1568) = -(rxt(k,168) + rxt(k,170)) * y(k,124)
         mat(k,2130) = -rxt(k,169)*y(k,124)
         mat(k,1925) = -rxt(k,181)*y(k,124)
         mat(k,2012) = -rxt(k,182)*y(k,124)
         mat(k,1776) = -rxt(k,183)*y(k,124)
         mat(k,1534) = -rxt(k,201)*y(k,124)
         mat(k,2037) = -rxt(k,232)*y(k,124)
         mat(k,1423) = -rxt(k,320)*y(k,124)
         mat(k,1390) = -rxt(k,371)*y(k,124)
         mat(k,754) = -rxt(k,429)*y(k,124)
         mat(k,706) = -rxt(k,432)*y(k,124)
         mat(k,877) = -rxt(k,435)*y(k,124)
         mat(k,467) = -rxt(k,439)*y(k,124)
         mat(k,524) = -rxt(k,442)*y(k,124)
         mat(k,1440) = -rxt(k,489)*y(k,124)
         mat(k,785) = rxt(k,373)*y(k,221)
         mat(k,358) = rxt(k,344)*y(k,125)
         mat(k,2037) = mat(k,2037) + rxt(k,231)*y(k,123)
         mat(k,1534) = mat(k,1534) + rxt(k,199)*y(k,123)
         mat(k,480) = rxt(k,162)*y(k,221)
         mat(k,581) = .700_r8*rxt(k,393)*y(k,221)
         mat(k,1221) = rxt(k,399)*y(k,123) + rxt(k,400)*y(k,125)
         mat(k,2300) = rxt(k,231)*y(k,18) + rxt(k,199)*y(k,58) + rxt(k,399)*y(k,100) &
                      + 2.000_r8*rxt(k,172)*y(k,125) + rxt(k,178)*y(k,133) &
                      + rxt(k,177)*y(k,137) + rxt(k,414)*y(k,192) + rxt(k,375) &
                      *y(k,193) + rxt(k,417)*y(k,195) + rxt(k,422)*y(k,197) &
                      + rxt(k,321)*y(k,198) + rxt(k,328)*y(k,199) + rxt(k,424) &
                      *y(k,200) + rxt(k,308)*y(k,201) + rxt(k,274)*y(k,202) &
                      + rxt(k,428)*y(k,203) + rxt(k,346)*y(k,204) + rxt(k,313) &
                      *y(k,206) + rxt(k,176)*y(k,207) + rxt(k,284)*y(k,208) &
                      + .920_r8*rxt(k,385)*y(k,209) + .920_r8*rxt(k,391)*y(k,210) &
                      + rxt(k,353)*y(k,213) + rxt(k,431)*y(k,214) + rxt(k,362) &
                      *y(k,215) + rxt(k,434)*y(k,216) + rxt(k,365)*y(k,217) &
                      + 1.600_r8*rxt(k,464)*y(k,219) + rxt(k,437)*y(k,222) &
                      + rxt(k,336)*y(k,223) + rxt(k,340)*y(k,224) + .900_r8*rxt(k,469) &
                      *y(k,225) + .800_r8*rxt(k,474)*y(k,226) + rxt(k,444)*y(k,227) &
                      + rxt(k,410)*y(k,229) + rxt(k,450)*y(k,230) + rxt(k,453) &
                      *y(k,232)
         mat(k,2012) = mat(k,2012) + rxt(k,344)*y(k,15) + rxt(k,400)*y(k,100) &
                      + 2.000_r8*rxt(k,172)*y(k,123) + rxt(k,173)*y(k,133) &
                      + rxt(k,297)*y(k,198) + rxt(k,309)*y(k,201) + rxt(k,275) &
                      *y(k,202) + rxt(k,171)*y(k,207) + rxt(k,386)*y(k,209) &
                      + rxt(k,392)*y(k,210) + rxt(k,352)*y(k,213) + rxt(k,363) &
                      *y(k,215) + 2.000_r8*rxt(k,465)*y(k,219) + rxt(k,174)*y(k,221) &
                      + rxt(k,411)*y(k,229)
         mat(k,853) = rxt(k,334)*y(k,221)
         mat(k,1568) = mat(k,1568) + rxt(k,178)*y(k,123) + rxt(k,173)*y(k,125)
         mat(k,2130) = mat(k,2130) + rxt(k,177)*y(k,123)
         mat(k,614) = rxt(k,471)*y(k,221)
         mat(k,524) = mat(k,524) + rxt(k,414)*y(k,123)
         mat(k,926) = rxt(k,375)*y(k,123)
         mat(k,504) = rxt(k,417)*y(k,123)
         mat(k,442) = rxt(k,422)*y(k,123)
         mat(k,1170) = rxt(k,321)*y(k,123) + rxt(k,297)*y(k,125)
         mat(k,811) = rxt(k,328)*y(k,123)
         mat(k,622) = rxt(k,424)*y(k,123)
         mat(k,1423) = mat(k,1423) + rxt(k,308)*y(k,123) + rxt(k,309)*y(k,125)
         mat(k,2183) = rxt(k,274)*y(k,123) + rxt(k,275)*y(k,125) + .500_r8*rxt(k,462) &
                      *y(k,219)
         mat(k,754) = mat(k,754) + rxt(k,428)*y(k,123)
         mat(k,572) = rxt(k,346)*y(k,123)
         mat(k,773) = rxt(k,313)*y(k,123)
         mat(k,1925) = mat(k,1925) + rxt(k,176)*y(k,123) + rxt(k,171)*y(k,125)
         mat(k,448) = rxt(k,284)*y(k,123)
         mat(k,1288) = .920_r8*rxt(k,385)*y(k,123) + rxt(k,386)*y(k,125)
         mat(k,1323) = .920_r8*rxt(k,391)*y(k,123) + rxt(k,392)*y(k,125)
         mat(k,1345) = rxt(k,353)*y(k,123) + rxt(k,352)*y(k,125)
         mat(k,706) = mat(k,706) + rxt(k,431)*y(k,123)
         mat(k,1390) = mat(k,1390) + rxt(k,362)*y(k,123) + rxt(k,363)*y(k,125)
         mat(k,877) = mat(k,877) + rxt(k,434)*y(k,123)
         mat(k,729) = rxt(k,365)*y(k,123)
         mat(k,1035) = 1.600_r8*rxt(k,464)*y(k,123) + 2.000_r8*rxt(k,465)*y(k,125) &
                      + .500_r8*rxt(k,462)*y(k,202)
         mat(k,1776) = mat(k,1776) + rxt(k,373)*y(k,1) + rxt(k,162)*y(k,89) &
                      + .700_r8*rxt(k,393)*y(k,98) + rxt(k,174)*y(k,125) + rxt(k,334) &
                      *y(k,126) + rxt(k,471)*y(k,179)
         mat(k,455) = rxt(k,437)*y(k,123)
         mat(k,795) = rxt(k,336)*y(k,123)
         mat(k,1149) = rxt(k,340)*y(k,123)
         mat(k,1127) = .900_r8*rxt(k,469)*y(k,123)
         mat(k,989) = .800_r8*rxt(k,474)*y(k,123)
         mat(k,721) = rxt(k,444)*y(k,123)
         mat(k,1196) = rxt(k,410)*y(k,123) + rxt(k,411)*y(k,125)
         mat(k,746) = rxt(k,450)*y(k,123)
         mat(k,512) = rxt(k,453)*y(k,123)
      end do
      end subroutine nlnmat05
      subroutine nlnmat06( avec_len, mat, y, rxt )
      use chem_mods, only : gas_pcnst, rxntot, nzcnt
      implicit none
!----------------------------------------------
! ... dummy arguments
!----------------------------------------------
      integer, intent(in) :: avec_len
      real(r8), intent(in) :: y(veclen,gas_pcnst)
      real(r8), intent(in) :: rxt(veclen,rxntot)
      real(r8), intent(inout) :: mat(veclen,nzcnt)
!----------------------------------------------
! ... local variables
!----------------------------------------------
      integer :: k
!----------------------------------------------
! ... complete matrix entries implicit species
!----------------------------------------------
      do k = 1,avec_len
         mat(k,2005) = -(rxt(k,171)*y(k,207) + rxt(k,172)*y(k,123) + rxt(k,173) &
                      *y(k,133) + rxt(k,174)*y(k,221) + rxt(k,182)*y(k,124) + rxt(k,268) &
                      *y(k,41) + rxt(k,275)*y(k,202) + rxt(k,297)*y(k,198) + rxt(k,302) &
                      *y(k,44) + rxt(k,309)*y(k,201) + rxt(k,324)*y(k,28) + rxt(k,331) &
                      *y(k,48) + rxt(k,344)*y(k,15) + rxt(k,352)*y(k,213) + rxt(k,363) &
                      *y(k,215) + rxt(k,386)*y(k,209) + rxt(k,392)*y(k,210) + rxt(k,395) &
                      *y(k,97) + rxt(k,400)*y(k,100) + rxt(k,411)*y(k,229) + rxt(k,456) &
                      *y(k,5) + rxt(k,459)*y(k,109) + rxt(k,465)*y(k,219) + rxt(k,476) &
                      *y(k,181) + rxt(k,479)*y(k,66))
         mat(k,1918) = -rxt(k,171)*y(k,125)
         mat(k,2293) = -rxt(k,172)*y(k,125)
         mat(k,1561) = -rxt(k,173)*y(k,125)
         mat(k,1769) = -rxt(k,174)*y(k,125)
         mat(k,2338) = -rxt(k,182)*y(k,125)
         mat(k,1943) = -rxt(k,268)*y(k,125)
         mat(k,2176) = -rxt(k,275)*y(k,125)
         mat(k,1166) = -rxt(k,297)*y(k,125)
         mat(k,1082) = -rxt(k,302)*y(k,125)
         mat(k,1418) = -rxt(k,309)*y(k,125)
         mat(k,1069) = -rxt(k,324)*y(k,125)
         mat(k,1258) = -rxt(k,331)*y(k,125)
         mat(k,357) = -rxt(k,344)*y(k,125)
         mat(k,1341) = -rxt(k,352)*y(k,125)
         mat(k,1385) = -rxt(k,363)*y(k,125)
         mat(k,1283) = -rxt(k,386)*y(k,125)
         mat(k,1318) = -rxt(k,392)*y(k,125)
         mat(k,845) = -rxt(k,395)*y(k,125)
         mat(k,1217) = -rxt(k,400)*y(k,125)
         mat(k,1192) = -rxt(k,411)*y(k,125)
         mat(k,910) = -rxt(k,456)*y(k,125)
         mat(k,972) = -rxt(k,459)*y(k,125)
         mat(k,1032) = -rxt(k,465)*y(k,125)
         mat(k,997) = -rxt(k,476)*y(k,125)
         mat(k,304) = -rxt(k,479)*y(k,125)
         mat(k,562) = rxt(k,233)*y(k,133)
         mat(k,1810) = rxt(k,200)*y(k,59)
         mat(k,935) = rxt(k,200)*y(k,55) + rxt(k,202)*y(k,133) + rxt(k,203)*y(k,221)
         mat(k,866) = rxt(k,247)*y(k,88)
         mat(k,1486) = rxt(k,247)*y(k,72) + rxt(k,184)*y(k,221)
         mat(k,473) = rxt(k,368)*y(k,221)
         mat(k,2338) = mat(k,2338) + rxt(k,170)*y(k,133) + rxt(k,169)*y(k,137)
         mat(k,1561) = mat(k,1561) + rxt(k,233)*y(k,19) + rxt(k,202)*y(k,59) &
                      + rxt(k,170)*y(k,124)
         mat(k,2123) = rxt(k,169)*y(k,124)
         mat(k,538) = rxt(k,318)*y(k,221)
         mat(k,1769) = mat(k,1769) + rxt(k,203)*y(k,59) + rxt(k,184)*y(k,88) &
                      + rxt(k,368)*y(k,108) + rxt(k,318)*y(k,142)
         mat(k,848) = -(rxt(k,334)*y(k,221))
         mat(k,1720) = -rxt(k,334)*y(k,126)
         mat(k,1055) = rxt(k,324)*y(k,125)
         mat(k,526) = .500_r8*rxt(k,394)*y(k,221)
         mat(k,395) = rxt(k,401)*y(k,221)
         mat(k,430) = rxt(k,405)*y(k,221)
         mat(k,1005) = rxt(k,406)*y(k,221)
         mat(k,1960) = rxt(k,324)*y(k,28)
         mat(k,1720) = mat(k,1720) + .500_r8*rxt(k,394)*y(k,99) + rxt(k,401)*y(k,101) &
                      + rxt(k,405)*y(k,114) + rxt(k,406)*y(k,115)
         mat(k,381) = -(rxt(k,466)*y(k,221))
         mat(k,1666) = -rxt(k,466)*y(k,127)
         mat(k,1839) = rxt(k,463)*y(k,219)
         mat(k,1020) = rxt(k,463)*y(k,207)
         mat(k,1555) = -(rxt(k,142)*y(k,137) + 4._r8*rxt(k,143)*y(k,133) + rxt(k,144) &
                      *y(k,134) + rxt(k,145)*y(k,76) + rxt(k,146)*y(k,78) + rxt(k,151) &
                      *y(k,207) + rxt(k,157)*y(k,221) + (rxt(k,168) + rxt(k,170) &
                      ) * y(k,124) + rxt(k,173)*y(k,125) + rxt(k,178)*y(k,123) &
                      + rxt(k,202)*y(k,59) + rxt(k,204)*y(k,58) + rxt(k,207)*y(k,84) &
                      + rxt(k,210)*y(k,91) + rxt(k,233)*y(k,19) + rxt(k,234)*y(k,18) &
                      + rxt(k,236)*y(k,80) + rxt(k,238)*y(k,90) + rxt(k,269)*y(k,41) &
                      + rxt(k,481)*y(k,140))
         mat(k,2117) = -rxt(k,142)*y(k,133)
         mat(k,2051) = -rxt(k,144)*y(k,133)
         mat(k,1243) = -rxt(k,145)*y(k,133)
         mat(k,596) = -rxt(k,146)*y(k,133)
         mat(k,1912) = -rxt(k,151)*y(k,133)
         mat(k,1763) = -rxt(k,157)*y(k,133)
         mat(k,2332) = -(rxt(k,168) + rxt(k,170)) * y(k,133)
         mat(k,1999) = -rxt(k,173)*y(k,133)
         mat(k,2287) = -rxt(k,178)*y(k,133)
         mat(k,932) = -rxt(k,202)*y(k,133)
         mat(k,1521) = -rxt(k,204)*y(k,133)
         mat(k,2194) = -rxt(k,207)*y(k,133)
         mat(k,824) = -rxt(k,210)*y(k,133)
         mat(k,561) = -rxt(k,233)*y(k,133)
         mat(k,2024) = -rxt(k,234)*y(k,133)
         mat(k,816) = -rxt(k,236)*y(k,133)
         mat(k,758) = -rxt(k,238)*y(k,133)
         mat(k,1937) = -rxt(k,269)*y(k,133)
         mat(k,365) = -rxt(k,481)*y(k,133)
         mat(k,1496) = rxt(k,149)*y(k,207)
         mat(k,660) = rxt(k,163)*y(k,123) + rxt(k,164)*y(k,124) + rxt(k,167)*y(k,134)
         mat(k,2287) = mat(k,2287) + rxt(k,163)*y(k,111)
         mat(k,2332) = mat(k,2332) + rxt(k,164)*y(k,111)
         mat(k,2051) = mat(k,2051) + rxt(k,167)*y(k,111) + rxt(k,483)*y(k,151) &
                      + rxt(k,490)*y(k,153) + (rxt(k,130)+rxt(k,131))*y(k,220)
         mat(k,2117) = mat(k,2117) + 2.000_r8*rxt(k,133)*y(k,220)
         mat(k,697) = rxt(k,483)*y(k,134)
         mat(k,1432) = rxt(k,490)*y(k,134)
         mat(k,1912) = mat(k,1912) + rxt(k,149)*y(k,75)
         mat(k,1598) = (rxt(k,130)+rxt(k,131))*y(k,134) + 2.000_r8*rxt(k,133)*y(k,137)
         mat(k,1763) = mat(k,1763) + 2.000_r8*rxt(k,159)*y(k,221)
         mat(k,2059) = -(rxt(k,130)*y(k,220) + rxt(k,136)*y(k,135) + rxt(k,144) &
                      *y(k,133) + rxt(k,150)*y(k,75) + rxt(k,167)*y(k,111) + rxt(k,315) &
                      *y(k,205) + rxt(k,483)*y(k,151) + rxt(k,490)*y(k,153))
         mat(k,1606) = -rxt(k,130)*y(k,134)
         mat(k,164) = -rxt(k,136)*y(k,134)
         mat(k,1563) = -rxt(k,144)*y(k,134)
         mat(k,1503) = -rxt(k,150)*y(k,134)
         mat(k,663) = -rxt(k,167)*y(k,134)
         mat(k,463) = -rxt(k,315)*y(k,134)
         mat(k,699) = -rxt(k,483)*y(k,134)
         mat(k,1437) = -rxt(k,490)*y(k,134)
         mat(k,1452) = rxt(k,225)*y(k,137) + rxt(k,224)*y(k,207)
         mat(k,2032) = 2.000_r8*rxt(k,226)*y(k,18) + (rxt(k,228)+rxt(k,229))*y(k,58) &
                      + rxt(k,234)*y(k,133) + rxt(k,230)*y(k,207)
         mat(k,1812) = rxt(k,193)*y(k,137) + rxt(k,191)*y(k,207)
         mat(k,1529) = (rxt(k,228)+rxt(k,229))*y(k,18) + (2.000_r8*rxt(k,195) &
                       +2.000_r8*rxt(k,196))*y(k,58) + rxt(k,204)*y(k,133) &
                      + rxt(k,198)*y(k,207) + rxt(k,206)*y(k,221)
         mat(k,1503) = mat(k,1503) + rxt(k,153)*y(k,137) + rxt(k,147)*y(k,207)
         mat(k,479) = rxt(k,162)*y(k,221)
         mat(k,663) = mat(k,663) + rxt(k,166)*y(k,124)
         mat(k,260) = rxt(k,180)*y(k,220)
         mat(k,2295) = rxt(k,177)*y(k,137)
         mat(k,2340) = rxt(k,166)*y(k,111) + rxt(k,168)*y(k,133) + rxt(k,169)*y(k,137)
         mat(k,2007) = rxt(k,173)*y(k,133) + rxt(k,171)*y(k,207)
         mat(k,1563) = mat(k,1563) + rxt(k,234)*y(k,18) + rxt(k,204)*y(k,58) &
                      + rxt(k,168)*y(k,124) + rxt(k,173)*y(k,125) &
                      + 2.000_r8*rxt(k,143)*y(k,133) + rxt(k,135)*y(k,135) &
                      + 2.000_r8*rxt(k,142)*y(k,137) + rxt(k,151)*y(k,207) &
                      + rxt(k,157)*y(k,221)
         mat(k,2059) = mat(k,2059) + 2.000_r8*rxt(k,136)*y(k,135)
         mat(k,164) = mat(k,164) + rxt(k,135)*y(k,133) + 2.000_r8*rxt(k,136)*y(k,134)
         mat(k,2125) = rxt(k,225)*y(k,16) + rxt(k,193)*y(k,55) + rxt(k,153)*y(k,75) &
                      + rxt(k,177)*y(k,123) + rxt(k,169)*y(k,124) &
                      + 2.000_r8*rxt(k,142)*y(k,133) + rxt(k,485)*y(k,151) &
                      + rxt(k,491)*y(k,153) + 2.000_r8*rxt(k,152)*y(k,207) + ( &
                      + 2.000_r8*rxt(k,132)+rxt(k,133))*y(k,220) + rxt(k,158)*y(k,221)
         mat(k,699) = mat(k,699) + rxt(k,485)*y(k,137)
         mat(k,1437) = mat(k,1437) + rxt(k,491)*y(k,137)
         mat(k,1167) = rxt(k,296)*y(k,207)
         mat(k,808) = rxt(k,327)*y(k,207)
         mat(k,2178) = rxt(k,273)*y(k,207) + .110_r8*rxt(k,276)*y(k,221)
         mat(k,1920) = rxt(k,224)*y(k,16) + rxt(k,230)*y(k,18) + rxt(k,191)*y(k,55) &
                      + rxt(k,198)*y(k,58) + rxt(k,147)*y(k,75) + rxt(k,171)*y(k,125) &
                      + rxt(k,151)*y(k,133) + 2.000_r8*rxt(k,152)*y(k,137) &
                      + rxt(k,296)*y(k,198) + rxt(k,327)*y(k,199) + rxt(k,273) &
                      *y(k,202) + 2.000_r8*rxt(k,161)*y(k,207) + rxt(k,156)*y(k,221) &
                      + rxt(k,335)*y(k,223)
         mat(k,1606) = mat(k,1606) + rxt(k,180)*y(k,112) + (2.000_r8*rxt(k,132) &
                       +rxt(k,133))*y(k,137)
         mat(k,1771) = rxt(k,206)*y(k,58) + rxt(k,162)*y(k,89) + rxt(k,157)*y(k,133) &
                      + rxt(k,158)*y(k,137) + .110_r8*rxt(k,276)*y(k,202) + rxt(k,156) &
                      *y(k,207)
         mat(k,793) = rxt(k,335)*y(k,207)
         mat(k,163) = -(rxt(k,135)*y(k,133) + rxt(k,136)*y(k,134))
         mat(k,1536) = -rxt(k,135)*y(k,135)
         mat(k,2039) = -rxt(k,136)*y(k,135)
         mat(k,1047) = rxt(k,137)*y(k,136)
         mat(k,1536) = mat(k,1536) + rxt(k,139)*y(k,136)
         mat(k,2039) = mat(k,2039) + rxt(k,140)*y(k,136)
         mat(k,165) = rxt(k,137)*y(k,62) + rxt(k,139)*y(k,133) + rxt(k,140)*y(k,134) &
                      + rxt(k,141)*y(k,137)
         mat(k,2071) = rxt(k,141)*y(k,136)
         mat(k,166) = -(rxt(k,137)*y(k,62) + rxt(k,139)*y(k,133) + rxt(k,140)*y(k,134) &
                      + rxt(k,141)*y(k,137))
         mat(k,1048) = -rxt(k,137)*y(k,136)
         mat(k,1537) = -rxt(k,139)*y(k,136)
         mat(k,2040) = -rxt(k,140)*y(k,136)
         mat(k,2072) = -rxt(k,141)*y(k,136)
         mat(k,2040) = mat(k,2040) + rxt(k,130)*y(k,220)
         mat(k,1579) = rxt(k,130)*y(k,134)
         mat(k,2126) = -((rxt(k,132) + rxt(k,133)) * y(k,220) + rxt(k,142)*y(k,133) &
                      + rxt(k,152)*y(k,207) + rxt(k,153)*y(k,75) + rxt(k,158)*y(k,221) &
                      + rxt(k,169)*y(k,124) + rxt(k,177)*y(k,123) + rxt(k,193)*y(k,55) &
                      + rxt(k,225)*y(k,16) + rxt(k,293)*y(k,24) + rxt(k,325)*y(k,28) &
                      + rxt(k,355)*y(k,104) + rxt(k,369)*y(k,110) + rxt(k,402)*y(k,97) &
                      + rxt(k,440)*y(k,144) + rxt(k,457)*y(k,5) + rxt(k,460)*y(k,109) &
                      + rxt(k,485)*y(k,151) + rxt(k,491)*y(k,153))
         mat(k,1607) = -(rxt(k,132) + rxt(k,133)) * y(k,137)
         mat(k,1564) = -rxt(k,142)*y(k,137)
         mat(k,1921) = -rxt(k,152)*y(k,137)
         mat(k,1504) = -rxt(k,153)*y(k,137)
         mat(k,1772) = -rxt(k,158)*y(k,137)
         mat(k,2341) = -rxt(k,169)*y(k,137)
         mat(k,2296) = -rxt(k,177)*y(k,137)
         mat(k,1813) = -rxt(k,193)*y(k,137)
         mat(k,1453) = -rxt(k,225)*y(k,137)
         mat(k,556) = -rxt(k,293)*y(k,137)
         mat(k,1071) = -rxt(k,325)*y(k,137)
         mat(k,1235) = -rxt(k,355)*y(k,137)
         mat(k,1366) = -rxt(k,369)*y(k,137)
         mat(k,846) = -rxt(k,402)*y(k,137)
         mat(k,466) = -rxt(k,440)*y(k,137)
         mat(k,911) = -rxt(k,457)*y(k,137)
         mat(k,973) = -rxt(k,460)*y(k,137)
         mat(k,700) = -rxt(k,485)*y(k,137)
         mat(k,1438) = -rxt(k,491)*y(k,137)
         mat(k,1564) = mat(k,1564) + rxt(k,144)*y(k,134)
         mat(k,2060) = rxt(k,144)*y(k,133)
         mat(k,1420) = .150_r8*rxt(k,307)*y(k,207)
         mat(k,1921) = mat(k,1921) + .150_r8*rxt(k,307)*y(k,201) + .150_r8*rxt(k,360) &
                      *y(k,215)
         mat(k,1387) = .150_r8*rxt(k,360)*y(k,207)
      end do
      end subroutine nlnmat06
      subroutine nlnmat07( avec_len, mat, y, rxt )
      use chem_mods, only : gas_pcnst, rxntot, nzcnt
      implicit none
!----------------------------------------------
! ... dummy arguments
!----------------------------------------------
      integer, intent(in) :: avec_len
      real(r8), intent(in) :: y(veclen,gas_pcnst)
      real(r8), intent(in) :: rxt(veclen,rxntot)
      real(r8), intent(inout) :: mat(veclen,nzcnt)
!----------------------------------------------
! ... local variables
!----------------------------------------------
      integer :: k
!----------------------------------------------
! ... complete matrix entries implicit species
!----------------------------------------------
      do k = 1,avec_len
         mat(k,327) = -(rxt(k,492)*y(k,153))
         mat(k,1425) = -rxt(k,492)*y(k,139)
         mat(k,2015) = rxt(k,227)*y(k,58)
         mat(k,1512) = rxt(k,227)*y(k,18) + 2.000_r8*rxt(k,197)*y(k,58)
         mat(k,359) = -(rxt(k,481)*y(k,133) + rxt(k,482)*y(k,221))
         mat(k,1538) = -rxt(k,481)*y(k,140)
         mat(k,1664) = -rxt(k,482)*y(k,140)
         mat(k,1085) = rxt(k,348)*y(k,221)
         mat(k,2221) = .100_r8*rxt(k,469)*y(k,225)
         mat(k,1644) = rxt(k,348)*y(k,92)
         mat(k,1108) = .100_r8*rxt(k,469)*y(k,123)
         mat(k,533) = -(rxt(k,318)*y(k,221))
         mat(k,1688) = -rxt(k,318)*y(k,142)
         mat(k,2309) = rxt(k,320)*y(k,201)
         mat(k,1393) = rxt(k,320)*y(k,124)
         mat(k,2302) = rxt(k,442)*y(k,192)
         mat(k,518) = rxt(k,442)*y(k,124)
         mat(k,464) = -(rxt(k,439)*y(k,124) + rxt(k,440)*y(k,137))
         mat(k,2305) = -rxt(k,439)*y(k,144)
         mat(k,2075) = -rxt(k,440)*y(k,144)
         mat(k,198) = .070_r8*rxt(k,426)*y(k,221)
         mat(k,2231) = rxt(k,424)*y(k,200)
         mat(k,181) = .060_r8*rxt(k,438)*y(k,221)
         mat(k,219) = .070_r8*rxt(k,454)*y(k,221)
         mat(k,616) = rxt(k,424)*y(k,123)
         mat(k,1678) = .070_r8*rxt(k,426)*y(k,65) + .060_r8*rxt(k,438)*y(k,145) &
                      + .070_r8*rxt(k,454)*y(k,188)
         mat(k,179) = -(rxt(k,438)*y(k,221))
         mat(k,1634) = -rxt(k,438)*y(k,145)
         mat(k,171) = .530_r8*rxt(k,415)*y(k,221)
         mat(k,1634) = mat(k,1634) + .530_r8*rxt(k,415)*y(k,6)
         mat(k,332) = -(rxt(k,441)*y(k,221))
         mat(k,1659) = -rxt(k,441)*y(k,146)
         mat(k,1836) = rxt(k,436)*y(k,222)
         mat(k,449) = rxt(k,436)*y(k,207)
         mat(k,541) = -(rxt(k,337)*y(k,221))
         mat(k,1689) = -rxt(k,337)*y(k,149)
         mat(k,1857) = rxt(k,335)*y(k,223)
         mat(k,786) = rxt(k,335)*y(k,207)
         mat(k,387) = -(rxt(k,341)*y(k,221))
         mat(k,1667) = -rxt(k,341)*y(k,150)
         mat(k,1840) = .850_r8*rxt(k,339)*y(k,224)
         mat(k,1138) = .850_r8*rxt(k,339)*y(k,207)
         mat(k,694) = -(rxt(k,483)*y(k,134) + rxt(k,485)*y(k,137) + rxt(k,488) &
                      *y(k,221))
         mat(k,2043) = -rxt(k,483)*y(k,151)
         mat(k,2079) = -rxt(k,485)*y(k,151)
         mat(k,1706) = -rxt(k,488)*y(k,151)
         mat(k,1428) = -(rxt(k,486)*y(k,18) + rxt(k,487)*y(k,58) + rxt(k,489)*y(k,124) &
                      + rxt(k,490)*y(k,134) + rxt(k,491)*y(k,137) + rxt(k,492) &
                      *y(k,139) + rxt(k,493)*y(k,221))
         mat(k,2019) = -rxt(k,486)*y(k,153)
         mat(k,1516) = -rxt(k,487)*y(k,153)
         mat(k,2326) = -rxt(k,489)*y(k,153)
         mat(k,2047) = -rxt(k,490)*y(k,153)
         mat(k,2111) = -rxt(k,491)*y(k,153)
         mat(k,329) = -rxt(k,492)*y(k,153)
         mat(k,1757) = -rxt(k,493)*y(k,153)
         mat(k,1549) = rxt(k,481)*y(k,140)
         mat(k,2047) = mat(k,2047) + rxt(k,483)*y(k,151)
         mat(k,2111) = mat(k,2111) + rxt(k,485)*y(k,151)
         mat(k,363) = rxt(k,481)*y(k,133)
         mat(k,695) = rxt(k,483)*y(k,134) + rxt(k,485)*y(k,137) + rxt(k,488)*y(k,221)
         mat(k,1757) = mat(k,1757) + rxt(k,488)*y(k,151)
         mat(k,879) = -(rxt(k,484)*y(k,221))
         mat(k,1724) = -rxt(k,484)*y(k,154)
         mat(k,2018) = rxt(k,486)*y(k,153)
         mat(k,1514) = rxt(k,487)*y(k,153)
         mat(k,300) = rxt(k,479)*y(k,125) + (rxt(k,480)+.500_r8*rxt(k,494))*y(k,221)
         mat(k,2317) = rxt(k,489)*y(k,153)
         mat(k,1962) = rxt(k,479)*y(k,66)
         mat(k,2044) = rxt(k,490)*y(k,153)
         mat(k,2083) = rxt(k,491)*y(k,153)
         mat(k,328) = rxt(k,492)*y(k,153)
         mat(k,361) = rxt(k,482)*y(k,221)
         mat(k,1427) = rxt(k,486)*y(k,18) + rxt(k,487)*y(k,58) + rxt(k,489)*y(k,124) &
                      + rxt(k,490)*y(k,134) + rxt(k,491)*y(k,137) + rxt(k,492) &
                      *y(k,139) + rxt(k,493)*y(k,221)
         mat(k,1724) = mat(k,1724) + (rxt(k,480)+.500_r8*rxt(k,494))*y(k,66) &
                      + rxt(k,482)*y(k,140) + rxt(k,493)*y(k,153)
         mat(k,263) = -(rxt(k,495)*y(k,233))
         mat(k,2348) = -rxt(k,495)*y(k,155)
         mat(k,878) = rxt(k,484)*y(k,221)
         mat(k,1650) = rxt(k,484)*y(k,154)
         mat(k,885) = .2202005_r8*rxt(k,513)*y(k,137)
         mat(k,945) = .0508005_r8*rxt(k,529)*y(k,137)
         mat(k,2209) = .1279005_r8*rxt(k,512)*y(k,194) + .0097005_r8*rxt(k,517) &
                      *y(k,196) + .0003005_r8*rxt(k,520)*y(k,211) &
                      + .1056005_r8*rxt(k,524)*y(k,212) + .0245005_r8*rxt(k,528) &
                      *y(k,218) + .0154005_r8*rxt(k,534)*y(k,228) &
                      + .0063005_r8*rxt(k,538)*y(k,231)
         mat(k,2066) = .2202005_r8*rxt(k,513)*y(k,5) + .0508005_r8*rxt(k,529)*y(k,109)
         mat(k,43) = .5931005_r8*rxt(k,531)*y(k,221)
         mat(k,49) = .1279005_r8*rxt(k,512)*y(k,123) + .2202005_r8*rxt(k,511)*y(k,207)
         mat(k,55) = .0097005_r8*rxt(k,517)*y(k,123) + .0023005_r8*rxt(k,516)*y(k,207)
         mat(k,1819) = .2202005_r8*rxt(k,511)*y(k,194) + .0023005_r8*rxt(k,516) &
                      *y(k,196) + .0031005_r8*rxt(k,519)*y(k,211) &
                      + .2381005_r8*rxt(k,523)*y(k,212) + .0508005_r8*rxt(k,527) &
                      *y(k,218) + .1364005_r8*rxt(k,533)*y(k,228) &
                      + .1677005_r8*rxt(k,537)*y(k,231)
         mat(k,61) = .0003005_r8*rxt(k,520)*y(k,123) + .0031005_r8*rxt(k,519)*y(k,207)
         mat(k,67) = .1056005_r8*rxt(k,524)*y(k,123) + .2381005_r8*rxt(k,523)*y(k,207)
         mat(k,75) = .0245005_r8*rxt(k,528)*y(k,123) + .0508005_r8*rxt(k,527)*y(k,207)
         mat(k,1613) = .5931005_r8*rxt(k,531)*y(k,176)
         mat(k,81) = .0154005_r8*rxt(k,534)*y(k,123) + .1364005_r8*rxt(k,533)*y(k,207)
         mat(k,87) = .0063005_r8*rxt(k,538)*y(k,123) + .1677005_r8*rxt(k,537)*y(k,207)
         mat(k,886) = .2067005_r8*rxt(k,513)*y(k,137)
         mat(k,946) = .1149005_r8*rxt(k,529)*y(k,137)
         mat(k,2210) = .1792005_r8*rxt(k,512)*y(k,194) + .0034005_r8*rxt(k,517) &
                      *y(k,196) + .0003005_r8*rxt(k,520)*y(k,211) &
                      + .1026005_r8*rxt(k,524)*y(k,212) + .0082005_r8*rxt(k,528) &
                      *y(k,218) + .0452005_r8*rxt(k,534)*y(k,228) &
                      + .0237005_r8*rxt(k,538)*y(k,231)
         mat(k,2067) = .2067005_r8*rxt(k,513)*y(k,5) + .1149005_r8*rxt(k,529)*y(k,109)
         mat(k,44) = .1534005_r8*rxt(k,531)*y(k,221)
         mat(k,50) = .1792005_r8*rxt(k,512)*y(k,123) + .2067005_r8*rxt(k,511)*y(k,207)
         mat(k,56) = .0034005_r8*rxt(k,517)*y(k,123) + .0008005_r8*rxt(k,516)*y(k,207)
         mat(k,1820) = .2067005_r8*rxt(k,511)*y(k,194) + .0008005_r8*rxt(k,516) &
                      *y(k,196) + .0035005_r8*rxt(k,519)*y(k,211) &
                      + .1308005_r8*rxt(k,523)*y(k,212) + .1149005_r8*rxt(k,527) &
                      *y(k,218) + .0101005_r8*rxt(k,533)*y(k,228) &
                      + .0174005_r8*rxt(k,537)*y(k,231)
         mat(k,62) = .0003005_r8*rxt(k,520)*y(k,123) + .0035005_r8*rxt(k,519)*y(k,207)
         mat(k,68) = .1026005_r8*rxt(k,524)*y(k,123) + .1308005_r8*rxt(k,523)*y(k,207)
         mat(k,76) = .0082005_r8*rxt(k,528)*y(k,123) + .1149005_r8*rxt(k,527)*y(k,207)
         mat(k,1614) = .1534005_r8*rxt(k,531)*y(k,176)
         mat(k,82) = .0452005_r8*rxt(k,534)*y(k,123) + .0101005_r8*rxt(k,533)*y(k,207)
         mat(k,88) = .0237005_r8*rxt(k,538)*y(k,123) + .0174005_r8*rxt(k,537)*y(k,207)
         mat(k,887) = .0653005_r8*rxt(k,513)*y(k,137)
         mat(k,947) = .0348005_r8*rxt(k,529)*y(k,137)
         mat(k,2211) = .0676005_r8*rxt(k,512)*y(k,194) + .1579005_r8*rxt(k,517) &
                      *y(k,196) + .0073005_r8*rxt(k,520)*y(k,211) &
                      + .0521005_r8*rxt(k,524)*y(k,212) + .0772005_r8*rxt(k,528) &
                      *y(k,218) + .0966005_r8*rxt(k,534)*y(k,228) &
                      + .0025005_r8*rxt(k,538)*y(k,231)
         mat(k,2068) = .0653005_r8*rxt(k,513)*y(k,5) + .0348005_r8*rxt(k,529)*y(k,109)
         mat(k,45) = .0459005_r8*rxt(k,531)*y(k,221)
         mat(k,51) = .0676005_r8*rxt(k,512)*y(k,123) + .0653005_r8*rxt(k,511)*y(k,207)
         mat(k,57) = .1579005_r8*rxt(k,517)*y(k,123) + .0843005_r8*rxt(k,516)*y(k,207)
         mat(k,1821) = .0653005_r8*rxt(k,511)*y(k,194) + .0843005_r8*rxt(k,516) &
                      *y(k,196) + .0003005_r8*rxt(k,519)*y(k,211) &
                      + .0348005_r8*rxt(k,523)*y(k,212) + .0348005_r8*rxt(k,527) &
                      *y(k,218) + .0763005_r8*rxt(k,533)*y(k,228) + .086_r8*rxt(k,537) &
                      *y(k,231)
         mat(k,63) = .0073005_r8*rxt(k,520)*y(k,123) + .0003005_r8*rxt(k,519)*y(k,207)
         mat(k,69) = .0521005_r8*rxt(k,524)*y(k,123) + .0348005_r8*rxt(k,523)*y(k,207)
         mat(k,77) = .0772005_r8*rxt(k,528)*y(k,123) + .0348005_r8*rxt(k,527)*y(k,207)
         mat(k,1615) = .0459005_r8*rxt(k,531)*y(k,176)
         mat(k,83) = .0966005_r8*rxt(k,534)*y(k,123) + .0763005_r8*rxt(k,533)*y(k,207)
         mat(k,89) = .0025005_r8*rxt(k,538)*y(k,123) + .086_r8*rxt(k,537)*y(k,207)
         mat(k,888) = .1749305_r8*rxt(k,510)*y(k,125) + .1284005_r8*rxt(k,513) &
                      *y(k,137)
         mat(k,829) = .0590245_r8*rxt(k,518)*y(k,125) + .0033005_r8*rxt(k,521) &
                      *y(k,137)
         mat(k,948) = .1749305_r8*rxt(k,526)*y(k,125) + .0554005_r8*rxt(k,529) &
                      *y(k,137)
         mat(k,2212) = .079_r8*rxt(k,512)*y(k,194) + .0059005_r8*rxt(k,517)*y(k,196) &
                      + .0057005_r8*rxt(k,520)*y(k,211) + .0143005_r8*rxt(k,524) &
                      *y(k,212) + .0332005_r8*rxt(k,528)*y(k,218) &
                      + .0073005_r8*rxt(k,534)*y(k,228) + .011_r8*rxt(k,538)*y(k,231)
         mat(k,1952) = .1749305_r8*rxt(k,510)*y(k,5) + .0590245_r8*rxt(k,518)*y(k,97) &
                      + .1749305_r8*rxt(k,526)*y(k,109)
         mat(k,2069) = .1284005_r8*rxt(k,513)*y(k,5) + .0033005_r8*rxt(k,521)*y(k,97) &
                      + .0554005_r8*rxt(k,529)*y(k,109)
         mat(k,46) = .0085005_r8*rxt(k,531)*y(k,221)
         mat(k,52) = .079_r8*rxt(k,512)*y(k,123) + .1284005_r8*rxt(k,511)*y(k,207)
         mat(k,58) = .0059005_r8*rxt(k,517)*y(k,123) + .0443005_r8*rxt(k,516)*y(k,207)
         mat(k,1822) = .1284005_r8*rxt(k,511)*y(k,194) + .0443005_r8*rxt(k,516) &
                      *y(k,196) + .0271005_r8*rxt(k,519)*y(k,211) &
                      + .0076005_r8*rxt(k,523)*y(k,212) + .0554005_r8*rxt(k,527) &
                      *y(k,218) + .2157005_r8*rxt(k,533)*y(k,228) &
                      + .0512005_r8*rxt(k,537)*y(k,231)
         mat(k,64) = .0057005_r8*rxt(k,520)*y(k,123) + .0271005_r8*rxt(k,519)*y(k,207)
         mat(k,70) = .0143005_r8*rxt(k,524)*y(k,123) + .0076005_r8*rxt(k,523)*y(k,207)
         mat(k,78) = .0332005_r8*rxt(k,528)*y(k,123) + .0554005_r8*rxt(k,527)*y(k,207)
         mat(k,1616) = .0085005_r8*rxt(k,531)*y(k,176)
         mat(k,84) = .0073005_r8*rxt(k,534)*y(k,123) + .2157005_r8*rxt(k,533)*y(k,207)
         mat(k,90) = .011_r8*rxt(k,538)*y(k,123) + .0512005_r8*rxt(k,537)*y(k,207)
         mat(k,889) = .5901905_r8*rxt(k,510)*y(k,125) + .114_r8*rxt(k,513)*y(k,137)
         mat(k,830) = .0250245_r8*rxt(k,518)*y(k,125)
         mat(k,949) = .5901905_r8*rxt(k,526)*y(k,125) + .1278005_r8*rxt(k,529) &
                      *y(k,137)
         mat(k,2213) = .1254005_r8*rxt(k,512)*y(k,194) + .0536005_r8*rxt(k,517) &
                      *y(k,196) + .0623005_r8*rxt(k,520)*y(k,211) &
                      + .0166005_r8*rxt(k,524)*y(k,212) + .130_r8*rxt(k,528)*y(k,218) &
                      + .238_r8*rxt(k,534)*y(k,228) + .1185005_r8*rxt(k,538)*y(k,231)
         mat(k,1953) = .5901905_r8*rxt(k,510)*y(k,5) + .0250245_r8*rxt(k,518)*y(k,97) &
                      + .5901905_r8*rxt(k,526)*y(k,109)
         mat(k,2070) = .114_r8*rxt(k,513)*y(k,5) + .1278005_r8*rxt(k,529)*y(k,109)
         mat(k,47) = .0128005_r8*rxt(k,531)*y(k,221)
         mat(k,53) = .1254005_r8*rxt(k,512)*y(k,123) + .114_r8*rxt(k,511)*y(k,207)
         mat(k,59) = .0536005_r8*rxt(k,517)*y(k,123) + .1621005_r8*rxt(k,516)*y(k,207)
         mat(k,1823) = .114_r8*rxt(k,511)*y(k,194) + .1621005_r8*rxt(k,516)*y(k,196) &
                      + .0474005_r8*rxt(k,519)*y(k,211) + .0113005_r8*rxt(k,523) &
                      *y(k,212) + .1278005_r8*rxt(k,527)*y(k,218) &
                      + .0738005_r8*rxt(k,533)*y(k,228) + .1598005_r8*rxt(k,537) &
                      *y(k,231)
         mat(k,65) = .0623005_r8*rxt(k,520)*y(k,123) + .0474005_r8*rxt(k,519)*y(k,207)
         mat(k,71) = .0166005_r8*rxt(k,524)*y(k,123) + .0113005_r8*rxt(k,523)*y(k,207)
         mat(k,79) = .130_r8*rxt(k,528)*y(k,123) + .1278005_r8*rxt(k,527)*y(k,207)
         mat(k,1617) = .0128005_r8*rxt(k,531)*y(k,176)
         mat(k,85) = .238_r8*rxt(k,534)*y(k,123) + .0738005_r8*rxt(k,533)*y(k,207)
         mat(k,91) = .1185005_r8*rxt(k,538)*y(k,123) + .1598005_r8*rxt(k,537)*y(k,207)
      end do
      end subroutine nlnmat07
      subroutine nlnmat08( avec_len, mat, y, rxt )
      use chem_mods, only : gas_pcnst, rxntot, nzcnt
      implicit none
!----------------------------------------------
! ... dummy arguments
!----------------------------------------------
      integer, intent(in) :: avec_len
      real(r8), intent(in) :: y(veclen,gas_pcnst)
      real(r8), intent(in) :: rxt(veclen,rxntot)
      real(r8), intent(inout) :: mat(veclen,nzcnt)
!----------------------------------------------
! ... local variables
!----------------------------------------------
      integer :: k
!----------------------------------------------
! ... complete matrix entries implicit species
!----------------------------------------------
      do k = 1,avec_len
         mat(k,48) = -(rxt(k,531)*y(k,221))
         mat(k,1618) = -rxt(k,531)*y(k,176)
         mat(k,191) = .100_r8*rxt(k,446)*y(k,221)
         mat(k,209) = .230_r8*rxt(k,448)*y(k,221)
         mat(k,1638) = .100_r8*rxt(k,446)*y(k,184) + .230_r8*rxt(k,448)*y(k,186)
         mat(k,634) = -(rxt(k,470)*y(k,221))
         mat(k,1700) = -rxt(k,470)*y(k,178)
         mat(k,1862) = rxt(k,468)*y(k,225)
         mat(k,1109) = rxt(k,468)*y(k,207)
         mat(k,609) = -(rxt(k,471)*y(k,221))
         mat(k,1697) = -rxt(k,471)*y(k,179)
         mat(k,2240) = .200_r8*rxt(k,464)*y(k,219) + .200_r8*rxt(k,474)*y(k,226)
         mat(k,2136) = .500_r8*rxt(k,462)*y(k,219)
         mat(k,1021) = .200_r8*rxt(k,464)*y(k,123) + .500_r8*rxt(k,462)*y(k,202)
         mat(k,978) = .200_r8*rxt(k,474)*y(k,123)
         mat(k,489) = -(rxt(k,475)*y(k,221))
         mat(k,1682) = -rxt(k,475)*y(k,180)
         mat(k,1853) = rxt(k,473)*y(k,226)
         mat(k,977) = rxt(k,473)*y(k,207)
         mat(k,990) = -(rxt(k,476)*y(k,125) + rxt(k,477)*y(k,221))
         mat(k,1968) = -rxt(k,476)*y(k,181)
         mat(k,1731) = -rxt(k,477)*y(k,181)
         mat(k,898) = .330_r8*rxt(k,457)*y(k,137)
         mat(k,958) = .330_r8*rxt(k,460)*y(k,137)
         mat(k,2258) = .800_r8*rxt(k,464)*y(k,219) + .800_r8*rxt(k,474)*y(k,226)
         mat(k,1968) = mat(k,1968) + rxt(k,465)*y(k,219)
         mat(k,2089) = .330_r8*rxt(k,457)*y(k,5) + .330_r8*rxt(k,460)*y(k,109)
         mat(k,610) = rxt(k,471)*y(k,221)
         mat(k,2143) = .500_r8*rxt(k,462)*y(k,219) + rxt(k,472)*y(k,226)
         mat(k,1023) = .800_r8*rxt(k,464)*y(k,123) + rxt(k,465)*y(k,125) &
                      + .500_r8*rxt(k,462)*y(k,202)
         mat(k,1731) = mat(k,1731) + rxt(k,471)*y(k,179)
         mat(k,981) = .800_r8*rxt(k,474)*y(k,123) + rxt(k,472)*y(k,202)
         mat(k,1037) = -(rxt(k,478)*y(k,221))
         mat(k,1735) = -rxt(k,478)*y(k,182)
         mat(k,901) = .300_r8*rxt(k,457)*y(k,137)
         mat(k,961) = .300_r8*rxt(k,460)*y(k,137)
         mat(k,2262) = .900_r8*rxt(k,469)*y(k,225)
         mat(k,2092) = .300_r8*rxt(k,457)*y(k,5) + .300_r8*rxt(k,460)*y(k,109)
         mat(k,2147) = rxt(k,467)*y(k,225)
         mat(k,1112) = .900_r8*rxt(k,469)*y(k,123) + rxt(k,467)*y(k,202)
         mat(k,647) = -(rxt(k,445)*y(k,221))
         mat(k,1701) = -rxt(k,445)*y(k,183)
         mat(k,1863) = rxt(k,443)*y(k,227)
         mat(k,710) = rxt(k,443)*y(k,207)
         mat(k,189) = -(rxt(k,446)*y(k,221))
         mat(k,1636) = -rxt(k,446)*y(k,184)
         mat(k,205) = -(rxt(k,412)*y(k,221))
         mat(k,1639) = -rxt(k,412)*y(k,185)
         mat(k,1832) = rxt(k,409)*y(k,229)
         mat(k,1178) = rxt(k,409)*y(k,207)
         mat(k,210) = -(rxt(k,448)*y(k,221))
         mat(k,1640) = -rxt(k,448)*y(k,186)
         mat(k,683) = -(rxt(k,451)*y(k,221))
         mat(k,1705) = -rxt(k,451)*y(k,187)
         mat(k,1866) = rxt(k,449)*y(k,230)
         mat(k,734) = rxt(k,449)*y(k,207)
         mat(k,218) = -(rxt(k,454)*y(k,221))
         mat(k,1641) = -rxt(k,454)*y(k,188)
         mat(k,211) = .150_r8*rxt(k,448)*y(k,221)
         mat(k,1641) = mat(k,1641) + .150_r8*rxt(k,448)*y(k,186)
         mat(k,423) = -(rxt(k,455)*y(k,221))
         mat(k,1673) = -rxt(k,455)*y(k,189)
         mat(k,1845) = rxt(k,452)*y(k,232)
         mat(k,505) = rxt(k,452)*y(k,207)
         mat(k,519) = -(rxt(k,413)*y(k,207) + rxt(k,414)*y(k,123) + rxt(k,442) &
                      *y(k,124))
         mat(k,1856) = -rxt(k,413)*y(k,192)
         mat(k,2235) = -rxt(k,414)*y(k,192)
         mat(k,2308) = -rxt(k,442)*y(k,192)
         mat(k,241) = rxt(k,419)*y(k,221)
         mat(k,1686) = rxt(k,419)*y(k,21)
         mat(k,917) = -(rxt(k,374)*y(k,207) + (rxt(k,375) + rxt(k,376)) * y(k,123))
         mat(k,1881) = -rxt(k,374)*y(k,193)
         mat(k,2255) = -(rxt(k,375) + rxt(k,376)) * y(k,193)
         mat(k,626) = rxt(k,377)*y(k,221)
         mat(k,229) = rxt(k,378)*y(k,221)
         mat(k,1726) = rxt(k,377)*y(k,2) + rxt(k,378)*y(k,14)
         mat(k,54) = -(rxt(k,511)*y(k,207) + rxt(k,512)*y(k,123))
         mat(k,1824) = -rxt(k,511)*y(k,194)
         mat(k,2214) = -rxt(k,512)*y(k,194)
         mat(k,890) = rxt(k,514)*y(k,221)
         mat(k,1619) = rxt(k,514)*y(k,5)
         mat(k,498) = -(rxt(k,416)*y(k,207) + rxt(k,417)*y(k,123))
         mat(k,1854) = -rxt(k,416)*y(k,195)
         mat(k,2232) = -rxt(k,417)*y(k,195)
         mat(k,172) = .350_r8*rxt(k,415)*y(k,221)
         mat(k,419) = rxt(k,418)*y(k,221)
         mat(k,1683) = .350_r8*rxt(k,415)*y(k,6) + rxt(k,418)*y(k,7)
         mat(k,60) = -(rxt(k,516)*y(k,207) + rxt(k,517)*y(k,123))
         mat(k,1825) = -rxt(k,516)*y(k,196)
         mat(k,2215) = -rxt(k,517)*y(k,196)
         mat(k,168) = rxt(k,515)*y(k,221)
         mat(k,1620) = rxt(k,515)*y(k,6)
         mat(k,437) = -(rxt(k,420)*y(k,207) + rxt(k,422)*y(k,123))
         mat(k,1846) = -rxt(k,420)*y(k,197)
         mat(k,2226) = -rxt(k,422)*y(k,197)
         mat(k,339) = rxt(k,421)*y(k,221)
         mat(k,192) = .070_r8*rxt(k,446)*y(k,221)
         mat(k,212) = .060_r8*rxt(k,448)*y(k,221)
         mat(k,1675) = rxt(k,421)*y(k,22) + .070_r8*rxt(k,446)*y(k,184) &
                      + .060_r8*rxt(k,448)*y(k,186)
         mat(k,1158) = -(4._r8*rxt(k,294)*y(k,198) + rxt(k,295)*y(k,202) + rxt(k,296) &
                      *y(k,207) + rxt(k,297)*y(k,125) + (rxt(k,321) + rxt(k,322) &
                      ) * y(k,123))
         mat(k,2154) = -rxt(k,295)*y(k,198)
         mat(k,1894) = -rxt(k,296)*y(k,198)
         mat(k,1981) = -rxt(k,297)*y(k,198)
         mat(k,2270) = -(rxt(k,321) + rxt(k,322)) * y(k,198)
         mat(k,348) = .500_r8*rxt(k,299)*y(k,221)
         mat(k,294) = rxt(k,300)*y(k,55) + rxt(k,301)*y(k,221)
         mat(k,1794) = rxt(k,300)*y(k,27)
         mat(k,1744) = .500_r8*rxt(k,299)*y(k,26) + rxt(k,301)*y(k,27)
         mat(k,802) = -(rxt(k,326)*y(k,202) + rxt(k,327)*y(k,207) + rxt(k,328) &
                      *y(k,123))
         mat(k,2139) = -rxt(k,326)*y(k,199)
         mat(k,1875) = -rxt(k,327)*y(k,199)
         mat(k,2251) = -rxt(k,328)*y(k,199)
         mat(k,400) = rxt(k,329)*y(k,221)
         mat(k,110) = rxt(k,330)*y(k,221)
         mat(k,1716) = rxt(k,329)*y(k,29) + rxt(k,330)*y(k,30)
         mat(k,617) = -(rxt(k,423)*y(k,207) + rxt(k,424)*y(k,123))
         mat(k,1860) = -rxt(k,423)*y(k,200)
         mat(k,2241) = -rxt(k,424)*y(k,200)
         mat(k,273) = rxt(k,425)*y(k,221)
         mat(k,2241) = mat(k,2241) + rxt(k,414)*y(k,192)
         mat(k,2077) = rxt(k,440)*y(k,144)
         mat(k,465) = rxt(k,440)*y(k,137)
         mat(k,520) = rxt(k,414)*y(k,123) + .400_r8*rxt(k,413)*y(k,207)
         mat(k,1860) = mat(k,1860) + .400_r8*rxt(k,413)*y(k,192)
         mat(k,1698) = rxt(k,425)*y(k,31)
         mat(k,1411) = -(4._r8*rxt(k,305)*y(k,201) + rxt(k,306)*y(k,202) + rxt(k,307) &
                      *y(k,207) + rxt(k,308)*y(k,123) + rxt(k,309)*y(k,125) + rxt(k,320) &
                      *y(k,124) + rxt(k,349)*y(k,213) + rxt(k,382)*y(k,209) + rxt(k,387) &
                      *y(k,210) + rxt(k,396)*y(k,100) + rxt(k,407)*y(k,229))
         mat(k,2165) = -rxt(k,306)*y(k,201)
         mat(k,1906) = -rxt(k,307)*y(k,201)
         mat(k,2281) = -rxt(k,308)*y(k,201)
         mat(k,1992) = -rxt(k,309)*y(k,201)
         mat(k,2325) = -rxt(k,320)*y(k,201)
         mat(k,1335) = -rxt(k,349)*y(k,201)
         mat(k,1277) = -rxt(k,382)*y(k,201)
         mat(k,1312) = -rxt(k,387)*y(k,201)
         mat(k,1211) = -rxt(k,396)*y(k,201)
         mat(k,1187) = -rxt(k,407)*y(k,201)
         mat(k,906) = .060_r8*rxt(k,457)*y(k,137)
         mat(k,1078) = rxt(k,302)*y(k,125) + rxt(k,303)*y(k,221)
         mat(k,1253) = rxt(k,331)*y(k,125) + rxt(k,332)*y(k,221)
         mat(k,604) = .500_r8*rxt(k,311)*y(k,221)
         mat(k,841) = .080_r8*rxt(k,402)*y(k,137)
         mat(k,1229) = .100_r8*rxt(k,355)*y(k,137)
         mat(k,968) = .060_r8*rxt(k,460)*y(k,137)
         mat(k,1357) = .280_r8*rxt(k,369)*y(k,137)
         mat(k,2281) = mat(k,2281) + .530_r8*rxt(k,353)*y(k,213) + rxt(k,362)*y(k,215) &
                      + rxt(k,365)*y(k,217) + rxt(k,340)*y(k,224)
         mat(k,1992) = mat(k,1992) + rxt(k,302)*y(k,44) + rxt(k,331)*y(k,48) &
                      + .530_r8*rxt(k,352)*y(k,213) + rxt(k,363)*y(k,215)
         mat(k,2110) = .060_r8*rxt(k,457)*y(k,5) + .080_r8*rxt(k,402)*y(k,97) &
                      + .100_r8*rxt(k,355)*y(k,104) + .060_r8*rxt(k,460)*y(k,109) &
                      + .280_r8*rxt(k,369)*y(k,110)
         mat(k,1041) = .650_r8*rxt(k,478)*y(k,221)
         mat(k,1411) = mat(k,1411) + .530_r8*rxt(k,349)*y(k,213)
         mat(k,2165) = mat(k,2165) + .260_r8*rxt(k,350)*y(k,213) + rxt(k,359)*y(k,215) &
                      + .300_r8*rxt(k,338)*y(k,224)
         mat(k,1906) = mat(k,1906) + .450_r8*rxt(k,360)*y(k,215) + .200_r8*rxt(k,364) &
                      *y(k,217) + .150_r8*rxt(k,339)*y(k,224)
         mat(k,1335) = mat(k,1335) + .530_r8*rxt(k,353)*y(k,123) + .530_r8*rxt(k,352) &
                      *y(k,125) + .530_r8*rxt(k,349)*y(k,201) + .260_r8*rxt(k,350) &
                      *y(k,202)
         mat(k,1379) = rxt(k,362)*y(k,123) + rxt(k,363)*y(k,125) + rxt(k,359)*y(k,202) &
                      + .450_r8*rxt(k,360)*y(k,207) + 4.000_r8*rxt(k,361)*y(k,215)
         mat(k,725) = rxt(k,365)*y(k,123) + .200_r8*rxt(k,364)*y(k,207)
         mat(k,1756) = rxt(k,303)*y(k,44) + rxt(k,332)*y(k,48) + .500_r8*rxt(k,311) &
                      *y(k,50) + .650_r8*rxt(k,478)*y(k,182)
         mat(k,1143) = rxt(k,340)*y(k,123) + .300_r8*rxt(k,338)*y(k,202) &
                      + .150_r8*rxt(k,339)*y(k,207)
         mat(k,2180) = -(rxt(k,194)*y(k,58) + (4._r8*rxt(k,271) + 4._r8*rxt(k,272) &
                      ) * y(k,202) + rxt(k,273)*y(k,207) + rxt(k,274)*y(k,123) &
                      + rxt(k,275)*y(k,125) + rxt(k,276)*y(k,221) + rxt(k,295) &
                      *y(k,198) + rxt(k,306)*y(k,201) + rxt(k,326)*y(k,199) + rxt(k,338) &
                      *y(k,224) + rxt(k,350)*y(k,213) + rxt(k,359)*y(k,215) + rxt(k,383) &
                      *y(k,209) + rxt(k,388)*y(k,210) + rxt(k,397)*y(k,100) + rxt(k,408) &
                      *y(k,229) + rxt(k,462)*y(k,219) + rxt(k,467)*y(k,225) + rxt(k,472) &
                      *y(k,226))
         mat(k,1531) = -rxt(k,194)*y(k,202)
         mat(k,1922) = -rxt(k,273)*y(k,202)
         mat(k,2297) = -rxt(k,274)*y(k,202)
         mat(k,2009) = -rxt(k,275)*y(k,202)
         mat(k,1773) = -rxt(k,276)*y(k,202)
         mat(k,1168) = -rxt(k,295)*y(k,202)
         mat(k,1421) = -rxt(k,306)*y(k,202)
         mat(k,809) = -rxt(k,326)*y(k,202)
         mat(k,1147) = -rxt(k,338)*y(k,202)
         mat(k,1343) = -rxt(k,350)*y(k,202)
         mat(k,1388) = -rxt(k,359)*y(k,202)
         mat(k,1286) = -rxt(k,383)*y(k,202)
         mat(k,1321) = -rxt(k,388)*y(k,202)
         mat(k,1219) = -rxt(k,397)*y(k,202)
         mat(k,1194) = -rxt(k,408)*y(k,202)
         mat(k,1033) = -rxt(k,462)*y(k,202)
         mat(k,1125) = -rxt(k,467)*y(k,202)
         mat(k,987) = -rxt(k,472)*y(k,202)
         mat(k,1072) = .280_r8*rxt(k,325)*y(k,137)
         mat(k,669) = rxt(k,310)*y(k,221)
         mat(k,409) = .700_r8*rxt(k,278)*y(k,221)
         mat(k,1471) = rxt(k,188)*y(k,55) + rxt(k,244)*y(k,72) + rxt(k,285)*y(k,220) &
                      + rxt(k,279)*y(k,221)
         mat(k,1814) = rxt(k,188)*y(k,53)
         mat(k,867) = rxt(k,244)*y(k,53)
         mat(k,847) = .050_r8*rxt(k,402)*y(k,137)
         mat(k,1219) = mat(k,1219) + rxt(k,396)*y(k,201)
         mat(k,2297) = mat(k,2297) + rxt(k,308)*y(k,201) + .830_r8*rxt(k,428)*y(k,203) &
                      + .170_r8*rxt(k,434)*y(k,216)
         mat(k,2009) = mat(k,2009) + rxt(k,309)*y(k,201)
         mat(k,2127) = .280_r8*rxt(k,325)*y(k,28) + .050_r8*rxt(k,402)*y(k,97)
         mat(k,1421) = mat(k,1421) + rxt(k,396)*y(k,100) + rxt(k,308)*y(k,123) &
                      + rxt(k,309)*y(k,125) + 4.000_r8*rxt(k,305)*y(k,201) &
                      + .900_r8*rxt(k,306)*y(k,202) + .490_r8*rxt(k,307)*y(k,207) &
                      + rxt(k,382)*y(k,209) + rxt(k,387)*y(k,210) + rxt(k,349) &
                      *y(k,213) + rxt(k,358)*y(k,215) + rxt(k,407)*y(k,229)
         mat(k,2180) = mat(k,2180) + .900_r8*rxt(k,306)*y(k,201)
         mat(k,752) = .830_r8*rxt(k,428)*y(k,123) + .330_r8*rxt(k,427)*y(k,207)
         mat(k,1922) = mat(k,1922) + .490_r8*rxt(k,307)*y(k,201) + .330_r8*rxt(k,427) &
                      *y(k,203) + .070_r8*rxt(k,433)*y(k,216)
         mat(k,1286) = mat(k,1286) + rxt(k,382)*y(k,201)
         mat(k,1321) = mat(k,1321) + rxt(k,387)*y(k,201)
         mat(k,1343) = mat(k,1343) + rxt(k,349)*y(k,201)
         mat(k,1388) = mat(k,1388) + rxt(k,358)*y(k,201)
         mat(k,875) = .170_r8*rxt(k,434)*y(k,123) + .070_r8*rxt(k,433)*y(k,207)
         mat(k,1608) = rxt(k,285)*y(k,53)
         mat(k,1773) = mat(k,1773) + rxt(k,310)*y(k,49) + .700_r8*rxt(k,278)*y(k,52) &
                      + rxt(k,279)*y(k,53)
         mat(k,1194) = mat(k,1194) + rxt(k,407)*y(k,201)
      end do
      end subroutine nlnmat08
      subroutine nlnmat09( avec_len, mat, y, rxt )
      use chem_mods, only : gas_pcnst, rxntot, nzcnt
      implicit none
!----------------------------------------------
! ... dummy arguments
!----------------------------------------------
      integer, intent(in) :: avec_len
      real(r8), intent(in) :: y(veclen,gas_pcnst)
      real(r8), intent(in) :: rxt(veclen,rxntot)
      real(r8), intent(inout) :: mat(veclen,nzcnt)
!----------------------------------------------
! ... local variables
!----------------------------------------------
      integer :: k
!----------------------------------------------
! ... complete matrix entries implicit species
!----------------------------------------------
      do k = 1,avec_len
         mat(k,747) = -(rxt(k,427)*y(k,207) + rxt(k,428)*y(k,123) + rxt(k,429) &
                      *y(k,124))
         mat(k,1871) = -rxt(k,427)*y(k,203)
         mat(k,2247) = -rxt(k,428)*y(k,203)
         mat(k,2314) = -rxt(k,429)*y(k,203)
         mat(k,565) = -((rxt(k,346) + rxt(k,347)) * y(k,123))
         mat(k,2237) = -(rxt(k,346) + rxt(k,347)) * y(k,204)
         mat(k,352) = rxt(k,345)*y(k,221)
         mat(k,1691) = rxt(k,345)*y(k,15)
         mat(k,459) = -(rxt(k,315)*y(k,134))
         mat(k,2041) = -rxt(k,315)*y(k,205)
         mat(k,2230) = .750_r8*rxt(k,313)*y(k,206)
         mat(k,765) = .750_r8*rxt(k,313)*y(k,123)
         mat(k,766) = -(rxt(k,312)*y(k,207) + rxt(k,313)*y(k,123))
         mat(k,1873) = -rxt(k,312)*y(k,206)
         mat(k,2248) = -rxt(k,313)*y(k,206)
         mat(k,550) = rxt(k,319)*y(k,221)
         mat(k,1712) = rxt(k,319)*y(k,24)
         mat(k,1916) = -((rxt(k,147) + rxt(k,148) + rxt(k,149)) * y(k,75) + rxt(k,151) &
                      *y(k,133) + rxt(k,152)*y(k,137) + rxt(k,156)*y(k,221) &
                      + 4._r8*rxt(k,161)*y(k,207) + rxt(k,171)*y(k,125) + rxt(k,176) &
                      *y(k,123) + rxt(k,181)*y(k,124) + (rxt(k,191) + rxt(k,192) &
                      ) * y(k,55) + rxt(k,198)*y(k,58) + rxt(k,224)*y(k,16) + rxt(k,230) &
                      *y(k,18) + rxt(k,267)*y(k,41) + rxt(k,273)*y(k,202) + rxt(k,282) &
                      *y(k,208) + rxt(k,296)*y(k,198) + rxt(k,307)*y(k,201) + rxt(k,312) &
                      *y(k,206) + rxt(k,327)*y(k,199) + rxt(k,335)*y(k,223) + rxt(k,339) &
                      *y(k,224) + rxt(k,351)*y(k,213) + rxt(k,360)*y(k,215) + rxt(k,364) &
                      *y(k,217) + rxt(k,374)*y(k,193) + rxt(k,384)*y(k,209) + rxt(k,389) &
                      *y(k,210) + rxt(k,398)*y(k,100) + rxt(k,409)*y(k,229) + rxt(k,413) &
                      *y(k,192) + rxt(k,416)*y(k,195) + rxt(k,420)*y(k,197) + rxt(k,423) &
                      *y(k,200) + rxt(k,427)*y(k,203) + rxt(k,430)*y(k,214) + rxt(k,433) &
                      *y(k,216) + rxt(k,436)*y(k,222) + rxt(k,443)*y(k,227) + rxt(k,449) &
                      *y(k,230) + rxt(k,452)*y(k,232) + rxt(k,463)*y(k,219) + rxt(k,468) &
                      *y(k,225) + rxt(k,473)*y(k,226))
         mat(k,1500) = -(rxt(k,147) + rxt(k,148) + rxt(k,149)) * y(k,207)
         mat(k,1559) = -rxt(k,151)*y(k,207)
         mat(k,2121) = -rxt(k,152)*y(k,207)
         mat(k,1767) = -rxt(k,156)*y(k,207)
         mat(k,2003) = -rxt(k,171)*y(k,207)
         mat(k,2291) = -rxt(k,176)*y(k,207)
         mat(k,2336) = -rxt(k,181)*y(k,207)
         mat(k,1808) = -(rxt(k,191) + rxt(k,192)) * y(k,207)
         mat(k,1525) = -rxt(k,198)*y(k,207)
         mat(k,1449) = -rxt(k,224)*y(k,207)
         mat(k,2028) = -rxt(k,230)*y(k,207)
         mat(k,1941) = -rxt(k,267)*y(k,207)
         mat(k,2174) = -rxt(k,273)*y(k,207)
         mat(k,445) = -rxt(k,282)*y(k,207)
         mat(k,1164) = -rxt(k,296)*y(k,207)
         mat(k,1416) = -rxt(k,307)*y(k,207)
         mat(k,769) = -rxt(k,312)*y(k,207)
         mat(k,806) = -rxt(k,327)*y(k,207)
         mat(k,791) = -rxt(k,335)*y(k,207)
         mat(k,1145) = -rxt(k,339)*y(k,207)
         mat(k,1339) = -rxt(k,351)*y(k,207)
         mat(k,1383) = -rxt(k,360)*y(k,207)
         mat(k,727) = -rxt(k,364)*y(k,207)
         mat(k,923) = -rxt(k,374)*y(k,207)
         mat(k,1281) = -rxt(k,384)*y(k,207)
         mat(k,1316) = -rxt(k,389)*y(k,207)
         mat(k,1215) = -rxt(k,398)*y(k,207)
         mat(k,1190) = -rxt(k,409)*y(k,207)
         mat(k,522) = -rxt(k,413)*y(k,207)
         mat(k,502) = -rxt(k,416)*y(k,207)
         mat(k,440) = -rxt(k,420)*y(k,207)
         mat(k,619) = -rxt(k,423)*y(k,207)
         mat(k,751) = -rxt(k,427)*y(k,207)
         mat(k,704) = -rxt(k,430)*y(k,207)
         mat(k,874) = -rxt(k,433)*y(k,207)
         mat(k,453) = -rxt(k,436)*y(k,207)
         mat(k,719) = -rxt(k,443)*y(k,207)
         mat(k,744) = -rxt(k,449)*y(k,207)
         mat(k,510) = -rxt(k,452)*y(k,207)
         mat(k,1030) = -rxt(k,463)*y(k,207)
         mat(k,1122) = -rxt(k,468)*y(k,207)
         mat(k,985) = -rxt(k,473)*y(k,207)
         mat(k,908) = .570_r8*rxt(k,457)*y(k,137)
         mat(k,174) = .650_r8*rxt(k,415)*y(k,221)
         mat(k,1449) = mat(k,1449) + rxt(k,223)*y(k,41)
         mat(k,2028) = mat(k,2028) + rxt(k,235)*y(k,221)
         mat(k,292) = .350_r8*rxt(k,291)*y(k,221)
         mat(k,554) = .130_r8*rxt(k,293)*y(k,137)
         mat(k,270) = rxt(k,298)*y(k,221)
         mat(k,1067) = .280_r8*rxt(k,325)*y(k,137)
         mat(k,1941) = mat(k,1941) + rxt(k,223)*y(k,16) + rxt(k,187)*y(k,55) &
                      + rxt(k,268)*y(k,125) + rxt(k,269)*y(k,133)
         mat(k,591) = rxt(k,252)*y(k,55) + rxt(k,253)*y(k,221)
         mat(k,371) = rxt(k,255)*y(k,55) + rxt(k,256)*y(k,221)
         mat(k,104) = rxt(k,304)*y(k,221)
         mat(k,799) = rxt(k,277)*y(k,221)
         mat(k,1467) = rxt(k,286)*y(k,220)
         mat(k,1808) = mat(k,1808) + rxt(k,187)*y(k,41) + rxt(k,252)*y(k,42) &
                      + rxt(k,255)*y(k,45) + rxt(k,190)*y(k,78)
         mat(k,1525) = mat(k,1525) + rxt(k,194)*y(k,202) + rxt(k,205)*y(k,221)
         mat(k,1176) = rxt(k,289)*y(k,221)
         mat(k,200) = .730_r8*rxt(k,426)*y(k,221)
         mat(k,303) = .500_r8*rxt(k,494)*y(k,221)
         mat(k,1135) = rxt(k,316)*y(k,221)
         mat(k,944) = rxt(k,317)*y(k,221)
         mat(k,1500) = mat(k,1500) + rxt(k,150)*y(k,134)
         mat(k,599) = rxt(k,190)*y(k,55) + rxt(k,146)*y(k,133) + rxt(k,155)*y(k,221)
         mat(k,187) = rxt(k,280)*y(k,221)
         mat(k,857) = rxt(k,281)*y(k,221)
         mat(k,1096) = rxt(k,348)*y(k,221)
         mat(k,1106) = rxt(k,333)*y(k,221)
         mat(k,843) = .370_r8*rxt(k,402)*y(k,137)
         mat(k,579) = .300_r8*rxt(k,393)*y(k,221)
         mat(k,532) = rxt(k,394)*y(k,221)
         mat(k,1215) = mat(k,1215) + rxt(k,399)*y(k,123) + rxt(k,400)*y(k,125) &
                      + rxt(k,396)*y(k,201) + 1.200_r8*rxt(k,397)*y(k,202)
         mat(k,397) = rxt(k,401)*y(k,221)
         mat(k,1232) = .140_r8*rxt(k,355)*y(k,137)
         mat(k,316) = .200_r8*rxt(k,357)*y(k,221)
         mat(k,970) = .570_r8*rxt(k,460)*y(k,137)
         mat(k,1362) = .280_r8*rxt(k,369)*y(k,137)
         mat(k,434) = rxt(k,405)*y(k,221)
         mat(k,1015) = rxt(k,406)*y(k,221)
         mat(k,2291) = mat(k,2291) + rxt(k,399)*y(k,100) + rxt(k,375)*y(k,193) &
                      + rxt(k,417)*y(k,195) + rxt(k,422)*y(k,197) + rxt(k,321) &
                      *y(k,198) + rxt(k,328)*y(k,199) + rxt(k,274)*y(k,202) &
                      + .170_r8*rxt(k,428)*y(k,203) + rxt(k,346)*y(k,204) &
                      + .250_r8*rxt(k,313)*y(k,206) + rxt(k,284)*y(k,208) &
                      + .920_r8*rxt(k,385)*y(k,209) + .920_r8*rxt(k,391)*y(k,210) &
                      + .470_r8*rxt(k,353)*y(k,213) + .400_r8*rxt(k,431)*y(k,214) &
                      + .830_r8*rxt(k,434)*y(k,216) + rxt(k,437)*y(k,222) + rxt(k,336) &
                      *y(k,223) + .900_r8*rxt(k,469)*y(k,225) + .800_r8*rxt(k,474) &
                      *y(k,226) + rxt(k,444)*y(k,227) + rxt(k,410)*y(k,229) &
                      + rxt(k,450)*y(k,230) + rxt(k,453)*y(k,232)
         mat(k,2003) = mat(k,2003) + rxt(k,268)*y(k,41) + rxt(k,400)*y(k,100) &
                      + rxt(k,297)*y(k,198) + rxt(k,275)*y(k,202) + rxt(k,386) &
                      *y(k,209) + rxt(k,392)*y(k,210) + .470_r8*rxt(k,352)*y(k,213) &
                      + rxt(k,174)*y(k,221) + rxt(k,411)*y(k,229)
         mat(k,1559) = mat(k,1559) + rxt(k,269)*y(k,41) + rxt(k,146)*y(k,78)
         mat(k,2055) = rxt(k,150)*y(k,75) + rxt(k,315)*y(k,205)
         mat(k,2121) = mat(k,2121) + .570_r8*rxt(k,457)*y(k,5) + .130_r8*rxt(k,293) &
                      *y(k,24) + .280_r8*rxt(k,325)*y(k,28) + .370_r8*rxt(k,402) &
                      *y(k,97) + .140_r8*rxt(k,355)*y(k,104) + .570_r8*rxt(k,460) &
                      *y(k,109) + .280_r8*rxt(k,369)*y(k,110) + rxt(k,158)*y(k,221)
         mat(k,183) = .800_r8*rxt(k,438)*y(k,221)
         mat(k,883) = rxt(k,484)*y(k,221)
         mat(k,1043) = .200_r8*rxt(k,478)*y(k,221)
         mat(k,195) = .280_r8*rxt(k,446)*y(k,221)
         mat(k,217) = .380_r8*rxt(k,448)*y(k,221)
         mat(k,222) = .630_r8*rxt(k,454)*y(k,221)
         mat(k,923) = mat(k,923) + rxt(k,375)*y(k,123)
         mat(k,502) = mat(k,502) + rxt(k,417)*y(k,123)
         mat(k,440) = mat(k,440) + rxt(k,422)*y(k,123)
         mat(k,1164) = mat(k,1164) + rxt(k,321)*y(k,123) + rxt(k,297)*y(k,125) &
                      + 2.400_r8*rxt(k,294)*y(k,198) + rxt(k,295)*y(k,202)
         mat(k,806) = mat(k,806) + rxt(k,328)*y(k,123) + rxt(k,326)*y(k,202)
         mat(k,1416) = mat(k,1416) + rxt(k,396)*y(k,100) + .900_r8*rxt(k,306)*y(k,202) &
                      + rxt(k,382)*y(k,209) + rxt(k,387)*y(k,210) + .470_r8*rxt(k,349) &
                      *y(k,213) + rxt(k,407)*y(k,229)
         mat(k,2174) = mat(k,2174) + rxt(k,194)*y(k,58) + 1.200_r8*rxt(k,397)*y(k,100) &
                      + rxt(k,274)*y(k,123) + rxt(k,275)*y(k,125) + rxt(k,295) &
                      *y(k,198) + rxt(k,326)*y(k,199) + .900_r8*rxt(k,306)*y(k,201) &
                      + 4.000_r8*rxt(k,271)*y(k,202) + rxt(k,383)*y(k,209) &
                      + rxt(k,388)*y(k,210) + .730_r8*rxt(k,350)*y(k,213) + rxt(k,359) &
                      *y(k,215) + .500_r8*rxt(k,462)*y(k,219) + 1.780_r8*rxt(k,276) &
                      *y(k,221) + .300_r8*rxt(k,338)*y(k,224) + rxt(k,467)*y(k,225) &
                      + rxt(k,472)*y(k,226) + .800_r8*rxt(k,408)*y(k,229)
         mat(k,751) = mat(k,751) + .170_r8*rxt(k,428)*y(k,123) + .070_r8*rxt(k,427) &
                      *y(k,207)
         mat(k,569) = rxt(k,346)*y(k,123)
         mat(k,461) = rxt(k,315)*y(k,134)
         mat(k,769) = mat(k,769) + .250_r8*rxt(k,313)*y(k,123)
         mat(k,1916) = mat(k,1916) + .070_r8*rxt(k,427)*y(k,203) + .160_r8*rxt(k,430) &
                      *y(k,214) + .330_r8*rxt(k,433)*y(k,216)
         mat(k,445) = mat(k,445) + rxt(k,284)*y(k,123)
         mat(k,1281) = mat(k,1281) + .920_r8*rxt(k,385)*y(k,123) + rxt(k,386)*y(k,125) &
                      + rxt(k,382)*y(k,201) + rxt(k,383)*y(k,202)
         mat(k,1316) = mat(k,1316) + .920_r8*rxt(k,391)*y(k,123) + rxt(k,392)*y(k,125) &
                      + rxt(k,387)*y(k,201) + rxt(k,388)*y(k,202)
         mat(k,1339) = mat(k,1339) + .470_r8*rxt(k,353)*y(k,123) + .470_r8*rxt(k,352) &
                      *y(k,125) + .470_r8*rxt(k,349)*y(k,201) + .730_r8*rxt(k,350) &
                      *y(k,202)
         mat(k,704) = mat(k,704) + .400_r8*rxt(k,431)*y(k,123) + .160_r8*rxt(k,430) &
                      *y(k,207)
         mat(k,1383) = mat(k,1383) + rxt(k,359)*y(k,202)
         mat(k,874) = mat(k,874) + .830_r8*rxt(k,434)*y(k,123) + .330_r8*rxt(k,433) &
                      *y(k,207)
         mat(k,1030) = mat(k,1030) + .500_r8*rxt(k,462)*y(k,202)
         mat(k,1602) = rxt(k,286)*y(k,53)
         mat(k,1767) = mat(k,1767) + .650_r8*rxt(k,415)*y(k,6) + rxt(k,235)*y(k,18) &
                      + .350_r8*rxt(k,291)*y(k,23) + rxt(k,298)*y(k,25) + rxt(k,253) &
                      *y(k,42) + rxt(k,256)*y(k,45) + rxt(k,304)*y(k,46) + rxt(k,277) &
                      *y(k,51) + rxt(k,205)*y(k,58) + rxt(k,289)*y(k,61) &
                      + .730_r8*rxt(k,426)*y(k,65) + .500_r8*rxt(k,494)*y(k,66) &
                      + rxt(k,316)*y(k,73) + rxt(k,317)*y(k,74) + rxt(k,155)*y(k,78) &
                      + rxt(k,280)*y(k,85) + rxt(k,281)*y(k,86) + rxt(k,348)*y(k,92) &
                      + rxt(k,333)*y(k,94) + .300_r8*rxt(k,393)*y(k,98) + rxt(k,394) &
                      *y(k,99) + rxt(k,401)*y(k,101) + .200_r8*rxt(k,357)*y(k,105) &
                      + rxt(k,405)*y(k,114) + rxt(k,406)*y(k,115) + rxt(k,174) &
                      *y(k,125) + rxt(k,158)*y(k,137) + .800_r8*rxt(k,438)*y(k,145) &
                      + rxt(k,484)*y(k,154) + .200_r8*rxt(k,478)*y(k,182) &
                      + .280_r8*rxt(k,446)*y(k,184) + .380_r8*rxt(k,448)*y(k,186) &
                      + .630_r8*rxt(k,454)*y(k,188) + 1.780_r8*rxt(k,276)*y(k,202)
         mat(k,453) = mat(k,453) + rxt(k,437)*y(k,123)
         mat(k,791) = mat(k,791) + rxt(k,336)*y(k,123)
         mat(k,1145) = mat(k,1145) + .300_r8*rxt(k,338)*y(k,202)
         mat(k,1122) = mat(k,1122) + .900_r8*rxt(k,469)*y(k,123) + rxt(k,467)*y(k,202)
         mat(k,985) = mat(k,985) + .800_r8*rxt(k,474)*y(k,123) + rxt(k,472)*y(k,202)
         mat(k,719) = mat(k,719) + rxt(k,444)*y(k,123)
         mat(k,1190) = mat(k,1190) + rxt(k,410)*y(k,123) + rxt(k,411)*y(k,125) &
                      + rxt(k,407)*y(k,201) + .800_r8*rxt(k,408)*y(k,202)
         mat(k,744) = mat(k,744) + rxt(k,450)*y(k,123)
         mat(k,510) = mat(k,510) + rxt(k,453)*y(k,123)
      end do
      end subroutine nlnmat09
      subroutine nlnmat10( avec_len, mat, y, rxt )
      use chem_mods, only : gas_pcnst, rxntot, nzcnt
      implicit none
!----------------------------------------------
! ... dummy arguments
!----------------------------------------------
      integer, intent(in) :: avec_len
      real(r8), intent(in) :: y(veclen,gas_pcnst)
      real(r8), intent(in) :: rxt(veclen,rxntot)
      real(r8), intent(inout) :: mat(veclen,nzcnt)
!----------------------------------------------
! ... local variables
!----------------------------------------------
      integer :: k
!----------------------------------------------
! ... complete matrix entries implicit species
!----------------------------------------------
      do k = 1,avec_len
         mat(k,443) = -(rxt(k,282)*y(k,207) + rxt(k,284)*y(k,123))
         mat(k,1847) = -rxt(k,282)*y(k,208)
         mat(k,2227) = -rxt(k,284)*y(k,208)
         mat(k,1927) = rxt(k,267)*y(k,207)
         mat(k,1847) = mat(k,1847) + rxt(k,267)*y(k,41)
         mat(k,1273) = -(rxt(k,382)*y(k,201) + rxt(k,383)*y(k,202) + rxt(k,384) &
                      *y(k,207) + rxt(k,385)*y(k,123) + rxt(k,386)*y(k,125))
         mat(k,1406) = -rxt(k,382)*y(k,209)
         mat(k,2160) = -rxt(k,383)*y(k,209)
         mat(k,1901) = -rxt(k,384)*y(k,209)
         mat(k,2276) = -rxt(k,385)*y(k,209)
         mat(k,1987) = -rxt(k,386)*y(k,209)
         mat(k,838) = .600_r8*rxt(k,403)*y(k,221)
         mat(k,1751) = .600_r8*rxt(k,403)*y(k,97)
         mat(k,1308) = -(rxt(k,387)*y(k,201) + rxt(k,388)*y(k,202) + rxt(k,389) &
                      *y(k,207) + rxt(k,391)*y(k,123) + rxt(k,392)*y(k,125))
         mat(k,1407) = -rxt(k,387)*y(k,210)
         mat(k,2161) = -rxt(k,388)*y(k,210)
         mat(k,1902) = -rxt(k,389)*y(k,210)
         mat(k,2277) = -rxt(k,391)*y(k,210)
         mat(k,1988) = -rxt(k,392)*y(k,210)
         mat(k,839) = .400_r8*rxt(k,403)*y(k,221)
         mat(k,1752) = .400_r8*rxt(k,403)*y(k,97)
         mat(k,66) = -(rxt(k,519)*y(k,207) + rxt(k,520)*y(k,123))
         mat(k,1826) = -rxt(k,519)*y(k,211)
         mat(k,2216) = -rxt(k,520)*y(k,211)
         mat(k,831) = rxt(k,522)*y(k,221)
         mat(k,1621) = rxt(k,522)*y(k,97)
         mat(k,72) = -(rxt(k,523)*y(k,207) + rxt(k,524)*y(k,123))
         mat(k,1827) = -rxt(k,523)*y(k,212)
         mat(k,2217) = -rxt(k,524)*y(k,212)
         mat(k,73) = rxt(k,525)*y(k,221)
         mat(k,1622) = rxt(k,525)*y(k,103)
         mat(k,1333) = -(rxt(k,349)*y(k,201) + rxt(k,350)*y(k,202) + rxt(k,351) &
                      *y(k,207) + rxt(k,352)*y(k,125) + (rxt(k,353) + rxt(k,354) &
                      ) * y(k,123))
         mat(k,1408) = -rxt(k,349)*y(k,213)
         mat(k,2162) = -rxt(k,350)*y(k,213)
         mat(k,1903) = -rxt(k,351)*y(k,213)
         mat(k,1989) = -rxt(k,352)*y(k,213)
         mat(k,2278) = -(rxt(k,353) + rxt(k,354)) * y(k,213)
         mat(k,1227) = .500_r8*rxt(k,356)*y(k,221)
         mat(k,313) = .200_r8*rxt(k,357)*y(k,221)
         mat(k,1354) = rxt(k,370)*y(k,221)
         mat(k,1753) = .500_r8*rxt(k,356)*y(k,104) + .200_r8*rxt(k,357)*y(k,105) &
                      + rxt(k,370)*y(k,110)
         mat(k,701) = -(rxt(k,430)*y(k,207) + rxt(k,431)*y(k,123) + rxt(k,432) &
                      *y(k,124))
         mat(k,1867) = -rxt(k,430)*y(k,214)
         mat(k,2243) = -rxt(k,431)*y(k,214)
         mat(k,2313) = -rxt(k,432)*y(k,214)
         mat(k,1378) = -(rxt(k,358)*y(k,201) + rxt(k,359)*y(k,202) + rxt(k,360) &
                      *y(k,207) + 4._r8*rxt(k,361)*y(k,215) + rxt(k,362)*y(k,123) &
                      + rxt(k,363)*y(k,125) + rxt(k,371)*y(k,124))
         mat(k,1410) = -rxt(k,358)*y(k,215)
         mat(k,2164) = -rxt(k,359)*y(k,215)
         mat(k,1905) = -rxt(k,360)*y(k,215)
         mat(k,2280) = -rxt(k,362)*y(k,215)
         mat(k,1991) = -rxt(k,363)*y(k,215)
         mat(k,2324) = -rxt(k,371)*y(k,215)
         mat(k,1228) = .500_r8*rxt(k,356)*y(k,221)
         mat(k,314) = .500_r8*rxt(k,357)*y(k,221)
         mat(k,1755) = .500_r8*rxt(k,356)*y(k,104) + .500_r8*rxt(k,357)*y(k,105)
         mat(k,869) = -(rxt(k,433)*y(k,207) + rxt(k,434)*y(k,123) + rxt(k,435) &
                      *y(k,124))
         mat(k,1880) = -rxt(k,433)*y(k,216)
         mat(k,2254) = -rxt(k,434)*y(k,216)
         mat(k,2316) = -rxt(k,435)*y(k,216)
         mat(k,723) = -(rxt(k,364)*y(k,207) + rxt(k,365)*y(k,123))
         mat(k,1869) = -rxt(k,364)*y(k,217)
         mat(k,2245) = -rxt(k,365)*y(k,217)
         mat(k,514) = rxt(k,366)*y(k,221)
         mat(k,318) = rxt(k,367)*y(k,221)
         mat(k,1709) = rxt(k,366)*y(k,106) + rxt(k,367)*y(k,107)
         mat(k,80) = -(rxt(k,527)*y(k,207) + rxt(k,528)*y(k,123))
         mat(k,1828) = -rxt(k,527)*y(k,218)
         mat(k,2218) = -rxt(k,528)*y(k,218)
         mat(k,950) = rxt(k,530)*y(k,221)
         mat(k,1624) = rxt(k,530)*y(k,109)
         mat(k,1024) = -(rxt(k,462)*y(k,202) + rxt(k,463)*y(k,207) + rxt(k,464) &
                      *y(k,123) + rxt(k,465)*y(k,125))
         mat(k,2146) = -rxt(k,462)*y(k,219)
         mat(k,1886) = -rxt(k,463)*y(k,219)
         mat(k,2261) = -rxt(k,464)*y(k,219)
         mat(k,1971) = -rxt(k,465)*y(k,219)
         mat(k,900) = rxt(k,456)*y(k,125)
         mat(k,960) = rxt(k,459)*y(k,125)
         mat(k,1971) = mat(k,1971) + rxt(k,456)*y(k,5) + rxt(k,459)*y(k,109) &
                      + .500_r8*rxt(k,476)*y(k,181)
         mat(k,383) = rxt(k,466)*y(k,221)
         mat(k,991) = .500_r8*rxt(k,476)*y(k,125)
         mat(k,1734) = rxt(k,466)*y(k,127)
         mat(k,1599) = -(rxt(k,127)*y(k,76) + rxt(k,128)*y(k,233) + (rxt(k,130) &
                      + rxt(k,131)) * y(k,134) + (rxt(k,132) + rxt(k,133)) * y(k,137) &
                      + (rxt(k,179) + rxt(k,180)) * y(k,112) + rxt(k,212)*y(k,32) &
                      + rxt(k,213)*y(k,33) + rxt(k,214)*y(k,35) + rxt(k,215)*y(k,36) &
                      + rxt(k,216)*y(k,37) + rxt(k,217)*y(k,38) + rxt(k,218)*y(k,39) &
                      + (rxt(k,219) + rxt(k,220)) * y(k,84) + rxt(k,239)*y(k,34) &
                      + rxt(k,240)*y(k,54) + rxt(k,241)*y(k,77) + (rxt(k,242) &
                      + rxt(k,243)) * y(k,80) + rxt(k,248)*y(k,63) + rxt(k,249) &
                      *y(k,64) + rxt(k,262)*y(k,40) + rxt(k,263)*y(k,42) + rxt(k,264) &
                      *y(k,81) + rxt(k,265)*y(k,82) + rxt(k,266)*y(k,83) + (rxt(k,285) &
                      + rxt(k,286) + rxt(k,287)) * y(k,53) + rxt(k,288)*y(k,85))
         mat(k,1244) = -rxt(k,127)*y(k,220)
         mat(k,2360) = -rxt(k,128)*y(k,220)
         mat(k,2052) = -(rxt(k,130) + rxt(k,131)) * y(k,220)
         mat(k,2118) = -(rxt(k,132) + rxt(k,133)) * y(k,220)
         mat(k,259) = -(rxt(k,179) + rxt(k,180)) * y(k,220)
         mat(k,100) = -rxt(k,212)*y(k,220)
         mat(k,144) = -rxt(k,213)*y(k,220)
         mat(k,115) = -rxt(k,214)*y(k,220)
         mat(k,154) = -rxt(k,215)*y(k,220)
         mat(k,119) = -rxt(k,216)*y(k,220)
         mat(k,159) = -rxt(k,217)*y(k,220)
         mat(k,123) = -rxt(k,218)*y(k,220)
         mat(k,2195) = -(rxt(k,219) + rxt(k,220)) * y(k,220)
         mat(k,150) = -rxt(k,239)*y(k,220)
         mat(k,413) = -rxt(k,240)*y(k,220)
         mat(k,108) = -rxt(k,241)*y(k,220)
         mat(k,817) = -(rxt(k,242) + rxt(k,243)) * y(k,220)
         mat(k,239) = -rxt(k,248)*y(k,220)
         mat(k,250) = -rxt(k,249)*y(k,220)
         mat(k,484) = -rxt(k,262)*y(k,220)
         mat(k,588) = -rxt(k,263)*y(k,220)
         mat(k,245) = -rxt(k,264)*y(k,220)
         mat(k,255) = -rxt(k,265)*y(k,220)
         mat(k,308) = -rxt(k,266)*y(k,220)
         mat(k,1464) = -(rxt(k,285) + rxt(k,286) + rxt(k,287)) * y(k,220)
         mat(k,185) = -rxt(k,288)*y(k,220)
         mat(k,1765) = -(rxt(k,154)*y(k,76) + rxt(k,155)*y(k,78) + rxt(k,156)*y(k,207) &
                      + rxt(k,157)*y(k,133) + rxt(k,158)*y(k,137) + (4._r8*rxt(k,159) &
                      + 4._r8*rxt(k,160)) * y(k,221) + rxt(k,162)*y(k,89) + rxt(k,174) &
                      *y(k,125) + rxt(k,175)*y(k,111) + rxt(k,183)*y(k,124) + rxt(k,184) &
                      *y(k,88) + rxt(k,203)*y(k,59) + (rxt(k,205) + rxt(k,206) &
                      ) * y(k,58) + rxt(k,208)*y(k,84) + rxt(k,211)*y(k,91) + rxt(k,235) &
                      *y(k,18) + rxt(k,237)*y(k,80) + rxt(k,251)*y(k,40) + rxt(k,253) &
                      *y(k,42) + rxt(k,254)*y(k,43) + rxt(k,256)*y(k,45) + rxt(k,258) &
                      *y(k,54) + rxt(k,259)*y(k,81) + rxt(k,260)*y(k,82) + rxt(k,261) &
                      *y(k,83) + rxt(k,270)*y(k,41) + rxt(k,276)*y(k,202) + rxt(k,277) &
                      *y(k,51) + rxt(k,278)*y(k,52) + rxt(k,279)*y(k,53) + rxt(k,280) &
                      *y(k,85) + rxt(k,281)*y(k,86) + rxt(k,289)*y(k,61) + rxt(k,291) &
                      *y(k,23) + rxt(k,298)*y(k,25) + rxt(k,299)*y(k,26) + rxt(k,301) &
                      *y(k,27) + rxt(k,303)*y(k,44) + rxt(k,304)*y(k,46) + rxt(k,310) &
                      *y(k,49) + rxt(k,311)*y(k,50) + rxt(k,316)*y(k,73) + rxt(k,317) &
                      *y(k,74) + rxt(k,318)*y(k,142) + rxt(k,319)*y(k,24) + rxt(k,329) &
                      *y(k,29) + rxt(k,330)*y(k,30) + rxt(k,332)*y(k,48) + rxt(k,333) &
                      *y(k,94) + rxt(k,334)*y(k,126) + rxt(k,337)*y(k,149) + rxt(k,341) &
                      *y(k,150) + rxt(k,342)*y(k,28) + rxt(k,343)*y(k,47) + rxt(k,345) &
                      *y(k,15) + rxt(k,348)*y(k,92) + rxt(k,356)*y(k,104) + rxt(k,357) &
                      *y(k,105) + rxt(k,366)*y(k,106) + rxt(k,367)*y(k,107) + rxt(k,368) &
                      *y(k,108) + rxt(k,370)*y(k,110) + rxt(k,373)*y(k,1) + rxt(k,377) &
                      *y(k,2) + rxt(k,378)*y(k,14) + rxt(k,379)*y(k,93) + rxt(k,380) &
                      *y(k,95) + rxt(k,381)*y(k,96) + rxt(k,393)*y(k,98) + rxt(k,394) &
                      *y(k,99) + rxt(k,401)*y(k,101) + rxt(k,403)*y(k,97) + rxt(k,404) &
                      *y(k,102) + rxt(k,405)*y(k,114) + rxt(k,406)*y(k,115) + rxt(k,412) &
                      *y(k,185) + rxt(k,415)*y(k,6) + rxt(k,418)*y(k,7) + rxt(k,419) &
                      *y(k,21) + rxt(k,421)*y(k,22) + rxt(k,425)*y(k,31) + rxt(k,426) &
                      *y(k,65) + rxt(k,438)*y(k,145) + rxt(k,441)*y(k,146) + rxt(k,445) &
                      *y(k,183) + rxt(k,446)*y(k,184) + rxt(k,448)*y(k,186) + rxt(k,451) &
                      *y(k,187) + rxt(k,454)*y(k,188) + rxt(k,455)*y(k,189) + rxt(k,458) &
                      *y(k,5) + rxt(k,461)*y(k,109) + rxt(k,466)*y(k,127) + rxt(k,470) &
                      *y(k,178) + rxt(k,471)*y(k,179) + rxt(k,475)*y(k,180) + rxt(k,477) &
                      *y(k,181) + rxt(k,478)*y(k,182) + (rxt(k,480) + rxt(k,494) &
                      ) * y(k,66) + rxt(k,482)*y(k,140) + rxt(k,484)*y(k,154) &
                      + rxt(k,488)*y(k,151) + rxt(k,493)*y(k,153) + rxt(k,496) &
                      *y(k,119))
         mat(k,1245) = -rxt(k,154)*y(k,221)
         mat(k,597) = -rxt(k,155)*y(k,221)
         mat(k,1914) = -rxt(k,156)*y(k,221)
         mat(k,1557) = -rxt(k,157)*y(k,221)
         mat(k,2119) = -rxt(k,158)*y(k,221)
         mat(k,476) = -rxt(k,162)*y(k,221)
         mat(k,2001) = -rxt(k,174)*y(k,221)
         mat(k,662) = -rxt(k,175)*y(k,221)
         mat(k,2334) = -rxt(k,183)*y(k,221)
         mat(k,1482) = -rxt(k,184)*y(k,221)
         mat(k,933) = -rxt(k,203)*y(k,221)
         mat(k,1523) = -(rxt(k,205) + rxt(k,206)) * y(k,221)
         mat(k,2196) = -rxt(k,208)*y(k,221)
         mat(k,825) = -rxt(k,211)*y(k,221)
         mat(k,2026) = -rxt(k,235)*y(k,221)
         mat(k,818) = -rxt(k,237)*y(k,221)
         mat(k,485) = -rxt(k,251)*y(k,221)
         mat(k,589) = -rxt(k,253)*y(k,221)
         mat(k,126) = -rxt(k,254)*y(k,221)
         mat(k,369) = -rxt(k,256)*y(k,221)
         mat(k,414) = -rxt(k,258)*y(k,221)
         mat(k,246) = -rxt(k,259)*y(k,221)
         mat(k,256) = -rxt(k,260)*y(k,221)
         mat(k,309) = -rxt(k,261)*y(k,221)
         mat(k,1939) = -rxt(k,270)*y(k,221)
         mat(k,2172) = -rxt(k,276)*y(k,221)
         mat(k,798) = -rxt(k,277)*y(k,221)
         mat(k,407) = -rxt(k,278)*y(k,221)
         mat(k,1465) = -rxt(k,279)*y(k,221)
         mat(k,186) = -rxt(k,280)*y(k,221)
         mat(k,856) = -rxt(k,281)*y(k,221)
         mat(k,1175) = -rxt(k,289)*y(k,221)
         mat(k,291) = -rxt(k,291)*y(k,221)
         mat(k,269) = -rxt(k,298)*y(k,221)
         mat(k,349) = -rxt(k,299)*y(k,221)
         mat(k,295) = -rxt(k,301)*y(k,221)
         mat(k,1080) = -rxt(k,303)*y(k,221)
         mat(k,103) = -rxt(k,304)*y(k,221)
         mat(k,668) = -rxt(k,310)*y(k,221)
         mat(k,605) = -rxt(k,311)*y(k,221)
         mat(k,1134) = -rxt(k,316)*y(k,221)
         mat(k,943) = -rxt(k,317)*y(k,221)
         mat(k,536) = -rxt(k,318)*y(k,221)
         mat(k,553) = -rxt(k,319)*y(k,221)
         mat(k,402) = -rxt(k,329)*y(k,221)
         mat(k,111) = -rxt(k,330)*y(k,221)
         mat(k,1256) = -rxt(k,332)*y(k,221)
         mat(k,1105) = -rxt(k,333)*y(k,221)
         mat(k,851) = -rxt(k,334)*y(k,221)
         mat(k,545) = -rxt(k,337)*y(k,221)
         mat(k,390) = -rxt(k,341)*y(k,221)
         mat(k,1066) = -rxt(k,342)*y(k,221)
         mat(k,1001) = -rxt(k,343)*y(k,221)
         mat(k,355) = -rxt(k,345)*y(k,221)
         mat(k,1095) = -rxt(k,348)*y(k,221)
         mat(k,1231) = -rxt(k,356)*y(k,221)
         mat(k,315) = -rxt(k,357)*y(k,221)
         mat(k,517) = -rxt(k,366)*y(k,221)
         mat(k,321) = -rxt(k,367)*y(k,221)
         mat(k,472) = -rxt(k,368)*y(k,221)
         mat(k,1361) = -rxt(k,370)*y(k,221)
         mat(k,781) = -rxt(k,373)*y(k,221)
         mat(k,631) = -rxt(k,377)*y(k,221)
         mat(k,230) = -rxt(k,378)*y(k,221)
         mat(k,226) = -rxt(k,379)*y(k,221)
         mat(k,345) = -rxt(k,380)*y(k,221)
         mat(k,137) = -rxt(k,381)*y(k,221)
         mat(k,578) = -rxt(k,393)*y(k,221)
         mat(k,531) = -rxt(k,394)*y(k,221)
         mat(k,396) = -rxt(k,401)*y(k,221)
         mat(k,842) = -rxt(k,403)*y(k,221)
         mat(k,676) = -rxt(k,404)*y(k,221)
         mat(k,433) = -rxt(k,405)*y(k,221)
         mat(k,1014) = -rxt(k,406)*y(k,221)
         mat(k,207) = -rxt(k,412)*y(k,221)
         mat(k,173) = -rxt(k,415)*y(k,221)
         mat(k,421) = -rxt(k,418)*y(k,221)
         mat(k,242) = -rxt(k,419)*y(k,221)
         mat(k,341) = -rxt(k,421)*y(k,221)
         mat(k,274) = -rxt(k,425)*y(k,221)
         mat(k,199) = -rxt(k,426)*y(k,221)
         mat(k,182) = -rxt(k,438)*y(k,221)
         mat(k,335) = -rxt(k,441)*y(k,221)
         mat(k,655) = -rxt(k,445)*y(k,221)
         mat(k,194) = -rxt(k,446)*y(k,221)
         mat(k,216) = -rxt(k,448)*y(k,221)
         mat(k,692) = -rxt(k,451)*y(k,221)
         mat(k,221) = -rxt(k,454)*y(k,221)
         mat(k,427) = -rxt(k,455)*y(k,221)
         mat(k,907) = -rxt(k,458)*y(k,221)
         mat(k,969) = -rxt(k,461)*y(k,221)
         mat(k,385) = -rxt(k,466)*y(k,221)
         mat(k,641) = -rxt(k,470)*y(k,221)
         mat(k,612) = -rxt(k,471)*y(k,221)
         mat(k,493) = -rxt(k,475)*y(k,221)
         mat(k,995) = -rxt(k,477)*y(k,221)
         mat(k,1042) = -rxt(k,478)*y(k,221)
         mat(k,302) = -(rxt(k,480) + rxt(k,494)) * y(k,221)
         mat(k,366) = -rxt(k,482)*y(k,221)
         mat(k,882) = -rxt(k,484)*y(k,221)
         mat(k,698) = -rxt(k,488)*y(k,221)
         mat(k,1433) = -rxt(k,493)*y(k,221)
         mat(k,97) = -rxt(k,496)*y(k,221)
         mat(k,907) = mat(k,907) + .630_r8*rxt(k,457)*y(k,137)
         mat(k,291) = mat(k,291) + .650_r8*rxt(k,291)*y(k,221)
         mat(k,553) = mat(k,553) + .130_r8*rxt(k,293)*y(k,137)
         mat(k,349) = mat(k,349) + .500_r8*rxt(k,299)*y(k,221)
         mat(k,1066) = mat(k,1066) + .360_r8*rxt(k,325)*y(k,137)
         mat(k,1939) = mat(k,1939) + rxt(k,269)*y(k,133)
         mat(k,407) = mat(k,407) + .300_r8*rxt(k,278)*y(k,221)
         mat(k,1465) = mat(k,1465) + rxt(k,285)*y(k,220)
         mat(k,1806) = rxt(k,192)*y(k,207)
         mat(k,865) = rxt(k,246)*y(k,233)
         mat(k,1498) = rxt(k,153)*y(k,137) + 2.000_r8*rxt(k,148)*y(k,207)
         mat(k,1245) = mat(k,1245) + rxt(k,145)*y(k,133) + rxt(k,127)*y(k,220)
         mat(k,597) = mat(k,597) + rxt(k,146)*y(k,133)
         mat(k,818) = mat(k,818) + rxt(k,236)*y(k,133) + rxt(k,242)*y(k,220)
         mat(k,2196) = mat(k,2196) + rxt(k,207)*y(k,133) + rxt(k,219)*y(k,220)
         mat(k,186) = mat(k,186) + rxt(k,288)*y(k,220)
         mat(k,759) = rxt(k,238)*y(k,133)
         mat(k,825) = mat(k,825) + rxt(k,210)*y(k,133)
         mat(k,842) = mat(k,842) + .320_r8*rxt(k,402)*y(k,137)
         mat(k,676) = mat(k,676) + .600_r8*rxt(k,404)*y(k,221)
         mat(k,1231) = mat(k,1231) + .240_r8*rxt(k,355)*y(k,137)
         mat(k,315) = mat(k,315) + .100_r8*rxt(k,357)*y(k,221)
         mat(k,969) = mat(k,969) + .630_r8*rxt(k,460)*y(k,137)
         mat(k,1361) = mat(k,1361) + .360_r8*rxt(k,369)*y(k,137)
         mat(k,2289) = rxt(k,176)*y(k,207)
         mat(k,2001) = mat(k,2001) + rxt(k,171)*y(k,207)
         mat(k,1557) = mat(k,1557) + rxt(k,269)*y(k,41) + rxt(k,145)*y(k,76) &
                      + rxt(k,146)*y(k,78) + rxt(k,236)*y(k,80) + rxt(k,207)*y(k,84) &
                      + rxt(k,238)*y(k,90) + rxt(k,210)*y(k,91) + rxt(k,151)*y(k,207)
         mat(k,2119) = mat(k,2119) + .630_r8*rxt(k,457)*y(k,5) + .130_r8*rxt(k,293) &
                      *y(k,24) + .360_r8*rxt(k,325)*y(k,28) + rxt(k,153)*y(k,75) &
                      + .320_r8*rxt(k,402)*y(k,97) + .240_r8*rxt(k,355)*y(k,104) &
                      + .630_r8*rxt(k,460)*y(k,109) + .360_r8*rxt(k,369)*y(k,110) &
                      + rxt(k,152)*y(k,207)
         mat(k,545) = mat(k,545) + .500_r8*rxt(k,337)*y(k,221)
         mat(k,207) = mat(k,207) + .500_r8*rxt(k,412)*y(k,221)
         mat(k,521) = .400_r8*rxt(k,413)*y(k,207)
         mat(k,1415) = .490_r8*rxt(k,307)*y(k,207)
         mat(k,750) = .400_r8*rxt(k,427)*y(k,207)
         mat(k,1914) = mat(k,1914) + rxt(k,192)*y(k,55) + 2.000_r8*rxt(k,148)*y(k,75) &
                      + rxt(k,176)*y(k,123) + rxt(k,171)*y(k,125) + rxt(k,151) &
                      *y(k,133) + rxt(k,152)*y(k,137) + .400_r8*rxt(k,413)*y(k,192) &
                      + .490_r8*rxt(k,307)*y(k,201) + .400_r8*rxt(k,427)*y(k,203) &
                      + .450_r8*rxt(k,360)*y(k,215) + .400_r8*rxt(k,433)*y(k,216) &
                      + .200_r8*rxt(k,364)*y(k,217) + .150_r8*rxt(k,339)*y(k,224)
         mat(k,1382) = .450_r8*rxt(k,360)*y(k,207)
         mat(k,873) = .400_r8*rxt(k,433)*y(k,207)
         mat(k,726) = .200_r8*rxt(k,364)*y(k,207)
         mat(k,1600) = rxt(k,285)*y(k,53) + rxt(k,127)*y(k,76) + rxt(k,242)*y(k,80) &
                      + rxt(k,219)*y(k,84) + rxt(k,288)*y(k,85) + 2.000_r8*rxt(k,128) &
                      *y(k,233)
         mat(k,1765) = mat(k,1765) + .650_r8*rxt(k,291)*y(k,23) + .500_r8*rxt(k,299) &
                      *y(k,26) + .300_r8*rxt(k,278)*y(k,52) + .600_r8*rxt(k,404) &
                      *y(k,102) + .100_r8*rxt(k,357)*y(k,105) + .500_r8*rxt(k,337) &
                      *y(k,149) + .500_r8*rxt(k,412)*y(k,185)
         mat(k,1144) = .150_r8*rxt(k,339)*y(k,207)
         mat(k,2361) = rxt(k,246)*y(k,72) + 2.000_r8*rxt(k,128)*y(k,220)
      end do
      end subroutine nlnmat10
      subroutine nlnmat11( avec_len, mat, y, rxt )
      use chem_mods, only : gas_pcnst, rxntot, nzcnt
      implicit none
!----------------------------------------------
! ... dummy arguments
!----------------------------------------------
      integer, intent(in) :: avec_len
      real(r8), intent(in) :: y(veclen,gas_pcnst)
      real(r8), intent(in) :: rxt(veclen,rxntot)
      real(r8), intent(inout) :: mat(veclen,nzcnt)
!----------------------------------------------
! ... local variables
!----------------------------------------------
      integer :: k
!----------------------------------------------
! ... complete matrix entries implicit species
!----------------------------------------------
      do k = 1,avec_len
         mat(k,450) = -(rxt(k,436)*y(k,207) + rxt(k,437)*y(k,123))
         mat(k,1848) = -rxt(k,436)*y(k,222)
         mat(k,2228) = -rxt(k,437)*y(k,222)
         mat(k,197) = .200_r8*rxt(k,426)*y(k,221)
         mat(k,180) = .140_r8*rxt(k,438)*y(k,221)
         mat(k,333) = rxt(k,441)*y(k,221)
         mat(k,1676) = .200_r8*rxt(k,426)*y(k,65) + .140_r8*rxt(k,438)*y(k,145) &
                      + rxt(k,441)*y(k,146)
         mat(k,787) = -(rxt(k,335)*y(k,207) + rxt(k,336)*y(k,123))
         mat(k,1874) = -rxt(k,335)*y(k,223)
         mat(k,2250) = -rxt(k,336)*y(k,223)
         mat(k,1054) = rxt(k,342)*y(k,221)
         mat(k,542) = .500_r8*rxt(k,337)*y(k,221)
         mat(k,1714) = rxt(k,342)*y(k,28) + .500_r8*rxt(k,337)*y(k,149)
         mat(k,1141) = -(rxt(k,338)*y(k,202) + rxt(k,339)*y(k,207) + rxt(k,340) &
                      *y(k,123))
         mat(k,2153) = -rxt(k,338)*y(k,224)
         mat(k,1893) = -rxt(k,339)*y(k,224)
         mat(k,2269) = -rxt(k,340)*y(k,224)
         mat(k,903) = .060_r8*rxt(k,457)*y(k,137)
         mat(k,999) = rxt(k,343)*y(k,221)
         mat(k,964) = .060_r8*rxt(k,460)*y(k,137)
         mat(k,2099) = .060_r8*rxt(k,457)*y(k,5) + .060_r8*rxt(k,460)*y(k,109)
         mat(k,388) = rxt(k,341)*y(k,221)
         mat(k,1039) = .150_r8*rxt(k,478)*y(k,221)
         mat(k,1743) = rxt(k,343)*y(k,47) + rxt(k,341)*y(k,150) + .150_r8*rxt(k,478) &
                      *y(k,182)
         mat(k,1114) = -(rxt(k,467)*y(k,202) + rxt(k,468)*y(k,207) + rxt(k,469) &
                      *y(k,123))
         mat(k,2151) = -rxt(k,467)*y(k,225)
         mat(k,1891) = -rxt(k,468)*y(k,225)
         mat(k,2267) = -rxt(k,469)*y(k,225)
         mat(k,1978) = .500_r8*rxt(k,476)*y(k,181)
         mat(k,638) = rxt(k,470)*y(k,221)
         mat(k,993) = .500_r8*rxt(k,476)*y(k,125) + rxt(k,477)*y(k,221)
         mat(k,1741) = rxt(k,470)*y(k,178) + rxt(k,477)*y(k,181)
         mat(k,980) = -(rxt(k,472)*y(k,202) + rxt(k,473)*y(k,207) + rxt(k,474) &
                      *y(k,123))
         mat(k,2142) = -rxt(k,472)*y(k,226)
         mat(k,1883) = -rxt(k,473)*y(k,226)
         mat(k,2257) = -rxt(k,474)*y(k,226)
         mat(k,897) = rxt(k,458)*y(k,221)
         mat(k,957) = rxt(k,461)*y(k,221)
         mat(k,490) = rxt(k,475)*y(k,221)
         mat(k,1730) = rxt(k,458)*y(k,5) + rxt(k,461)*y(k,109) + rxt(k,475)*y(k,180)
         mat(k,712) = -(rxt(k,443)*y(k,207) + rxt(k,444)*y(k,123))
         mat(k,1868) = -rxt(k,443)*y(k,227)
         mat(k,2244) = -rxt(k,444)*y(k,227)
         mat(k,649) = rxt(k,445)*y(k,221)
         mat(k,193) = .650_r8*rxt(k,446)*y(k,221)
         mat(k,1708) = rxt(k,445)*y(k,183) + .650_r8*rxt(k,446)*y(k,184)
         mat(k,86) = -(rxt(k,533)*y(k,207) + rxt(k,534)*y(k,123))
         mat(k,1829) = -rxt(k,533)*y(k,228)
         mat(k,2219) = -rxt(k,534)*y(k,228)
         mat(k,188) = rxt(k,532)*y(k,221)
         mat(k,1625) = rxt(k,532)*y(k,184)
         mat(k,1185) = -(rxt(k,407)*y(k,201) + rxt(k,408)*y(k,202) + rxt(k,409) &
                      *y(k,207) + rxt(k,410)*y(k,123) + rxt(k,411)*y(k,125))
         mat(k,1402) = -rxt(k,407)*y(k,229)
         mat(k,2156) = -rxt(k,408)*y(k,229)
         mat(k,1896) = -rxt(k,409)*y(k,229)
         mat(k,2272) = -rxt(k,410)*y(k,229)
         mat(k,1983) = -rxt(k,411)*y(k,229)
         mat(k,225) = rxt(k,379)*y(k,221)
         mat(k,344) = rxt(k,380)*y(k,221)
         mat(k,136) = rxt(k,381)*y(k,221)
         mat(k,673) = .400_r8*rxt(k,404)*y(k,221)
         mat(k,206) = .500_r8*rxt(k,412)*y(k,221)
         mat(k,1746) = rxt(k,379)*y(k,93) + rxt(k,380)*y(k,95) + rxt(k,381)*y(k,96) &
                      + .400_r8*rxt(k,404)*y(k,102) + .500_r8*rxt(k,412)*y(k,185)
         mat(k,736) = -(rxt(k,449)*y(k,207) + rxt(k,450)*y(k,123))
         mat(k,1870) = -rxt(k,449)*y(k,230)
         mat(k,2246) = -rxt(k,450)*y(k,230)
         mat(k,213) = .560_r8*rxt(k,448)*y(k,221)
         mat(k,685) = rxt(k,451)*y(k,221)
         mat(k,1710) = .560_r8*rxt(k,448)*y(k,186) + rxt(k,451)*y(k,187)
         mat(k,92) = -(rxt(k,537)*y(k,207) + rxt(k,538)*y(k,123))
         mat(k,1830) = -rxt(k,537)*y(k,231)
         mat(k,2220) = -rxt(k,538)*y(k,231)
         mat(k,208) = rxt(k,536)*y(k,221)
         mat(k,1626) = rxt(k,536)*y(k,186)
         mat(k,506) = -(rxt(k,452)*y(k,207) + rxt(k,453)*y(k,123))
         mat(k,1855) = -rxt(k,452)*y(k,232)
         mat(k,2233) = -rxt(k,453)*y(k,232)
         mat(k,220) = .300_r8*rxt(k,454)*y(k,221)
         mat(k,424) = rxt(k,455)*y(k,221)
         mat(k,1684) = .300_r8*rxt(k,454)*y(k,188) + rxt(k,455)*y(k,189)
         mat(k,2373) = -(rxt(k,128)*y(k,220) + rxt(k,246)*y(k,72) + rxt(k,495) &
                      *y(k,155))
         mat(k,1612) = -rxt(k,128)*y(k,233)
         mat(k,868) = -rxt(k,246)*y(k,233)
         mat(k,266) = -rxt(k,495)*y(k,233)
         mat(k,298) = rxt(k,301)*y(k,221)
         mat(k,404) = rxt(k,329)*y(k,221)
         mat(k,112) = rxt(k,330)*y(k,221)
         mat(k,488) = rxt(k,251)*y(k,221)
         mat(k,1951) = rxt(k,270)*y(k,221)
         mat(k,594) = rxt(k,253)*y(k,221)
         mat(k,128) = rxt(k,254)*y(k,221)
         mat(k,1084) = rxt(k,303)*y(k,221)
         mat(k,374) = rxt(k,256)*y(k,221)
         mat(k,1003) = rxt(k,343)*y(k,221)
         mat(k,1260) = rxt(k,332)*y(k,221)
         mat(k,670) = rxt(k,310)*y(k,221)
         mat(k,608) = rxt(k,311)*y(k,221)
         mat(k,410) = rxt(k,278)*y(k,221)
         mat(k,1473) = rxt(k,279)*y(k,221)
         mat(k,1508) = rxt(k,149)*y(k,207)
         mat(k,1250) = rxt(k,154)*y(k,221)
         mat(k,601) = rxt(k,155)*y(k,221)
         mat(k,820) = rxt(k,237)*y(k,221)
         mat(k,311) = rxt(k,261)*y(k,221)
         mat(k,2208) = (rxt(k,547)+rxt(k,552))*y(k,90) + (rxt(k,540)+rxt(k,546) &
                       +rxt(k,551))*y(k,91) + rxt(k,208)*y(k,221)
         mat(k,858) = rxt(k,281)*y(k,221)
         mat(k,1491) = rxt(k,184)*y(k,221)
         mat(k,481) = rxt(k,162)*y(k,221)
         mat(k,763) = (rxt(k,547)+rxt(k,552))*y(k,84)
         mat(k,828) = (rxt(k,540)+rxt(k,546)+rxt(k,551))*y(k,84) + rxt(k,211)*y(k,221)
         mat(k,1236) = .500_r8*rxt(k,356)*y(k,221)
         mat(k,98) = rxt(k,496)*y(k,221)
         mat(k,548) = rxt(k,337)*y(k,221)
         mat(k,392) = rxt(k,341)*y(k,221)
         mat(k,1926) = rxt(k,149)*y(k,75) + rxt(k,156)*y(k,221)
         mat(k,1777) = rxt(k,301)*y(k,27) + rxt(k,329)*y(k,29) + rxt(k,330)*y(k,30) &
                      + rxt(k,251)*y(k,40) + rxt(k,270)*y(k,41) + rxt(k,253)*y(k,42) &
                      + rxt(k,254)*y(k,43) + rxt(k,303)*y(k,44) + rxt(k,256)*y(k,45) &
                      + rxt(k,343)*y(k,47) + rxt(k,332)*y(k,48) + rxt(k,310)*y(k,49) &
                      + rxt(k,311)*y(k,50) + rxt(k,278)*y(k,52) + rxt(k,279)*y(k,53) &
                      + rxt(k,154)*y(k,76) + rxt(k,155)*y(k,78) + rxt(k,237)*y(k,80) &
                      + rxt(k,261)*y(k,83) + rxt(k,208)*y(k,84) + rxt(k,281)*y(k,86) &
                      + rxt(k,184)*y(k,88) + rxt(k,162)*y(k,89) + rxt(k,211)*y(k,91) &
                      + .500_r8*rxt(k,356)*y(k,104) + rxt(k,496)*y(k,119) + rxt(k,337) &
                      *y(k,149) + rxt(k,341)*y(k,150) + rxt(k,156)*y(k,207) &
                      + 2.000_r8*rxt(k,159)*y(k,221)
      end do
      end subroutine nlnmat11
      subroutine nlnmat_finit( avec_len, mat, lmat, dti )
      use chem_mods, only : gas_pcnst, rxntot, nzcnt
      implicit none
!----------------------------------------------
! ... dummy arguments
!----------------------------------------------
      integer, intent(in) :: avec_len
      real(r8), intent(in) :: dti(veclen)
      real(r8), intent(in) :: lmat(veclen,nzcnt)
      real(r8), intent(inout) :: mat(veclen,nzcnt)
!----------------------------------------------
! ... local variables
!----------------------------------------------
      integer :: k
!----------------------------------------------
! ... complete matrix entries implicit species
!----------------------------------------------
      do k = 1,avec_len
         mat(k, 1) = lmat(k, 1)
         mat(k, 2) = lmat(k, 2)
         mat(k, 3) = lmat(k, 3)
         mat(k, 4) = lmat(k, 4)
         mat(k, 5) = lmat(k, 5)
         mat(k, 6) = lmat(k, 6)
         mat(k, 7) = lmat(k, 7)
         mat(k, 8) = lmat(k, 8)
         mat(k, 9) = lmat(k, 9)
         mat(k, 10) = lmat(k, 10)
         mat(k, 11) = lmat(k, 11)
         mat(k, 12) = lmat(k, 12)
         mat(k, 13) = lmat(k, 13)
         mat(k, 14) = lmat(k, 14)
         mat(k, 15) = lmat(k, 15)
         mat(k, 16) = lmat(k, 16)
         mat(k, 17) = lmat(k, 17)
         mat(k, 18) = lmat(k, 18)
         mat(k, 19) = lmat(k, 19)
         mat(k, 20) = lmat(k, 20)
         mat(k, 21) = lmat(k, 21)
         mat(k, 22) = lmat(k, 22)
         mat(k, 23) = lmat(k, 23)
         mat(k, 24) = lmat(k, 24)
         mat(k, 25) = lmat(k, 25)
         mat(k, 26) = lmat(k, 26)
         mat(k, 27) = lmat(k, 27)
         mat(k, 28) = lmat(k, 28)
         mat(k, 29) = lmat(k, 29)
         mat(k, 30) = lmat(k, 30)
         mat(k, 31) = lmat(k, 31)
         mat(k, 32) = lmat(k, 32)
         mat(k, 33) = lmat(k, 33)
         mat(k, 34) = lmat(k, 34)
         mat(k, 35) = lmat(k, 35)
         mat(k, 36) = lmat(k, 36)
         mat(k, 37) = lmat(k, 37)
         mat(k, 38) = lmat(k, 38)
         mat(k, 39) = lmat(k, 39)
         mat(k, 40) = lmat(k, 40)
         mat(k, 41) = lmat(k, 41)
         mat(k, 42) = lmat(k, 42)
         mat(k, 48) = mat(k, 48) + lmat(k, 48)
         mat(k, 54) = mat(k, 54) + lmat(k, 54)
         mat(k, 60) = mat(k, 60) + lmat(k, 60)
         mat(k, 66) = mat(k, 66) + lmat(k, 66)
         mat(k, 72) = mat(k, 72) + lmat(k, 72)
         mat(k, 74) = mat(k, 74) + lmat(k, 74)
         mat(k, 80) = mat(k, 80) + lmat(k, 80)
         mat(k, 86) = mat(k, 86) + lmat(k, 86)
         mat(k, 92) = mat(k, 92) + lmat(k, 92)
         mat(k, 93) = lmat(k, 93)
         mat(k, 94) = lmat(k, 94)
         mat(k, 95) = lmat(k, 95)
         mat(k, 96) = mat(k, 96) + lmat(k, 96)
         mat(k, 99) = mat(k, 99) + lmat(k, 99)
         mat(k, 101) = mat(k, 101) + lmat(k, 101)
         mat(k, 102) = mat(k, 102) + lmat(k, 102)
         mat(k, 105) = mat(k, 105) + lmat(k, 105)
         mat(k, 106) = mat(k, 106) + lmat(k, 106)
         mat(k, 107) = mat(k, 107) + lmat(k, 107)
         mat(k, 109) = mat(k, 109) + lmat(k, 109)
         mat(k, 113) = mat(k, 113) + lmat(k, 113)
         mat(k, 114) = mat(k, 114) + lmat(k, 114)
         mat(k, 116) = mat(k, 116) + lmat(k, 116)
         mat(k, 117) = mat(k, 117) + lmat(k, 117)
         mat(k, 118) = mat(k, 118) + lmat(k, 118)
         mat(k, 120) = mat(k, 120) + lmat(k, 120)
         mat(k, 121) = mat(k, 121) + lmat(k, 121)
         mat(k, 122) = mat(k, 122) + lmat(k, 122)
         mat(k, 124) = mat(k, 124) + lmat(k, 124)
         mat(k, 125) = mat(k, 125) + lmat(k, 125)
         mat(k, 127) = mat(k, 127) + lmat(k, 127)
         mat(k, 129) = lmat(k, 129)
         mat(k, 130) = lmat(k, 130)
         mat(k, 131) = lmat(k, 131)
         mat(k, 132) = lmat(k, 132)
         mat(k, 133) = lmat(k, 133)
         mat(k, 134) = lmat(k, 134)
         mat(k, 135) = mat(k, 135) + lmat(k, 135)
         mat(k, 138) = lmat(k, 138)
         mat(k, 139) = lmat(k, 139)
         mat(k, 140) = lmat(k, 140)
         mat(k, 141) = mat(k, 141) + lmat(k, 141)
         mat(k, 142) = mat(k, 142) + lmat(k, 142)
         mat(k, 143) = mat(k, 143) + lmat(k, 143)
         mat(k, 145) = mat(k, 145) + lmat(k, 145)
         mat(k, 146) = mat(k, 146) + lmat(k, 146)
         mat(k, 147) = mat(k, 147) + lmat(k, 147)
         mat(k, 148) = mat(k, 148) + lmat(k, 148)
         mat(k, 149) = mat(k, 149) + lmat(k, 149)
         mat(k, 151) = mat(k, 151) + lmat(k, 151)
         mat(k, 152) = mat(k, 152) + lmat(k, 152)
         mat(k, 153) = mat(k, 153) + lmat(k, 153)
         mat(k, 155) = mat(k, 155) + lmat(k, 155)
         mat(k, 156) = mat(k, 156) + lmat(k, 156)
         mat(k, 157) = mat(k, 157) + lmat(k, 157)
         mat(k, 158) = mat(k, 158) + lmat(k, 158)
         mat(k, 160) = mat(k, 160) + lmat(k, 160)
         mat(k, 161) = lmat(k, 161)
         mat(k, 162) = lmat(k, 162)
         mat(k, 163) = mat(k, 163) + lmat(k, 163)
         mat(k, 164) = mat(k, 164) + lmat(k, 164)
         mat(k, 165) = mat(k, 165) + lmat(k, 165)
         mat(k, 166) = mat(k, 166) + lmat(k, 166)
         mat(k, 167) = lmat(k, 167)
         mat(k, 169) = mat(k, 169) + lmat(k, 169)
         mat(k, 175) = lmat(k, 175)
         mat(k, 176) = lmat(k, 176)
         mat(k, 177) = lmat(k, 177)
         mat(k, 178) = lmat(k, 178)
         mat(k, 179) = mat(k, 179) + lmat(k, 179)
         mat(k, 184) = mat(k, 184) + lmat(k, 184)
         mat(k, 189) = mat(k, 189) + lmat(k, 189)
         mat(k, 196) = mat(k, 196) + lmat(k, 196)
         mat(k, 201) = lmat(k, 201)
         mat(k, 202) = lmat(k, 202)
         mat(k, 203) = lmat(k, 203)
         mat(k, 204) = lmat(k, 204)
         mat(k, 205) = mat(k, 205) + lmat(k, 205)
         mat(k, 207) = mat(k, 207) + lmat(k, 207)
         mat(k, 210) = mat(k, 210) + lmat(k, 210)
         mat(k, 218) = mat(k, 218) + lmat(k, 218)
         mat(k, 223) = mat(k, 223) + lmat(k, 223)
         mat(k, 224) = lmat(k, 224)
         mat(k, 226) = mat(k, 226) + lmat(k, 226)
         mat(k, 227) = lmat(k, 227)
         mat(k, 228) = mat(k, 228) + lmat(k, 228)
         mat(k, 231) = lmat(k, 231)
         mat(k, 232) = lmat(k, 232)
         mat(k, 233) = lmat(k, 233)
         mat(k, 234) = lmat(k, 234)
         mat(k, 235) = lmat(k, 235)
         mat(k, 236) = lmat(k, 236)
         mat(k, 237) = mat(k, 237) + lmat(k, 237)
         mat(k, 238) = mat(k, 238) + lmat(k, 238)
         mat(k, 240) = mat(k, 240) + lmat(k, 240)
         mat(k, 243) = mat(k, 243) + lmat(k, 243)
         mat(k, 244) = mat(k, 244) + lmat(k, 244)
         mat(k, 247) = mat(k, 247) + lmat(k, 247)
         mat(k, 248) = mat(k, 248) + lmat(k, 248)
         mat(k, 249) = mat(k, 249) + lmat(k, 249)
         mat(k, 251) = mat(k, 251) + lmat(k, 251)
         mat(k, 252) = mat(k, 252) + lmat(k, 252)
         mat(k, 253) = mat(k, 253) + lmat(k, 253)
         mat(k, 257) = mat(k, 257) + lmat(k, 257)
         mat(k, 258) = mat(k, 258) + lmat(k, 258)
         mat(k, 259) = mat(k, 259) + lmat(k, 259)
         mat(k, 263) = mat(k, 263) + lmat(k, 263)
         mat(k, 264) = lmat(k, 264)
         mat(k, 265) = lmat(k, 265)
         mat(k, 267) = mat(k, 267) + lmat(k, 267)
         mat(k, 271) = mat(k, 271) + lmat(k, 271)
         mat(k, 272) = lmat(k, 272)
         mat(k, 274) = mat(k, 274) + lmat(k, 274)
         mat(k, 275) = lmat(k, 275)
         mat(k, 276) = lmat(k, 276)
         mat(k, 277) = lmat(k, 277)
         mat(k, 278) = lmat(k, 278)
         mat(k, 279) = lmat(k, 279)
         mat(k, 280) = lmat(k, 280)
         mat(k, 281) = lmat(k, 281)
         mat(k, 282) = lmat(k, 282)
         mat(k, 283) = lmat(k, 283)
         mat(k, 284) = lmat(k, 284)
         mat(k, 285) = lmat(k, 285)
         mat(k, 286) = lmat(k, 286)
         mat(k, 287) = mat(k, 287) + lmat(k, 287)
         mat(k, 293) = mat(k, 293) + lmat(k, 293)
         mat(k, 299) = mat(k, 299) + lmat(k, 299)
         mat(k, 305) = mat(k, 305) + lmat(k, 305)
         mat(k, 306) = mat(k, 306) + lmat(k, 306)
         mat(k, 310) = mat(k, 310) + lmat(k, 310)
         mat(k, 312) = mat(k, 312) + lmat(k, 312)
         mat(k, 317) = mat(k, 317) + lmat(k, 317)
         mat(k, 319) = lmat(k, 319)
         mat(k, 320) = lmat(k, 320)
         mat(k, 321) = mat(k, 321) + lmat(k, 321)
         mat(k, 322) = lmat(k, 322)
         mat(k, 323) = lmat(k, 323)
         mat(k, 324) = lmat(k, 324)
         mat(k, 325) = lmat(k, 325)
         mat(k, 326) = lmat(k, 326)
         mat(k, 327) = mat(k, 327) + lmat(k, 327)
         mat(k, 330) = mat(k, 330) + lmat(k, 330)
         mat(k, 331) = lmat(k, 331)
         mat(k, 332) = mat(k, 332) + lmat(k, 332)
         mat(k, 334) = lmat(k, 334)
         mat(k, 335) = mat(k, 335) + lmat(k, 335)
         mat(k, 336) = lmat(k, 336)
         mat(k, 337) = lmat(k, 337)
         mat(k, 338) = mat(k, 338) + lmat(k, 338)
         mat(k, 341) = mat(k, 341) + lmat(k, 341)
         mat(k, 342) = lmat(k, 342)
         mat(k, 343) = mat(k, 343) + lmat(k, 343)
         mat(k, 346) = mat(k, 346) + lmat(k, 346)
         mat(k, 347) = mat(k, 347) + lmat(k, 347)
         mat(k, 349) = mat(k, 349) + lmat(k, 349)
         mat(k, 350) = lmat(k, 350)
         mat(k, 351) = mat(k, 351) + lmat(k, 351)
         mat(k, 359) = mat(k, 359) + lmat(k, 359)
         mat(k, 360) = lmat(k, 360)
         mat(k, 362) = mat(k, 362) + lmat(k, 362)
         mat(k, 367) = mat(k, 367) + lmat(k, 367)
         mat(k, 370) = mat(k, 370) + lmat(k, 370)
         mat(k, 372) = lmat(k, 372)
         mat(k, 375) = lmat(k, 375)
         mat(k, 376) = lmat(k, 376)
         mat(k, 377) = lmat(k, 377)
         mat(k, 378) = lmat(k, 378)
         mat(k, 379) = lmat(k, 379)
         mat(k, 380) = lmat(k, 380)
         mat(k, 381) = mat(k, 381) + lmat(k, 381)
         mat(k, 382) = lmat(k, 382)
         mat(k, 384) = lmat(k, 384)
         mat(k, 385) = mat(k, 385) + lmat(k, 385)
         mat(k, 386) = lmat(k, 386)
         mat(k, 387) = mat(k, 387) + lmat(k, 387)
         mat(k, 389) = lmat(k, 389)
         mat(k, 390) = mat(k, 390) + lmat(k, 390)
         mat(k, 391) = lmat(k, 391)
         mat(k, 393) = mat(k, 393) + lmat(k, 393)
         mat(k, 394) = lmat(k, 394)
         mat(k, 397) = mat(k, 397) + lmat(k, 397)
         mat(k, 398) = lmat(k, 398)
         mat(k, 399) = mat(k, 399) + lmat(k, 399)
         mat(k, 401) = lmat(k, 401)
         mat(k, 402) = mat(k, 402) + lmat(k, 402)
         mat(k, 403) = lmat(k, 403)
         mat(k, 405) = mat(k, 405) + lmat(k, 405)
         mat(k, 406) = lmat(k, 406)
         mat(k, 407) = mat(k, 407) + lmat(k, 407)
         mat(k, 408) = mat(k, 408) + lmat(k, 408)
         mat(k, 411) = mat(k, 411) + lmat(k, 411)
         mat(k, 412) = mat(k, 412) + lmat(k, 412)
         mat(k, 417) = mat(k, 417) + lmat(k, 417)
         mat(k, 418) = lmat(k, 418)
         mat(k, 420) = lmat(k, 420)
         mat(k, 421) = mat(k, 421) + lmat(k, 421)
         mat(k, 422) = lmat(k, 422)
         mat(k, 423) = mat(k, 423) + lmat(k, 423)
         mat(k, 425) = lmat(k, 425)
         mat(k, 426) = lmat(k, 426)
         mat(k, 427) = mat(k, 427) + lmat(k, 427)
         mat(k, 428) = lmat(k, 428)
         mat(k, 429) = mat(k, 429) + lmat(k, 429)
         mat(k, 432) = lmat(k, 432)
         mat(k, 437) = mat(k, 437) + lmat(k, 437)
         mat(k, 443) = mat(k, 443) + lmat(k, 443)
         mat(k, 445) = mat(k, 445) + lmat(k, 445)
         mat(k, 446) = lmat(k, 446)
         mat(k, 450) = mat(k, 450) + lmat(k, 450)
         mat(k, 456) = lmat(k, 456)
         mat(k, 457) = lmat(k, 457)
         mat(k, 458) = lmat(k, 458)
         mat(k, 459) = mat(k, 459) + lmat(k, 459)
         mat(k, 461) = mat(k, 461) + lmat(k, 461)
         mat(k, 462) = lmat(k, 462)
         mat(k, 464) = mat(k, 464) + lmat(k, 464)
         mat(k, 468) = mat(k, 468) + lmat(k, 468)
         mat(k, 471) = lmat(k, 471)
         mat(k, 474) = lmat(k, 474)
         mat(k, 475) = mat(k, 475) + lmat(k, 475)
         mat(k, 476) = mat(k, 476) + lmat(k, 476)
         mat(k, 477) = lmat(k, 477)
         mat(k, 478) = lmat(k, 478)
         mat(k, 480) = mat(k, 480) + lmat(k, 480)
         mat(k, 482) = mat(k, 482) + lmat(k, 482)
         mat(k, 483) = mat(k, 483) + lmat(k, 483)
         mat(k, 489) = mat(k, 489) + lmat(k, 489)
         mat(k, 491) = lmat(k, 491)
         mat(k, 492) = lmat(k, 492)
         mat(k, 493) = mat(k, 493) + lmat(k, 493)
         mat(k, 494) = lmat(k, 494)
         mat(k, 495) = lmat(k, 495)
         mat(k, 498) = mat(k, 498) + lmat(k, 498)
         mat(k, 506) = mat(k, 506) + lmat(k, 506)
         mat(k, 513) = mat(k, 513) + lmat(k, 513)
         mat(k, 515) = lmat(k, 515)
         mat(k, 516) = lmat(k, 516)
         mat(k, 519) = mat(k, 519) + lmat(k, 519)
         mat(k, 525) = mat(k, 525) + lmat(k, 525)
         mat(k, 530) = lmat(k, 530)
         mat(k, 533) = mat(k, 533) + lmat(k, 533)
         mat(k, 534) = lmat(k, 534)
         mat(k, 535) = lmat(k, 535)
         mat(k, 538) = mat(k, 538) + lmat(k, 538)
         mat(k, 539) = lmat(k, 539)
         mat(k, 540) = lmat(k, 540)
         mat(k, 541) = mat(k, 541) + lmat(k, 541)
         mat(k, 543) = lmat(k, 543)
         mat(k, 545) = mat(k, 545) + lmat(k, 545)
         mat(k, 546) = lmat(k, 546)
         mat(k, 547) = lmat(k, 547)
         mat(k, 549) = mat(k, 549) + lmat(k, 549)
         mat(k, 557) = mat(k, 557) + lmat(k, 557)
         mat(k, 558) = lmat(k, 558)
         mat(k, 559) = lmat(k, 559)
         mat(k, 560) = lmat(k, 560)
         mat(k, 562) = mat(k, 562) + lmat(k, 562)
         mat(k, 563) = mat(k, 563) + lmat(k, 563)
         mat(k, 564) = lmat(k, 564)
         mat(k, 565) = mat(k, 565) + lmat(k, 565)
         mat(k, 573) = mat(k, 573) + lmat(k, 573)
         mat(k, 577) = lmat(k, 577)
         mat(k, 582) = lmat(k, 582)
         mat(k, 583) = lmat(k, 583)
         mat(k, 584) = lmat(k, 584)
         mat(k, 585) = lmat(k, 585)
         mat(k, 586) = mat(k, 586) + lmat(k, 586)
         mat(k, 587) = mat(k, 587) + lmat(k, 587)
         mat(k, 592) = lmat(k, 592)
         mat(k, 595) = mat(k, 595) + lmat(k, 595)
         mat(k, 597) = mat(k, 597) + lmat(k, 597)
         mat(k, 602) = mat(k, 602) + lmat(k, 602)
         mat(k, 603) = mat(k, 603) + lmat(k, 603)
         mat(k, 605) = mat(k, 605) + lmat(k, 605)
         mat(k, 607) = lmat(k, 607)
         mat(k, 609) = mat(k, 609) + lmat(k, 609)
         mat(k, 610) = mat(k, 610) + lmat(k, 610)
         mat(k, 611) = lmat(k, 611)
         mat(k, 613) = lmat(k, 613)
         mat(k, 614) = mat(k, 614) + lmat(k, 614)
         mat(k, 617) = mat(k, 617) + lmat(k, 617)
         mat(k, 623) = lmat(k, 623)
         mat(k, 624) = mat(k, 624) + lmat(k, 624)
         mat(k, 627) = lmat(k, 627)
         mat(k, 628) = lmat(k, 628)
         mat(k, 631) = mat(k, 631) + lmat(k, 631)
         mat(k, 632) = lmat(k, 632)
         mat(k, 633) = lmat(k, 633)
         mat(k, 634) = mat(k, 634) + lmat(k, 634)
         mat(k, 635) = lmat(k, 635)
         mat(k, 636) = lmat(k, 636)
         mat(k, 637) = lmat(k, 637)
         mat(k, 639) = lmat(k, 639)
         mat(k, 640) = lmat(k, 640)
         mat(k, 641) = mat(k, 641) + lmat(k, 641)
         mat(k, 642) = lmat(k, 642)
         mat(k, 643) = lmat(k, 643)
         mat(k, 644) = lmat(k, 644)
         mat(k, 645) = lmat(k, 645)
         mat(k, 646) = lmat(k, 646)
         mat(k, 647) = mat(k, 647) + lmat(k, 647)
         mat(k, 652) = lmat(k, 652)
         mat(k, 654) = lmat(k, 654)
         mat(k, 655) = mat(k, 655) + lmat(k, 655)
         mat(k, 656) = lmat(k, 656)
         mat(k, 658) = mat(k, 658) + lmat(k, 658)
         mat(k, 666) = mat(k, 666) + lmat(k, 666)
         mat(k, 672) = mat(k, 672) + lmat(k, 672)
         mat(k, 674) = lmat(k, 674)
         mat(k, 675) = lmat(k, 675)
         mat(k, 676) = mat(k, 676) + lmat(k, 676)
         mat(k, 677) = lmat(k, 677)
         mat(k, 678) = lmat(k, 678)
         mat(k, 679) = lmat(k, 679)
         mat(k, 680) = lmat(k, 680)
         mat(k, 681) = lmat(k, 681)
         mat(k, 682) = lmat(k, 682)
         mat(k, 683) = mat(k, 683) + lmat(k, 683)
         mat(k, 688) = lmat(k, 688)
         mat(k, 690) = lmat(k, 690)
         mat(k, 692) = mat(k, 692) + lmat(k, 692)
         mat(k, 693) = lmat(k, 693)
         mat(k, 694) = mat(k, 694) + lmat(k, 694)
         mat(k, 701) = mat(k, 701) + lmat(k, 701)
         mat(k, 712) = mat(k, 712) + lmat(k, 712)
         mat(k, 723) = mat(k, 723) + lmat(k, 723)
         mat(k, 736) = mat(k, 736) + lmat(k, 736)
         mat(k, 747) = mat(k, 747) + lmat(k, 747)
         mat(k, 756) = mat(k, 756) + lmat(k, 756)
         mat(k, 757) = lmat(k, 757)
         mat(k, 759) = mat(k, 759) + lmat(k, 759)
         mat(k, 766) = mat(k, 766) + lmat(k, 766)
         mat(k, 774) = lmat(k, 774)
         mat(k, 776) = mat(k, 776) + lmat(k, 776)
         mat(k, 777) = mat(k, 777) + lmat(k, 777)
         mat(k, 778) = mat(k, 778) + lmat(k, 778)
         mat(k, 782) = lmat(k, 782)
         mat(k, 783) = mat(k, 783) + lmat(k, 783)
         mat(k, 785) = mat(k, 785) + lmat(k, 785)
         mat(k, 787) = mat(k, 787) + lmat(k, 787)
         mat(k, 797) = mat(k, 797) + lmat(k, 797)
         mat(k, 802) = mat(k, 802) + lmat(k, 802)
         mat(k, 813) = mat(k, 813) + lmat(k, 813)
         mat(k, 814) = mat(k, 814) + lmat(k, 814)
         mat(k, 815) = mat(k, 815) + lmat(k, 815)
         mat(k, 822) = mat(k, 822) + lmat(k, 822)
         mat(k, 825) = mat(k, 825) + lmat(k, 825)
         mat(k, 826) = mat(k, 826) + lmat(k, 826)
         mat(k, 832) = mat(k, 832) + lmat(k, 832)
         mat(k, 848) = mat(k, 848) + lmat(k, 848)
         mat(k, 850) = lmat(k, 850)
         mat(k, 852) = lmat(k, 852)
         mat(k, 853) = mat(k, 853) + lmat(k, 853)
         mat(k, 854) = mat(k, 854) + lmat(k, 854)
         mat(k, 860) = mat(k, 860) + lmat(k, 860)
         mat(k, 869) = mat(k, 869) + lmat(k, 869)
         mat(k, 879) = mat(k, 879) + lmat(k, 879)
         mat(k, 880) = lmat(k, 880)
         mat(k, 881) = lmat(k, 881)
         mat(k, 894) = mat(k, 894) + lmat(k, 894)
         mat(k, 917) = mat(k, 917) + lmat(k, 917)
         mat(k, 928) = mat(k, 928) + lmat(k, 928)
         mat(k, 929) = mat(k, 929) + lmat(k, 929)
         mat(k, 930) = mat(k, 930) + lmat(k, 930)
         mat(k, 931) = mat(k, 931) + lmat(k, 931)
         mat(k, 934) = mat(k, 934) + lmat(k, 934)
         mat(k, 935) = mat(k, 935) + lmat(k, 935)
         mat(k, 937) = lmat(k, 937)
         mat(k, 939) = lmat(k, 939)
         mat(k, 940) = mat(k, 940) + lmat(k, 940)
         mat(k, 942) = mat(k, 942) + lmat(k, 942)
         mat(k, 944) = mat(k, 944) + lmat(k, 944)
         mat(k, 956) = mat(k, 956) + lmat(k, 956)
         mat(k, 980) = mat(k, 980) + lmat(k, 980)
         mat(k, 990) = mat(k, 990) + lmat(k, 990)
         mat(k, 992) = lmat(k, 992)
         mat(k, 994) = lmat(k, 994)
         mat(k, 996) = lmat(k, 996)
         mat(k, 998) = mat(k, 998) + lmat(k, 998)
         mat(k,1000) = lmat(k,1000)
         mat(k,1002) = lmat(k,1002)
         mat(k,1004) = lmat(k,1004)
         mat(k,1008) = mat(k,1008) + lmat(k,1008)
         mat(k,1013) = lmat(k,1013)
         mat(k,1015) = mat(k,1015) + lmat(k,1015)
         mat(k,1019) = lmat(k,1019)
         mat(k,1024) = mat(k,1024) + lmat(k,1024)
         mat(k,1036) = mat(k,1036) + lmat(k,1036)
         mat(k,1037) = mat(k,1037) + lmat(k,1037)
         mat(k,1038) = mat(k,1038) + lmat(k,1038)
         mat(k,1039) = mat(k,1039) + lmat(k,1039)
         mat(k,1040) = mat(k,1040) + lmat(k,1040)
         mat(k,1041) = mat(k,1041) + lmat(k,1041)
         mat(k,1043) = mat(k,1043) + lmat(k,1043)
         mat(k,1044) = mat(k,1044) + lmat(k,1044)
         mat(k,1049) = lmat(k,1049)
         mat(k,1050) = lmat(k,1050)
         mat(k,1051) = lmat(k,1051)
         mat(k,1058) = mat(k,1058) + lmat(k,1058)
         mat(k,1076) = mat(k,1076) + lmat(k,1076)
         mat(k,1077) = lmat(k,1077)
         mat(k,1081) = lmat(k,1081)
         mat(k,1083) = lmat(k,1083)
         mat(k,1086) = lmat(k,1086)
         mat(k,1087) = lmat(k,1087)
         mat(k,1088) = mat(k,1088) + lmat(k,1088)
         mat(k,1089) = lmat(k,1089)
         mat(k,1090) = lmat(k,1090)
         mat(k,1092) = lmat(k,1092)
         mat(k,1093) = lmat(k,1093)
         mat(k,1094) = lmat(k,1094)
         mat(k,1096) = mat(k,1096) + lmat(k,1096)
         mat(k,1097) = lmat(k,1097)
         mat(k,1100) = lmat(k,1100)
         mat(k,1102) = mat(k,1102) + lmat(k,1102)
         mat(k,1104) = lmat(k,1104)
         mat(k,1106) = mat(k,1106) + lmat(k,1106)
         mat(k,1107) = lmat(k,1107)
         mat(k,1114) = mat(k,1114) + lmat(k,1114)
         mat(k,1131) = mat(k,1131) + lmat(k,1131)
         mat(k,1132) = lmat(k,1132)
         mat(k,1135) = mat(k,1135) + lmat(k,1135)
         mat(k,1136) = mat(k,1136) + lmat(k,1136)
         mat(k,1141) = mat(k,1141) + lmat(k,1141)
         mat(k,1158) = mat(k,1158) + lmat(k,1158)
         mat(k,1173) = mat(k,1173) + lmat(k,1173)
         mat(k,1185) = mat(k,1185) + lmat(k,1185)
         mat(k,1207) = mat(k,1207) + lmat(k,1207)
         mat(k,1224) = mat(k,1224) + lmat(k,1224)
         mat(k,1225) = mat(k,1225) + lmat(k,1225)
         mat(k,1228) = mat(k,1228) + lmat(k,1228)
         mat(k,1229) = mat(k,1229) + lmat(k,1229)
         mat(k,1232) = mat(k,1232) + lmat(k,1232)
         mat(k,1233) = mat(k,1233) + lmat(k,1233)
         mat(k,1239) = mat(k,1239) + lmat(k,1239)
         mat(k,1251) = mat(k,1251) + lmat(k,1251)
         mat(k,1252) = mat(k,1252) + lmat(k,1252)
         mat(k,1253) = mat(k,1253) + lmat(k,1253)
         mat(k,1257) = lmat(k,1257)
         mat(k,1273) = mat(k,1273) + lmat(k,1273)
         mat(k,1290) = lmat(k,1290)
         mat(k,1308) = mat(k,1308) + lmat(k,1308)
         mat(k,1316) = mat(k,1316) + lmat(k,1316)
         mat(k,1333) = mat(k,1333) + lmat(k,1333)
         mat(k,1349) = lmat(k,1349)
         mat(k,1352) = mat(k,1352) + lmat(k,1352)
         mat(k,1355) = mat(k,1355) + lmat(k,1355)
         mat(k,1357) = mat(k,1357) + lmat(k,1357)
         mat(k,1367) = lmat(k,1367)
         mat(k,1378) = mat(k,1378) + lmat(k,1378)
         mat(k,1411) = mat(k,1411) + lmat(k,1411)
         mat(k,1426) = lmat(k,1426)
         mat(k,1428) = mat(k,1428) + lmat(k,1428)
         mat(k,1432) = mat(k,1432) + lmat(k,1432)
         mat(k,1444) = mat(k,1444) + lmat(k,1444)
         mat(k,1457) = lmat(k,1457)
         mat(k,1458) = lmat(k,1458)
         mat(k,1459) = mat(k,1459) + lmat(k,1459)
         mat(k,1460) = mat(k,1460) + lmat(k,1460)
         mat(k,1462) = mat(k,1462) + lmat(k,1462)
         mat(k,1463) = lmat(k,1463)
         mat(k,1465) = mat(k,1465) + lmat(k,1465)
         mat(k,1468) = mat(k,1468) + lmat(k,1468)
         mat(k,1471) = mat(k,1471) + lmat(k,1471)
         mat(k,1473) = mat(k,1473) + lmat(k,1473)
         mat(k,1478) = mat(k,1478) + lmat(k,1478)
         mat(k,1482) = mat(k,1482) + lmat(k,1482)
         mat(k,1490) = lmat(k,1490)
         mat(k,1495) = mat(k,1495) + lmat(k,1495)
         mat(k,1520) = mat(k,1520) + lmat(k,1520)
         mat(k,1521) = mat(k,1521) + lmat(k,1521)
         mat(k,1524) = mat(k,1524) + lmat(k,1524)
         mat(k,1555) = mat(k,1555) + lmat(k,1555)
         mat(k,1598) = mat(k,1598) + lmat(k,1598)
         mat(k,1599) = mat(k,1599) + lmat(k,1599)
         mat(k,1765) = mat(k,1765) + lmat(k,1765)
         mat(k,1807) = mat(k,1807) + lmat(k,1807)
         mat(k,1916) = mat(k,1916) + lmat(k,1916)
         mat(k,1926) = mat(k,1926) + lmat(k,1926)
         mat(k,1931) = mat(k,1931) + lmat(k,1931)
         mat(k,1932) = lmat(k,1932)
         mat(k,1936) = mat(k,1936) + lmat(k,1936)
         mat(k,1942) = mat(k,1942) + lmat(k,1942)
         mat(k,1996) = mat(k,1996) + lmat(k,1996)
         mat(k,1999) = mat(k,1999) + lmat(k,1999)
         mat(k,2005) = mat(k,2005) + lmat(k,2005)
         mat(k,2007) = mat(k,2007) + lmat(k,2007)
         mat(k,2011) = mat(k,2011) + lmat(k,2011)
         mat(k,2012) = mat(k,2012) + lmat(k,2012)
         mat(k,2020) = mat(k,2020) + lmat(k,2020)
         mat(k,2024) = mat(k,2024) + lmat(k,2024)
         mat(k,2031) = mat(k,2031) + lmat(k,2031)
         mat(k,2051) = mat(k,2051) + lmat(k,2051)
         mat(k,2052) = mat(k,2052) + lmat(k,2052)
         mat(k,2059) = mat(k,2059) + lmat(k,2059)
         mat(k,2071) = mat(k,2071) + lmat(k,2071)
         mat(k,2117) = mat(k,2117) + lmat(k,2117)
         mat(k,2118) = mat(k,2118) + lmat(k,2118)
         mat(k,2125) = mat(k,2125) + lmat(k,2125)
         mat(k,2126) = mat(k,2126) + lmat(k,2126)
         mat(k,2180) = mat(k,2180) + lmat(k,2180)
         mat(k,2192) = mat(k,2192) + lmat(k,2192)
         mat(k,2197) = mat(k,2197) + lmat(k,2197)
         mat(k,2205) = mat(k,2205) + lmat(k,2205)
         mat(k,2242) = mat(k,2242) + lmat(k,2242)
         mat(k,2287) = mat(k,2287) + lmat(k,2287)
         mat(k,2299) = mat(k,2299) + lmat(k,2299)
         mat(k,2329) = mat(k,2329) + lmat(k,2329)
         mat(k,2332) = mat(k,2332) + lmat(k,2332)
         mat(k,2334) = mat(k,2334) + lmat(k,2334)
         mat(k,2344) = mat(k,2344) + lmat(k,2344)
         mat(k,2345) = mat(k,2345) + lmat(k,2345)
         mat(k,2352) = lmat(k,2352)
         mat(k,2357) = lmat(k,2357)
         mat(k,2359) = lmat(k,2359)
         mat(k,2360) = mat(k,2360) + lmat(k,2360)
         mat(k,2361) = mat(k,2361) + lmat(k,2361)
         mat(k,2373) = mat(k,2373) + lmat(k,2373)
         mat(k, 214) = 0._r8
         mat(k, 215) = 0._r8
         mat(k, 254) = 0._r8
         mat(k, 307) = 0._r8
         mat(k, 340) = 0._r8
         mat(k, 438) = 0._r8
         mat(k, 439) = 0._r8
         mat(k, 452) = 0._r8
         mat(k, 499) = 0._r8
         mat(k, 501) = 0._r8
         mat(k, 509) = 0._r8
         mat(k, 618) = 0._r8
         mat(k, 620) = 0._r8
         mat(k, 625) = 0._r8
         mat(k, 629) = 0._r8
         mat(k, 630) = 0._r8
         mat(k, 648) = 0._r8
         mat(k, 650) = 0._r8
         mat(k, 651) = 0._r8
         mat(k, 653) = 0._r8
         mat(k, 661) = 0._r8
         mat(k, 684) = 0._r8
         mat(k, 686) = 0._r8
         mat(k, 687) = 0._r8
         mat(k, 689) = 0._r8
         mat(k, 691) = 0._r8
         mat(k, 711) = 0._r8
         mat(k, 713) = 0._r8
         mat(k, 714) = 0._r8
         mat(k, 716) = 0._r8
         mat(k, 718) = 0._r8
         mat(k, 735) = 0._r8
         mat(k, 737) = 0._r8
         mat(k, 738) = 0._r8
         mat(k, 740) = 0._r8
         mat(k, 742) = 0._r8
         mat(k, 743) = 0._r8
         mat(k, 760) = 0._r8
         mat(k, 767) = 0._r8
         mat(k, 768) = 0._r8
         mat(k, 771) = 0._r8
         mat(k, 775) = 0._r8
         mat(k, 779) = 0._r8
         mat(k, 780) = 0._r8
         mat(k, 784) = 0._r8
         mat(k, 789) = 0._r8
         mat(k, 790) = 0._r8
         mat(k, 796) = 0._r8
         mat(k, 805) = 0._r8
         mat(k, 812) = 0._r8
         mat(k, 884) = 0._r8
         mat(k, 895) = 0._r8
         mat(k, 896) = 0._r8
         mat(k, 905) = 0._r8
         mat(k, 912) = 0._r8
         mat(k, 915) = 0._r8
         mat(k, 920) = 0._r8
         mat(k, 921) = 0._r8
         mat(k, 922) = 0._r8
         mat(k, 938) = 0._r8
         mat(k, 954) = 0._r8
         mat(k, 955) = 0._r8
         mat(k, 963) = 0._r8
         mat(k, 965) = 0._r8
         mat(k, 967) = 0._r8
         mat(k, 974) = 0._r8
         mat(k, 975) = 0._r8
         mat(k, 976) = 0._r8
         mat(k, 983) = 0._r8
         mat(k, 984) = 0._r8
         mat(k,1006) = 0._r8
         mat(k,1009) = 0._r8
         mat(k,1010) = 0._r8
         mat(k,1011) = 0._r8
         mat(k,1012) = 0._r8
         mat(k,1016) = 0._r8
         mat(k,1017) = 0._r8
         mat(k,1018) = 0._r8
         mat(k,1025) = 0._r8
         mat(k,1026) = 0._r8
         mat(k,1027) = 0._r8
         mat(k,1028) = 0._r8
         mat(k,1029) = 0._r8
         mat(k,1045) = 0._r8
         mat(k,1046) = 0._r8
         mat(k,1052) = 0._r8
         mat(k,1060) = 0._r8
         mat(k,1062) = 0._r8
         mat(k,1063) = 0._r8
         mat(k,1065) = 0._r8
         mat(k,1070) = 0._r8
         mat(k,1073) = 0._r8
         mat(k,1074) = 0._r8
         mat(k,1075) = 0._r8
         mat(k,1091) = 0._r8
         mat(k,1098) = 0._r8
         mat(k,1099) = 0._r8
         mat(k,1101) = 0._r8
         mat(k,1116) = 0._r8
         mat(k,1118) = 0._r8
         mat(k,1119) = 0._r8
         mat(k,1120) = 0._r8
         mat(k,1121) = 0._r8
         mat(k,1124) = 0._r8
         mat(k,1128) = 0._r8
         mat(k,1133) = 0._r8
         mat(k,1137) = 0._r8
         mat(k,1150) = 0._r8
         mat(k,1155) = 0._r8
         mat(k,1157) = 0._r8
         mat(k,1159) = 0._r8
         mat(k,1160) = 0._r8
         mat(k,1161) = 0._r8
         mat(k,1162) = 0._r8
         mat(k,1163) = 0._r8
         mat(k,1171) = 0._r8
         mat(k,1174) = 0._r8
         mat(k,1177) = 0._r8
         mat(k,1188) = 0._r8
         mat(k,1189) = 0._r8
         mat(k,1193) = 0._r8
         mat(k,1199) = 0._r8
         mat(k,1201) = 0._r8
         mat(k,1203) = 0._r8
         mat(k,1204) = 0._r8
         mat(k,1205) = 0._r8
         mat(k,1206) = 0._r8
         mat(k,1208) = 0._r8
         mat(k,1209) = 0._r8
         mat(k,1210) = 0._r8
         mat(k,1212) = 0._r8
         mat(k,1213) = 0._r8
         mat(k,1214) = 0._r8
         mat(k,1218) = 0._r8
         mat(k,1223) = 0._r8
         mat(k,1230) = 0._r8
         mat(k,1234) = 0._r8
         mat(k,1240) = 0._r8
         mat(k,1241) = 0._r8
         mat(k,1247) = 0._r8
         mat(k,1248) = 0._r8
         mat(k,1255) = 0._r8
         mat(k,1259) = 0._r8
         mat(k,1265) = 0._r8
         mat(k,1266) = 0._r8
         mat(k,1267) = 0._r8
         mat(k,1268) = 0._r8
         mat(k,1269) = 0._r8
         mat(k,1270) = 0._r8
         mat(k,1272) = 0._r8
         mat(k,1274) = 0._r8
         mat(k,1276) = 0._r8
         mat(k,1278) = 0._r8
         mat(k,1279) = 0._r8
         mat(k,1280) = 0._r8
         mat(k,1284) = 0._r8
         mat(k,1285) = 0._r8
         mat(k,1289) = 0._r8
         mat(k,1293) = 0._r8
         mat(k,1296) = 0._r8
         mat(k,1297) = 0._r8
         mat(k,1299) = 0._r8
         mat(k,1300) = 0._r8
         mat(k,1303) = 0._r8
         mat(k,1304) = 0._r8
         mat(k,1305) = 0._r8
         mat(k,1306) = 0._r8
         mat(k,1309) = 0._r8
         mat(k,1310) = 0._r8
         mat(k,1311) = 0._r8
         mat(k,1313) = 0._r8
         mat(k,1314) = 0._r8
         mat(k,1315) = 0._r8
         mat(k,1319) = 0._r8
         mat(k,1320) = 0._r8
         mat(k,1324) = 0._r8
         mat(k,1330) = 0._r8
         mat(k,1334) = 0._r8
         mat(k,1336) = 0._r8
         mat(k,1337) = 0._r8
         mat(k,1338) = 0._r8
         mat(k,1342) = 0._r8
         mat(k,1346) = 0._r8
         mat(k,1351) = 0._r8
         mat(k,1356) = 0._r8
         mat(k,1358) = 0._r8
         mat(k,1359) = 0._r8
         mat(k,1360) = 0._r8
         mat(k,1364) = 0._r8
         mat(k,1365) = 0._r8
         mat(k,1368) = 0._r8
         mat(k,1369) = 0._r8
         mat(k,1370) = 0._r8
         mat(k,1375) = 0._r8
         mat(k,1376) = 0._r8
         mat(k,1377) = 0._r8
         mat(k,1380) = 0._r8
         mat(k,1381) = 0._r8
         mat(k,1386) = 0._r8
         mat(k,1391) = 0._r8
         mat(k,1412) = 0._r8
         mat(k,1413) = 0._r8
         mat(k,1414) = 0._r8
         mat(k,1419) = 0._r8
         mat(k,1424) = 0._r8
         mat(k,1435) = 0._r8
         mat(k,1441) = 0._r8
         mat(k,1445) = 0._r8
         mat(k,1446) = 0._r8
         mat(k,1447) = 0._r8
         mat(k,1448) = 0._r8
         mat(k,1454) = 0._r8
         mat(k,1461) = 0._r8
         mat(k,1469) = 0._r8
         mat(k,1470) = 0._r8
         mat(k,1476) = 0._r8
         mat(k,1477) = 0._r8
         mat(k,1479) = 0._r8
         mat(k,1480) = 0._r8
         mat(k,1481) = 0._r8
         mat(k,1483) = 0._r8
         mat(k,1484) = 0._r8
         mat(k,1485) = 0._r8
         mat(k,1487) = 0._r8
         mat(k,1488) = 0._r8
         mat(k,1489) = 0._r8
         mat(k,1493) = 0._r8
         mat(k,1494) = 0._r8
         mat(k,1497) = 0._r8
         mat(k,1499) = 0._r8
         mat(k,1501) = 0._r8
         mat(k,1502) = 0._r8
         mat(k,1505) = 0._r8
         mat(k,1506) = 0._r8
         mat(k,1507) = 0._r8
         mat(k,1518) = 0._r8
         mat(k,1519) = 0._r8
         mat(k,1522) = 0._r8
         mat(k,1527) = 0._r8
         mat(k,1530) = 0._r8
         mat(k,1535) = 0._r8
         mat(k,1541) = 0._r8
         mat(k,1545) = 0._r8
         mat(k,1551) = 0._r8
         mat(k,1552) = 0._r8
         mat(k,1556) = 0._r8
         mat(k,1565) = 0._r8
         mat(k,1569) = 0._r8
         mat(k,1595) = 0._r8
         mat(k,1604) = 0._r8
         mat(k,1611) = 0._r8
         mat(k,1677) = 0._r8
         mat(k,1693) = 0._r8
         mat(k,1707) = 0._r8
         mat(k,1711) = 0._r8
         mat(k,1722) = 0._r8
         mat(k,1723) = 0._r8
         mat(k,1747) = 0._r8
         mat(k,1764) = 0._r8
         mat(k,1787) = 0._r8
         mat(k,1789) = 0._r8
         mat(k,1791) = 0._r8
         mat(k,1792) = 0._r8
         mat(k,1793) = 0._r8
         mat(k,1797) = 0._r8
         mat(k,1798) = 0._r8
         mat(k,1801) = 0._r8
         mat(k,1804) = 0._r8
         mat(k,1805) = 0._r8
         mat(k,1811) = 0._r8
         mat(k,1816) = 0._r8
         mat(k,1817) = 0._r8
         mat(k,1818) = 0._r8
         mat(k,1849) = 0._r8
         mat(k,1850) = 0._r8
         mat(k,1851) = 0._r8
         mat(k,1878) = 0._r8
         mat(k,1884) = 0._r8
         mat(k,1885) = 0._r8
         mat(k,1887) = 0._r8
         mat(k,1890) = 0._r8
         mat(k,1892) = 0._r8
         mat(k,1898) = 0._r8
         mat(k,1904) = 0._r8
         mat(k,1908) = 0._r8
         mat(k,1909) = 0._r8
         mat(k,1913) = 0._r8
         mat(k,1929) = 0._r8
         mat(k,1930) = 0._r8
         mat(k,1934) = 0._r8
         mat(k,1938) = 0._r8
         mat(k,1944) = 0._r8
         mat(k,1945) = 0._r8
         mat(k,1946) = 0._r8
         mat(k,1947) = 0._r8
         mat(k,1949) = 0._r8
         mat(k,1950) = 0._r8
         mat(k,1958) = 0._r8
         mat(k,1961) = 0._r8
         mat(k,1964) = 0._r8
         mat(k,1967) = 0._r8
         mat(k,1972) = 0._r8
         mat(k,1976) = 0._r8
         mat(k,1980) = 0._r8
         mat(k,1993) = 0._r8
         mat(k,1994) = 0._r8
         mat(k,1995) = 0._r8
         mat(k,1997) = 0._r8
         mat(k,1998) = 0._r8
         mat(k,2000) = 0._r8
         mat(k,2002) = 0._r8
         mat(k,2006) = 0._r8
         mat(k,2008) = 0._r8
         mat(k,2010) = 0._r8
         mat(k,2013) = 0._r8
         mat(k,2021) = 0._r8
         mat(k,2022) = 0._r8
         mat(k,2025) = 0._r8
         mat(k,2029) = 0._r8
         mat(k,2030) = 0._r8
         mat(k,2033) = 0._r8
         mat(k,2034) = 0._r8
         mat(k,2035) = 0._r8
         mat(k,2038) = 0._r8
         mat(k,2046) = 0._r8
         mat(k,2048) = 0._r8
         mat(k,2050) = 0._r8
         mat(k,2053) = 0._r8
         mat(k,2054) = 0._r8
         mat(k,2056) = 0._r8
         mat(k,2057) = 0._r8
         mat(k,2058) = 0._r8
         mat(k,2061) = 0._r8
         mat(k,2062) = 0._r8
         mat(k,2064) = 0._r8
         mat(k,2065) = 0._r8
         mat(k,2080) = 0._r8
         mat(k,2085) = 0._r8
         mat(k,2086) = 0._r8
         mat(k,2088) = 0._r8
         mat(k,2091) = 0._r8
         mat(k,2096) = 0._r8
         mat(k,2097) = 0._r8
         mat(k,2098) = 0._r8
         mat(k,2100) = 0._r8
         mat(k,2102) = 0._r8
         mat(k,2105) = 0._r8
         mat(k,2106) = 0._r8
         mat(k,2107) = 0._r8
         mat(k,2109) = 0._r8
         mat(k,2114) = 0._r8
         mat(k,2128) = 0._r8
         mat(k,2131) = 0._r8
         mat(k,2140) = 0._r8
         mat(k,2166) = 0._r8
         mat(k,2167) = 0._r8
         mat(k,2168) = 0._r8
         mat(k,2170) = 0._r8
         mat(k,2171) = 0._r8
         mat(k,2177) = 0._r8
         mat(k,2179) = 0._r8
         mat(k,2181) = 0._r8
         mat(k,2184) = 0._r8
         mat(k,2190) = 0._r8
         mat(k,2198) = 0._r8
         mat(k,2199) = 0._r8
         mat(k,2200) = 0._r8
         mat(k,2201) = 0._r8
         mat(k,2202) = 0._r8
         mat(k,2203) = 0._r8
         mat(k,2204) = 0._r8
         mat(k,2206) = 0._r8
         mat(k,2207) = 0._r8
         mat(k,2252) = 0._r8
         mat(k,2283) = 0._r8
         mat(k,2284) = 0._r8
         mat(k,2285) = 0._r8
         mat(k,2288) = 0._r8
         mat(k,2298) = 0._r8
         mat(k,2301) = 0._r8
         mat(k,2311) = 0._r8
         mat(k,2315) = 0._r8
         mat(k,2319) = 0._r8
         mat(k,2320) = 0._r8
         mat(k,2321) = 0._r8
         mat(k,2322) = 0._r8
         mat(k,2323) = 0._r8
         mat(k,2327) = 0._r8
         mat(k,2328) = 0._r8
         mat(k,2330) = 0._r8
         mat(k,2333) = 0._r8
         mat(k,2335) = 0._r8
         mat(k,2337) = 0._r8
         mat(k,2342) = 0._r8
         mat(k,2343) = 0._r8
         mat(k,2346) = 0._r8
         mat(k,2351) = 0._r8
         mat(k,2353) = 0._r8
         mat(k,2354) = 0._r8
         mat(k,2355) = 0._r8
         mat(k,2356) = 0._r8
         mat(k,2358) = 0._r8
         mat(k,2362) = 0._r8
         mat(k,2363) = 0._r8
         mat(k,2364) = 0._r8
         mat(k,2365) = 0._r8
         mat(k,2366) = 0._r8
         mat(k,2367) = 0._r8
         mat(k,2368) = 0._r8
         mat(k,2369) = 0._r8
         mat(k,2370) = 0._r8
         mat(k,2371) = 0._r8
         mat(k,2372) = 0._r8
         mat(k, 1) = mat(k, 1) - dti(k)
         mat(k, 2) = mat(k, 2) - dti(k)
         mat(k, 3) = mat(k, 3) - dti(k)
         mat(k, 4) = mat(k, 4) - dti(k)
         mat(k, 5) = mat(k, 5) - dti(k)
         mat(k, 6) = mat(k, 6) - dti(k)
         mat(k, 7) = mat(k, 7) - dti(k)
         mat(k, 8) = mat(k, 8) - dti(k)
         mat(k, 9) = mat(k, 9) - dti(k)
         mat(k, 10) = mat(k, 10) - dti(k)
         mat(k, 11) = mat(k, 11) - dti(k)
         mat(k, 12) = mat(k, 12) - dti(k)
         mat(k, 13) = mat(k, 13) - dti(k)
         mat(k, 14) = mat(k, 14) - dti(k)
         mat(k, 15) = mat(k, 15) - dti(k)
         mat(k, 16) = mat(k, 16) - dti(k)
         mat(k, 17) = mat(k, 17) - dti(k)
         mat(k, 18) = mat(k, 18) - dti(k)
         mat(k, 19) = mat(k, 19) - dti(k)
         mat(k, 20) = mat(k, 20) - dti(k)
         mat(k, 21) = mat(k, 21) - dti(k)
         mat(k, 22) = mat(k, 22) - dti(k)
         mat(k, 23) = mat(k, 23) - dti(k)
         mat(k, 24) = mat(k, 24) - dti(k)
         mat(k, 25) = mat(k, 25) - dti(k)
         mat(k, 26) = mat(k, 26) - dti(k)
         mat(k, 27) = mat(k, 27) - dti(k)
         mat(k, 28) = mat(k, 28) - dti(k)
         mat(k, 29) = mat(k, 29) - dti(k)
         mat(k, 30) = mat(k, 30) - dti(k)
         mat(k, 31) = mat(k, 31) - dti(k)
         mat(k, 32) = mat(k, 32) - dti(k)
         mat(k, 33) = mat(k, 33) - dti(k)
         mat(k, 34) = mat(k, 34) - dti(k)
         mat(k, 35) = mat(k, 35) - dti(k)
         mat(k, 36) = mat(k, 36) - dti(k)
         mat(k, 37) = mat(k, 37) - dti(k)
         mat(k, 38) = mat(k, 38) - dti(k)
         mat(k, 39) = mat(k, 39) - dti(k)
         mat(k, 40) = mat(k, 40) - dti(k)
         mat(k, 41) = mat(k, 41) - dti(k)
         mat(k, 42) = mat(k, 42) - dti(k)
         mat(k, 48) = mat(k, 48) - dti(k)
         mat(k, 54) = mat(k, 54) - dti(k)
         mat(k, 60) = mat(k, 60) - dti(k)
         mat(k, 66) = mat(k, 66) - dti(k)
         mat(k, 72) = mat(k, 72) - dti(k)
         mat(k, 74) = mat(k, 74) - dti(k)
         mat(k, 80) = mat(k, 80) - dti(k)
         mat(k, 86) = mat(k, 86) - dti(k)
         mat(k, 92) = mat(k, 92) - dti(k)
         mat(k, 93) = mat(k, 93) - dti(k)
         mat(k, 96) = mat(k, 96) - dti(k)
         mat(k, 99) = mat(k, 99) - dti(k)
         mat(k, 102) = mat(k, 102) - dti(k)
         mat(k, 105) = mat(k, 105) - dti(k)
         mat(k, 109) = mat(k, 109) - dti(k)
         mat(k, 113) = mat(k, 113) - dti(k)
         mat(k, 117) = mat(k, 117) - dti(k)
         mat(k, 121) = mat(k, 121) - dti(k)
         mat(k, 125) = mat(k, 125) - dti(k)
         mat(k, 129) = mat(k, 129) - dti(k)
         mat(k, 132) = mat(k, 132) - dti(k)
         mat(k, 135) = mat(k, 135) - dti(k)
         mat(k, 138) = mat(k, 138) - dti(k)
         mat(k, 141) = mat(k, 141) - dti(k)
         mat(k, 146) = mat(k, 146) - dti(k)
         mat(k, 151) = mat(k, 151) - dti(k)
         mat(k, 156) = mat(k, 156) - dti(k)
         mat(k, 161) = mat(k, 161) - dti(k)
         mat(k, 163) = mat(k, 163) - dti(k)
         mat(k, 166) = mat(k, 166) - dti(k)
         mat(k, 169) = mat(k, 169) - dti(k)
         mat(k, 175) = mat(k, 175) - dti(k)
         mat(k, 179) = mat(k, 179) - dti(k)
         mat(k, 184) = mat(k, 184) - dti(k)
         mat(k, 189) = mat(k, 189) - dti(k)
         mat(k, 196) = mat(k, 196) - dti(k)
         mat(k, 201) = mat(k, 201) - dti(k)
         mat(k, 205) = mat(k, 205) - dti(k)
         mat(k, 210) = mat(k, 210) - dti(k)
         mat(k, 218) = mat(k, 218) - dti(k)
         mat(k, 223) = mat(k, 223) - dti(k)
         mat(k, 228) = mat(k, 228) - dti(k)
         mat(k, 231) = mat(k, 231) - dti(k)
         mat(k, 234) = mat(k, 234) - dti(k)
         mat(k, 237) = mat(k, 237) - dti(k)
         mat(k, 240) = mat(k, 240) - dti(k)
         mat(k, 243) = mat(k, 243) - dti(k)
         mat(k, 248) = mat(k, 248) - dti(k)
         mat(k, 253) = mat(k, 253) - dti(k)
         mat(k, 258) = mat(k, 258) - dti(k)
         mat(k, 263) = mat(k, 263) - dti(k)
         mat(k, 267) = mat(k, 267) - dti(k)
         mat(k, 271) = mat(k, 271) - dti(k)
         mat(k, 275) = mat(k, 275) - dti(k)
         mat(k, 281) = mat(k, 281) - dti(k)
         mat(k, 284) = mat(k, 284) - dti(k)
         mat(k, 287) = mat(k, 287) - dti(k)
         mat(k, 293) = mat(k, 293) - dti(k)
         mat(k, 299) = mat(k, 299) - dti(k)
         mat(k, 306) = mat(k, 306) - dti(k)
         mat(k, 312) = mat(k, 312) - dti(k)
         mat(k, 317) = mat(k, 317) - dti(k)
         mat(k, 322) = mat(k, 322) - dti(k)
         mat(k, 327) = mat(k, 327) - dti(k)
         mat(k, 332) = mat(k, 332) - dti(k)
         mat(k, 338) = mat(k, 338) - dti(k)
         mat(k, 343) = mat(k, 343) - dti(k)
         mat(k, 346) = mat(k, 346) - dti(k)
         mat(k, 351) = mat(k, 351) - dti(k)
         mat(k, 359) = mat(k, 359) - dti(k)
         mat(k, 367) = mat(k, 367) - dti(k)
         mat(k, 375) = mat(k, 375) - dti(k)
         mat(k, 381) = mat(k, 381) - dti(k)
         mat(k, 387) = mat(k, 387) - dti(k)
         mat(k, 393) = mat(k, 393) - dti(k)
         mat(k, 399) = mat(k, 399) - dti(k)
         mat(k, 405) = mat(k, 405) - dti(k)
         mat(k, 411) = mat(k, 411) - dti(k)
         mat(k, 417) = mat(k, 417) - dti(k)
         mat(k, 423) = mat(k, 423) - dti(k)
         mat(k, 429) = mat(k, 429) - dti(k)
         mat(k, 437) = mat(k, 437) - dti(k)
         mat(k, 443) = mat(k, 443) - dti(k)
         mat(k, 450) = mat(k, 450) - dti(k)
         mat(k, 456) = mat(k, 456) - dti(k)
         mat(k, 459) = mat(k, 459) - dti(k)
         mat(k, 464) = mat(k, 464) - dti(k)
         mat(k, 468) = mat(k, 468) - dti(k)
         mat(k, 475) = mat(k, 475) - dti(k)
         mat(k, 482) = mat(k, 482) - dti(k)
         mat(k, 489) = mat(k, 489) - dti(k)
         mat(k, 498) = mat(k, 498) - dti(k)
         mat(k, 506) = mat(k, 506) - dti(k)
         mat(k, 513) = mat(k, 513) - dti(k)
         mat(k, 519) = mat(k, 519) - dti(k)
         mat(k, 525) = mat(k, 525) - dti(k)
         mat(k, 533) = mat(k, 533) - dti(k)
         mat(k, 541) = mat(k, 541) - dti(k)
         mat(k, 549) = mat(k, 549) - dti(k)
         mat(k, 557) = mat(k, 557) - dti(k)
         mat(k, 565) = mat(k, 565) - dti(k)
         mat(k, 573) = mat(k, 573) - dti(k)
         mat(k, 582) = mat(k, 582) - dti(k)
         mat(k, 586) = mat(k, 586) - dti(k)
         mat(k, 595) = mat(k, 595) - dti(k)
         mat(k, 602) = mat(k, 602) - dti(k)
         mat(k, 609) = mat(k, 609) - dti(k)
         mat(k, 617) = mat(k, 617) - dti(k)
         mat(k, 624) = mat(k, 624) - dti(k)
         mat(k, 634) = mat(k, 634) - dti(k)
         mat(k, 647) = mat(k, 647) - dti(k)
         mat(k, 658) = mat(k, 658) - dti(k)
         mat(k, 666) = mat(k, 666) - dti(k)
         mat(k, 672) = mat(k, 672) - dti(k)
         mat(k, 683) = mat(k, 683) - dti(k)
         mat(k, 694) = mat(k, 694) - dti(k)
         mat(k, 701) = mat(k, 701) - dti(k)
         mat(k, 712) = mat(k, 712) - dti(k)
         mat(k, 723) = mat(k, 723) - dti(k)
         mat(k, 736) = mat(k, 736) - dti(k)
         mat(k, 747) = mat(k, 747) - dti(k)
         mat(k, 756) = mat(k, 756) - dti(k)
         mat(k, 766) = mat(k, 766) - dti(k)
         mat(k, 776) = mat(k, 776) - dti(k)
         mat(k, 787) = mat(k, 787) - dti(k)
         mat(k, 797) = mat(k, 797) - dti(k)
         mat(k, 802) = mat(k, 802) - dti(k)
         mat(k, 813) = mat(k, 813) - dti(k)
         mat(k, 822) = mat(k, 822) - dti(k)
         mat(k, 832) = mat(k, 832) - dti(k)
         mat(k, 848) = mat(k, 848) - dti(k)
         mat(k, 854) = mat(k, 854) - dti(k)
         mat(k, 860) = mat(k, 860) - dti(k)
         mat(k, 869) = mat(k, 869) - dti(k)
         mat(k, 879) = mat(k, 879) - dti(k)
         mat(k, 894) = mat(k, 894) - dti(k)
         mat(k, 917) = mat(k, 917) - dti(k)
         mat(k, 929) = mat(k, 929) - dti(k)
         mat(k, 940) = mat(k, 940) - dti(k)
         mat(k, 956) = mat(k, 956) - dti(k)
         mat(k, 980) = mat(k, 980) - dti(k)
         mat(k, 990) = mat(k, 990) - dti(k)
         mat(k, 998) = mat(k, 998) - dti(k)
         mat(k,1008) = mat(k,1008) - dti(k)
         mat(k,1024) = mat(k,1024) - dti(k)
         mat(k,1037) = mat(k,1037) - dti(k)
         mat(k,1049) = mat(k,1049) - dti(k)
         mat(k,1058) = mat(k,1058) - dti(k)
         mat(k,1076) = mat(k,1076) - dti(k)
         mat(k,1088) = mat(k,1088) - dti(k)
         mat(k,1102) = mat(k,1102) - dti(k)
         mat(k,1114) = mat(k,1114) - dti(k)
         mat(k,1131) = mat(k,1131) - dti(k)
         mat(k,1141) = mat(k,1141) - dti(k)
         mat(k,1158) = mat(k,1158) - dti(k)
         mat(k,1173) = mat(k,1173) - dti(k)
         mat(k,1185) = mat(k,1185) - dti(k)
         mat(k,1207) = mat(k,1207) - dti(k)
         mat(k,1225) = mat(k,1225) - dti(k)
         mat(k,1239) = mat(k,1239) - dti(k)
         mat(k,1252) = mat(k,1252) - dti(k)
         mat(k,1273) = mat(k,1273) - dti(k)
         mat(k,1308) = mat(k,1308) - dti(k)
         mat(k,1333) = mat(k,1333) - dti(k)
         mat(k,1355) = mat(k,1355) - dti(k)
         mat(k,1378) = mat(k,1378) - dti(k)
         mat(k,1411) = mat(k,1411) - dti(k)
         mat(k,1428) = mat(k,1428) - dti(k)
         mat(k,1444) = mat(k,1444) - dti(k)
         mat(k,1460) = mat(k,1460) - dti(k)
         mat(k,1478) = mat(k,1478) - dti(k)
         mat(k,1495) = mat(k,1495) - dti(k)
         mat(k,1520) = mat(k,1520) - dti(k)
         mat(k,1555) = mat(k,1555) - dti(k)
         mat(k,1599) = mat(k,1599) - dti(k)
         mat(k,1765) = mat(k,1765) - dti(k)
         mat(k,1807) = mat(k,1807) - dti(k)
         mat(k,1916) = mat(k,1916) - dti(k)
         mat(k,1942) = mat(k,1942) - dti(k)
         mat(k,2005) = mat(k,2005) - dti(k)
         mat(k,2031) = mat(k,2031) - dti(k)
         mat(k,2059) = mat(k,2059) - dti(k)
         mat(k,2126) = mat(k,2126) - dti(k)
         mat(k,2180) = mat(k,2180) - dti(k)
         mat(k,2205) = mat(k,2205) - dti(k)
         mat(k,2299) = mat(k,2299) - dti(k)
         mat(k,2345) = mat(k,2345) - dti(k)
         mat(k,2373) = mat(k,2373) - dti(k)
      end do
      end subroutine nlnmat_finit
      subroutine nlnmat( avec_len, mat, y, rxt, lmat, dti )
      use chem_mods, only : gas_pcnst, rxntot, nzcnt
      implicit none
!----------------------------------------------
! ... dummy arguments
!----------------------------------------------
      integer, intent(in) :: avec_len
      real(r8), intent(in) :: dti(veclen)
      real(r8), intent(in) :: lmat(veclen,nzcnt)
      real(r8), intent(in) :: y(veclen,gas_pcnst)
      real(r8), intent(in) :: rxt(veclen,rxntot)
      real(r8), intent(inout) :: mat(veclen,nzcnt)
      call nlnmat01( avec_len, mat, y, rxt )
      call nlnmat02( avec_len, mat, y, rxt )
      call nlnmat03( avec_len, mat, y, rxt )
      call nlnmat04( avec_len, mat, y, rxt )
      call nlnmat05( avec_len, mat, y, rxt )
      call nlnmat06( avec_len, mat, y, rxt )
      call nlnmat07( avec_len, mat, y, rxt )
      call nlnmat08( avec_len, mat, y, rxt )
      call nlnmat09( avec_len, mat, y, rxt )
      call nlnmat10( avec_len, mat, y, rxt )
      call nlnmat11( avec_len, mat, y, rxt )
      call nlnmat_finit( avec_len, mat, lmat, dti )
      end subroutine nlnmat
      end module mo_nln_matrix
