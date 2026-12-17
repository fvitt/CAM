      module mo_prod_loss
      use shr_kind_mod, only : r8 => shr_kind_r8
      use chem_mods, only : veclen
      private
      public :: exp_prod_loss
      public :: imp_prod_loss
      contains
      subroutine exp_prod_loss( ofl, ofu, prod, loss, y, &
                                rxt, het_rates, chnkpnts )
      use chem_mods, only : gas_pcnst,rxntot,clscnt1
      implicit none
!--------------------------------------------------------------------
! ... dummy args
!--------------------------------------------------------------------
      integer, intent(in) :: ofl, ofu, chnkpnts
      real(r8), dimension(chnkpnts,max(1,clscnt1)), intent(out) :: &
            prod, &
            loss
      real(r8), intent(in) :: y(chnkpnts,gas_pcnst)
      real(r8), intent(in) :: rxt(chnkpnts,rxntot)
      real(r8), intent(in) :: het_rates(chnkpnts,gas_pcnst)
      end subroutine exp_prod_loss
      subroutine imp_prod_loss( avec_len, prod, loss, y, &
                                rxt, het_rates )
      use chem_mods, only : gas_pcnst,rxntot,clscnt4
      implicit none
!--------------------------------------------------------------------
! ... dummy args
!--------------------------------------------------------------------
      integer, intent(in) :: avec_len
      real(r8), dimension(veclen,clscnt4), intent(out) :: &
            prod, &
            loss
      real(r8), intent(in) :: y(veclen,gas_pcnst)
      real(r8), intent(in) :: rxt(veclen,rxntot)
      real(r8), intent(in) :: het_rates(veclen,gas_pcnst)
!--------------------------------------------------------------------
! ... local variables
!--------------------------------------------------------------------
      integer :: k
!--------------------------------------------------------------------
! ... loss and production for Implicit method
!--------------------------------------------------------------------
      do k = 1,avec_len
         loss(k,1) = ( + het_rates(k,1))* y(k,1)
         prod(k,1) = 0._r8
         loss(k,2) = ( + het_rates(k,2))* y(k,2)
         prod(k,2) = 0._r8
         loss(k,3) = ( + rxt(k,8) + het_rates(k,3))* y(k,3)
         prod(k,3) = 0._r8
         loss(k,4) = ( + rxt(k,9) + het_rates(k,4))* y(k,4)
         prod(k,4) = 0._r8
         loss(k,5) = ( + rxt(k,10) + het_rates(k,5))* y(k,5)
         prod(k,5) = 0._r8
         loss(k,6) = ( + rxt(k,11) + rxt(k,12) + rxt(k,14) + het_rates(k,6))* y(k,6)
         prod(k,6) = 0._r8
         loss(k,7) = ( + het_rates(k,7))* y(k,7)
         prod(k,7) = 0._r8
         loss(k,8) = ( + het_rates(k,8))* y(k,8)
         prod(k,8) = 0._r8
         loss(k,9) = ( + het_rates(k,9))* y(k,9)
         prod(k,9) = 0._r8
         loss(k,10) = ( + rxt(k,1) + rxt(k,5) + het_rates(k,10))* y(k,10)
         prod(k,10) = 0._r8
         loss(k,11) = ( + het_rates(k,11))* y(k,11)
         prod(k,11) =rxt(k,13)*y(k,22)
         loss(k,12) = ( + rxt(k,7) + het_rates(k,12))* y(k,12)
         prod(k,12) = 0._r8
         loss(k,13) = ( + het_rates(k,13))* y(k,13)
         prod(k,13) = 0._r8
         loss(k,14) = ( + het_rates(k,14))* y(k,14)
         prod(k,14) = 0._r8
         loss(k,15) = ( + het_rates(k,15))* y(k,15)
         prod(k,15) = 0._r8
         loss(k,16) = ( + het_rates(k,16))* y(k,16)
         prod(k,16) = 0._r8
         loss(k,17) = ( + het_rates(k,17))* y(k,17)
         prod(k,17) = 0._r8
         loss(k,18) = ( + het_rates(k,18))* y(k,18)
         prod(k,18) = 0._r8
         loss(k,19) = ( + het_rates(k,19))* y(k,19)
         prod(k,19) = 0._r8
         loss(k,20) = ( + het_rates(k,20))* y(k,20)
         prod(k,20) = 0._r8
         loss(k,21) = ( + het_rates(k,21))* y(k,21)
         prod(k,21) = 0._r8
         loss(k,22) = ( + rxt(k,13) + het_rates(k,22))* y(k,22)
         prod(k,22) = (rxt(k,11) +rxt(k,12) +.500_r8*rxt(k,14))*y(k,6)
         loss(k,23) = ( + het_rates(k,23))* y(k,23)
         prod(k,23) = 0._r8
         loss(k,24) = ( + het_rates(k,24))* y(k,24)
         prod(k,24) = 0._r8
         loss(k,25) = ( + het_rates(k,25))* y(k,25)
         prod(k,25) = 0._r8
         loss(k,26) = ( + rxt(k,2) + het_rates(k,26))* y(k,26)
         prod(k,26) = 0._r8
         loss(k,27) = ( + rxt(k,3) + het_rates(k,27))* y(k,27)
         prod(k,27) = 0._r8
         loss(k,28) = ( + rxt(k,15) + het_rates(k,28))* y(k,28)
         prod(k,28) = 0._r8
         loss(k,29) = ( + het_rates(k,29))* y(k,29)
         prod(k,29) =rxt(k,15)*y(k,28)
         loss(k,30) = ( + rxt(k,4) + het_rates(k,30))* y(k,30)
         prod(k,30) =2.000_r8*rxt(k,10)*y(k,5) +rxt(k,5)*y(k,10)
      end do
      end subroutine imp_prod_loss
      end module mo_prod_loss
