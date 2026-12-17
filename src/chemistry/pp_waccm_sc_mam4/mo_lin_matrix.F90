      module mo_lin_matrix
      use chem_mods, only: veclen
      private
      public :: linmat
      contains
      subroutine linmat01( avec_len, mat, y, rxt, het_rates )
!----------------------------------------------
! ... linear matrix entries for implicit species
!----------------------------------------------
      use chem_mods, only : gas_pcnst, rxntot, nzcnt
      use shr_kind_mod, only : r8 => shr_kind_r8
      implicit none
!----------------------------------------------
! ... dummy arguments
!----------------------------------------------
      integer, intent(in) :: avec_len
      real(r8), intent(in) :: y(veclen,gas_pcnst)
      real(r8), intent(in) :: rxt(veclen,rxntot)
      real(r8), intent(in) :: het_rates(veclen,gas_pcnst)
      real(r8), intent(inout) :: mat(veclen,nzcnt)
!----------------------------------------------
! ... local variables
!----------------------------------------------
      integer :: k
      do k = 1,avec_len
         mat(k,1) = -( het_rates(k,1) )
         mat(k,2) = -( het_rates(k,2) )
         mat(k,3) = -( rxt(k,8) + het_rates(k,3) )
         mat(k,4) = -( rxt(k,9) + het_rates(k,4) )
         mat(k,5) = -( rxt(k,10) + het_rates(k,5) )
         mat(k,7) = -( rxt(k,11) + rxt(k,12) + rxt(k,14) + het_rates(k,6) )
         mat(k,9) = -( het_rates(k,7) )
         mat(k,10) = -( het_rates(k,8) )
         mat(k,11) = -( het_rates(k,9) )
         mat(k,12) = -( rxt(k,1) + rxt(k,5) + het_rates(k,10) )
         mat(k,14) = -( het_rates(k,11) )
         mat(k,25) = rxt(k,13)
         mat(k,15) = -( rxt(k,7) + het_rates(k,12) )
         mat(k,16) = -( het_rates(k,13) )
         mat(k,17) = -( het_rates(k,14) )
         mat(k,18) = -( het_rates(k,15) )
         mat(k,19) = -( het_rates(k,16) )
         mat(k,20) = -( het_rates(k,17) )
         mat(k,21) = -( het_rates(k,18) )
         mat(k,22) = -( het_rates(k,19) )
         mat(k,23) = -( het_rates(k,20) )
         mat(k,24) = -( het_rates(k,21) )
         mat(k,26) = -( rxt(k,13) + het_rates(k,22) )
         mat(k,8) = rxt(k,11) + rxt(k,12) + .500_r8*rxt(k,14)
         mat(k,27) = -( het_rates(k,23) )
         mat(k,28) = -( het_rates(k,24) )
         mat(k,29) = -( het_rates(k,25) )
         mat(k,30) = -( rxt(k,2) + het_rates(k,26) )
         mat(k,31) = -( rxt(k,3) + het_rates(k,27) )
         mat(k,32) = -( rxt(k,15) + het_rates(k,28) )
         mat(k,34) = -( het_rates(k,29) )
         mat(k,33) = rxt(k,15)
         mat(k,35) = -( rxt(k,4) + het_rates(k,30) )
         mat(k,13) = rxt(k,5)
         mat(k,6) = 2.000_r8*rxt(k,10)
      end do
      end subroutine linmat01
      subroutine linmat( avec_len, mat, y, rxt, het_rates )
!----------------------------------------------
! ... linear matrix entries for implicit species
!----------------------------------------------
      use chem_mods, only : gas_pcnst, rxntot, nzcnt
      use shr_kind_mod, only : r8 => shr_kind_r8
      implicit none
!----------------------------------------------
! ... dummy arguments
!----------------------------------------------
      integer, intent(in) :: avec_len
      real(r8), intent(in) :: y(veclen,gas_pcnst)
      real(r8), intent(in) :: rxt(veclen,rxntot)
      real(r8), intent(in) :: het_rates(veclen,gas_pcnst)
      real(r8), intent(inout) :: mat(veclen,nzcnt)
      call linmat01( avec_len, mat, y, rxt, het_rates )
      end subroutine linmat
      end module mo_lin_matrix
