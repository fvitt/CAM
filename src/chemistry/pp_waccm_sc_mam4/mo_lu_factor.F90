      module mo_lu_factor
      use chem_mods, only: veclen
      private
      public :: lu_fac
      contains
      subroutine lu_fac01( avec_len, lu )
      use chem_mods, only : nzcnt
      use shr_kind_mod, only : r8 => shr_kind_r8
      implicit none
!-----------------------------------------------------------------------
! ... dummy args
!-----------------------------------------------------------------------
      integer, intent(in) :: avec_len
      real(r8), intent(inout) :: lu(veclen,nzcnt)
!-----------------------------------------------------------------------
! ... local variables
!-----------------------------------------------------------------------
      integer :: k
      do k = 1,avec_len
         lu(k,1) = 1._r8 / lu(k,1)
         lu(k,2) = 1._r8 / lu(k,2)
         lu(k,3) = 1._r8 / lu(k,3)
         lu(k,4) = 1._r8 / lu(k,4)
         lu(k,5) = 1._r8 / lu(k,5)
         lu(k,6) = lu(k,6) * lu(k,5)
         lu(k,7) = 1._r8 / lu(k,7)
         lu(k,8) = lu(k,8) * lu(k,7)
         lu(k,9) = 1._r8 / lu(k,9)
         lu(k,10) = 1._r8 / lu(k,10)
         lu(k,11) = 1._r8 / lu(k,11)
         lu(k,12) = 1._r8 / lu(k,12)
         lu(k,13) = lu(k,13) * lu(k,12)
         lu(k,14) = 1._r8 / lu(k,14)
         lu(k,15) = 1._r8 / lu(k,15)
         lu(k,16) = 1._r8 / lu(k,16)
         lu(k,17) = 1._r8 / lu(k,17)
         lu(k,18) = 1._r8 / lu(k,18)
         lu(k,19) = 1._r8 / lu(k,19)
         lu(k,20) = 1._r8 / lu(k,20)
         lu(k,21) = 1._r8 / lu(k,21)
         lu(k,22) = 1._r8 / lu(k,22)
         lu(k,23) = 1._r8 / lu(k,23)
         lu(k,24) = 1._r8 / lu(k,24)
         lu(k,26) = 1._r8 / lu(k,26)
         lu(k,27) = 1._r8 / lu(k,27)
         lu(k,28) = 1._r8 / lu(k,28)
         lu(k,29) = 1._r8 / lu(k,29)
         lu(k,30) = 1._r8 / lu(k,30)
         lu(k,31) = 1._r8 / lu(k,31)
         lu(k,32) = 1._r8 / lu(k,32)
         lu(k,33) = lu(k,33) * lu(k,32)
         lu(k,34) = 1._r8 / lu(k,34)
         lu(k,35) = 1._r8 / lu(k,35)
      end do
      end subroutine lu_fac01
      subroutine lu_fac( avec_len, lu )
      use chem_mods, only : nzcnt
      use shr_kind_mod, only : r8 => shr_kind_r8
      implicit none
!-----------------------------------------------------------------------
! ... dummy args
!-----------------------------------------------------------------------
      integer, intent(in) :: avec_len
      real(r8), intent(inout) :: lu(veclen,nzcnt)
      call lu_fac01( avec_len, lu )
      end subroutine lu_fac
      end module mo_lu_factor
