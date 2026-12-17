      module mo_lu_solve
      use chem_mods, only: veclen
      private
      public :: lu_slv
      contains
      subroutine lu_slv01( avec_len, lu, b )
      use shr_kind_mod, only : r8 => shr_kind_r8
      use chem_mods, only : clscnt4, nzcnt
      implicit none
!-----------------------------------------------------------------------
! ... Dummy args
!-----------------------------------------------------------------------
      integer, intent(in) :: avec_len
      real(r8), intent(in) :: lu(veclen,max(1,nzcnt))
      real(r8), intent(inout) :: b(veclen,clscnt4)
!-----------------------------------------------------------------------
! ... Local variables
!-----------------------------------------------------------------------
      integer :: k
!-----------------------------------------------------------------------
! ... solve L * y = b
!-----------------------------------------------------------------------
      do k = 1,avec_len
         b(k,30) = b(k,30) - lu(k,6) * b(k,5)
         b(k,22) = b(k,22) - lu(k,8) * b(k,6)
         b(k,30) = b(k,30) - lu(k,13) * b(k,10)
         b(k,29) = b(k,29) - lu(k,33) * b(k,28)
      end do
      end subroutine lu_slv01
      subroutine lu_slv02( avec_len, lu, b )
      use shr_kind_mod, only : r8 => shr_kind_r8
      use chem_mods, only : clscnt4, nzcnt
      implicit none
!-----------------------------------------------------------------------
! ... Dummy args
!-----------------------------------------------------------------------
      integer, intent(in) :: avec_len
      real(r8), intent(in) :: lu(veclen,max(1,nzcnt))
      real(r8), intent(inout) :: b(veclen,clscnt4)
!-----------------------------------------------------------------------
! ... Local variables
!-----------------------------------------------------------------------
      integer :: k
!-----------------------------------------------------------------------
! ... solve L * y = b
!-----------------------------------------------------------------------
      do k = 1,avec_len
!-----------------------------------------------------------------------
! ... Solve U * x = y
!-----------------------------------------------------------------------
         b(k,30) = b(k,30) * lu(k,35)
         b(k,29) = b(k,29) * lu(k,34)
         b(k,28) = b(k,28) * lu(k,32)
         b(k,27) = b(k,27) * lu(k,31)
         b(k,26) = b(k,26) * lu(k,30)
         b(k,25) = b(k,25) * lu(k,29)
         b(k,24) = b(k,24) * lu(k,28)
         b(k,23) = b(k,23) * lu(k,27)
         b(k,22) = b(k,22) * lu(k,26)
         b(k,11) = b(k,11) - lu(k,25) * b(k,22)
         b(k,21) = b(k,21) * lu(k,24)
         b(k,20) = b(k,20) * lu(k,23)
         b(k,19) = b(k,19) * lu(k,22)
         b(k,18) = b(k,18) * lu(k,21)
         b(k,17) = b(k,17) * lu(k,20)
         b(k,16) = b(k,16) * lu(k,19)
         b(k,15) = b(k,15) * lu(k,18)
         b(k,14) = b(k,14) * lu(k,17)
         b(k,13) = b(k,13) * lu(k,16)
         b(k,12) = b(k,12) * lu(k,15)
         b(k,11) = b(k,11) * lu(k,14)
         b(k,10) = b(k,10) * lu(k,12)
         b(k,9) = b(k,9) * lu(k,11)
         b(k,8) = b(k,8) * lu(k,10)
         b(k,7) = b(k,7) * lu(k,9)
         b(k,6) = b(k,6) * lu(k,7)
         b(k,5) = b(k,5) * lu(k,5)
         b(k,4) = b(k,4) * lu(k,4)
         b(k,3) = b(k,3) * lu(k,3)
         b(k,2) = b(k,2) * lu(k,2)
         b(k,1) = b(k,1) * lu(k,1)
      end do
      end subroutine lu_slv02
      subroutine lu_slv( avec_len, lu, b )
      use shr_kind_mod, only : r8 => shr_kind_r8
      use chem_mods, only : clscnt4, nzcnt
      implicit none
!-----------------------------------------------------------------------
! ... Dummy args
!-----------------------------------------------------------------------
      integer, intent(in) :: avec_len
      real(r8), intent(in) :: lu(veclen,max(1,nzcnt))
      real(r8), intent(inout) :: b(veclen,clscnt4)
      call lu_slv01( avec_len, lu, b )
      call lu_slv02( avec_len, lu, b )
      end subroutine lu_slv
      end module mo_lu_solve
