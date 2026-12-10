      program test_loopints_qp
      implicit none
#include "loopints.h"
      real*16 m1, m2, m3, m4, s12, s23, p1, p2, p3, p4
      complex*32 resA, resB
      double complex resC, resD0, resD00

      call loopints_init
      call setmudim(1.0d4)

      m1 = 80.385q0**2
      m2 = 91.1876q0**2
      m3 = 173.0q0**2
      m4 = 0.0q0
      p1 = 0.0q0
      p2 = 0.0q0
      p3 = m1
      p4 = m2
      s12 = 500.0q0**2
      s23 = -120.0q0**2

      resA   = A0QP(m1)
      resB   = B0iQP(bb0, s12, m1, m2)

      write(*,'(A,2ES42.33E3)') 'A0QP   = ', real(resA,16), aimag(resA)
      write(*,'(A,2ES42.33E3)') 'B0QP   = ', real(resB,16), aimag(resB)
      end program
