module mphi
    implicit none

contains
    subroutine matriz_phi(ksi1, ksi2, ksi3, mat_phi)
        implicit none
        integer, parameter :: npe=40
        real(8) :: phi(npe), dphid1(npe), dphid2(npe), dphid3(npe)
        real(8), intent(out) :: mat_phi(npe,4)
        real(8), intent(in) :: ksi1, ksi2, ksi3
        ! Funções de forma
        phi(1) = ((-2.0 + 9.0*ksi1**3.0 + 11.0*ksi2 - 18.0*ksi2**2.0 + 9.0*ksi2**3.0 + 9.0*ksi1**2.0*(-2.0 + 3.0*ksi2) + &
                ksi1*(11.0 - 36.0*ksi2 + 27.0*ksi2**2.0))*(1.0 - ksi3 - 9.0*ksi3**2.0 + 9.0*ksi3**3))/32.0
        phi(2) = (-9.0*ksi1*(2.0 + 3.0*ksi1**2.0 - 5.0*ksi2 + 3.0*ksi2**2.0 + ksi1*(-5.0 + 6.0*ksi2))*&
                (1.0 - ksi3 - 9.0*ksi3**2.0 + 9.0*ksi3**3))/32.0
        phi(3) = (9.0*ksi1*(-1.0 + 3.0*ksi1)*(-1.0 + ksi1 + ksi2)*(1.0 - ksi3 - 9.0*ksi3**2.0 + 9.0*ksi3**3))/32.0
        phi(4) = -0.03125*(ksi1*(2.0 - 9.0*ksi1 + 9.0*ksi1**2)*(1.0 - ksi3 - 9.0*ksi3**2 + 9.0*ksi3**3))
        phi(5) = (-9.0*ksi2*(2.0 + 3.0*ksi1**2.0 - 5.0*ksi2 + 3.0*ksi2**2.0 + ksi1*(-5.0 + 6.0*ksi2))*&
                (1.0 - ksi3 - 9.0*ksi3**2.0 + 9.0*ksi3**3))/32.0
        phi(6) = (27.0*ksi1*ksi2*(-1.0 + ksi1 + ksi2)*(1.0 - ksi3 - 9.0*ksi3**2.0 + 9.0*ksi3**3))/16.0
        phi(7) = (-9*ksi1*(-1 + 3*ksi1)*ksi2*(1 - ksi3 - 9*ksi3**2 + 9*ksi3**3))/32.
        phi(8) = (9*ksi2*(-1 + ksi1 + ksi2)*(-1 + 3*ksi2)*(1 - ksi3 - 9*ksi3**2 + 9*ksi3**3))/32.
        phi(9) = (-9*ksi1*ksi2*(-1 + 3*ksi2)*(1 - ksi3 - 9*ksi3**2 + 9*ksi3**3))/32.
        phi(10) = -0.03125*(ksi2*(2 - 9*ksi2 + 9*ksi2**2)*(1 - ksi3 - 9*ksi3**2 + 9*ksi3**3))
        phi(11) = (-9*(-2 + 9*ksi1**3 + 11*ksi2 - 18*ksi2**2 + 9*ksi2**3 + 9*ksi1**2*(-2 + 3*ksi2) + &
                ksi1*(11 - 36*ksi2 + 27*ksi2**2))*(1 - 3*ksi3 - ksi3**2 + 3*ksi3**3))/32.
        phi(12) = (81*ksi1*(2 + 3*ksi1**2 - 5*ksi2 + 3*ksi2**2 + ksi1*(-5 + 6*ksi2))*(1 - 3*ksi3 - ksi3**2 + 3*ksi3**3))/32.
        phi(13) = (-81*ksi1*(-1 + 3*ksi1)*(-1 + ksi1 + ksi2)*(1 - 3*ksi3 - ksi3**2 + 3*ksi3**3))/32.
        phi(14) = (9*ksi1*(2 - 9*ksi1 + 9*ksi1**2)*(1 - 3*ksi3 - ksi3**2 + 3*ksi3**3))/32.
        phi(15) = (81*ksi2*(2 + 3*ksi1**2 - 5*ksi2 + 3*ksi2**2 + ksi1*(-5 + 6*ksi2))*(1 - 3*ksi3 - ksi3**2 + 3*ksi3**3))/32.
        phi(16) = (-243*ksi1*ksi2*(-1 + ksi1 + ksi2)*(1 - 3*ksi3 - ksi3**2 + 3*ksi3**3))/16.
        phi(17) = (81*ksi1*(-1 + 3*ksi1)*ksi2*(1 - 3*ksi3 - ksi3**2 + 3*ksi3**3))/32.
        phi(18) = (-81*ksi2*(-1 + ksi1 + ksi2)*(-1 + 3*ksi2)*(1 - 3*ksi3 - ksi3**2 + 3*ksi3**3))/32.
        phi(19) = (81*ksi1*ksi2*(-1 + 3*ksi2)*(1 - 3*ksi3 - ksi3**2 + 3*ksi3**3))/32.
        phi(20) = (9*ksi2*(2 - 9*ksi2 + 9*ksi2**2)*(1 - 3*ksi3 - ksi3**2 + 3*ksi3**3))/32.
        phi(21) = (9*(-2 + 9*ksi1**3 + 11*ksi2 - 18*ksi2**2 + 9*ksi2**3 + 9*ksi1**2*(-2 + 3*ksi2) + &
                ksi1*(11 - 36*ksi2 + 27*ksi2**2))*(-1 - 3*ksi3 + ksi3**2 + 3*ksi3**3))/32.
        phi(22) = (-81*ksi1*(2 + 3*ksi1**2 - 5*ksi2 + 3*ksi2**2 + ksi1*(-5 + 6*ksi2))*(-1 - 3*ksi3 + ksi3**2 + 3*ksi3**3))/32.
        phi(23) = (81*ksi1*(-1 + 3*ksi1)*(-1 + ksi1 + ksi2)*(-1 - 3*ksi3 + ksi3**2 + 3*ksi3**3))/32.
        phi(24) = (-9*ksi1*(2 - 9*ksi1 + 9*ksi1**2)*(-1 - 3*ksi3 + ksi3**2 + 3*ksi3**3))/32.
        phi(25) = (-81*ksi2*(2 + 3*ksi1**2 - 5*ksi2 + 3*ksi2**2 + ksi1*(-5 + 6*ksi2))*(-1 - 3*ksi3 + ksi3**2 + 3*ksi3**3))/32.
        phi(26) = (243*ksi1*ksi2*(-1 + ksi1 + ksi2)*(-1 - 3*ksi3 + ksi3**2 + 3*ksi3**3))/16.
        phi(27) = (-81*ksi1*(-1 + 3*ksi1)*ksi2*(-1 - 3*ksi3 + ksi3**2 + 3*ksi3**3))/32.
        phi(28) = (81*ksi2*(-1 + ksi1 + ksi2)*(-1 + 3*ksi2)*(-1 - 3*ksi3 + ksi3**2 + 3*ksi3**3))/32.
        phi(29) = (-81*ksi1*ksi2*(-1 + 3*ksi2)*(-1 - 3*ksi3 + ksi3**2 + 3*ksi3**3))/32.
        phi(30) = (-9*ksi2*(2 - 9*ksi2 + 9*ksi2**2)*(-1 - 3*ksi3 + ksi3**2 + 3*ksi3**3))/32.
        phi(31) = -0.03125*((-2 + 9*ksi1**3 + 11*ksi2 - 18*ksi2**2 + 9*ksi2**3 + 9*ksi1**2*(-2 + 3*ksi2) + &
                ksi1*(11 - 36*ksi2 + 27*ksi2**2))*(-1 - ksi3 + 9*ksi3**2 + 9*ksi3**3))
        phi(32) = (9*ksi1*(2 + 3*ksi1**2 - 5*ksi2 + 3*ksi2**2 + ksi1*(-5 + 6*ksi2))*(-1 - ksi3 + 9*ksi3**2 + 9*ksi3**3))/32.
        phi(33) = (-9*ksi1*(-1 + 3*ksi1)*(-1 + ksi1 + ksi2)*(-1 - ksi3 + 9*ksi3**2 + 9*ksi3**3))/32.
        phi(34) = (ksi1*(2 - 9*ksi1 + 9*ksi1**2)*(-1 - ksi3 + 9*ksi3**2 + 9*ksi3**3))/32.
        phi(35) = (9*ksi2*(2 + 3*ksi1**2 - 5*ksi2 + 3*ksi2**2 + ksi1*(-5 + 6*ksi2))*(-1 - ksi3 + 9*ksi3**2 + 9*ksi3**3))/32.
        phi(36) = (-27*ksi1*ksi2*(-1 + ksi1 + ksi2)*(-1 - ksi3 + 9*ksi3**2 + 9*ksi3**3))/16.
        phi(37) = (9*ksi1*(-1 + 3*ksi1)*ksi2*(-1 - ksi3 + 9*ksi3**2 + 9*ksi3**3))/32.
        phi(38) = (-9*ksi2*(-1 + ksi1 + ksi2)*(-1 + 3*ksi2)*(-1 - ksi3 + 9*ksi3**2 + 9*ksi3**3))/32.
        phi(39) = (9*ksi1*ksi2*(-1 + 3*ksi2)*(-1 - ksi3 + 9*ksi3**2 + 9*ksi3**3))/32.
        phi(40) = (ksi2*(2 - 9*ksi2 + 9*ksi2**2)*(-1 - ksi3 + 9*ksi3**2 + 9*ksi3**3))/32.
        
        ! Derivada das funções de forma em relação a ksi1
        dphid1(1) = ((11 + 27*ksi1**2 - 36*ksi2 + 27*ksi2**2 + 18*ksi1*(-2 + 3*ksi2))*(1 - ksi3 - 9*ksi3**2 + 9*ksi3**3))/32.
        dphid1(2) = (-9*ksi1*(-5 + 6*ksi1 + 6*ksi2)*(1 - ksi3 - 9*ksi3**2 + 9*ksi3**3))/32. - &
                    (9*(2 + 3*ksi1**2 - 5*ksi2 + 3*ksi2**2 + ksi1*(-5 + 6*ksi2))*(1 - ksi3 - 9*ksi3**2 + 9*ksi3**3))/32.
        dphid1(3) = (9*ksi1*(-1 + 3*ksi1)*(1 - ksi3 - 9*ksi3**2 + 9*ksi3**3))/32. + (27*ksi1*(-1 + ksi1 + ksi2)*&
                    (1 - ksi3 - 9*ksi3**2 + 9*ksi3**3))/32. + (9*(-1 + 3*ksi1)*(-1 + ksi1 + ksi2)*&
                    (1 - ksi3 - 9*ksi3**2 + 9*ksi3**3))/32.
        dphid1(4) = -0.03125*(ksi1*(-9 + 18*ksi1)*(1 - ksi3 - 9*ksi3**2 + 9*ksi3**3)) - ((2 - 9*ksi1 + 9*ksi1**2)*&
                    (1 - ksi3 - 9*ksi3**2 + 9*ksi3**3))/32.
        dphid1(5) = (-9*ksi2*(-5 + 6*ksi1 + 6*ksi2)*(1 - ksi3 - 9*ksi3**2 + 9*ksi3**3))/32.
        dphid1(6) = (27*ksi1*ksi2*(1 - ksi3 - 9*ksi3**2 + 9*ksi3**3))/16. + (27*ksi2*(-1 + ksi1 + ksi2)*&
                    (1 - ksi3 - 9*ksi3**2 + 9*ksi3**3))/16.
        dphid1(7) = (-27*ksi1*ksi2*(1 - ksi3 - 9*ksi3**2 + 9*ksi3**3))/32. - (9*(-1 + 3*ksi1)*ksi2*&
                    (1 - ksi3 - 9*ksi3**2 + 9*ksi3**3))/32.
        dphid1(8) = (9*ksi2*(-1 + 3*ksi2)*(1 - ksi3 - 9*ksi3**2 + 9*ksi3**3))/32.
        dphid1(9) = (-9*ksi2*(-1 + 3*ksi2)*(1 - ksi3 - 9*ksi3**2 + 9*ksi3**3))/32.
        dphid1(10) = 0
        dphid1(11) = (-9*(11 + 27*ksi1**2 - 36*ksi2 + 27*ksi2**2 + 18*ksi1*(-2 + 3*ksi2))*(1 - 3*ksi3 - ksi3**2 + 3*ksi3**3))/32.
        dphid1(12) = (81*ksi1*(-5 + 6*ksi1 + 6*ksi2)*(1 - 3*ksi3 - ksi3**2 + 3*ksi3**3))/32. + (81*&
                    (2 + 3*ksi1**2 - 5*ksi2 + 3*ksi2**2 + ksi1*(-5 + 6*ksi2))*(1 - 3*ksi3 - ksi3**2 + 3*ksi3**3))/32.
        dphid1(13) = (-81*ksi1*(-1 + 3*ksi1)*(1 - 3*ksi3 - ksi3**2 + 3*ksi3**3))/32. - (243*ksi1*(-1 + ksi1 + ksi2)*&
                    (1 - 3*ksi3 - ksi3**2 + 3*ksi3**3))/32. - (81*(-1 + 3*ksi1)*(-1 + ksi1 + ksi2)*&
                    (1 - 3*ksi3 - ksi3**2 + 3*ksi3**3))/32.
        dphid1(14) = (9*ksi1*(-9 + 18*ksi1)*(1 - 3*ksi3 - ksi3**2 + 3*ksi3**3))/32. + (9*(2 - 9*ksi1 + 9*ksi1**2)*&
                    (1 - 3*ksi3 - ksi3**2 + 3*ksi3**3))/32.
        dphid1(15) = (81*ksi2*(-5 + 6*ksi1 + 6*ksi2)*(1 - 3*ksi3 - ksi3**2 + 3*ksi3**3))/32.
        dphid1(16) = (-243*ksi1*ksi2*(1 - 3*ksi3 - ksi3**2 + 3*ksi3**3))/16. - (243*ksi2*(-1 + ksi1 + ksi2)*&
                    (1 - 3*ksi3 - ksi3**2 + 3*ksi3**3))/16.
        dphid1(17) = (243*ksi1*ksi2*(1 - 3*ksi3 - ksi3**2 + 3*ksi3**3))/32. + &
                    (81*(-1 + 3*ksi1)*ksi2*(1 - 3*ksi3 - ksi3**2 + 3*ksi3**3))/32.
        dphid1(18) = (-81*ksi2*(-1 + 3*ksi2)*(1 - 3*ksi3 - ksi3**2 + 3*ksi3**3))/32.
        dphid1(19) = (81*ksi2*(-1 + 3*ksi2)*(1 - 3*ksi3 - ksi3**2 + 3*ksi3**3))/32.
        dphid1(20) = 0
        dphid1(21) = (9*(11 + 27*ksi1**2 - 36*ksi2 + 27*ksi2**2 + 18*ksi1*(-2 + 3*ksi2))*(-1 - 3*ksi3 + ksi3**2 + 3*ksi3**3))/32.
        dphid1(22) = (-81*ksi1*(-5 + 6*ksi1 + 6*ksi2)*(-1 - 3*ksi3 + ksi3**2 + 3*ksi3**3))/32. - &
                    (81*(2 + 3*ksi1**2 - 5*ksi2 + 3*ksi2**2 + ksi1*(-5 + 6*ksi2))*(-1 - 3*ksi3 + ksi3**2 + 3*ksi3**3))/32.
        dphid1(23) = (81*ksi1*(-1 + 3*ksi1)*(-1 - 3*ksi3 + ksi3**2 + 3*ksi3**3))/32. + &
                    (243*ksi1*(-1 + ksi1 + ksi2)*(-1 - 3*ksi3 + ksi3**2 + 3*ksi3**3))/32. + &
                    (81*(-1 + 3*ksi1)*(-1 + ksi1 + ksi2)*(-1 - 3*ksi3 + ksi3**2 + 3*ksi3**3))/32.
        dphid1(24) = (-9*ksi1*(-9 + 18*ksi1)*(-1 - 3*ksi3 + ksi3**2 + 3*ksi3**3))/32. - &
                    (9*(2 - 9*ksi1 + 9*ksi1**2)*(-1 - 3*ksi3 + ksi3**2 + 3*ksi3**3))/32.
        dphid1(25) = (-81*ksi2*(-5 + 6*ksi1 + 6*ksi2)*(-1 - 3*ksi3 + ksi3**2 + 3*ksi3**3))/32.
        dphid1(26) = (243*ksi1*ksi2*(-1 - 3*ksi3 + ksi3**2 + 3*ksi3**3))/16. + &
                    (243*ksi2*(-1 + ksi1 + ksi2)*(-1 - 3*ksi3 + ksi3**2 + 3*ksi3**3))/16.
        dphid1(27) = (-243*ksi1*ksi2*(-1 - 3*ksi3 + ksi3**2 + 3*ksi3**3))/32. - &
                    (81*(-1 + 3*ksi1)*ksi2*(-1 - 3*ksi3 + ksi3**2 + 3*ksi3**3))/32.
        dphid1(28) = (81*ksi2*(-1 + 3*ksi2)*(-1 - 3*ksi3 + ksi3**2 + 3*ksi3**3))/32.
        dphid1(29) = (-81*ksi2*(-1 + 3*ksi2)*(-1 - 3*ksi3 + ksi3**2 + 3*ksi3**3))/32.
        dphid1(30) = 0
        dphid1(31) = -0.03125*((11 + 27*ksi1**2 - 36*ksi2 + 27*ksi2**2 + 18*ksi1*(-2 + 3*ksi2))*(-1 - ksi3 + 9*ksi3**2 + 9*ksi3**3))
        dphid1(32) = (9*ksi1*(-5 + 6*ksi1 + 6*ksi2)*(-1 - ksi3 + 9*ksi3**2 + 9*ksi3**3))/32. + &
                    (9*(2 + 3*ksi1**2 - 5*ksi2 + 3*ksi2**2 + ksi1*(-5 + 6*ksi2))*(-1 - ksi3 + 9*ksi3**2 + 9*ksi3**3))/32.
        dphid1(33) = (-9*ksi1*(-1 + 3*ksi1)*(-1 - ksi3 + 9*ksi3**2 + 9*ksi3**3))/32. - (27*ksi1*(-1 + ksi1 + ksi2)*(-1 - ksi3 + &
                    9*ksi3**2 + 9*ksi3**3))/32. - (9*(-1 + 3*ksi1)*(-1 + ksi1 + ksi2)*(-1 - ksi3 + 9*ksi3**2 + 9*ksi3**3))/32.
        dphid1(34) = (ksi1*(-9 + 18*ksi1)*(-1 - ksi3 + 9*ksi3**2 + 9*ksi3**3))/32. + ((2 - 9*ksi1 + 9*ksi1**2)*(-1 - ksi3 + &
                    9*ksi3**2 + 9*ksi3**3))/32.
        dphid1(35) = (9*ksi2*(-5 + 6*ksi1 + 6*ksi2)*(-1 - ksi3 + 9*ksi3**2 + 9*ksi3**3))/32.
        dphid1(36) = (-27*ksi1*ksi2*(-1 - ksi3 + 9*ksi3**2 + 9*ksi3**3))/16. - &
                    (27*ksi2*(-1 + ksi1 + ksi2)*(-1 - ksi3 + 9*ksi3**2 + 9*ksi3**3))/16.
        dphid1(37) = (27*ksi1*ksi2*(-1 - ksi3 + 9*ksi3**2 + 9*ksi3**3))/32. + &
                    (9*(-1 + 3*ksi1)*ksi2*(-1 - ksi3 + 9*ksi3**2 + 9*ksi3**3))/32.
        dphid1(38) = (-9*ksi2*(-1 + 3*ksi2)*(-1 - ksi3 + 9*ksi3**2 + 9*ksi3**3))/32.
        dphid1(39) = (9*ksi2*(-1 + 3*ksi2)*(-1 - ksi3 + 9*ksi3**2 + 9*ksi3**3))/32.
        dphid1(40) = 0
        
        ! Derivada das funções de forma em relação a ksi2
        dphid2(1) = ((11 + 27*ksi1**2 - 36*ksi2 + 27*ksi2**2 + ksi1*(-36 + 54*ksi2))*(1 - ksi3 - 9*ksi3**2 + 9*ksi3**3))/32.
        dphid2(2) = (-9*ksi1*(-5 + 6*ksi1 + 6*ksi2)*(1 - ksi3 - 9*ksi3**2 + 9*ksi3**3))/32.
        dphid2(3) = (9*ksi1*(-1 + 3*ksi1)*(1 - ksi3 - 9*ksi3**2 + 9*ksi3**3))/32.
        dphid2(4) = 0
        dphid2(5) = (-9*ksi2*(-5 + 6*ksi1 + 6*ksi2)*(1 - ksi3 - 9*ksi3**2 + 9*ksi3**3))/32. - (9*(2 + 3*ksi1**2 - 5*ksi2 + &
                    3*ksi2**2 + ksi1*(-5 + 6*ksi2))*(1 - ksi3 - 9*ksi3**2 + 9*ksi3**3))/32.
        dphid2(6) = (27*ksi1*ksi2*(1 - ksi3 - 9*ksi3**2 + 9*ksi3**3))/16. + &
                    (27*ksi1*(-1 + ksi1 + ksi2)*(1 - ksi3 - 9*ksi3**2 + 9*ksi3**3))/16.
        dphid2(7) = (-9*ksi1*(-1 + 3*ksi1)*(1 - ksi3 - 9*ksi3**2 + 9*ksi3**3))/32.
        dphid2(8) = (27*ksi2*(-1 + ksi1 + ksi2)*(1 - ksi3 - 9*ksi3**2 + 9*ksi3**3))/32. + (9*ksi2*(-1 + 3*ksi2)*(1 - ksi3 - &
                    9*ksi3**2 + 9*ksi3**3))/32. + (9*(-1 + ksi1 + ksi2)*(-1 + 3*ksi2)*(1 - ksi3 - 9*ksi3**2 + 9*ksi3**3))/32.
        dphid2(9) = (-27*ksi1*ksi2*(1 - ksi3 - 9*ksi3**2 + 9*ksi3**3))/32. - &
                    (9*ksi1*(-1 + 3*ksi2)*(1 - ksi3 - 9*ksi3**2 + 9*ksi3**3))/32.
        dphid2(10) = -0.03125*(ksi2*(-9 + 18*ksi2)*(1 - ksi3 - 9*ksi3**2 + 9*ksi3**3)) - ((2 - 9*ksi2 + 9*ksi2**2)*(1 - &
                    ksi3 - 9*ksi3**2 + 9*ksi3**3))/32.
        dphid2(11) = (-9*(11 + 27*ksi1**2 - 36*ksi2 + 27*ksi2**2 + ksi1*(-36 + 54*ksi2))*(1 - 3*ksi3 - ksi3**2 + 3*ksi3**3))/32.
        dphid2(12) = (81*ksi1*(-5 + 6*ksi1 + 6*ksi2)*(1 - 3*ksi3 - ksi3**2 + 3*ksi3**3))/32.
        dphid2(13) = (-81*ksi1*(-1 + 3*ksi1)*(1 - 3*ksi3 - ksi3**2 + 3*ksi3**3))/32.
        dphid2(14) = 0
        dphid2(15) = (81*ksi2*(-5 + 6*ksi1 + 6*ksi2)*(1 - 3*ksi3 - ksi3**2 + 3*ksi3**3))/32. + (81*(2 + 3*ksi1**2 - &
                    5*ksi2 + 3*ksi2**2 + ksi1*(-5 + 6*ksi2))*(1 - 3*ksi3 - ksi3**2 + 3*ksi3**3))/32.
        dphid2(16) = (-243*ksi1*ksi2*(1 - 3*ksi3 - ksi3**2 + 3*ksi3**3))/16. - (243*ksi1*(-1 + ksi1 + ksi2)*(1 - &
                    3*ksi3 - ksi3**2 + 3*ksi3**3))/16.
        dphid2(17) = (81*ksi1*(-1 + 3*ksi1)*(1 - 3*ksi3 - ksi3**2 + 3*ksi3**3))/32.
        dphid2(18) = (-243*ksi2*(-1 + ksi1 + ksi2)*(1 - 3*ksi3 - ksi3**2 + 3*ksi3**3))/32. - &
                    (81*ksi2*(-1 + 3*ksi2)*(1 - 3*ksi3 - ksi3**2 + 3*ksi3**3))/32. - &
                    (81*(-1 + ksi1 + ksi2)*(-1 + 3*ksi2)*(1 - 3*ksi3 - ksi3**2 + 3*ksi3**3))/32.
        dphid2(19) = (243*ksi1*ksi2*(1 - 3*ksi3 - ksi3**2 + 3*ksi3**3))/32. + &
                    (81*ksi1*(-1 + 3*ksi2)*(1 - 3*ksi3 - ksi3**2 + 3*ksi3**3))/32.
        dphid2(20) = (9*ksi2*(-9 + 18*ksi2)*(1 - 3*ksi3 - ksi3**2 + 3*ksi3**3))/32. + &
                    (9*(2 - 9*ksi2 + 9*ksi2**2)*(1 - 3*ksi3 - ksi3**2 + 3*ksi3**3))/32.
        dphid2(21) = (9*(11 + 27*ksi1**2 - 36*ksi2 + 27*ksi2**2 + ksi1*(-36 + 54*ksi2))*(-1 - 3*ksi3 + ksi3**2 + 3*ksi3**3))/32.
        dphid2(22) = (-81*ksi1*(-5 + 6*ksi1 + 6*ksi2)*(-1 - 3*ksi3 + ksi3**2 + 3*ksi3**3))/32.
        dphid2(23) = (81*ksi1*(-1 + 3*ksi1)*(-1 - 3*ksi3 + ksi3**2 + 3*ksi3**3))/32.
        dphid2(24) = 0
        dphid2(25) = (-81*ksi2*(-5 + 6*ksi1 + 6*ksi2)*(-1 - 3*ksi3 + ksi3**2 + 3*ksi3**3))/32. - (81*(2 + 3*ksi1**2 - &
                    5*ksi2 + 3*ksi2**2 + ksi1*(-5 + 6*ksi2))*(-1 - 3*ksi3 + ksi3**2 + 3*ksi3**3))/32.
        dphid2(26) = (243*ksi1*ksi2*(-1 - 3*ksi3 + ksi3**2 + 3*ksi3**3))/16. + (243*ksi1*(-1 + ksi1 + ksi2)*(-1 - &
                    3*ksi3 + ksi3**2 + 3*ksi3**3))/16.
        dphid2(27) = (-81*ksi1*(-1 + 3*ksi1)*(-1 - 3*ksi3 + ksi3**2 + 3*ksi3**3))/32.
        dphid2(28) = (243*ksi2*(-1 + ksi1 + ksi2)*(-1 - 3*ksi3 + ksi3**2 + 3*ksi3**3))/32. + &
                    (81*ksi2*(-1 + 3*ksi2)*(-1 - 3*ksi3 + ksi3**2 + 3*ksi3**3))/32. + &
                    (81*(-1 + ksi1 + ksi2)*(-1 + 3*ksi2)*(-1 - 3*ksi3 + ksi3**2 + 3*ksi3**3))/32.
        dphid2(29) = (-243*ksi1*ksi2*(-1 - 3*ksi3 + ksi3**2 + 3*ksi3**3))/32. - (81*ksi1*(-1 + 3*ksi2)*(-1 - 3*ksi3 + &
                    ksi3**2 + 3*ksi3**3))/32.
        dphid2(30) = (-9*ksi2*(-9 + 18*ksi2)*(-1 - 3*ksi3 + ksi3**2 + 3*ksi3**3))/32. - (9*(2 - 9*ksi2 + 9*ksi2**2)*(-1 - &
                    3*ksi3 + ksi3**2 + 3*ksi3**3))/32.
        dphid2(31) = -0.03125*((11 + 27*ksi1**2 - 36*ksi2 + 27*ksi2**2 + ksi1*(-36 + 54*ksi2))*(-1 - ksi3 + 9*ksi3**2 + 9*ksi3**3))
        dphid2(32) = (9*ksi1*(-5 + 6*ksi1 + 6*ksi2)*(-1 - ksi3 + 9*ksi3**2 + 9*ksi3**3))/32.
        dphid2(33) = (-9*ksi1*(-1 + 3*ksi1)*(-1 - ksi3 + 9*ksi3**2 + 9*ksi3**3))/32.
        dphid2(34) = 0
        dphid2(35) = (9*ksi2*(-5 + 6*ksi1 + 6*ksi2)*(-1 - ksi3 + 9*ksi3**2 + 9*ksi3**3))/32. + (9*(2 + 3*ksi1**2 - &
                    5*ksi2 + 3*ksi2**2 + ksi1*(-5 + 6*ksi2))*(-1 - ksi3 + 9*ksi3**2 + 9*ksi3**3))/32.
        dphid2(36) = (-27*ksi1*ksi2*(-1 - ksi3 + 9*ksi3**2 + 9*ksi3**3))/16. - (27*ksi1*(-1 + ksi1 + ksi2)*(-1 - &
                    ksi3 + 9*ksi3**2 + 9*ksi3**3))/16.
        dphid2(37) = (9*ksi1*(-1 + 3*ksi1)*(-1 - ksi3 + 9*ksi3**2 + 9*ksi3**3))/32.
        dphid2(38) = (-27*ksi2*(-1 + ksi1 + ksi2)*(-1 - ksi3 + 9*ksi3**2 + 9*ksi3**3))/32. - &
                    (9*ksi2*(-1 + 3*ksi2)*(-1 - ksi3 + 9*ksi3**2 + 9*ksi3**3))/32. - &
                    (9*(-1 + ksi1 + ksi2)*(-1 + 3*ksi2)*(-1 - ksi3 + 9*ksi3**2 + 9*ksi3**3))/32.
        dphid2(39) = (27*ksi1*ksi2*(-1 - ksi3 + 9*ksi3**2 + 9*ksi3**3))/32. + &
                    (9*ksi1*(-1 + 3*ksi2)*(-1 - ksi3 + 9*ksi3**2 + 9*ksi3**3))/32.
        dphid2(40) = (ksi2*(-9 + 18*ksi2)*(-1 - ksi3 + 9*ksi3**2 + 9*ksi3**3))/32. + ((2 - 9*ksi2 + 9*ksi2**2)*(-1 - &
                    ksi3 + 9*ksi3**2 + 9*ksi3**3))/32.
        
        ! Derivada das funções de forma em relação a ksi3
        dphid3(1) = ((-2 + 9*ksi1**3 + 11*ksi2 - 18*ksi2**2 + 9*ksi2**3 + 9*ksi1**2*(-2 + 3*ksi2) + ksi1*(11 - &
                    36*ksi2 + 27*ksi2**2))*(-1 - 18*ksi3 + 27*ksi3**2))/32.
        dphid3(2) = (-9*ksi1*(2 + 3*ksi1**2 - 5*ksi2 + 3*ksi2**2 + ksi1*(-5 + 6*ksi2))*(-1 - 18*ksi3 + 27*ksi3**2))/32.
        dphid3(3) = (9*ksi1*(-1 + 3*ksi1)*(-1 + ksi1 + ksi2)*(-1 - 18*ksi3 + 27*ksi3**2))/32.
        dphid3(4) = -0.03125*(ksi1*(2 - 9*ksi1 + 9*ksi1**2)*(-1 - 18*ksi3 + 27*ksi3**2))
        dphid3(5) = (-9*ksi2*(2 + 3*ksi1**2 - 5*ksi2 + 3*ksi2**2 + ksi1*(-5 + 6*ksi2))*(-1 - 18*ksi3 + 27*ksi3**2))/32.
        dphid3(6) = (27*ksi1*ksi2*(-1 + ksi1 + ksi2)*(-1 - 18*ksi3 + 27*ksi3**2))/16.
        dphid3(7) = (-9*ksi1*(-1 + 3*ksi1)*ksi2*(-1 - 18*ksi3 + 27*ksi3**2))/32.
        dphid3(8) = (9*ksi2*(-1 + ksi1 + ksi2)*(-1 + 3*ksi2)*(-1 - 18*ksi3 + 27*ksi3**2))/32.
        dphid3(9) = (-9*ksi1*ksi2*(-1 + 3*ksi2)*(-1 - 18*ksi3 + 27*ksi3**2))/32.
        dphid3(10) = -0.03125*(ksi2*(2 - 9*ksi2 + 9*ksi2**2)*(-1 - 18*ksi3 + 27*ksi3**2))
        dphid3(11) = (-9*(-2 + 9*ksi1**3 + 11*ksi2 - 18*ksi2**2 + 9*ksi2**3 + 9*ksi1**2*(-2 + 3*ksi2) + ksi1*(11 - &
                    36*ksi2 + 27*ksi2**2))*(-3 - 2*ksi3 + 9*ksi3**2))/32.
        dphid3(12) = (81*ksi1*(2 + 3*ksi1**2 - 5*ksi2 + 3*ksi2**2 + ksi1*(-5 + 6*ksi2))*(-3 - 2*ksi3 + 9*ksi3**2))/32.
        dphid3(13) = (-81*ksi1*(-1 + 3*ksi1)*(-1 + ksi1 + ksi2)*(-3 - 2*ksi3 + 9*ksi3**2))/32.
        dphid3(14) = (9*ksi1*(2 - 9*ksi1 + 9*ksi1**2)*(-3 - 2*ksi3 + 9*ksi3**2))/32.
        dphid3(15) = (81*ksi2*(2 + 3*ksi1**2 - 5*ksi2 + 3*ksi2**2 + ksi1*(-5 + 6*ksi2))*(-3 - 2*ksi3 + 9*ksi3**2))/32.
        dphid3(16) = (-243*ksi1*ksi2*(-1 + ksi1 + ksi2)*(-3 - 2*ksi3 + 9*ksi3**2))/16.
        dphid3(17) = (81*ksi1*(-1 + 3*ksi1)*ksi2*(-3 - 2*ksi3 + 9*ksi3**2))/32.
        dphid3(18) = (-81*ksi2*(-1 + ksi1 + ksi2)*(-1 + 3*ksi2)*(-3 - 2*ksi3 + 9*ksi3**2))/32.
        dphid3(19) = (81*ksi1*ksi2*(-1 + 3*ksi2)*(-3 - 2*ksi3 + 9*ksi3**2))/32.
        dphid3(20) = (9*ksi2*(2 - 9*ksi2 + 9*ksi2**2)*(-3 - 2*ksi3 + 9*ksi3**2))/32.
        dphid3(21) = (9*(-2 + 9*ksi1**3 + 11*ksi2 - 18*ksi2**2 + 9*ksi2**3 + 9*ksi1**2*(-2 + 3*ksi2) + ksi1*(11 - &
                    36*ksi2 + 27*ksi2**2))*(-3 + 2*ksi3 + 9*ksi3**2))/32.
        dphid3(22) = (-81*ksi1*(2 + 3*ksi1**2 - 5*ksi2 + 3*ksi2**2 + ksi1*(-5 + 6*ksi2))*(-3 + 2*ksi3 + 9*ksi3**2))/32.
        dphid3(23) = (81*ksi1*(-1 + 3*ksi1)*(-1 + ksi1 + ksi2)*(-3 + 2*ksi3 + 9*ksi3**2))/32.
        dphid3(24) = (-9*ksi1*(2 - 9*ksi1 + 9*ksi1**2)*(-3 + 2*ksi3 + 9*ksi3**2))/32.
        dphid3(25) = (-81*ksi2*(2 + 3*ksi1**2 - 5*ksi2 + 3*ksi2**2 + ksi1*(-5 + 6*ksi2))*(-3 + 2*ksi3 + 9*ksi3**2))/32.
        dphid3(26) = (243*ksi1*ksi2*(-1 + ksi1 + ksi2)*(-3 + 2*ksi3 + 9*ksi3**2))/16.
        dphid3(27) = (-81*ksi1*(-1 + 3*ksi1)*ksi2*(-3 + 2*ksi3 + 9*ksi3**2))/32.
        dphid3(28) = (81*ksi2*(-1 + ksi1 + ksi2)*(-1 + 3*ksi2)*(-3 + 2*ksi3 + 9*ksi3**2))/32.
        dphid3(29) = (-81*ksi1*ksi2*(-1 + 3*ksi2)*(-3 + 2*ksi3 + 9*ksi3**2))/32.
        dphid3(30) = (-9*ksi2*(2 - 9*ksi2 + 9*ksi2**2)*(-3 + 2*ksi3 + 9*ksi3**2))/32.
        dphid3(31) = -0.03125*((-2 + 9*ksi1**3 + 11*ksi2 - 18*ksi2**2 + 9*ksi2**3 + 9*ksi1**2*(-2 + 3*ksi2) + &
                    ksi1*(11 - 36*ksi2 + 27*ksi2**2))*(-1 + 18*ksi3 + 27*ksi3**2))
        dphid3(32) = (9*ksi1*(2 + 3*ksi1**2 - 5*ksi2 + 3*ksi2**2 + ksi1*(-5 + 6*ksi2))*(-1 + 18*ksi3 + 27*ksi3**2))/32.
        dphid3(33) = (-9*ksi1*(-1 + 3*ksi1)*(-1 + ksi1 + ksi2)*(-1 + 18*ksi3 + 27*ksi3**2))/32.
        dphid3(34) = (ksi1*(2 - 9*ksi1 + 9*ksi1**2)*(-1 + 18*ksi3 + 27*ksi3**2))/32.
        dphid3(35) = (9*ksi2*(2 + 3*ksi1**2 - 5*ksi2 + 3*ksi2**2 + ksi1*(-5 + 6*ksi2))*(-1 + 18*ksi3 + 27*ksi3**2))/32.
        dphid3(36) = (-27*ksi1*ksi2*(-1 + ksi1 + ksi2)*(-1 + 18*ksi3 + 27*ksi3**2))/16.
        dphid3(37) = (9*ksi1*(-1 + 3*ksi1)*ksi2*(-1 + 18*ksi3 + 27*ksi3**2))/32.
        dphid3(38) = (-9*ksi2*(-1 + ksi1 + ksi2)*(-1 + 3*ksi2)*(-1 + 18*ksi3 + 27*ksi3**2))/32.
        dphid3(39) = (9*ksi1*ksi2*(-1 + 3*ksi2)*(-1 + 18*ksi3 + 27*ksi3**2))/32.
        dphid3(40) = (ksi2*(2 - 9*ksi2 + 9*ksi2**2)*(-1 + 18*ksi3 + 27*ksi3**2))/32.

        mat_phi(:,1) = phi
        mat_phi(:,2) = dphid1
        mat_phi(:,3) = dphid2
        mat_phi(:,4) = dphid3
    end subroutine matriz_phi
end module mphi