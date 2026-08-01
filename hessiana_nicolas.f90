module Hessiana
    implicit none
    contains
        subroutine build_hess(npe, iel, A1m, A1tm, A0im, A0itm, mfi_part, S, inc, &
                            Hess, F_int, NNOS, wg, wh, det, K, G, v)
            !--------------------
            ! ARGUMENTOS
            !--------------------
            integer, intent(in) :: npe, iel, NNOS
            real(8), intent(in) :: A1m(3,3), A0im(3,3), A0itm(3,3), A1tm(3,3)
            real(8), intent(in) :: mfi_part(:,:)
            real(8), intent(in) :: S(3,3)
            integer, intent(in) :: inc(:,:)
            real(8), intent(inout) :: Hess(:,:), F_int(:)
            real(8), intent(in) :: wg, wh, det, K, G, v
            !--------------------
            !   VARIABLES LOCALES
            !--------------------
            real(8) :: DA1(3,3), DA1t(3,3)
            real(8) :: DE(3,3), DE_gz(3,3)
            real(8) :: DA1_gz(3,3), DA1t_gz(3,3)
            real(8) :: D2E(3,3)
            real(8) :: DS(3,3)
            real(8) :: fl, h
            real(8) :: term1(3,3), term2(3,3)
            integer :: alpha, beta, gamma, z, i, j
            integer :: node_beta, node_z
            integer :: nH1, nH2

            nH1 = size(Hess,1)
            nH2 = size(Hess,2)
            do beta= 1,npe !Nodo
                do alpha= 1,3 !Direccion
                    call DA1_build(alpha, beta, mfi_part, DA1, DA1t)
                    call DE_build(A1m, A1tm, A0im, A0itm, DA1, DA1t, DE)

                    DS(1,1) = K*(1.d0-v)*DE(1,1)+K*v*(DE(2,2)+DE(3,3))
                    DS(2,2) = K*(1.d0-v)*DE(2,2)+K*v*(DE(1,1)+DE(3,3))
                    DS(3,3) = K*(1.d0-v)*DE(3,3)+K*v*(DE(1,1)+DE(2,2))
                    DS(1,2) = 2.d0*G*DE(1,2)
                    DS(2,1) = DS(1,2)
                    DS(1,3) = 2.d0*G*DE(1,3)
                    DS(3,1) = DS(1,3)
                    DS(2,3) = 2.d0*G*DE(2,3)
                    DS(3,2) = DS(2,3)

                    !Fuerza interna elemental
                    fl = sum(DE * S)
                    
                    node_beta = inc(iel,beta)
                    if (node_beta < 1) then
                        print *, 'Error: nodo inválido en inc(', iel, ',', beta, ') =', node_beta
                        stop
                    end if 

                    i = 3*(node_beta-1)+alpha
                    if (i < 1 .or. i > 3*NNOS) then
                        print *, 'Indice fuera de rango en build_hess: i=', i, 'NNOS=', NNOS
                        stop
                    end if
                    ! Ensamblaje de fuerza interna global
                    F_int(i) = F_int(i) + fl*wh*wg*det

                    do z= 1,npe !Nodo
                        do gamma= 1,3 !Direccion
                            node_z = inc(iel,z)
                            j = 3*(node_z-1)+gamma
                            if (node_beta < 1 .or. node_z < 1) then
                                print *, 'Error: nodo inválido en inc en build_hess: inc(', iel, 'beta/z=', beta, '/', z
                                stop
                            end if
                                
                            if (i < 1 .or. i > nH1 .or. j<1 .or. j>nH2) then
                                print *, 'Indice en Hess fuera de rango en build_hess: i=', i, 'j=', j
                                stop
                            end if

                            if (j >= i) then
                                call DA1_build(gamma, z, mfi_part, DA1_gz, DA1t_gz)
                                call DE_build(A1m, A1tm, A0im, A0itm, DA1_gz, DA1t_gz, DE_gz)
    
                                !D2Ealphabetagammaz
                                term1=matmul(A0itm,matmul(DA1t,matmul(DA1_gz,A0im)))
                                term2=matmul(A0itm,matmul(DA1t_gz,matmul(DA1,A0im)))
                                D2E= 0.5d0*(term1+term2)

                                !halphabetagammaz
                                h = sum(DE_gz*DS) + sum(S * D2E)                              

                                !H(i,j)
                                Hess(i,j)=Hess(i,j) + h*wh*wg*det
                                if (j /= i) then
                                    Hess(j,i) = Hess(j,i) + h*wh*wg*det
                                end if
                            end if ! Condicion j >= i
                        end do !gamma
                    end do !z
                end do !alpha
            end do !beta      

        end subroutine build_hess

        subroutine DA1_build(alpha, beta, mfi_part, DA1, DA1t)
            implicit none
            integer, intent(in) :: alpha, beta
            real(8), intent(in) :: mfi_part(:,:)
            real(8), intent(out) :: DA1(3,3), DA1t(3,3)

            DA1= 0.d0
            DA1(alpha,1)=mfi_part(beta,1)
            DA1(alpha,2)=mfi_part(beta,2)
            DA1(alpha,3)=mfi_part(beta,3)
            DA1t = transpose(DA1)
        end subroutine DA1_build

        subroutine DE_build(A1m, A1tm, A0im, A0itm, DA1, DA1t, DE)
            implicit none
            real(8), intent(in) :: A1m(:,:), A1tm(:,:), A0im(:,:), A0itm(:,:)
            real(8), intent(in) :: DA1(:,:), DA1t(:,:)
            real(8), intent(out) :: DE(3,3)
            real(8) :: term1(3,3), term2(3,3)
            
            term1 = matmul(A0itm,matmul(DA1t,matmul(A1m,A0im)))
            term2 = matmul(A0itm,matmul(A1tm,matmul(DA1,A0im)))
            DE = 0.5d0*(term1+term2)

        end subroutine DE_build

end module Hessiana