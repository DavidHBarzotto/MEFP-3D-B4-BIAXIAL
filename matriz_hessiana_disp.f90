module matriz_hessiana
  
  use mphi, only: matriz_phi
  use sparse
  use omp_lib
  implicit none
  
  integer, parameter :: dp = kind(1.0d0)

contains
  
  subroutine monta_mphi(npe, nph, npg, hammer, gauss, mphi_fortran)
    integer, intent(in) :: npe, nph, npg
    real(dp), dimension(3, nph), intent(in) :: hammer
    real(dp), dimension(2, npg), intent(in) :: gauss
    real(dp), dimension(nph*npg, 4, npe), intent(out) :: mphi_fortran
    integer :: k, ih, ig
    real(dp) :: ksi1, ksi2, ksi3
    real(dp), dimension(npe, 4) :: mat_phi_ponto 

    k = 0 
    do ih = 1, nph
      ksi1 = hammer(1, ih)
      ksi2 = hammer(2, ih)
      do ig = 1, npg
        k = k + 1
        ksi3 = gauss(1, ig)
        call matriz_phi(ksi1, ksi2, ksi3, mat_phi_ponto)
        mphi_fortran(k, 1, :) = mat_phi_ponto(:, 1)
        mphi_fortran(k, 2, :) = mat_phi_ponto(:, 2)
        mphi_fortran(k, 3, :) = mat_phi_ponto(:, 3)
        mphi_fortran(k, 4, :) = mat_phi_ponto(:, 4)
      end do
    end do
  end subroutine monta_mphi
  
  subroutine mcon(young, ni, mc)
    real(dp), intent(in) :: young, ni
    real(dp), dimension(9,9), intent(out) :: mc
    mc = 0.0_dp
    mc(1,1) = 1.0_dp - ni; mc(1,5) = ni; mc(1,9) = ni
    mc(2,2) = 1.0_dp; mc(3,3) = 1.0_dp; mc(4,4) = 1.0_dp
    mc(5,1) = ni; mc(5,5) = 1.0_dp - ni; mc(5,9) = ni
    mc(6,6) = 1.0_dp; mc(7,7) = 1.0_dp; mc(8,8) = 1.0_dp
    mc(9,1) = ni; mc(9,5) = ni; mc(9,9) = 1.0_dp - ni
    mc = mc * (young/((1.0_dp + ni)*(1.0_dp - 2.0_dp*ni)))
    mc(2,2) = young/(2.0_dp*(1.0_dp + ni)); mc(3,3) = young/(2.0_dp*(1.0_dp + ni))
    mc(4,4) = young/(2.0_dp*(1.0_dp + ni)); mc(6,6) = young/(2.0_dp*(1.0_dp + ni))
    mc(7,7) = young/(2.0_dp*(1.0_dp + ni)); mc(8,8) = young/(2.0_dp*(1.0_dp + ni))
  end subroutine mcon

  subroutine calcula_gradientes_ponto_integracao(iel, ihg, npe, conectividade, &
    coordenadas_iniciais, coordenadas_atuais, mphi_fortran, &
    jac, A0, A1, A0i, A0it)
    
    implicit none
    integer, parameter :: dp = kind(1.0d0)

    integer, intent(in) :: iel, ihg, npe
    integer, dimension(:,:), intent(in) :: conectividade
    real(dp), dimension(:,:), intent(in) :: coordenadas_iniciais
    real(dp), dimension(:,:), intent(in) :: coordenadas_atuais
    real(dp), dimension(:,:,:), intent(in) :: mphi_fortran

    real(dp), intent(out) :: jac
    real(dp), dimension(3,3), intent(out) :: A0, A1, A0i, A0it

    integer :: in1, no_global, i
    real(dp), dimension(npe, 3) :: xcoord_elem, ycoord_elem, derivadas_mphi
    real(dp), dimension(3,3) :: A0_lapack
    integer, dimension(3)    :: ipiv
    integer                  :: info
    integer, parameter       :: lwork = 9
    real(dp), dimension(lwork) :: work
    integer :: perm_sign

    do in1 = 1, npe
      no_global = conectividade(iel, in1)
      xcoord_elem(in1, :) = coordenadas_iniciais(no_global, :)
      ycoord_elem(in1, :) = coordenadas_atuais(no_global, :)
    end do

    derivadas_mphi(:, 1) = mphi_fortran(ihg, 2, :)
    derivadas_mphi(:, 2) = mphi_fortran(ihg, 3, :)
    derivadas_mphi(:, 3) = mphi_fortran(ihg, 4, :)
    
    ! A0 = gradiente da config. inicial em relação a adimensional
    A0 = matmul(transpose(xcoord_elem), derivadas_mphi)
    ! A1 = gradiente da config. atual em relação a adimensional
    A1 = matmul(transpose(ycoord_elem), derivadas_mphi)

    ! Calcular inversa de A0 usando LAPACK
    A0_lapack = A0
    call DGETRF(3, 3, A0_lapack, 3, ipiv, info)
    if (info > 0) then
      write(*,*) 'ERRO: Matriz Jacobiana singular no elemento', iel
      stop
    end if
    
    ! Determinante = produto diagonal * sinal das permutações
    jac = A0_lapack(1,1) * A0_lapack(2,2) * A0_lapack(3,3)
    perm_sign = 1
    do i = 1, 3
      if (ipiv(i) /= i) perm_sign = -perm_sign
    end do
    jac = jac * perm_sign
    
    if (jac <= 0.0_dp) then
      write(*,*) 'ERRO: Jacobiano não-positivo no elemento', iel, 'jac =', jac
      stop
    end if
    
    call DGETRI(3, A0_lapack, 3, ipiv, work, lwork, info)
    if (info > 0) then
      write(*,*) 'ERRO: Falha ao inverter a Jacobiana no elemento', iel
      stop
    end if
    
    A0i = A0_lapack
    A0it = transpose(A0i)
    
  end subroutine calcula_gradientes_ponto_integracao
  
  subroutine calcula_forcas_e_hessiana(npe, nelems, nph, npg, &
      conectividade, coordenadas_iniciais, coordenadas_atuais, mphi_fortran, &
      mat_elem, young, ni, hammer_weights, gauss_weights, &
      fint_global, hessiana_global_sp)

    implicit none

    integer, intent(in) :: npe, nelems, nph, npg
    integer, dimension(:,:), intent(in) :: conectividade
    real(dp), dimension(:,:), intent(in) :: coordenadas_iniciais, coordenadas_atuais
    real(dp), dimension(:,:,:), intent(in) :: mphi_fortran
    integer, dimension(:), intent(in) :: mat_elem
    real(dp), dimension(:), intent(in) :: young, ni
    real(dp), dimension(:), intent(in) :: hammer_weights, gauss_weights
    real(dp), dimension(:), intent(inout) :: fint_global
    type(sparse_matrix), intent(inout) :: hessiana_global_sp

    integer :: iel, ih, ig, ihg, in1, id1, in2, id2, mat_id
    integer :: no_global1, idx1
    real(dp) :: jac, wh, wg, young_elem, ni_elem
    real(dp) :: forca_interna_contrib, h_constitutiva, h_geometrica, hess_contrib
    real(dp), dimension(3,3) :: A0, A1, A0i, A0it, E_mat, I_mat, A1t, F_grad, temp_mat
    real(dp), dimension(3,3) :: dA1_dY_alfa, dA1_dY_beta, term1, term2
    real(dp), dimension(3,3) :: dE_dY_alfa, dE_dY_beta, d2E_dY2
    real(dp), dimension(9)   :: E_vec, dE_alfa_vec, dE_beta_vec, S_vec, d2E_vec
    real(dp), dimension(9,9) :: mc
    real(dp), dimension(npe, 3) :: derivadas_mphi

    integer :: ndof_local, idx_local_1, idx_local_2
    real(dp), dimension(:,:), allocatable :: hess_local
    integer, dimension(:), allocatable :: indexes

    I_mat = reshape([1.0_dp, 0.0_dp, 0.0_dp, &
                     0.0_dp, 1.0_dp, 0.0_dp, &
                     0.0_dp, 0.0_dp, 1.0_dp], [3,3])
    ndof_local = 3 * npe

    !$OMP PARALLEL DO &
    !$OMP DEFAULT(SHARED) &
    !$OMP PRIVATE(iel, mat_id, young_elem, ni_elem, mc, hess_local, indexes, &
    !$OMP&         ihg, ih, ig, wh, wg, jac, A0, A1, A0i, A0it, A1t, F_grad, &
    !$OMP&         derivadas_mphi, E_mat, E_vec, S_vec, &
    !$OMP&         in1, id1, idx_local_1, dA1_dY_alfa, dE_dY_alfa, dE_alfa_vec, &
    !$OMP&         forca_interna_contrib, no_global1, idx1, &
    !$OMP&         in2, id2, idx_local_2, dA1_dY_beta, dE_dY_beta, dE_beta_vec, &
    !$OMP&         d2E_dY2, h_constitutiva, h_geometrica, hess_contrib) &
    !$OMP REDUCTION(+: fint_global) &
    !$OMP SCHEDULE(DYNAMIC)
    do iel = 1, nelems
      mat_id = mat_elem(iel)
      young_elem = young(mat_id)
      ni_elem = ni(mat_id)
      call mcon(young_elem, ni_elem, mc)

      allocate(hess_local(ndof_local, ndof_local), indexes(ndof_local))
      hess_local = 0.0_dp

      ! Montar vetor de índices globais
      do in1 = 1, npe
          no_global1 = conectividade(iel, in1)
          indexes(3*(in1-1) + 1) = 3*(no_global1-1) + 1
          indexes(3*(in1-1) + 2) = 3*(no_global1-1) + 2
          indexes(3*(in1-1) + 3) = 3*(no_global1-1) + 3
      end do

      ihg = 0
      do ih = 1, nph
        wh = hammer_weights(ih)
        do ig = 1, npg
          wg = gauss_weights(ig)
          ihg = ihg + 1
          call escreve_matriz_txt(mc, 9, 9, 'saida_mcon.txt')
          call escreve_matriz_txt(S_vec, 9, 1, 'saida_svec.txt')
          ! Calcular gradientes
          call calcula_gradientes_ponto_integracao(iel, ihg, npe, conectividade, &
               coordenadas_iniciais, coordenadas_atuais, mphi_fortran, &
               jac, A0, A1, A0i, A0it)

          derivadas_mphi(:, 1) = mphi_fortran(ihg, 2, :)
          derivadas_mphi(:, 2) = mphi_fortran(ihg, 3, :)
          derivadas_mphi(:, 3) = mphi_fortran(ihg, 4, :)

          A1t = transpose(A1)
          
          ! Gradiente de deformação: F = A1 * A0^(-1)
          F_grad = matmul(A1, A0i)

          ! Tensor de Green-Lagrange: E = 0.5 * (F^T * F - I)
          E_mat = 0.5_dp * (matmul(transpose(F_grad), F_grad) - I_mat)
          
          ! Vetor de deformações (notação de Voigt modificada - 9 componentes)
          E_vec = [E_mat(1,1), E_mat(1,2), E_mat(1,3), &
                   E_mat(2,1), E_mat(2,2), E_mat(2,3), &
                   E_mat(3,1), E_mat(3,2), E_mat(3,3)]


          ! Tensor de tensões (Segunda Piola-Kirchhoff): S = C : E
          S_vec = matmul(mc, E_vec)

          ! ========== CÁLCULO DA FORÇA INTERNA ==========
          ! F_int = ∫ (∂E/∂Y)^T : S dV
          
          do in1 = 1, npe
            do id1 = 1, 3
              idx_local_1 = 3 * (in1 - 1) + id1

              ! Derivada de A1 em relação a Y_{id1, in1}
              dA1_dY_alfa = 0.0_dp
              dA1_dY_alfa(id1, :) = derivadas_mphi(in1, :)

              ! Derivada de E em relação a Y_{id1, in1}
              ! dE/dY = 0.5 * A0^(-T) * (dA1^T * A1 + A1^T * dA1) * A0^(-1)
              term1 = matmul(matmul(A0it,transpose(dA1_dY_alfa)), matmul(A1,A0i)) 
              term2 = matmul(matmul(A0it,transpose(A1)),matmul(dA1_dY_alfa,A0i))
              temp_mat = 0.5_dp * (term1 + term2)
                       
              dE_alfa_vec = [temp_mat(1,1), temp_mat(1,2), temp_mat(1,3), &
                                     temp_mat(2,1), temp_mat(2,2), temp_mat(2,3), &
                                     temp_mat(3,1), temp_mat(3,2), temp_mat(3,3)]

              ! Força interna: F = S : dE (produto interno tensorial)
              forca_interna_contrib = dot_product(S_vec, dE_alfa_vec) * wh * wg * jac
 
              no_global1 = conectividade(iel, in1)
              idx1 = 3 * (no_global1 - 1) + id1
              fint_global(idx1) = fint_global(idx1) + forca_interna_contrib

              ! ========== CÁLCULO DA HESSIANA ==========
              ! H = ∫ [(dE/dY)^T : C : (dE/dY) + S : (d²E/dY²)] dV
              
              do in2 = 1, npe
                do id2 = 1, 3
                  idx_local_2 = 3 * (in2 - 1) + id2
                  
                  ! Derivada de A1 em relação a Y_{id2, in2}
                  dA1_dY_beta = 0.0_dp
                  dA1_dY_beta(id2, :) = derivadas_mphi(in2, :)

                  ! Derivada de E em relação a Y_{id2, in2}
                  term1 = matmul(matmul(A0it,transpose(dA1_dY_beta)), matmul(A1,A0i)) 
                  term2 = matmul(matmul(A0it,transpose(A1)),matmul(dA1_dY_beta,A0i))
                  temp_mat = 0.5_dp * (term1 + term2)

                  dE_beta_vec = [temp_mat(1,1), temp_mat(1,2), temp_mat(1,3), &
                                         temp_mat(2,1), temp_mat(2,2), temp_mat(2,3), &
                                         temp_mat(3,1), temp_mat(3,2), temp_mat(3,3)]

                  ! ===== PARTE CONSTITUTIVA (Material) =====
                  ! H_const = (dE/dY_alfa)^T : C : (dE/dY_beta)
                  h_constitutiva = dot_product(dE_alfa_vec, matmul(mc, dE_beta_vec))

                  ! ===== PARTE GEOMÉTRICA (Inicial) =====
                  ! d²E/dY² em relação a Y_{id1,in1} e Y_{id2,in2}
                  ! d²E = 0.5 * A0^(-T) * (dA1_alfa^T * dA1_beta + dA1_beta^T * dA1_alfa) * A0^(-1)
                  d2E_dY2 = 0.5_dp * (matmul(matmul(A0it,transpose(dA1_dY_alfa)),matmul(dA1_dY_beta,A0i)) + &
                  matmul(matmul(A0it,transpose(dA1_dY_beta)),matmul(dA1_dY_alfa,A0i)))
                  
                  d2E_vec = [d2E_dY2(1,1), d2E_dY2(1,2), d2E_dY2(1,3), &
                  d2E_dY2(2,1), d2E_dY2(2,2), d2E_dY2(2,3), &
                  d2E_dY2(3,1), d2E_dY2(3,2), d2E_dY2(3,3)]
                  ! H_geom = S : d²E
                  h_geometrica = dot_product(S_vec, d2E_vec)
                  ! Contribuição total da Hessiana
                  hess_contrib = (h_constitutiva + h_geometrica) * wh * wg * jac

                  hess_local(idx_local_1, idx_local_2) = &
                      hess_local(idx_local_1, idx_local_2) + hess_contrib
                      
                end do
              end do
            end do
          end do
        end do
      end do ! Fim dos loops de integração

      !$OMP CRITICAL (ADD_MATRIX)
      call add_matrix(hessiana_global_sp, hess_local, indexes, ndof_local)
      !$OMP END CRITICAL (ADD_MATRIX)
      
      deallocate(hess_local, indexes)

    end do
    !$OMP END PARALLEL DO

  end subroutine calcula_forcas_e_hessiana

  subroutine aplica_concon_e_resolve(nnos, hess_sp, &
       ndvinc, vinc_no, vinc_dir, vinc_val, &
      g, desl)
    implicit none
    integer, intent(in) :: nnos, ndvinc
    integer, dimension(:), intent(in) :: vinc_no, vinc_dir
    real(dp), dimension(:), intent(in) :: vinc_val
    type(sparse_matrix), intent(inout) :: hess_sp
    real(dp), dimension(:), intent(inout) :: g ! <-- MUDOU: Era intent(out)
    real(dp), dimension(:), intent(out) :: desl
    integer :: iv, i, idx, n_eqs
    real(dp) :: val_vinc
    real(dp), dimension(size(g)) :: residual_sp ! <-- MUDOU: Era fext_sp

    n_eqs = 3 * nnos

    ! REMOVIDO: Bloco de "Montar vetor de forças externas"
    ! O vetor 'g' (resíduo) já foi calculado no programa principal (g = Fext_step - fint)
    ! e é passado como intent(inout).
   
    residual_sp = g ! Copia o resíduo de entrada para o vetor de trabalho

    ! Aplicar vínculos (condições de contorno)
    do iv = 1, ndvinc
        idx = 3 * (vinc_no(iv) - 1) + vinc_dir(iv)
        val_vinc = vinc_val(iv)

        ! Modificar residual_sp considerando matriz esparsa
        ! Parte 1: Termos (i, idx) onde i <= idx (diagonal + acima)
        call get_col(hess_sp, idx)
        do i = 1, sp_nterms
            residual_sp(sp_row(i)) = residual_sp(sp_row(i)) - sp_val(i) * val_vinc
        end do

         ! Parte 2: Termos (idx, i) onde i > idx (abaixo da diagonal)
        call get_row(hess_sp, idx)
        do i = 1, sp_nterms
            if (sp_col(i) > idx) then
              residual_sp(sp_col(i)) = residual_sp(sp_col(i)) - sp_val(i) * val_vinc
            end if
        end do

         ! Zerar linha/coluna e colocar 1 na diagonal
        call set_value_to_row(hess_sp, idx, 0.0_dp)
        call set_value_to_col(hess_sp, idx, 0.0_dp)
        call set_value_in_term(hess_sp, idx, idx, 1.0_dp)
   
        residual_sp(idx) = val_vinc
    end do

    ! Resolver sistema linear: K_T * desl = R
    call solve_system_of_equation(hess_sp, residual_sp, desl)

  end subroutine aplica_concon_e_resolve

  subroutine escreve_matriz_txt(matriz, n_linhas, n_colunas, nome_arquivo)
    implicit none
    integer, intent(in) :: n_linhas, n_colunas
    real(dp), dimension(n_linhas, n_colunas), intent(in) :: matriz
    character(len=*), intent(in) :: nome_arquivo
    integer :: i, j

    open(unit=99, file=nome_arquivo, status='replace', action='write')
    do i = 1, n_linhas
      write(99, '(1000E22.14)') (matriz(i, j), j = 1, n_colunas)
    end do
    close(99)
    
  end subroutine escreve_matriz_txt

! ----------------------------------------------------------------------
  ! Calcula Tensão de Cauchy (Real) nos Nós - 6 Componentes
  ! Saída: Matriz (nnos, 6) contendo: [xx, yy, zz, xy, yz, zx]
  ! ----------------------------------------------------------------------
  subroutine calcula_tensoes_cauchy_nodais(npe, nelems, nph, npg, &
       conectividade, coordenadas_iniciais, coordenadas_atuais, mphi_fortran, &
       mat_elem, young, ni, hammer_weights, gauss_weights, &
       cauchy_nodal)

    implicit none
    integer, intent(in) :: npe, nelems, nph, npg
    integer, dimension(:,:), intent(in) :: conectividade
    real(dp), dimension(:,:), intent(in) :: coordenadas_iniciais, coordenadas_atuais
    real(dp), dimension(:,:,:), intent(in) :: mphi_fortran
    integer, dimension(:), intent(in) :: mat_elem
    real(dp), dimension(:), intent(in) :: young, ni
    real(dp), dimension(:), intent(in) :: hammer_weights, gauss_weights
    
    ! Saida: Matriz (Num_Nos, 6 componentes)
    real(dp), dimension(:,:), intent(out) :: cauchy_nodal

    integer :: iel, ih, ig, ihg, mat_id, in1, no_global, i, k
    real(dp) :: young_elem, ni_elem, jac
    real(dp), dimension(9,9) :: mc
    real(dp), dimension(3,3) :: A0, A1, A0i, A0it, F_grad, E_mat, I_mat, S_tensor, Cauchy_tensor
    real(dp), dimension(9) :: E_vec, S_vec
    
    ! Vetor temporário para média do elemento: [xx, yy, zz, xy, yz, zx]
    real(dp), dimension(6) :: cauchy_elem_sum 
    real(dp), dimension(size(cauchy_nodal, 1)) :: contador_nos

    I_mat = reshape([1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp], [3,3])
    
    cauchy_nodal = 0.0_dp
    contador_nos = 0.0_dp

    ! Loop sobre elementos
    do iel = 1, nelems
       mat_id = mat_elem(iel)
       young_elem = young(mat_id)
       ni_elem = ni(mat_id)
       call mcon(young_elem, ni_elem, mc)
       
       cauchy_elem_sum = 0.0_dp
       ihg = 0
       
       ! Loop Gauss
       do ih = 1, nph
          do ig = 1, npg
             ihg = ihg + 1
             
             call calcula_gradientes_ponto_integracao(iel, ihg, npe, conectividade, &
                  coordenadas_iniciais, coordenadas_atuais, mphi_fortran, &
                  jac, A0, A1, A0i, A0it)
             
             ! F = Gradiente de Deformação
             F_grad = matmul(A1, A0i)
             
             ! E = Green-Lagrange
             E_mat = 0.5_dp * (matmul(transpose(F_grad), F_grad) - I_mat)
             E_vec = [E_mat(1,1), E_mat(1,2), E_mat(1,3), &
                      E_mat(2,1), E_mat(2,2), E_mat(2,3), &
                      E_mat(3,1), E_mat(3,2), E_mat(3,3)]
             
             ! S = 2a Piola-Kirchhoff
             S_vec = matmul(mc, E_vec)
             
             S_tensor(1,1) = S_vec(1); S_tensor(1,2) = S_vec(2); S_tensor(1,3) = S_vec(3)
             S_tensor(2,1) = S_vec(4); S_tensor(2,2) = S_vec(5); S_tensor(2,3) = S_vec(6)
             S_tensor(3,1) = S_vec(7); S_tensor(3,2) = S_vec(8); S_tensor(3,3) = S_vec(9)
             
             ! Sigma (Cauchy) = (1/J) * F * S * F^T
             Cauchy_tensor = (1.0_dp / jac) * matmul(matmul(F_grad, S_tensor), transpose(F_grad))
             
             ! Acumula componentes [xx, yy, zz, xy, yz, zx]
             cauchy_elem_sum(1) = cauchy_elem_sum(1) + Cauchy_tensor(1,1)
             cauchy_elem_sum(2) = cauchy_elem_sum(2) + Cauchy_tensor(2,2)
             cauchy_elem_sum(3) = cauchy_elem_sum(3) + Cauchy_tensor(3,3)
             cauchy_elem_sum(4) = cauchy_elem_sum(4) + Cauchy_tensor(1,2)
             cauchy_elem_sum(5) = cauchy_elem_sum(5) + Cauchy_tensor(2,3)
             cauchy_elem_sum(6) = cauchy_elem_sum(6) + Cauchy_tensor(3,1)
          end do
       end do
       
       ! Média do Elemento
       cauchy_elem_sum = cauchy_elem_sum / real(nph * npg, dp)
       
       ! Extrapolação para nós (Soma direta)
       do i = 1, npe
          no_global = conectividade(iel, i)
          cauchy_nodal(no_global, :) = cauchy_nodal(no_global, :) + cauchy_elem_sum(:)
          contador_nos(no_global) = contador_nos(no_global) + 1.0_dp
       end do
       
    end do
    
    ! Média final nos nós (Suavização)
    do i = 1, size(cauchy_nodal, 1)
       if (contador_nos(i) > 0.0_dp) then
          cauchy_nodal(i, :) = cauchy_nodal(i, :) / contador_nos(i)
       endif
    end do

  end subroutine calcula_tensoes_cauchy_nodais

end module matriz_hessiana