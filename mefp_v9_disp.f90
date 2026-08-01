!====================================================!
!            Autor: David Hapner Barzotto            !
!                  Data: 05/10/2025                  !
! Disciplina: Estratégias de programação (SET-5957)  !
!                       Arquivos:                    !
!                      * mefp_v9.f90                 !
!                      * leitura.f90                 !
!                      * pontos_integrais.f90        !
!                      * mphi.f90                    !
!                      * matriz_hessiana.f90         !
!                      * acadview.f90                !
!====================================================!

program mefp_lite

    use sparse
    use leitura_dados
    use pontos_integrais
    use matriz_hessiana
    use mphi
    use acadview

    implicit none
    
    integer :: n_eqs, n_termos_local, n_termos_total
    type(sparse_matrix) :: hessiana_sp

    integer :: nnos, nelems, nmats, ndvinc, ndcar, npg, nph, npe, i, step, passo, iter, max_iter, idx
    real(dp), dimension(:,:), allocatable :: coordenadas_iniciais, coordenadas_atuais
    integer, dimension(:,:), allocatable :: conectividade
    integer, dimension(:),   allocatable :: mat_elem

    real(dp), allocatable :: gauss(:,:), hammer(:,:)
    real(dp), allocatable :: mphi_fortran(:, :, :)
    real(dp), dimension(:), allocatable :: young, ni

    integer, dimension(:), allocatable :: vinc_no, vinc_dir, car_no, car_dir
    real(dp), dimension(:), allocatable :: vinc_val, car_val
    real(dp), allocatable :: vinc_val_iter(:) ! Vetor para passar a condicao do passo
    
    real(dp), allocatable :: fint(:), fext(:), desl(:), Fext_step(:), g(:), desl_total(:)

    real(dp) :: delta_y, norm_x, tol, crit
    real(dp) :: inc_passo ! Variavel escalar auxiliar
    real(dp), allocatable :: tensoes_cauchy(:,:)

    real(4) :: t_inicio, t_fim

    character(len=100) :: nome_do_arquivo = 'cubo_rtkishino.txt'

    t_inicio = secnds(0.0)

    call ler_arquivo( &
        nome=nome_do_arquivo, &
        nnos=nnos, nelems=nelems, nmats=nmats, ndvinc=ndvinc, ndcar=ndcar, npg=npg, nph=nph, &
        coordenadas=coordenadas_iniciais, conectividade=conectividade, mat_elem=mat_elem, &
        vinc_no=vinc_no, vinc_dir=vinc_dir, vinc_val=vinc_val, &
        car_no=car_no, car_dir=car_dir, car_val=car_val, young=young, ni=ni &
    )
    
    npe = 40
    
    allocate(fint(3*nnos), fext(3*nnos), desl(3*nnos), g(3*nnos), Fext_step(3*nnos), desl_total(3*nnos))
    allocate(coordenadas_atuais(nnos, 3))
    allocate(gauss(2,npg), hammer(3,nph))
    allocate(mphi_fortran(nph * npg, 4, npe))
    allocate(vinc_val_iter(ndvinc))
    allocate(tensoes_cauchy(nnos, 6))

    n_eqs = 3 * nnos
    n_termos_local = ((3*npe)**2 + (3*npe))/2
    n_termos_total = nelems * n_termos_local

    call gauss_ponto(npg, gauss)
    call hammer_ponto(nph, hammer)
    call monta_mphi(npe, nph, npg, hammer, gauss, mphi_fortran)

    write(*,*) "Configurando estado inicial..."
    
    call prepare_to_use(hessiana_sp, n_eqs, n_termos_total)

    fint = 0.0_dp
    fext = 0.0_dp
    
    coordenadas_atuais = coordenadas_iniciais

    ! Aplica condicoes iniciais se houver (normalmente zero no inicio)
    do i = 1, ndvinc
        if (vinc_val(i) /= 0.0_dp) then
             ! Nota: Se houver deslocamento inicial ja prescrito, cuidado.
             ! Normalmente comecamos do zero.
        end if
    end do

    passo = 10
    max_iter = 100
    tol = 1.d-6
    g = 0.0_dp
    Fext_step = 0.0_dp

    ! Inicializa com zero
    vinc_val_iter = 0.0_dp 

    ! =================================================================
    ! LOOP DE PASSOS (Load Steps)
    ! =================================================================
    do step = 1, passo
        write(*,'(A,I3,A,I3)') '--- Passo: ', step, ' / ', passo, ' ---'

        ! IMPORTANTE:
        ! Nao movemos as coordenadas manualmente aqui. Deixamos o solver fazer isso.
        
        do iter = 1, max_iter

            ! 1. Zera vetores e matrizes
            fint = 0.0_dp
            call clear_data(hessiana_sp)
            
            ! 2. Calcula F_int (Baseado na posicao ATUAL)
            call calcula_forcas_e_hessiana(npe, nelems, nph, npg, &
                conectividade, coordenadas_iniciais, coordenadas_atuais, mphi_fortran, &
                mat_elem, young, ni, hammer(3, 1:nph), gauss(2, 1:npg), &
                fint, hessiana_sp)

            ! 3. Calcula Residuo Global (R = F_ext - F_int)
            ! Para controle de posicao puro, Fext_step geralmente eh zero.
            g = Fext_step - fint

            ! 4. Monta Matriz Tangente Global
            write(*,*) "Montando a matriz esparsa..."
            call assemble_sparse_matrix(hessiana_sp, timeit=.false.)

            ! 5. LOGICA DE CONTROLE DE DESLOCAMENTO
            ! Define qual deve ser o delta_u (desl) prescrito para esta iteracao
            
            if (iter == 1) then
                ! Iteracao 1 (Predictor):
                ! Queremos que o no ande uma fração do total.
                ! Ex: Se total = 10mm e passos = 10, queremos andar 1mm agora.
                
                do i = 1, ndvinc
                    ! Incremento do passo = Total / Numero de Passos
                    inc_passo = vinc_val(i) / real(passo, dp)
                    vinc_val_iter(i) = inc_passo
                end do
            else
                ! Iteracao > 1 (Corrector):
                ! O no ja andou o incremento na iteracao 1.
                ! Agora ele deve ficar PARADO enquanto os outros nos se ajustam.
                ! Entao o delta_u prescrito eh ZERO.
                
                vinc_val_iter = 0.0_dp
            end if
            
            ! 6. Resolve o Sistema Linear
            ! Passamos vinc_val_iter que contem o incremento exigido (ou zero)
            call aplica_concon_e_resolve(nnos, hessiana_sp, &
                    ndvinc, vinc_no, vinc_dir, vinc_val_iter, &
                    g, desl)
            
            ! 7. Atualiza geometria
            ! 'desl' contem tanto o movimento prescrito (nos presos)
            ! quanto o movimento de relaxamento (nos livres)
            do i = 1, nnos
                coordenadas_atuais(i, 1) = coordenadas_atuais(i, 1) + desl(3*(i-1) + 1)
                coordenadas_atuais(i, 2) = coordenadas_atuais(i, 2) + desl(3*(i-1) + 2)
                coordenadas_atuais(i, 3) = coordenadas_atuais(i, 3) + desl(3*(i-1) + 3)
            end do
            
            ! 8. Verificação de convergência
            delta_y = sqrt(sum(desl**2))
            norm_x = sqrt(sum(coordenadas_atuais**2)) ! Normaliza pela config atual
            
            crit = delta_y / norm_x

            write(*,'(A,I3,A,E12.5)') 'Iteração: ', iter, ' - ||dy||/||x|| = ', crit

            if (crit < tol) exit

        end do
    end do
        
    write(*,*) "Sistema resolvido. Gravando resultados..."
    open(unit=8, file='saida_leitura.txt', status='unknown', position='append', action='write')
    write(8, '(A)') " "
    write(8, '(A)') "----- No,      Deslocamento_X,         Deslocamento_Y,         Deslocamento_Z -----"
    
    do i = 1, nnos
        idx = 3 * (i - 1)
        desl_total(idx + 1) = coordenadas_atuais(i, 1) - coordenadas_iniciais(i, 1)
        desl_total(idx + 2) = coordenadas_atuais(i, 2) - coordenadas_iniciais(i, 2)
        desl_total(idx + 3) = coordenadas_atuais(i, 3) - coordenadas_iniciais(i, 3)
    end do

    do i = 1, nnos
        idx = 3 * (i - 1)
        write(8,*) i, desl_total(idx + 1), desl_total(idx + 2), desl_total(idx + 3)
    end do
    
    close(8)

    write(*,*) "Resultados de deslocamento gravados em 'saida_leitura.txt'"

    call calcula_tensoes_cauchy_nodais(npe, nelems, nph, npg, &
        conectividade, coordenadas_iniciais, coordenadas_atuais, mphi_fortran, &
        mat_elem, young, ni, hammer(3, 1:nph), gauss(2, 1:npg), &
        tensoes_cauchy) ! <--- NOVO: Chamada da rotina implementada no modulo

    call acadview_exit(nnos=nnos, nelems=nelems, coordenadas=coordenadas_iniciais, &
            conectividade=conectividade, desl=desl_total, &
            tensoes=tensoes_cauchy) ! <--- NOVO: Passando a matriz

    write(*,*) "Arquivo de visualização gravado em 'saida_acadview.ogl'"

    deallocate(mphi_fortran, gauss, hammer)
    deallocate(coordenadas_iniciais, coordenadas_atuais, conectividade, mat_elem, young, ni)
    deallocate(fint, fext, desl)
    if (allocated(vinc_no)) deallocate(vinc_no, vinc_dir, vinc_val)
    if (allocated(car_no))  deallocate(car_no, car_dir, car_val)
    if (allocated(vinc_val_iter)) deallocate(vinc_val_iter)
    call deallocate_sparse_matrix(hessiana_sp)

    write(*,*)
    write(*,*) '--- Memória liberada. Programa finalizado. ---'

    t_fim = secnds(0.0)
    print *, "Tempo de CPU gasto (secnds): ", (t_fim - t_inicio), " segundos"

end program mefp_lite