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
    use modeloB4inc_dir1
    use modeloB4inc_dir2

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

    real(dp), allocatable :: fint(:), fext(:), desl(:), Fext_step(:), g(:), desl_total(:)

    real(dp) :: delta_y, norm_x, tol, crit

    real(4) :: t_inicio, t_fim

    real(dp) :: t_anterior, dt, t_atual, t_carregamento, t_fim_cura, t_final
    real(dp) :: eps_B4_total_dir1, esh_B4_total_dir1, eps_B4_total_dir2, esh_B4_total_dir2 ! Variáveis para acumular o histórico
    real(dp) :: de_flu_passo_dir1, de_ret_passo_dir1, de_flu_passo_dir2, de_ret_passo_dir2

    
    character(len=100) :: nome_do_arquivo = 'biaxial.txt'
    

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

    do i = 1, ndvinc
        coordenadas_atuais(vinc_no(i), vinc_dir(i)) = coordenadas_atuais(vinc_no(i), vinc_dir(i)) + vinc_val(i)
    end do

    ! KATAOKA
    t_carregamento = 90.0_dp
    t_fim_cura = 90.0_dp
    t_final = 1090.0_dp

    eps_B4_total_dir1 = 0.0_dp
    esh_B4_total_dir1 = 0.0_dp
    eps_B4_total_dir2 = 0.0_dp
    esh_B4_total_dir2 = 0.0_dp
    t_anterior   = 90.0_dp ! t_carregamento inicial
    t_atual = 90.0_dp

    dt = 1.0_dp  ! Define o dt fixo como 5 dias

    passo = 1000
    max_iter = 100
    tol = 1.d-6
    g = 0.0_dp
    Fext_step = 0.0_dp

    do i = 1, ndcar
        idx = 3 * (car_no(i) - 1) + car_dir(i)
        Fext_step(idx) = Fext_step(idx) + car_val(i)
    end do

    do step = -4, passo
        if (step == -4) then 
            t_atual = 90.01
        else if (step == -3) then
            t_atual = 90.05
        else if (step == -2) then
            t_atual = 90.1
        else if (step == -1) then
            t_atual = 90.5
        ! else if (step == 0) then
        !     t_atual = 91.0
        else
            t_atual = 90 + real(step + 1, dp)
            !t_atual = 90 + real(step, dp) ! Primeiro atualiza o tempo
            !t_carregamento =  real(step, dp)
        end if
        dt = t_atual - t_anterior
        if (dt <= 0.0_dp) dt = 1.d-6

        write(*,'(A,F8.2,A,F8.4)') '--- Tempo Atual: ', t_atual, ' | dt: ', dt
        ! if (step == 1) then
        !     Fext_step = 0.0_dp
        ! end if
        
        ! do i = 1, ndvinc
        !     coordenadas_atuais(vinc_no(i), vinc_dir(i)) = coordenadas_iniciais(vinc_no(i), vinc_dir(i)) + &
        !     vinc_val(i) * real(step, dp) / real(passo, dp)
        ! end do
        Fext_step = Fext_step !+ F_gravidade
        write(*,'(A,F8.2,A,I4)') '--- Tempo Atual: ', t_atual, ' dias | Passo: ', step

        call calcular_modeloB4_inc_dir1(t_atual, dt, t_carregamento, t_fim_cura, &
                                   de_flu_passo_dir1, de_ret_passo_dir1)

        call calcular_modeloB4_inc_dir2(t_atual, dt, t_carregamento, t_fim_cura, &
                                   de_flu_passo_dir2, de_ret_passo_dir2)


        eps_B4_total_dir1 = eps_B4_total_dir1 + de_flu_passo_dir1
        esh_B4_total_dir1 = esh_B4_total_dir1 + de_ret_passo_dir1

        eps_B4_total_dir2 = eps_B4_total_dir2 + de_flu_passo_dir2
        esh_B4_total_dir2 = esh_B4_total_dir2 + de_ret_passo_dir2

        do iter = 1, max_iter

            fint = 0.0_dp
            call clear_data(hessiana_sp)
            write(*,*) "Calculando forças internas e matriz Hessiana..."

            call calcula_forcas_e_hessiana(npe, nelems, nph, npg, &
                conectividade, coordenadas_iniciais, coordenadas_atuais, mphi_fortran, &
                mat_elem, young, ni, hammer(3, 1:nph), gauss(2, 1:npg), &
                fint, hessiana_sp, t_atual, t_carregamento, t_fim_cura, &
                eps_B4_total_dir1, esh_B4_total_dir1, eps_B4_total_dir2, esh_B4_total_dir2)

            g = Fext_step - fint
            !write(*,*) "Salvando a matriz Hessiana em 'hessiana_output.txt'..."
            !call escreve_matriz_txt(hess, 3*nnos, 3*nnos, 'hessiana_output.txt')

            write(*,*) "Montando a matriz esparsa (assemble_sparse_matrix)..."
            call assemble_sparse_matrix(hessiana_sp, timeit=.true.)

            write(*,*) "Aplicando condições de contorno e resolvendo o sistema..."

            
			call aplica_concon_e_resolve(nnos, hessiana_sp, &
				ndvinc, vinc_no, vinc_dir, vinc_val, &
				g, desl)
            
            do i = 1, nnos
                coordenadas_atuais(i, 1) = coordenadas_atuais(i, 1) + desl(3*(i-1) + 1)
                coordenadas_atuais(i, 2) = coordenadas_atuais(i, 2) + desl(3*(i-1) + 2)
                coordenadas_atuais(i, 3) = coordenadas_atuais(i, 3) + desl(3*(i-1) + 3)
            end do
            
            delta_y = sqrt(sum(desl**2))
            norm_x = sqrt(sum(coordenadas_iniciais**2))

            crit = delta_y / norm_x

            write(*,'(A,I3,A,E12.5)') 'Iteração: ', iter, ' - ||Δy||/||x|| = ', crit

            if (crit < tol) exit

        end do

        open(unit=29, file='saida_leitura_biaxial_dir1.txt', &
        status='unknown', position='append', action='write')
        write(29, '(ES25.16E3)', advance='no') ((coordenadas_atuais(937,1) - coordenadas_atuais(934,1)) - &
        (coordenadas_iniciais(937,1)-coordenadas_iniciais(934,1)))&
        /(coordenadas_iniciais(937,1)-coordenadas_iniciais(934,1))

        write(29, '(A)') ''  ! Nova linha

        close(29)

        open(unit=31, file='saida_leitura_biaxial_dir2.txt', &
        status='unknown', position='append', action='write')
        write(31, '(ES25.16E3)', advance='no') ((coordenadas_atuais(967,2) - coordenadas_atuais(937,2)) - &
        (coordenadas_iniciais(967,2)-coordenadas_iniciais(937,2)))&
        /(coordenadas_iniciais(967,2)-coordenadas_iniciais(937,2))

        write(31, '(A)') ''  ! Nova linha

        close(31)

        open(unit=33, file='saida_leitura_biaxial_dir3.txt', &
        status='unknown', position='append', action='write')
        write(33, '(ES25.16E3)', advance='no') ((coordenadas_atuais(937,3) - coordenadas_atuais(37,3)) - &
        (coordenadas_iniciais(937,3)-coordenadas_iniciais(37,3)))&
        /(coordenadas_iniciais(937,3)-coordenadas_iniciais(37,3))

        write(33, '(A)') ''  ! Nova linha

        close(33)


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

    call acadview_exit(nnos=nnos, nelems=nelems, coordenadas=coordenadas_iniciais, &
        conectividade=conectividade, desl=desl_total)
    write(*,*) "Arquivo de visualização gravado em 'saida_acadview.ogl'"

    deallocate(mphi_fortran, gauss, hammer)
    deallocate(coordenadas_iniciais, coordenadas_atuais, conectividade, mat_elem, young, ni)
    deallocate(fint, fext, desl)
    if (allocated(vinc_no)) deallocate(vinc_no, vinc_dir, vinc_val)
    if (allocated(car_no))  deallocate(car_no, car_dir, car_val)
    call deallocate_sparse_matrix(hessiana_sp)

    write(*,*)
    write(*,*) '--- Memória liberada. Programa finalizado. ---'

    t_fim = secnds(0.0)
    print *, "Tempo de CPU gasto (secnds): ", (t_fim - t_inicio), " segundos"

end program mefp_lite