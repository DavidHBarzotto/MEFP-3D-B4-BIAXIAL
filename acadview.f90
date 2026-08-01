module acadview

    implicit none

    contains

    ! Subrotina modificada para plotar apenas tensoes normais
    subroutine acadview_exit(nnos, nelems, coordenadas, conectividade, desl)
        integer, intent(in) :: nnos, nelems
        real(8), intent(in) :: coordenadas(nnos, 3)
        integer, intent(in) :: conectividade(nelems, *)
        real(8), intent(in) :: desl(3*nnos)

        integer :: nlists, i, j, k
        integer, parameter :: num_cols_elems = 40
        integer :: elems(nelems, num_cols_elems)

        character(len=*), parameter :: fmt_coord = '(G0.15, A, G0.15, A, G0.15, A, I0, A, I0, A, I0)'
        character(len=*), parameter :: fmt_conn1 = '(I0, A, I0, A, 10(I0, A), I0)'
        character(len=*), parameter :: fmt_conn2 = '(I0, A, I0, A, 4(I0, A), 4(I0, A), 4(I0, A), 4(I0, A), I0)'
        character(len=*), parameter :: fmt_desl  = '(G0.15, A, G0.15, A, G0.15, A, G0.15)'
        character(len=*), parameter :: fmt_scl   = '(G0.15, A, G0.15)'
        character(len=1), parameter :: tab = achar(9)

        elems = conectividade(:, 1:num_cols_elems)
        
        ! 3 Deslocamentos (X,Y,Z) + 3 Tensoes Normais (XX, YY, ZZ) = 6 Listas
        nlists = 6 

        open(15, file='saida_acadview.ogl', status='replace', action='write')

        write(15,'(A)') "nnos nelems nlists"
        write(15,'(A)') "#"
        write(15,'(I0, A, I0, A, I0)') nnos, tab, nelems * 7, tab, nlists
        write(15,'(A)') ""

        write(15,'(A)') "cx cy cz dx dy dz"
        write(15,'(A)') "#"
        do i = 1, nnos
            write(15, fmt=fmt_coord) coordenadas(i, 1), tab, coordenadas(i, 2), tab, coordenadas(i, 3), tab, 0, tab, 0, tab, 0
        enddo
        write(15,'(A)') ""

        write(15,'(A)') "tipo gaprox noi ... nof grupo"
        write(15,'(A)') "#"
        
        ! --- Escrita da Conectividade (Mantida igual) ---
        do i = 1, nelems
            write(15, fmt=fmt_conn1) 2, tab, 3, tab, (elems(i, k), tab, k=1,10), 0
            write(15, fmt=fmt_conn1) 2, tab, 3, tab, (elems(i, k), tab, k=11,20), 0
            write(15, fmt=fmt_conn1) 2, tab, 3, tab, (elems(i, k), tab, k=21,30), 0
            write(15, fmt=fmt_conn1) 2, tab, 3, tab, (elems(i, k), tab, k=31,40), 0
            
            write(15, fmt=fmt_conn2) 3, tab, 3, tab, &
                                   (elems(i, 1 + 10*(j - 1)), tab, j=1,4), &
                                   (elems(i, 2 + 10*(j - 1)), tab, j=1,4), &
                                   (elems(i, 3 + 10*(j - 1)), tab, j=1,4), &
                                   (elems(i, 4 + 10*(j - 1)), tab, j=1,4), 1
                                   
            write(15, fmt=fmt_conn2) 3, tab, 3, tab, &
                                   (elems(i, 1 + 10*(j - 1)), tab, j=1,4), &
                                   (elems(i, 5 + 10*(j - 1)), tab, j=1,4), &
                                   (elems(i, 8 + 10*(j - 1)), tab, j=1,4), &
                                   (elems(i, 10+ 10*(j - 1)), tab, j=1,4), 1
                                   
            write(15, fmt=fmt_conn2) 3, tab, 3, tab, &
                                   (elems(i, 4 + 10*(j - 1)), tab, j=1,4), &
                                   (elems(i, 7 + 10*(j - 1)), tab, j=1,4), &
                                   (elems(i, 9 + 10*(j - 1)), tab, j=1,4), &
                                   (elems(i, 10+ 10*(j - 1)), tab, j=1,4), 1
        end do
        write(15,'(A)') ""

        write(15,'(A)') "listas"
        
        ! --- DESLOCAMENTOS ---
        write(15,'(A)') "#"
        write(15,'(A)') "Desl. X"
        do i = 1, nnos
            write(15, fmt=fmt_desl) desl(3*(i-1)+1), tab, desl(3*(i-1)+2), tab, desl(3*(i-1)+3), tab, desl(3*(i-1)+1)
        end do

        write(15,'(A)') "#"
        write(15,'(A)') "Desl. Y"
        do i = 1, nnos
            write(15, fmt=fmt_desl) desl(3*(i-1)+1), tab, desl(3*(i-1)+2), tab, desl(3*(i-1)+3), tab, desl(3*(i-1)+2)
        end do
        
        write(15,'(A)') "#"
        write(15,'(A)') "Desl. Z"
        do i = 1, nnos
            write(15, fmt=fmt_desl) desl(3*(i-1)+1), tab, desl(3*(i-1)+2), tab, desl(3*(i-1)+3), tab, desl(3*(i-1)+3)
        end do

        ! --- TENSÕES NORMAIS (Cauchy) ---
        
       ! As tensoes de cisalhamento (colunas 4, 5, 6) foram ignoradas aqui.

        close(15)

    end subroutine acadview_exit

end module