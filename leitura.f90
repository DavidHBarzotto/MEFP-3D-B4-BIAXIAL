module leitura_dados

    implicit none

contains

    subroutine ler_arquivo(nome, nnos, nelems, nmats, ndvinc, ndcar, &
                           npg, nph, coordenadas, conectividade, &
                           mat_elem, vinc_no, vinc_dir, vinc_val, &
                           car_no, car_dir, car_val, young, ni)

        character(len=*), intent(in) :: nome

      
        integer, intent(out) :: nnos      ! número total de nós
        integer, intent(out) :: nelems    ! número total de elementos
        integer, intent(out) :: nmats     ! número de materiais
        integer, intent(out) :: ndvinc    ! número de vínculos (restrições de deslocamento)
        integer, intent(out) :: ndcar     ! número de cargas nodais
        integer, intent(out) :: npg, nph  ! parâmetros gerais

        real(8), dimension(:,:), allocatable, intent(out) :: coordenadas   ! (nnos, 3) - coordenadas x, y, z dos nós
        integer, dimension(:,:), allocatable, intent(out) :: conectividade ! (nelems, npe) - nós que formam cada elemento
        integer, dimension(:), allocatable, intent(out) :: mat_elem      ! (nelems) - material de cada elemento
        real(8), dimension(:), allocatable, intent(out) :: young
        real(8), dimension(:), allocatable, intent(out) :: ni
        integer, dimension(:), allocatable, intent(out) :: vinc_no       ! (ndvinc) - nó do vínculo
        integer, dimension(:), allocatable, intent(out) :: vinc_dir      ! (ndvinc) - direção do vínculo
        real(8), dimension(:), allocatable, intent(out) :: vinc_val      ! (ndvinc) - valor do vínculo
        integer, dimension(:), allocatable, intent(out) :: car_no        ! (ndcar) - nó da carga
        integer, dimension(:), allocatable, intent(out) :: car_dir       ! (ndcar) - direção da carga
        real(8), dimension(:), allocatable, intent(out) :: car_val       ! (ndcar) - valor da carga

        integer :: unit_in = 10, unit_out = 11
        integer :: i, j
        integer :: no_temp, elem_temp, mat_temp_id
        
        integer, parameter :: npe = 40 ! nós por elemento finito

        open(unit_in, file=nome, status='old', action='read')
        open(unit_out, file='saida_leitura.txt', status='replace', action='write')

        read(unit_in,*) 
        read(unit_in,*) nnos, nelems, nmats, ndvinc, ndcar, npg, nph

        write(unit_out,'(A)') '-------------------------------'
        write(unit_out,'(A)') '--- PROGRAMA MEFP LINEAR ---'
        write(unit_out,'(A)') '--- SET - 5957 ---'
        write(unit_out,'(A)') '--- DAVID HAPNER BARZOTTO ---'
        write(unit_out,'(A)') '-------------------------------'
        write(unit_out,'(A)') '--- PARAMETROS GERAIS LIDOS ---'
        write(unit_out,'(A, I0)') 'Numero de Nos (NNOS):       ', nnos
        write(unit_out,'(A, I0)') 'Numero de Elementos (NELEMS):', nelems
        write(unit_out,'(A, I0)') 'Numero de Materiais (NMATS): ', nmats
        write(unit_out,'(A, I0)') 'Numero de Vinculos (NDVINC):', ndvinc
        write(unit_out,'(A, I0)') 'Numero de Cargas (NDCAR):  ', ndcar
        write(unit_out,'(A, I0)') 'Parametro Geral (NPG):      ', npg
        write(unit_out,'(A, I0)') 'Parametro Geral (NPH):      ', nph
        write(unit_out,*)

        allocate(coordenadas(nnos, 3))
        allocate(conectividade(nelems, npe))
        allocate(mat_elem(nelems))
        
        if (ndvinc > 0) allocate(vinc_no(ndvinc), vinc_dir(ndvinc), vinc_val(ndvinc))
        if (ndcar > 0) allocate(car_no(ndcar), car_dir(ndcar), car_val(ndcar))
        if (nmats > 0) allocate(young(nmats), ni(nmats))

        read(unit_in, *)
        read(unit_in, *) ! "No Cx Cy Cz"
        write(unit_out,'(A)') '--- COORDENADAS DOS NOS ---'
        write(unit_out,'(A)') ' No.     Coord. X      Coord. Y      Coord. Z'
        do i = 1, nnos
            read(unit_in, *) no_temp, coordenadas(i, 1), coordenadas(i, 2), coordenadas(i, 3)
            write(unit_out,'(I5, 3(2x, F12.8))') no_temp, coordenadas(i, 1), coordenadas(i, 2), coordenadas(i, 3)
        end do
        write(unit_out,*)

        read(unit_in, *)
        read(unit_in, *) ! "Elem No_1 ..."
        write(unit_out,'(A)') '--- CONECTIVIDADE DOS ELEMENTOS ---'
        do i = 1, nelems
            read(unit_in, *) elem_temp, (conectividade(i, j), j=1, npe), mat_elem(i)
            write(unit_out,'(A, I3, A, I3)') 'Elemento: ', elem_temp, ' | Material: ', mat_elem(i)
            write(unit_out,'(10I6)') (conectividade(i, j), j=1, npe)
        end do
        write(unit_out,*)


        read(unit_in, *)
        read(unit_in, *) !' Mat  Young  ni'
        write(unit_out,'(A)') '--- PROPRIEDADES DOS MATERIAIS ---'
        write(unit_out,'(A)') ' Mat     Young           ni'
        do i = 1, nmats
            read(unit_in, *) mat_temp_id, young(i), ni(i)
            write(unit_out,'(I5, 2x, E15.6, 2x, F12.8)') mat_temp_id, young(i), ni(i)
        end do
        write(unit_out,*)

        read(unit_in, *)
        read(unit_in, *) !"No Dir Val - vinc"
        write(unit_out,'(A)') '--- VINCULOS (RESTRICOES) ---'
        write(unit_out,'(A)') ' No.   Direcao     Valor'
        do i = 1, ndvinc
            read(unit_in, *) vinc_no(i), vinc_dir(i), vinc_val(i)
            write(unit_out,'(I5, I8, 2x, F12.8)') vinc_no(i), vinc_dir(i), vinc_val(i)
        end do
        write(unit_out,*)
        
        read(unit_in, *) 
        read(unit_in, *) !"No Dir Val - car"
        write(unit_out,'(A)') '--- CARGAS NODAIS ---'
        write(unit_out,'(A)') ' No.   Direcao     Valor'
        do i = 1, ndcar
            read(unit_in, *) car_no(i), car_dir(i), car_val(i)
            write(unit_out,'(I5, I8, 2x, F12.8)') car_no(i), car_dir(i), car_val(i)
        end do
        write(unit_out,*)

        close(unit_in)
        close(unit_out)

        write(*,*) 'Leitura de dados concluida. Verifique o arquivo "saida_leitura.txt".'

    end subroutine ler_arquivo

end module leitura_dados
