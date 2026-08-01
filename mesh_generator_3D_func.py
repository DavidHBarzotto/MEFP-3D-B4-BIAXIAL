import numpy as np
import os

# --- FUNÇÃO PRINCIPAL DE GERAÇÃO DE MALHA (AJUSTADA E CORRIGIDA) ---
def mesh_generator(gat, npet, npe, nph, largura, altura, ndv1, ndv2, mat, vinc, svinc, car, scar, nodes, elems_arg, 
                   gal, npel, npg, ndv3, espessura):
    
    # 1. Geração de Coordenadas de Nós (NODES)
    coluna_X1 = []
    coluna_X2 = []
    coluna_X3 = []
    
    # VARIÁVEIS DE MAPEAMENTO AUXILIARES
    nodes_x = ndv1 * gat + 1  # Número total de nós em uma linha X (incremento horizontal)
    nodes_y = ndv2 * gat + 1  # Número total de nós em uma linha Y
    nodes_per_plane = nodes_x * nodes_y # Número total de nós em um plano XY
    
    # Mathematica: k=1, k<=ndv3*gal + 1
    # O loop Z (k) deve ser o mais externo para garantir a ordem correta (plano a plano)
    for k in range(1, ndv3 * gal + 2):
        X3 = espessura / (ndv3 * gal) * (k - 1)
        
        # Mathematica: j=1, j<=ndv2*gat + 1
        for j in range(1, ndv2 * gat + 2):
            X2 = altura / (ndv2 * gat) * (j - 1)
            
            # Mathematica: i=1, i<=ndv1*gat + 1
            for i in range(1, ndv1 * gat + 2):
                X1 = largura / (ndv1 * gat) * (i - 1)
                coluna_X1.append(X1)
                coluna_X2.append(X2)
                coluna_X3.append(X3)

    nodes = np.column_stack((coluna_X1, coluna_X2, coluna_X3))
    
    # ---
    
    # 2. Geração da Lista Base de Elementos (2D, Plano Z=0)
    mudar = 1
    tipo = 0
    elems_list = []
    
    # Deslocamento vertical por bloco (ndv2): gat * nodes_per_row
    base_shift_y = gat * nodes_x 
    
    # Mathematica: For[j = 1, j <= ndv2, ...]
    for j_ndv2 in range(1, ndv2 + 1):
        
        # Base de deslocamento vertical acumulada para o bloco (j_ndv2)
        base_y_index = (j_ndv2 - 1) * base_shift_y
        
        # Mathematica: For[i = 1, i <= ndv1, ...]
        for i_ndv1 in range(1, ndv1 + 1):
            
            # Alterna o tipo de triangulação (0 ou 1) para o quadrilátero atual
            tipo = abs(tipo - mudar)
            base_x_index = (i_ndv1 - 1) * gat
            
            e1 = []
            e2 = []
            
            # Loop interno para gerar os sub-elementos (triângulos) dentro do bloco gat x gat
            # Mathematica: For[i1 = 1, i1 <= gat + 1, ...]
            for k in range(1, gat + 2):
                
                # Mathematica: For[i2 = 1, i2 <= gat + 1 - i1 + 1, ...]
                for l in range(1, gat + 2 - k + 1):
                    
                    # CORREÇÃO CRÍTICA: Uso de nodes_x (nodes_per_row)
                    if tipo == 0:
                        # Nó de partida para o bloco e triângulo 1
                        e1_index = base_y_index + base_x_index + (k - 1) * nodes_x + l + k - 1
                        e1.append(e1_index)

                        # Nó de partida para o triângulo 2
                        e2_index = base_y_index + nodes_x * gat + i_ndv1 * gat + 1 - (k - 1) - (k - 1) * nodes_x - l + 1
                        e2.append(e2_index)
                    else:
                        # Nó de partida para o bloco e triângulo 1
                        e1_index = base_y_index + base_x_index + (k - 1) * nodes_x + l
                        e1.append(e1_index)

                        # Nó de partida para o triângulo 2
                        e2_index = base_y_index + nodes_x * gat + i_ndv1 * gat + 1 - (k - 1) * nodes_x - l + 1
                        e2.append(e2_index)
            
            # Os nós são armazenados como 1-based (o que é típico de Mathematica/Fortran)
            elems_list.append(e1)
            elems_list.append(e2)

    # ---
    
    # --- 3. Lógica de Duplicação 3D (Z) - REATIVADA E CORRIGIDA ---
    # elems_list atualmente contém os elementos do plano Z=0 (num_base_elements)
    num_base_elements = len(elems_list)  # número de elementos no plano base (2D)
    increment_base_3D = nodes_per_plane   # deslocamento (em índices de nó) entre planos Z

    # Vamos guardar uma cópia dos elementos base e depois replicar
    base_elems = elems_list[:num_base_elements]

    # Para cada camada Z adicional (i = 1 .. ndv3-1) criamos cópias deslocadas
    for layer in range(1, ndv3):
        for be in base_elems:
            new_elem = [node + layer * increment_base_3D for node in be]
            elems_list.append(new_elem)
    
    # Mathematica: For[i = 1, i < ndv3, ...]
    # for i in range(1, ndv3):  # i de 1 até ndv3 - 1
        
    #     # Iterar APENAS sobre os elementos base (primeiros num_base_elements)
    #     # para replicar o padrão 2D em cada camada Z
    #     for j in range(num_base_elements):
            
    #         # Criar novo elemento deslocado
    #         new_3d_element = [
    #             elem + i * increment_base_3D
    #             for elem in elems_list[j]
    #         ]
            
    #         # Adicionar à lista
    #         elems_list.append(new_3d_element)

    # ---
    
    # 4. Último Laço de Concatenação (Join) - Adiciona gal nós por elemento
    # O incremento para a concatenação 3D é o número de nós em um plano XY
    increment_base_join = nodes_per_plane 
    
    # O loop percorre TODOS os elementos criados (2*ndv1*ndv2 * ndv3)
    # Mathematica: For[i = 1, i <= Length[elems], ...]
    for i in range(len(elems_list)):
        
        # Mathematica: For[j = 1, j <= gal, ...]
        for j in range(1, gal + 1):
            
            increment_term = j * increment_base_join
            
            # elems[[i, 1 ;; npet]] -> primeiros npet elementos
            source_slice = elems_list[i][0:npet]
            
            new_elements = [
                elem + increment_term
                for elem in source_slice
            ]
            
            # elems[[i]] = Join[elems[[i]], new_elements]
            elems_list[i] = elems_list[i] + new_elements
            
    # Converte a lista final de elementos para um Array NumPy
    elems = np.array(elems_list)

    # ---
    
    # 5. Cálculo de Vinculações (VINC) e Cargas (CAR) - SEM MUDANÇAS
    # A lógica de VINC/CAR é baseada em coordenadas, e está correta.
    for i in range(len(svinc)):
        cdir = svinc[i][0] - 1
        cval = svinc[i][1]
        dir = svinc[i][2] - 1
        val = svinc[i][3]
        for j in range(len(nodes)):
            if abs(nodes[j, cdir] - cval) < 0.0001:
                vinc.append([j + 1, dir, val])

    for i in range(len(scar)):
        cdir = scar[i][0] - 1
        cval = scar[i][1]
        dir = scar[i][2] - 1
        val = scar[i][3]
        for j in range(len(nodes)):
            if abs(nodes[j, cdir] - cval) < 0.0001:
                car.append([j + 1, dir, val])

    # ---

    # 6. Cálculo das Variáveis Finais e Escrita do Arquivo
    nnodes = len(nodes)
    nelems = len(elems)
    nmats = len(mat)
    ndvinc = len(vinc)
    ndcar = len(car)
    ynodes = 1.0 * nodes # Cópia para uso futuro (não usada na saída)

    # A lógica de adição de 'val' a ynodes é irrelevante para a saída de malha padrão,
    # mas mantida para consistência com o código original.
    for i in range(ndvinc):
        no = vinc[i][0]
        dir = vinc[i][1]
        val = vinc[i][2]
        ynodes[no - 1][dir] += val
            
    try:
        with open("mesh_exit_func_kataoka_3D_teste.txt", "w") as arquivo:

            arquivo.write("NNOS NELEMS NMATS NDVINC NDCAR NPG NPH\n")
            linha_de_dados = f"{nnodes} {nelems} {nmats} {ndvinc} {ndcar} {npg} {nph}\n"
            arquivo.write(linha_de_dados)
        
            arquivo.write("\nNo Cx Cy Cz\n")
            for i in range(nnodes):
                arquivo.write(f"{i + 1} {nodes[i, 0]:.4f} {nodes[i, 1]:.4f} {nodes[i, 2]:.4f}\n")

            arquivo.write("\nElem No_1 .... No_NPE mat\n")
            for i in range(nelems):
                # Conversão para string com separação por espaço
                # npet * npel deve ser o número de nós por elemento
                nos_str = ' '.join(map(str, elems[i])) 
                arquivo.write(f"{i + 1} {nos_str} 1\n")

            arquivo.write("\nMat young poisson\n")
            for i in range(nmats):
                arquivo.write(f"{i + 1} {mat[i][0]} {mat[i][1]}\n")

            arquivo.write("\nNo Dir Val - vinc\n")
            for item in vinc:
                no, direcao, valor = item
                # direcao + 1 para a saída
                arquivo.write(f"{int(no)} {direcao + 1} {valor}\n")

            arquivo.write("\nNo Dir Val - car\n")
            for item in car:
                no, direcao, valor = item
                # direcao + 1 para a saída
                arquivo.write(f"{int(no)} {direcao + 1} {valor}\n")

    except IOError as e:
        print(f"Erro ao escrever no arquivo: {e}")

    print("Script executado com sucesso.")
    print(f"Malha gerada: N_Nós={nnodes}, N_Elementos={nelems}.")
    
    return


if __name__ == '__main__':
    # VARIÁVEIS DE ENTRADA:
    gat = 3       # Graus de avanço de triangulação (subdivisão do bloco ndv1 x ndv2)
    gal = 3       # Graus de avanço longitudinal (subdivisão do bloco ndv3)
    npet = 10     # Nós por elemento na face (2D) - (Depende de gat)
    npel = gal + 1 # Nós longitudinais por elemento
    npe = npet * npel # Total de nós por elemento (3D) - Deve ser 20 se npet=10, gal=1
    nph = 12      # Algum parâmetro do elemento (grau polinomial?)
    npg = 4       # Número de pontos de Gauss
    largura = 150.0
    altura = 600.0
    espessura = 150.0
    ndv1 = 2   # Número de divisões na largura (X)
    ndv2 = 5      # Número de divisões na altura (Y)
    ndv3 = 2      # Número de divisões na espessura (Z)
    
    # Condições de Contorno e Materiais
    mat = [[26800.0, 0.2]]
    vinc = []
    svinc = [
        [2, 0, 2, 0], 
        [2, 0, 1, 0] 
    ]
    car = []
    scar = [
        [2, 600.0, 2, -2362.5], # Na coordenada 1 (X) = 10, aplicar CC 2 (Z) = -7.619 (Força em Z)
    ]
    nodes = []
    elems = []
    
    mesh_generator(gat, npet, npe, nph, largura, altura, ndv1, ndv2, mat, vinc, svinc, car, scar, nodes, elems,
                   gal, npel, npg, ndv3, espessura)