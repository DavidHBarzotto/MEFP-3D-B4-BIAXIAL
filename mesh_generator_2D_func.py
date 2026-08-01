import numpy as np

def mesh_generator(gat, npet, npe, nph, largura, altura, ndv1, ndv2, mat, vinc, svinc, car, scar, nodes, elems):
    coluna_X1 = []
    coluna_X2 = []
    for j in range(1, ndv2 * gat + 2):
        X2 = altura / ndv2 /  gat * (j - 1)
        for i in range(1, ndv1 * gat + 2):
            X1 = largura / ndv1 / gat * (i - 1)
            coluna_X1.append(X1)
            coluna_X2.append(X2)

    nodes = np.column_stack((coluna_X1, coluna_X2))

    muda = 1
    tipo = 0
    elems_list = []
    for i in range(1, ndv2 + 1):
        tipo = abs(tipo - muda)
        for j in range(1, ndv1 + 1):
            tipo = abs(tipo - muda)
            e1 = []
            e2 = []
            for k in range(1, gat + 2):
                for l in range(1, gat + 3 - k):
                    if tipo == 0:
                        e1.append((i - 1) * (ndv1 * gat + 1) * gat + (j - 1) * gat + (k - 1) * (ndv1 * gat + 1) + l + k - 1)
                        e2.append((i - 1) * (ndv1 * gat + 1) * gat + (ndv1 * gat + 1) * gat + j * gat + 1 - (k - 1) - (k - 1) * (ndv1 * gat + 1) - l + 1)
                    else:
                        e1.append((i - 1) * (ndv1 * gat + 1) * gat + (j - 1) * gat + (k - 1) * (ndv1 * gat + 1) + l)
                        e2.append((i - 1) * (ndv1 * gat + 1) * gat + (ndv1 * gat + 1) * gat + j * gat + 1 - (k - 1) * (ndv1 * gat  + 1) - l + 1)
            elems_list.append(e1)
            elems_list.append(e2)

    if elems_list:
        elems = np.array(elems_list)
        print(elems)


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

    nnodes = len(nodes)
    nelems = len(elems)
    nmats = len(mat)
    ndvinc = len(vinc)
    ndcar = len(car)
    ynodes = 1.0 * nodes

    for i in range(ndvinc):
        no = vinc[i][0]
        dir = vinc[i][1] 
        val = vinc[i][2]
        ynodes[no - 1][dir] += val
            
        
    try:
        with open("mesh_exit_func_sanches.txt", "w") as arquivo:

            arquivo.write("NNOS NELEMS NMATS NDVINC NDCAR NPH\n")
            linha_de_dados = f"{nnodes} {nelems} {nmats} {ndvinc} {ndcar} {nph}\n"
            arquivo.write(linha_de_dados)
   
            arquivo.write("\nNo Cx Cy\n")
            for i in range(nnodes):
                arquivo.write(f"{i + 1} {nodes[i, 0]} {nodes[i, 1]}\n")

            arquivo.write("\nElem No_1 .... No_NPE mat\n")
            for i in range(nelems):
                nos_str = ' '.join(map(str, elems[i]))
                arquivo.write(f"{i + 1} {nos_str} 1\n")

            arquivo.write("\nMat young poisson\n")
            for i in range(nmats):
                arquivo.write(f"{i + 1} {mat[i][0]} {mat[i][1]}\n")

            arquivo.write("\nNo Dir Val - vinc\n")
            for item in vinc:
                no, direcao, valor = item

                arquivo.write(f"{int(no)} {direcao + 1} {valor}\n")

            arquivo.write("\nNo Dir Val - car\n")
            for item in car:
                no, direcao, valor = item

                arquivo.write(f"{int(no)} {direcao + 1} {valor}\n")

    except IOError as e:
        print(f"Erro ao escrever no arquivo: {e}")


    print("Script executado com sucesso.")
    
    return


if __name__ == '__main__':
    gat = 3
    npet = 10
    npe = 10
    nph = 12
    largura = 1.2
    altura = 0.1856
    ndv1 = 4
    ndv2 = 1
    mat = [[2100000000000, 0.2]]
    vinc = []
    svinc = [
        [1, 0, 1, 0],
        [1, 0, 2, 0]
    ]
    car = []
    scar = [
        [1, 1.2, 2, -1250000],
    ]
    nodes = []
    elems = []
    
    mesh_generator(gat, npet, npe, nph, largura, altura, ndv1, ndv2, mat, vinc, svinc, car, scar, nodes, elems)