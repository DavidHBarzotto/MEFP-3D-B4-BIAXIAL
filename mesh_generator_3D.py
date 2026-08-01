import copy
import math
import os

# Variáveis Iniciais
gal = 3
gat = 3
npet = 10
npel = 4
npe = 40
npg = 4
nph = 12
largura = 150.0
altura = 150.0
espessura = 150.0
ndv1 = 3
ndv2 = 3
ndv3 = 3
mat = [[33050.0, 0.3]]

# Nó, Dir, Val
vinc = []
# Dir Coord Dir Val
svinc = [[1, 0.0, 1, 0.0], [2, 0.0, 2, 0.0], [3, 0.0, 3, 0.0]]

# Nó, Dir, Val
car = []
# Dir Coord Dir Val
scar = [[1, 150.0, 1, -1912.5], [2, 150.0, 2, -2700]]

# Geração da malha
nodes = []
elems = []

for k in range(1, ndv3 * gal + 2):
    X3 = espessura / ndv3 / gal * (k - 1)
    for j in range(1, ndv2 * gat + 2):
        X2 = altura / ndv2 / gat * (j - 1)
        for i in range(1, ndv1 * gat + 2):
            X1 = largura / ndv1 / gat * (i - 1)
            nodes.append([X1, X2, X3])

muda = 1
tipo = 0

for j in range(1, ndv2 + 1):
    tipo = abs(tipo - muda)
    for i in range(1, ndv1 + 1):
        tipo = abs(tipo - muda)
        e1 = []
        e2 = []
        for i1 in range(1, gat + 2):
            for i2 in range(1, gat + 2 - i1 + 1):
                if tipo == 0:
                    e1.append((j - 1) * (ndv1 * gat + 1) * gat + (i - 1) * gat + (i1 - 1) * (ndv1 * gat + 1) + i2 + i1 - 1)
                    e2.append((j - 1) * (ndv1 * gat + 1) * gat + (ndv1 * gat + 1) * gat + i * gat + 1 - (i1 - 1) - (i1 - 1) * (ndv1 * gat + 1) - i2 + 1)
                else:
                    e1.append((j - 1) * (ndv1 * gat + 1) * gat + (i - 1) * gat + (i1 - 1) * (ndv1 * gat + 1) + i2)
                    e2.append((j - 1) * (ndv1 * gat + 1) * gat + (ndv1 * gat + 1) * gat + i * gat + 1 - (i1 - 1) * (ndv1 * gat + 1) - i2 + 1)
        
        elems.append(e1)
        elems.append(e2)

tbase = copy.deepcopy(elems)

for i in range(1, ndv3):
    for j in range(1, 2 * ndv1 * ndv2 + 1):
        elems.append([item + i * gal * (ndv1 * gat + 1) * (ndv2 * gat + 1) for item in elems[j - 1]])

for i in range(1, len(elems) + 1):
    for j in range(1, gal + 1):
        elems[i - 1].extend([item + j * (ndv1 * gat + 1) * (ndv2 * gat + 1) for item in elems[i - 1][:npet]])

# Plotagem 3D opcional pode ser feita com matplotlib, comentada abaixo:
# import matplotlib.pyplot as plt
# from mpl_toolkits.mplot3d.art3d import Poly3DCollection
# fig = plt.figure()
# ax = fig.add_subplot(111, projection='3d')
# nodes_arr = list(zip(*nodes))
# ax.scatter(nodes_arr[0], nodes_arr[1], nodes_arr[2], s=1)
# plt.show()

# Geração das informações adicionais da geometria e Boundary Conditions (BC)
for i in range(len(svinc)):
    cdir = int(svinc[i][0]) - 1 # O índice de direção no Python é 0-based
    cval = svinc[i][1]
    dir_val = int(svinc[i][2])
    val = svinc[i][3]
    for j in range(len(nodes)):
        if abs(nodes[j][cdir] - cval) < 0.0001:
            vinc.append([j + 1, dir_val, val]) # Mantemos 1-based nas saídas do nó

for i in range(len(scar)):
    cdir = int(scar[i][0]) - 1
    cval = scar[i][1]
    dir_val = int(scar[i][2])
    val = scar[i][3]
    for j in range(len(nodes)):
        if abs(nodes[j][cdir] - cval) < 0.0001:
            car.append([j + 1, dir_val, val])

nnodes = len(nodes)
nelems = len(elems)
nmats = len(mat)
ndvinc = len(vinc)
ndcar = len(car)

ynodes = [[float(v) for v in row] for row in nodes]
for i in range(ndvinc):
    no = int(vinc[i][0]) - 1
    dir_val = int(vinc[i][1]) - 1
    val = vinc[i][2]
    ynodes[no][dir_val] += val

# Preparação do arquivo de saída
arquivo = []
arquivo.append(["NNOS NELEMS NMATS NDVINC NDCAR NPG NPH"])
arquivo.append([nnodes, nelems, nmats, ndvinc, ndcar, npg, nph])
arquivo.append([" "])
arquivo.append(["No Cx Cy Cz"])
for i in range(1, nnodes + 1):
    arquivo.append([i, nodes[i - 1][0], nodes[i - 1][1], nodes[i - 1][2]])

arquivo.append([" "])
arquivo.append(["Elem No_1 .... No_NPE mat"])
for i in range(1, nelems + 1):
    row = [i] + elems[i - 1] + [1]
    arquivo.append(row)

arquivo.append([" "])
arquivo.append(["Mat young poisson"])
for i in range(1, nmats + 1):
    arquivo.append([i, mat[i - 1][0], mat[i - 1][1]])

arquivo.append([" "])
arquivo.append(["No Dir Val - vinc"])
for i in range(ndvinc):
    arquivo.append(vinc[i])

arquivo.append([" "])
arquivo.append(["No Dir Val - car"])
for i in range(ndcar):
    arquivo.append(car[i])

# Exportar para arquivo texto
output_path = "biaxial.txt"

# Obter o diretório atual do script (para garantir que seja salvo no lugar certo)
script_dir = os.path.dirname(os.path.abspath(__file__))
full_output_path = os.path.join(script_dir, output_path)

with open(full_output_path, "w", encoding="utf-8") as f:
    for row in arquivo:
        if isinstance(row, list):
            f.write(" ".join(map(str, row)) + "\n")
        else:
            f.write(str(row) + "\n")

print(f"Arquivo '{output_path}' gerado com sucesso em '{full_output_path}'.")
