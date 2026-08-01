import copy
import math
import os
import numpy as np

# Variáveis Iniciais da Malha MEFP
gal = 3
gat = 3
npet = 10
npel = 4
npe = 40
npg = 4
nph = 12

# Geometria corrigida para 1/8 de simetria (Bloco total: 300x300x150)
largura = 150.0    # Metade de 300 mm (X)
altura = 600.0     # Metade de 300 mm (Y)
espessura = 1.0   # Metade de 150 mm (Z)

ndv1 = 2
ndv2 = 5
ndv3 = 1
mat = [[26800.0, 0.2]]

# Condições de Contorno (Deslocamentos fixos para simetria)
vinc = []
# Dir Coord Dir_Restrita Val
svinc = [
    [2, 0.0, 2, 0.0],
    [2, 0.0, 1, 0.0],  # Fixa Y na face Y=0
    #[3, 0.0, 3, 0.0]   # Fixa Z na face Z=0
]

# Cargas (Entrada com as tensões reais em MPa)
car = []
# Dir Coord(Face) Dir_Carga Pressão(MPa)
scar = [
    #[1, largura, 1, -8.5],  # Carga horizontal do ensaio 2D
    [2, altura, 2, -10.5]   # Carga vertical do ensaio 2D
]

# ----------------- GERAÇÃO DA MALHA DOS NÓS -----------------
nodes = []
elems = []

# Divisões totais por eixo
div_x = ndv1 * gat
div_y = ndv2 * gat
div_z = ndv3 * gal

# Uso do linspace para precisão absoluta nas coordenadas
x_coords = np.linspace(0, largura, div_x + 1)
y_coords = np.linspace(0, altura, div_y + 1)
z_coords = np.linspace(0, espessura, div_z + 1)

for z in z_coords:
    for y in y_coords:
        for x in x_coords:
            nodes.append([x, y, z])

# ----------------- GERAÇÃO DA CONECTIVIDADE DOS ELEMENTOS -----------------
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


# ----------------- ATRIBUIÇÃO DOS CONTORNOS (BCs) -----------------
for i in range(len(svinc)):
    cdir = int(svinc[i][0]) - 1 
    cval = svinc[i][1]
    dir_val = int(svinc[i][2])
    val = svinc[i][3]
    for j in range(len(nodes)):
        if abs(nodes[j][cdir] - cval) < 0.0001:
            vinc.append([j + 1, dir_val, val]) 

# ----------------- DISTRIBUIÇÃO DAS CARGAS NODUAIS EQUIVALENTES -----------------
step_x = largura / div_x
step_y = altura / div_y
step_z = espessura / div_z

for i in range(len(scar)):
    face_dir = int(scar[i][0]) - 1  # 0 para X, 1 para Y, 2 para Z
    face_val = scar[i][1]
    load_dir = int(scar[i][2])
    pressure = scar[i][3]
    
    # Define a área tributária padrão (miolo da face)
    if face_dir == 0:
        base_area = step_y * step_z
    elif face_dir == 1:
        base_area = step_x * step_z
    else:
        base_area = step_x * step_y
        
    for j in range(len(nodes)):
        if abs(nodes[j][face_dir] - face_val) < 0.0001:
            fator_area = 1.0
            
            # Checa pertinência às arestas para reduzir área de influência
            outras_dirs = [d for d in range(3) if d != face_dir]
            limites = [
                [0.0, largura],
                [0.0, altura],
                [0.0, espessura]
            ]
            
            for d in outras_dirs:
                if abs(nodes[j][d] - limites[d][0]) < 0.0001 or abs(nodes[j][d] - limites[d][1]) < 0.0001:
                    fator_area *= 0.5 
                    
            forca_nodal = pressure * base_area * fator_area
            car.append([j + 1, load_dir, forca_nodal])


# ----------------- ESCRITA DO ARQUIVO .TXT -----------------
nnodes = len(nodes)
nelems = len(elems)
nmats = len(mat)
ndvinc = len(vinc)
ndcar = len(car)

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
    # Formatação limpa das forças para o txt final
    arquivo.append([car[i][0], car[i][1], round(car[i][2], 4)])

output_path = "kataoka_2D.txt"
script_dir = os.path.dirname(os.path.abspath(__file__))
full_output_path = os.path.join(script_dir, output_path)

with open(full_output_path, "w", encoding="utf-8") as f:
    for row in arquivo:
        if isinstance(row, list):
            f.write(" ".join(map(str, row)) + "\n")
        else:
            f.write(str(row) + "\n")

print(f"Arquivo '{output_path}' gerado com sucesso em '{full_output_path}'.")