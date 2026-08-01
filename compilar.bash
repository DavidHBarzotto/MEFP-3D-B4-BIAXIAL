#!/bin/bash

# Para o script imediatamente se qualquer comando falhar
# (Boa prática para scripts de compilação)
set -e

# --- SCRIPT PARA COMPILAR O PROJETO MEFP-LITE COM SPARSE-SET ---

echo "==> Definindo caminhos..."
# Define o caminho para a biblioteca sparseSET e suas dependências
SPARSE_DIR="sparseset"
# SUPERLU_DIR E CBLAS_DIR não são mais necessários para os .o
LIB_DIR="${SPARSE_DIR}/lib" # <--- ADICIONADO

# Flags de compilação
# -I${SPARSE_DIR} -> Diz ao compilador onde PROCURAR por .mod (ex: sparse.mod)
# -J${SPARSE_DIR} -> Diz ao compilador onde SALVAR os .mod
FFLAGS="-Wall -g -fcheck=all -I${SPARSE_DIR}" # Corrigido: -fcheck=all

echo "==> Limpando arquivos antigos..."
# Limpa .o e .mod da pasta raiz E da pasta da biblioteca
rm -f *.o *.mod mefp_v9 ${SPARSE_DIR}/*.o ${SPARSE_DIR}/*.mod

echo "==> Compilando a biblioteca sparseSET..."
# Compila o módulo sparse e salva o .o e .mod dentro do seu diretório
# CORREÇÃO 1: O nome do arquivo era 'sparse_set.f90', não 'sparse.f90'
gfortran ${FFLAGS} -J${SPARSE_DIR} -c ${SPARSE_DIR}/sparse_set.f90 -o ${SPARSE_DIR}/sparse_set.o

echo "==> Compilando os módulos do MEFP..."
# Compila seus módulos. O -I${SPARSE_DIR} é crucial aqui
gfortran ${FFLAGS} -c leitura.f90
gfortran ${FFLAGS} -c pontos_integrais.f90
gfortran ${FFLAGS} -c modelob4_inc_dir1.f90
gfortran ${FFLAGS} -c modelob4_inc_dir2.f90
gfortran ${FFLAGS} -c mphi.f90
gfortran ${FFLAGS} -c matriz_hessiana.f90
gfortran ${FFLAGS} -c acadview.f90

echo "==> Compilando o programa principal..."
# Compila o programa principal, que também usa os módulos
gfortran ${FFLAGS} -c mefp_v9.f90

echo "==> Linkando o programa final..."
# --- MODIFICADO PARA USAR BIBLIOTECAS PRÉ-COMPILADAS ---
# 1. Todos os .o do seu projeto (na pasta raiz)
# 2. O .o da biblioteca sparse (sparseset/sparse_set.o)
# 3. O CAMINHO para as bibliotecas (-L${LIB_DIR})
# 4. OS NOMES das bibliotecas (-lsuperlu, -lblasslu)
# 5. Bibliotecas de sistema (lapack, blas, stdc++, m)

gfortran -g -fopenmp *.o ${SPARSE_DIR}/sparse_set.o \
         -L${LIB_DIR} -lsuperlu -lblasslu \
         -o mefp_v9 -llapack -lblas -lstdc++ -lm

echo "==> Compilação concluída com sucesso! Para rodar, use: ./mefp_v9"
