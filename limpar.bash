#!/bin/bash

# Para o script imediatamente se qualquer comando falhar
set -e

# --- SCRIPT PARA COMPILAR O PROJETO MEFP-LITE ---

echo "==> Limpando arquivos antigos..."
rm -f *.o *.mod mefp_v9