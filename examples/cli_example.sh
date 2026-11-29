#!/usr/bin/env bash
# Ejemplo corto de la CLI. Requiere el paquete instalado (pip install -e .).
set -euo pipefail

# 1) Autoverificación sintética (sin datos, ~segundos)
vlbi-pol-audit selftest --out runs/selftest

# 2) Auditoría completa sobre los UVFITS públicos EHT 2017 (Sgr A* + M87* como control).
#    DATA debe apuntar a la(s) carpeta(s) donde están los *.uvfits (búsqueda recursiva, copias idénticas
#    se descartan por SHA-256).
DATA=${DATA:-data}   # p. ej. data/2024-D02-01 y data/2023-D01-01 (ver README)
vlbi-pol-audit -v audit --data "$DATA" --out runs/validacion --seed 20261128

# 3) Reproducir el emparejamiento hi/lo exacto del informe H1' (solo para comparación)
# vlbi-pol-audit audit --data "$DATA" --out runs/legacy --pairing legacy_round --no-plots

# Resultados: runs/validacion/resultados.json, cotas_objetivo_vs_control.csv, run_metadata.json, figuras/*.png
python3 -c "import json; print(json.dumps(json.load(open('runs/validacion/resultados.json'))['cotas'], indent=2))"
