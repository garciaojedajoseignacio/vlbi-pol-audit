# Changelog

Formato basado en [Keep a Changelog](https://keepachangelog.com/es-ES/1.1.0/); versionado semántico.

## [0.2.0] — 2026-11-29

### Añadido
- `vlbi-pol-audit audit --export-series` (y `--series-max-per-group`): escribe `series_hi_lo.csv` con los pares hi/lo
  por visibilidad (Re(V/I) con signo, incertidumbres, elevación, S/N_I) para visualizarlos sin reprocesar los UVFITS,
  p. ej. con [vlbi-pol-viewer](https://github.com/garciaojedajoseignacio/vlbi-pol-viewer). Desactivado por defecto:
  con o sin la opción, el resto de las salidas es idéntico. Prueba en `tests/test_export_series.py`.
- Textos de ayuda en todas las opciones de la CLI y ejemplos en `vlbi-pol-audit -h`.
- `docs/HISTORY.md` (origen, hipótesis descartada, reencuadre, resultados y límites) y
  `docs/INFORME_H1prima_resumen.md`.
- README reorganizado: requisitos medidos, instalación paso a paso, obtención de los datos EHT, ayuda completa de la
  CLI, estructura de salidas y enlace al visor.

### Cambiado
- `pyproject.toml`: licencia como expresión SPDX (`license = "MIT"`, `license-files`), requiere setuptools ≥ 77
  (elimina los avisos de obsolescencia al instalar).
- README: conteos de `pytest` exactos con y sin astropy, y nota sobre `git.dirty`, tras verificarlo en un clon nuevo.
- `examples/cli_example.sh` usa `DATA=data` por defecto (la carpeta sugerida en el README).

## [0.1.0] — 2026-11-28

- Versión inicial: Re(V/I) con signo, covarianza y función de estructura cruzadas hi×lo libres de sesgo, cotas 95 %,
  M87\* como control, inyección y recuperación de ráfagas con semilla fija, diagnósticos de calidad, emparejamiento
  hi/lo por vecino más cercano (con `--pairing legacy_round` para reproducir el informe H1′), `run_metadata.json`.
