# Changelog

Formato basado en [Keep a Changelog](https://keepachangelog.com/es-ES/1.1.0/); versionado semántico.

## [0.2.4] — 2027-01-01

### Añadido
- Parámetros opcionales `control` y `control_pipelines` en `plots.structure_functions`: `audit.run` pasa el control
  real de la corrida, en español e inglés. Los valores por defecto conservan el texto anterior «M87* HOPS».
  La etiqueta $r_g/c$ ya se ubicaba en coordenadas mixtas (dato en $x$, relativa al eje en $y$) y se mantiene.
- 11 pruebas en `tests/test_v024_minor.py`: figuras en español e inglés, entradas vacías, muchos archivos,
  etiquetas de control, reutilización de marcas e inventario. Suite: 63/63, cobertura global 95 %, `plots.py` 100 %.

### Cambiado
- `inventario.csv` se escribe ordenado por nombre base de archivo (orden estable), independiente del árbol de
  directorios y del orden de entrada. Solo cambia la escritura del inventario; el orden de procesamiento es el mismo.
  En H1′ cambian de posición 20 de las 24 filas, con el mismo contenido; el inventario de M87* HOPS ya estaba ordenado.
  Invertir artificialmente el orden de los archivos de entrada no cambia el inventario ni las cotas UL95 de la función
  de estructura, pero sí puede cambiar (como en versiones anteriores) algunos valores Monte Carlo de
  `covarianza_cruzada.csv` y el orden de registros simultáneos en `series_hi_lo.csv`.
- `audit.run` calcula `diagnostics.artefact_flags` una sola vez y conserva únicamente las columnas necesarias para
  `plots.quality_panel`, reduciendo tiempo de cálculo sin duplicar toda la tabla en memoria.
  Se mantiene la conversión `category` → `str`: `load_records` devuelve columnas categóricas para reducir memoria
  durante la carga y `run` requiere texto para sus agrupaciones.

### Sin cambios
- Estimadores y cotas UL95. Con `--bh-method min_uncorrected` y el orden de entrada habitual, las salidas son idénticas
  a las referencias salvo el orden de `inventario.csv` de H1′.

## [0.2.3] — 2027-01-01

### Añadido
- Diagnóstico opcional de fuga polarimétrica $Q, U \to V$ (`--diag-leakage`, desactivado por defecto):
  `io.parallactic_angle_deg`, `io.read_uvfits(..., include_linear=True)` (extrae $|P|/|I|$ en base circular
  con $Q=(RL+LR)/2$, $U=i(LR-RL)/2$, $|P|=\sqrt{(|RL|^2+|LR|^2)/2}$ y ángulos paralácticos $\psi_1, \psi_2$)
  y `diagnostics.leakage_correlation` (Spearman de $\mathrm{Re}(V/I)$ vs $|P|/|I|$ y vs $\bar{\psi}$, más
  regresión armónica en $2\psi$ con test $F$ y BH-FDR; escribe `diag_fuga_pol.csv` solo si se activa).
  Base física: Hamaker, Bregman & Sault (1996, A&AS 117:137, DOI `10.1051/aas:1996146`), Sault, Hamaker &
  Bregman (1996, A&AS 117:149, DOI `10.1051/aas:1996100`), Hamaker & Bregman (1996, A&AS 117:161,
  DOI `10.1051/aas:1996147`) y EHT M87 Paper VII/IX (DOI `10.3847/2041-8213/abe71d`, `10.3847/2041-8213/acff70`).
- Función `estimators.bh_fdr_dual` y opción CLI `--bh-method {bonferroni_min,separate,min_uncorrected}`.
- Anotaciones de tipos (*type hints*, compatibles con Python >= 3.9 vía `from __future__ import annotations`)
  en todas las funciones públicas principales de `estimators.py`, `null_tests.py`, `diagnostics.py` y `audit.py`.
- 12 nuevos tests en `tests/test_v023_improvements.py` (suite completa: 52/52, cobertura 93 %).

### Corregido
- **BH-FDR sobre `(p_perm, p_flip)` en `covarianza_cruzada.csv`:** tomar `min(p_perm, p_flip)` sin ajuste
  es anti-conservador ($\mathbb{P}(\min(p_1,p_2) \le \alpha) \le 2\alpha$, violando la super-uniformidad de
  Benjamini & Hochberg 1995, JRSS B 57:289–300, DOI `10.1111/j.2517-6161.1995.tb02031.x`; ver también
  Benjamini & Yekutieli 2001, Ann. Stat. 29:1165, DOI `10.1214/aos/1013699998`). El defecto pasa a
  `bonferroni_min` ($p_{\text{comb}} = \min(1, 2\min(p_{\text{perm}}, p_{\text{flip}}))$, válido bajo
  dependencia arbitraria por cota de unión); `separate` calcula FDR independientes por nulo y
  `min_uncorrected` reproduce byte a byte `v0.2.2`/H1′.
- **Agrupación por `(bl, stage)` en función de estructura cruzada e inyección de ráfagas:** evita mezclar
  baselines o etapas de calibración con distintos offsets de ganancia R/L y D-terms dentro de `lag_pairs`
  en campañas futuras con múltiples baselines intra-sitio (p. ej. `AA-AP` y `SM-JC` en EHT 2018+) o
  `--sf-class corta/larga`. Cuando existe un único `(stage, bl)` por conjunto (EHT 2017 intra-sitio), se
  mantiene el esquema de columnas y claves retrocompatible.
- **Propagación de `--tau-max` y origen de tiempo en `burst_detection`:** `audit.run` ahora pasa
  `tau_window=(tau_edges[0], tau_max_s)` a `null_tests.burst_detection` (validando `tau_max_s > tau_edges[0]`),
  y `burst_detection` usa `T = t.max() - t.min()` con inicios en `[t.min(), t.max()]` en lugar de asumir
  `t.min() == 0`.

### Reproducibilidad
- Con `--bh-method min_uncorrected`, las corridas sobre los 24 UVFITS de H1′ (5/5 CSV + `resultados.json`)
  y la referencia M87* HOPS (13/13 CSV + `resultados.json`) son idénticas byte a byte a `v0.2.2`.
- Con el defecto riguroso (`--bh-method bonferroni_min`), solo cambia la columna `q_BH` de
  `covarianza_cruzada.csv` (H1′: `q_lt_0p05` pasa de 80/130 a 70/130; M87* HOPS: de 26/42 a 23/42).
  **Todas las cotas UL95** (H1′ combinada `0,0350–0,0438 %`, conservadora `0,1723 %`; M87* HOPS combinada
  `0,1250–0,1661 %`, conservadora `0,2702 %`) y las curvas de inyección ($A_{95}$) permanecen **idénticas
  byte a byte**.

## [0.2.2] — 2027-01-01

### Añadido
- Parámetro opcional `lang` en `plots.py` (`"es"` por defecto, `"en"` para etiquetas en inglés),
  retrocompatible: las corridas y la suite no cambian.
- Manuscrito metodológico en inglés (`paper/en/`): LaTeX (`main.tex`/`main.pdf`), traducción Markdown,
  `references.bib`, metadatos arXiv y 8 figuras regeneradas (Sgr A* vs M87* y referencia M87* HOPS).

### Corregido
- Etiquetas y leyendas ilegibles en las figuras de auditoría (eje \(r_g/c\), ticks de inyección,
  panel de calidad con muchos archivos).

### Sin cambios
- Estimadores, lectores UVFITS, nulos, CLI de auditoría y salidas numéricas de H1′: idénticos a `0.2.1`
  (36/36 pruebas con datos reales).

## [0.2.1] — 2026-12-31

### Corregido
- Tres correcciones críticas de la auditoría `0.2.0` (baselines vacíos / `--sf-class`, ejes FITS por `CTYPEk`,
  guardia de grados de libertad y nulo exacto de ráfagas). H1′ reproducido byte a byte. Ver
  `docs/AUDITORIA_0.2.0_20261231.md` y `docs/HISTORY.md`.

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
