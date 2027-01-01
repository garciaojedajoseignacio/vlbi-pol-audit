# Fuentes y dependencias de vlbi-pol-audit

**Fecha de actualización:** 1-ene-2027 (hora de Chile, UTC-3).
**Alcance:** dependencias de Python, datos EHT 2017 (Sgr A\*, M87\*, 3C 279 y L1), métodos, constantes físicas y papers citados en el código, los docstrings, el README, `paper/articulo_cotas_stokes_v_v021.md`, `paper/en/`, `docs/HISTORY.md`, `docs/INFORME_H1prima_resumen.md` y `docs/AUDITORIA_CALIBRADORES_2017.md`.
**Versión auditada:** `vlbi-pol-audit 0.2.3` (rama `main`, repositorio público [garciaojedajoseignacio/vlbi-pol-audit](https://github.com/garciaojedajoseignacio/vlbi-pol-audit)). **antix1 no estaba accesible** al momento de la verificación (ver §6).

## Etiquetas

- `VERIFIED_PUBLIC`: la fuente existe, es pública y se resolvió en vivo el 31-dic-2026 (doi.org, Crossref, DataCite, GitHub o PyPI).
- `MISSING_VERIFIED_SOURCE`: el paquete usa el método, la constante o la referencia sin una fuente externa con identificador verificable, o la URL de índice no respondió a consultas automáticas.
- `CONTROLLED_ACCESS_PENDING`: la fuente existe pero su acceso requiere autorización o no pudo comprobarse como público.

Resultado actualizado (1-ene-2027): **36 entradas en total** — **32 `VERIFIED_PUBLIC`**, **4 `MISSING_VERIFIED_SOURCE`**, **0 `CONTROLLED_ACCESS_PENDING`**.
Respecto de la primera auditoría de `0.2.0` (27 entradas: 20 `VERIFIED_PUBLIC`, 7 `MISSING_VERIFIED_SOURCE`), se cerraron tres vacíos previos mediante DOIs verificados en vivo (M6 con Jones & O'Dell 1977, M7 con Pence et al. 2010 y C2 con EHT Paper I 2019/2022) y se incorporaron cinco fuentes verificadas en vivo que sustentan la versión `0.2.1` y la auditoría de calibradores (D4, D5, P8, P9 y P10). Las cuatro entradas restantes marcadas `MISSING_VERIFIED_SOURCE` (D3, M5, M8 y C1) se documentan con justificación explícita.

**Nota 0.2.2 (1-ene-2027):** el bump `0.2.2` no altera estimadores, lectores, nulos ni las entradas de esta auditoría; solo añade etiquetas de figura bilingües (`plots.py`) y el manuscrito inglés autónomo en `paper/en/`.

**Nota 0.2.3 (1-ene-2027):** `0.2.3` implementa las cinco mejoras científicas abiertas de la auditoría (`(bl, stage)`, `--bh-method bonferroni_min`, `--tau-max` y `T = t.max() - t.min()`, *type hints* y `--diag-leakage`) e incorpora 4 fuentes adicionales verificadas en vivo en Crossref (P11, P12, P13 y M9; total 36 entradas: 32 `VERIFIED_PUBLIC`, 4 `MISSING_VERIFIED_SOURCE`). Las cotas UL95 de H1′ y M87* HOPS no cambian; `--bh-method min_uncorrected` reproduce `0.2.2` byte a byte.

## 1. Datos observacionales

| # | Referencia | Tipo | DOI / URL | Verificación en vivo (31-dic-2026) | Uso en el paquete | Etiqueta |
|---|---|---|---|---|---|---|
| D1 | EHT Collaboration, *EHT Sagittarius A\* Polarized Data*, producto **2024-D02-01** (2024) | dato | DOI [10.25739/k39c-mh27](https://doi.org/10.25739/k39c-mh27); espejo <https://github.com/eventhorizontelescope/2024-D02-01> | doi.org → `dc.cyverse.org/dataset/eht_sagittarius_a_polarized_data`; DataCite 200: "EHT Sagittarius A\* Polarized Data". GitHub responde 200, `main` = `91bdfa0` | Fuente objetivo Sgr A\*: 8 UVFITS (CASA y HOPS, días 096/097, hi/lo). Los 8 coinciden en SHA-256 con `validation/validacion_box/run_metadata.json` | `VERIFIED_PUBLIC` |
| D2 | EHT Collaboration, *EHT M87 Polarized Data*, producto **2023-D01-01** (2023) | dato | DOI [10.25739/q46m-m857](https://doi.org/10.25739/q46m-m857); espejo <https://github.com/eventhorizontelescope/2023-D01-01> | doi.org → `dc.cyverse.org/dataset/eht_m87_polarized_data`; DataCite 200: "EHT M87 Polarized Data". GitHub responde 200, `main` = `b713997` | Control instrumental M87\*: 16 UVFITS en H1′ (CASA y HOPS `ALMArot`, días 095/096/100/101, hi/lo) y 8 HOPS `ALMArot` en la corrida de referencia (`resultados_calibradores_2017/referencia_m87_hops/run_metadata.json`). Los archivos HOPS `zbl-dtcal+selfcal` se excluyen por defecto (`--exclude-stage zbl`) | `VERIFIED_PUBLIC` |
| D3 | Índice de productos de datos del EHT | dato (índice) | <https://eventhorizontelescope.org/for-astronomers/data> | Respondió **403** a la consulta automática desde el box; no se pudo comprobar el contenido por esta vía | Citado en el README como índice general; los productos D1, D2, D4 y D5 sí resuelven directamente por DOI DataCite y GitHub | `MISSING_VERIFIED_SOURCE` (justificación: portal web bloquea consultas automatizadas con HTTP 403; no afecta a la trazabilidad de D1–D5) |
| D4 | EHT Collaboration, *First 3C279 EHT Results: Calibrated Data*, producto **2020-D01-01** (2020) | dato | DOI [10.25739/vty0-ve39](https://doi.org/10.25739/vty0-ve39); espejo <https://github.com/eventhorizontelescope/2020-D01-01> | DataCite 200: "First 3C279 EHT Results: Calibrated Data" → `dc.cyverse.org/dataset/first_3c279_eht_results_calibrated_data` | Evaluado en `docs/AUDITORIA_CALIBRADORES_2017.md`. **Solo Stokes I** (`RL = LR = 0`, `RR = LL = I`, $V \equiv 0$); inutilizable para cotas de Stokes $V$ | `VERIFIED_PUBLIC` |
| D5 | EHT Collaboration, *Public Data Release of the Event Horizon Telescope 2017 Observations* (Nivel 1 / correlador, 2022) | dato (L1) | DOI [10.25739/kat4-na03](https://doi.org/10.25739/kat4-na03); portal ALMA <https://almascience.eso.org/alma-data/eht-2017> | DataCite 200: "Public Data Release of the Event Horizon Telescope 2017 Observations" → `dc.cyverse.org/dataset/public_data_release_of_the_event_horizon_telescope_2017_observations` | Datos crudos L1 para proyectos `2016.1.01176.V` (3C 279) y `2016.1.01114.V` (OJ 287); plan de reducción en `pendientes/REDUCCION_L1_CALIBRADORES_2017.md` | `VERIFIED_PUBLIC` |

Licencia de los datos D1 y D2: `LICENSE.txt` de ambos productos indica **ODC-PDDL 1.0** para los archivos de datos (los scripts, GPLv3). Los archivos `.uvfits` no se incluyen en este repositorio (`data/` y `*.uvfits` están en `.gitignore`).

Acceso y calibración según el README de cada producto: en `2024-D02-01` las ganancias R/L se calibraron suponiendo Stokes $V$ intrínseco = 0; en `2023-D01-01`, CASA supone $V = 0$ y HOPS usa un ajuste global multi-fuente. Esto respalda la decisión del paquete de usar solo M87\* HOPS como control instrumental.

## 2. Papers citados en el paquete y en el artículo

| # | Referencia | Tipo | DOI | Verificación en vivo (31-dic-2026) | Uso en el paquete / artículo | Etiqueta |
|---|---|---|---|---|---|---|
| P1 | EHT Collaboration 2024, ApJL 964, L25 (Sgr A\* Paper VII, polarización) | paper | [10.3847/2041-8213/ad2df0](https://doi.org/10.3847/2041-8213/ad2df0) | doi.org → IOPscience; Crossref 200 coincide | Referencia primaria de D1; citada en README, `INFORME_H1prima_resumen.md` y `paper/` | `VERIFIED_PUBLIC` |
| P2 | EHT Collaboration 2023, ApJL 957, L20 (M87\* Paper IX, polarización circular) | paper | [10.3847/2041-8213/acff70](https://doi.org/10.3847/2041-8213/acff70) | doi.org → IOPscience; Crossref 200 coincide | Referencia primaria de D2; citada en `INFORME_H1prima_resumen.md` y `paper/` | `VERIFIED_PUBLIC` |
| P3 | Goddi et al. 2021, ApJL 910, L14 (propiedades polarimétricas de blancos EHT desde ALMA) | paper | [10.3847/2041-8213/abee6a](https://doi.org/10.3847/2041-8213/abee6a) | doi.org → IOPscience; Crossref 200 coincide | Contexto de polarización de Sgr A\*, M87\* y blazares | `VERIFIED_PUBLIC` |
| P4 | Bower et al. 2018, ApJ 868, 101 (polarimetría ALMA de Sgr A\*) | paper | [10.3847/1538-4357/aae983](https://doi.org/10.3847/1538-4357/aae983) | doi.org → IOPscience; Crossref 200 coincide | Contexto polarimétrico de Sgr A\* en milimétrico | `VERIFIED_PUBLIC` |
| P5 | Emami et al. 2021, ApJ 923, 272 (efectos de positrones en imágenes polarizadas) | paper | [10.3847/1538-4357/ac2950](https://doi.org/10.3847/1538-4357/ac2950) | doi.org → IOPscience; Crossref 200 coincide | Contexto físico de interpretación de Stokes $V$ y pares | `VERIFIED_PUBLIC` |
| P6 | EHT Collaboration 2019, ApJL 875, L1 (M87\* Paper I: *The Shadow of the Supermassive Black Hole*) | paper | [10.3847/2041-8213/ab0ec7](https://doi.org/10.3847/2041-8213/ab0ec7) | Crossref 200: ApJL 875, L1 (2019-04-10) | Respaldo de la masa de M87\* ($6{,}5 \times 10^9\,M_\odot$, ver C2) | `VERIFIED_PUBLIC` |
| P7 | EHT Collaboration 2022, ApJL 930, L12 (Sgr A\* Paper I: *The Shadow of the Supermassive Black Hole in the Center of the Milky Way*) | paper | [10.3847/2041-8213/ac6674](https://doi.org/10.3847/2041-8213/ac6674) | Crossref 200: ApJL 930, L12 (2022-05-01) | Respaldo de la masa de Sgr A\* ($4{,}0 \times 10^6\,M_\odot$, ver C2) | `VERIFIED_PUBLIC` |
| P8 | Hamaker, Bregman & Sault 1996, A&AS 117, 137–147 (*Understanding radio polarimetry. I. Mathematical foundations*) | paper | [10.1051/aas:1996146](https://doi.org/10.1051/aas:1996146) | Crossref 200: A&AS 117, 137–147 (1996-05) | Formalismo polarimétrico de radiointerferometría, convención $V=(RR-LL)/2$, ganancias R/L y fugas D-terms ($Q,U \to V$) | `VERIFIED_PUBLIC` |
| P9 | EHT Collaboration 2019, ApJL 875, L3 (M87\* Paper III: *Data Processing and Calibration*) | paper | [10.3847/2041-8213/ab0c57](https://doi.org/10.3847/2041-8213/ab0c57) | Crossref 200: ApJL 875, L3 (2019-04-10) | Procesamiento, calibración polarimétrica y de ganancias R/L del EHT 2017 | `VERIFIED_PUBLIC` |
| P10 | Kim et al. 2020, A&A 640, A69 (*Event Horizon Telescope imaging of the archetypal blazar 3C 279 at an extreme 20 microarcsecond resolution*) | paper | [10.1051/0004-6361/202037493](https://doi.org/10.1051/0004-6361/202037493) | Crossref 200: A&A 640, A69 (2020-08) | Publicación asociada al producto D4 (`2020-D01-01`) de 3C 279 | `VERIFIED_PUBLIC` |
| P11 | Sault, Hamaker & Bregman 1996, A&AS 117, 149–159 (*Understanding radio polarimetry. II. Instrumental calibration of an interferometer array*) | paper | [10.1051/aas:1996100](https://doi.org/10.1051/aas:1996100) | Crossref 200 (1-ene-2027): A&AS 117, 149–159 (1996) | Calibración instrumental de D-terms y ganancias R/L; sustento de agrupación por `(bl, stage)` y `--diag-leakage` (`diagnostics.py`) | `VERIFIED_PUBLIC` |
| P12 | Hamaker & Bregman 1996, A&AS 117, 161–165 (*Understanding radio polarimetry. III. Interpreting the IAU/IEEE definitions of the Stokes parameters*) | paper | [10.1051/aas:1996147](https://doi.org/10.1051/aas:1996147) | Crossref 200 (1-ene-2027): A&AS 117, 161–165 (1996) | Definiciones IAU/IEEE de Stokes $I, Q, U, V$ en base circular $(RR, LL, RL, LR)$ usadas en `io.py` y `diagnostics.leakage_correlation` | `VERIFIED_PUBLIC` |
| P13 | EHT Collaboration 2021, ApJL 910, L12 (*First M87 Event Horizon Telescope Results. VII. Polarization of the Ring*) | paper | [10.3847/2041-8213/abe71d](https://doi.org/10.3847/2041-8213/abe71d) | Crossref 200 (1-ene-2027): ApJL 910, L12 (2021) | Calibración polarimétrica lineal, fracción $|P|/|I|$ y ángulo paraláctico en EHT 2017 (`diagnostics.leakage_correlation`) | `VERIFIED_PUBLIC` |

## 3. Métodos

| # | Método | Tipo | DOI / URL | Verificación en vivo (31-dic-2026) | Uso en el paquete | Etiqueta |
|---|---|---|---|---|---|---|
| M1 | Benjamini & Hochberg 1995, JRSS-B 57, 289–300 (control de FDR) | método | [10.1111/j.2517-6161.1995.tb02031.x](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x) | doi.org → academic.oup.com; Crossref 200 coincide | `estimators.bh_fdr`, columna `q_BH` en covarianza cruzada, diagnósticos y control M87\* | `VERIFIED_PUBLIC` |
| M2 | Rice, "Mathematical Analysis of Random Noise", Bell Syst. Tech. J. 23 (1944) y 24 (1945) | método | [10.1002/j.1538-7305.1944.tb00874.x](https://doi.org/10.1002/j.1538-7305.1944.tb00874.x), [10.1002/j.1538-7305.1945.tb00453.x](https://doi.org/10.1002/j.1538-7305.1945.tb00453.x) | Ambos resuelven en doi.org → IEEE Xplore; Crossref 200 coincide | "Sesgo de Rice" de $|V|$ (README, `estimators.py`, `HISTORY.md`, `paper/`) | `VERIFIED_PUBLIC` |
| M3 | Blackburn et al. 2019, ApJ 882, 23 (pipeline EHT-HOPS) | método / pipeline | [10.3847/1538-4357/ab328d](https://doi.org/10.3847/1538-4357/ab328d) | doi.org → IOPscience; Crossref 200 coincide | Pipeline HOPS de los productos usados como control M87\* | `VERIFIED_PUBLIC` |
| M4 | Janssen et al. 2019, A&A 626, A75 (rPICARD, pipeline basado en CASA) | método / pipeline | [10.1051/0004-6361/201935181](https://doi.org/10.1051/0004-6361/201935181) | doi.org → aanda.org; Crossref 200 coincide | Pipeline CASA de los productos EHT 2017 | `VERIFIED_PUBLIC` |
| M5 | Covarianza y función de estructura cruzadas entre sub-bandas hi/lo, libres de sesgo de ruido | método | — | Método propio introducido en `vlbi-pol-audit`, validado por simulación en `tests/test_cross_estimator_null.py` y descrito en `paper/articulo_cotas_stokes_v_v021.md` y en `paper/en/main.tex` | Núcleo del estimador (`estimators.py`) | `MISSING_VERIFIED_SOURCE` (justificación: método original de este paquete, sin publicación previa con DOI) |
| M6 | Conversión de Faraday ($V \propto \nu^{-3}$), razón entre bandas $(229{,}1/227{,}1)^{-3} \approx 0{,}974$ — Jones & O'Dell 1977, ApJ 214, 522 | método / constante | [10.1086/155278](https://doi.org/10.1086/155278) | Crossref 200: *Transfer of polarized radiation in self-absorbed synchrotron sources. I - Results for a homogeneous source*, ApJ 214, 522 (1977-06) | `null_tests.FARADAY_HI_LO = 0.974` en inyección de ráfagas. Comprobado: $(229{,}1/227{,}1)^{-3} = 0{,}97404$ | `VERIFIED_PUBLIC` |
| M7 | Estándar FITS y formato UVFITS (*random groups* y tablas AIPS AN) — Pence et al. 2010, A&A 524, A42 | método / formato | [10.1051/0004-6361/201015362](https://doi.org/10.1051/0004-6361/201015362) | Crossref 200: *Definition of the Flexible Image Transport System (FITS), version 3.0*, A&A 524, A42 (2010-12) | Lector propio `fitsio.py` e `io.py` (en 0.2.1 resuelve ejes por `CTYPEk`) | `VERIFIED_PUBLIC` |
| M8 | Informe interno H1′ (*Cotas a la variabilidad de Stokes V en EHT 2017…*, 28-nov-2026) | informe interno | — | Documento de trabajo interno de Actimbar SpA; el repositorio incluye su resumen público `docs/INFORME_H1prima_resumen.md` | Origen histórico de los métodos y de las cotas de referencia | `MISSING_VERIFIED_SOURCE` (justificación: documento interno sin DOI ni repositorio público; resultados reproducibles desde este repo) |
| M9 | Benjamini & Yekutieli 2001, Ann. Stat. 29, 1165–1188 (*The control of the false discovery rate in multiple testing under dependency*) | método | [10.1214/aos/1013699998](https://doi.org/10.1214/aos/1013699998) | Crossref 200 (1-ene-2027): Ann. Stat. 29, 1165–1188 (2001) | Respaldo estadístico sobre control de FDR bajo dependencia en `estimators.bh_fdr_dual` | `VERIFIED_PUBLIC` |

## 4. Constantes físicas

| # | Constante | Valor en el código | Fuente / respaldo | Etiqueta |
|---|---|---|---|---|
| C1 | $G$, $M_\odot$, $c$ | $6{,}67430\times 10^{-11}\,\mathrm{m^3\,kg^{-1}\,s^{-2}}$; $1{,}98847\times 10^{30}\,\mathrm{kg}$; $2{,}99792458\times 10^8\,\mathrm{m\,s^{-1}}$ | Sin fuente ni DOI citados en `estimators.py` (valores estándar CODATA/IAU; pendiente enlazar cita en docstring) | `MISSING_VERIFIED_SOURCE` (justificación: constantes físicas estándar no citadas con DOI en el código fuente) |
| C2 | Masas de Sgr A\* y M87\* | $4{,}0\times 10^6\,M_\odot$ ($r_g/c = 19{,}70\,\mathrm{s}$); $6{,}5\times 10^9\,M_\odot$ ($r_g/c = 32\,017\,\mathrm{s} \approx 8{,}9\,\mathrm{h}$) | EHT Collaboration 2019 (M87\* Paper I, [10.3847/2041-8213/ab0ec7](https://doi.org/10.3847/2041-8213/ab0ec7), P6) y EHT Collaboration 2022 (Sgr A\* Paper I, [10.3847/2041-8213/ac6674](https://doi.org/10.3847/2041-8213/ac6674), P7) | `VERIFIED_PUBLIC` |

## 5. Dependencias de Python

`pyproject.toml` declara cotas inferiores, **no versiones fijadas**; no hay `requirements.txt` ni archivo lock.
La columna "registrada en antix1" es la versión registrada en `run_metadata.json` de la corrida original del 28-nov-2026.

| # | Dependencia | Declarada | Registrada en antix1 | Usada en validación 0.2.1 (31-dic-2026) | Fuente | Etiqueta |
|---|---|---|---|---|---|---|
| Y1 | numpy | `>=1.22` | 2.5.5 | 2.6.0 | <https://pypi.org/project/numpy/> (200) | `VERIFIED_PUBLIC` |
| Y2 | scipy | `>=1.8` | 1.18.1 | 1.18.1 | <https://pypi.org/project/scipy/> (200) | `VERIFIED_PUBLIC` |
| Y3 | pandas | `>=1.4` | 3.1.1 | 3.1.2 | <https://pypi.org/project/pandas/> (200) | `VERIFIED_PUBLIC` |
| Y4 | matplotlib | `>=3.5` | 3.11.2 | 3.11.2 | <https://pypi.org/project/matplotlib/> (200) | `VERIFIED_PUBLIC` |
| Y5 | pytest (extra `test`) | `>=7` | 9.2.0 | 9.2.0 | <https://pypi.org/project/pytest/> (200) | `VERIFIED_PUBLIC` |
| Y6 | astropy (extra opcional, contraste del lector) | `>=5` | no instalado en antix1 | 8.0.3 | <https://pypi.org/project/astropy/> (200) | `VERIFIED_PUBLIC` |
| Y7 | setuptools (backend de construcción) | `>=61` en 0.1.0; `>=77` en 0.2.0/0.2.1 | — | — | <https://pypi.org/project/setuptools/> (200) | `VERIFIED_PUBLIC` |

Python: `>=3.9` declarado; `3.13.5` en antix1 y en las corridas de validación del 31-dic-2026.
Aunque numpy y pandas cambiaron de versión menor, las salidas numéricas de H1′ repetidas con `0.2.1` el 31-dic-2026 son idénticas byte a byte a las de antix1 (5/5 CSV y `resultados.json` salvo `tiempo_s`).

## 6. Repositorios del proyecto

| Referencia | URL | Verificación (31-dic-2026) | Etiqueta |
|---|---|---|---|
| vlbi-pol-audit (público) | <https://github.com/garciaojedajoseignacio/vlbi-pol-audit> | Rama `main`, versión `0.2.3` (mejoras metodológicas de auditoría: agrupación `(bl, stage)`, `--bh-method bonferroni_min`, `--tau-max`/`T`, *type hints* y `--diag-leakage`; cotas UL95 de H1′ inalteradas) | `VERIFIED_PUBLIC` |
| vlbi-pol-viewer (visor) | <https://github.com/garciaojedajoseignacio/vlbi-pol-viewer> | `git ls-remote`: `main` = `6ea5205` | `VERIFIED_PUBLIC` |
| Copia en antix1 `/home/admin/vlbi-pol-audit` | — | **No verificable el 31-dic-2026**: 10.0.0.19 no respondió (dos intentos, "No route to host") | pendiente de comprobar |
