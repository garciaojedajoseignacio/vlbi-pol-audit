# Fuentes y dependencias de vlbi-pol-audit

**Fecha de auditoría:** 31-dic-2026 (hora de Chile).
**Alcance:** dependencias de Python, datos EHT 2017, métodos y papers citados en el código, los docstrings, el README,
`docs/HISTORY.md`, `docs/INFORME_H1prima_resumen.md` y la bibliografía de la Research Note (`/workspace/paper_vlbi_pol/refs.bib`).
**Copia auditada:** `/workspace/vlbi-pol-audit-publish` (clon local del repositorio público, 0.2.0, commit `20f3f8d`,
idéntico a GitHub `main` verificado el 31-dic-2026) y `/workspace/vlbi-pol-audit` (copia de desarrollo 0.1.0, con la
corrida de validación hecha en antix1 el 28-nov-2026). **antix1 no estaba accesible** (ver §6).

## Etiquetas

- `VERIFIED_PUBLIC`: la fuente existe, es pública y se resolvió en vivo el 31-dic-2026 (doi.org, Crossref, DataCite, GitHub o PyPI).
- `MISSING_VERIFIED_SOURCE`: el paquete usa el método, la constante o la referencia sin citar una fuente verificable, o la fuente citada no se pudo verificar.
- `CONTROLLED_ACCESS_PENDING`: la fuente existe pero su acceso requiere autorización o no pudo comprobarse como público.

Resultado: **20 entradas `VERIFIED_PUBLIC`**, **7 `MISSING_VERIFIED_SOURCE`**, **0 `CONTROLLED_ACCESS_PENDING`**.
Los datos del EHT son públicos (licencia ODC-PDDL) y están disponibles en GitHub; no hay datos de acceso controlado.

## 1. Datos observacionales

| # | Referencia | Tipo | DOI / URL | Verificación en vivo (31-dic-2026) | Uso en el paquete | Etiqueta |
|---|---|---|---|---|---|---|
| D1 | EHT Collaboration, *EHT Sagittarius A\* Polarized Data*, producto **2024-D02-01** (2024) | dato | DOI [10.25739/k39c-mh27](https://doi.org/10.25739/k39c-mh27); espejo <https://github.com/eventhorizontelescope/2024-D02-01> | doi.org → `dc.cyverse.org/dataset/eht_sagittarius_a_polarized_data`; DataCite: "EHT Sagittarius A\* Polarized Data". GitHub responde 200, `main` = `91bdfa0`. La página CyVerse no respondió desde el box (sin conexión) | Fuente objetivo Sgr A\*: 8 UVFITS (CASA y HOPS, días 096/097, hi/lo). Los 8 archivos locales coinciden en SHA-256 con las entradas de `runs/validacion_antix1/run_metadata.json` | `VERIFIED_PUBLIC` |
| D2 | EHT Collaboration, *EHT M87 Polarized Data*, producto **2023-D01-01** (2023) | dato | DOI [10.25739/q46m-m857](https://doi.org/10.25739/q46m-m857); espejo <https://github.com/eventhorizontelescope/2023-D01-01> | doi.org → `dc.cyverse.org/dataset/eht_m87_polarized_data`; DataCite: "EHT M87 Polarized Data". GitHub responde 200, `main` = `b713997`, igual al clon local `eht-data/m87-polarized` | Control instrumental M87\*: se usan 16 UVFITS (CASA y HOPS-ALMArot, días 095/096/100/101, hi/lo). Los archivos HOPS `zbl-dtcal+selfcal` se excluyen por defecto (`--exclude-stage zbl`). Los 16 coinciden en SHA-256 con los metadatos de antix1 | `VERIFIED_PUBLIC` |
| D3 | Índice de productos de datos del EHT | dato (índice) | <https://eventhorizontelescope.org/for-astronomers/data> | Respondió **403** a la consulta automática desde el box; no se pudo comprobar el contenido. Los productos sí están accesibles por DOI y GitHub | Citado en el README como índice general | `MISSING_VERIFIED_SOURCE` (solo el índice; no afecta a D1 ni D2) |

Licencia de los datos: `LICENSE.txt` de ambos productos indica **ODC-PDDL 1.0** para los archivos de datos (los scripts, GPLv3).
Los datos no se incluyen en el repositorio (`data/` y `*.uvfits` están en `.gitignore`).

Acceso y calibración, según el README de cada producto: en 2024-D02-01 las ganancias R/L se calibraron suponiendo
Stokes V intrínseco = 0; en 2023-D01-01, CASA supone V = 0 y HOPS usa un ajuste global multi-fuente. Esto respalda
la decisión del paquete de usar solo M87\* HOPS como control.

## 2. Papers citados en el paquete

| # | Referencia | Tipo | DOI | Verificación en vivo | Uso en el paquete | Etiqueta |
|---|---|---|---|---|---|---|
| P1 | EHT Collaboration 2024, ApJL 964, L25 (Sgr A\* Paper VII, polarización) | paper | [10.3847/2041-8213/ad2df0](https://doi.org/10.3847/2041-8213/ad2df0) | doi.org → IOPscience; Crossref: título y revista coinciden | Referencia primaria de D1; citada en README e `INFORME_H1prima_resumen.md` | `VERIFIED_PUBLIC` |
| P2 | EHT Collaboration 2023, ApJL 957, L20 (M87\* Paper IX, polarización circular) | paper | [10.3847/2041-8213/acff70](https://doi.org/10.3847/2041-8213/acff70) | doi.org → IOPscience; Crossref coincide | Referencia primaria de D2; citada en `INFORME_H1prima_resumen.md` | `VERIFIED_PUBLIC` |
| P3 | Goddi et al. 2021, ApJL 910, L14 (propiedades polarimétricas de blancos EHT desde ALMA) | paper | [10.3847/2041-8213/abee6a](https://doi.org/10.3847/2041-8213/abee6a) | doi.org → IOPscience; Crossref coincide | Citada en `INFORME_H1prima_resumen.md` (contexto de polarización) | `VERIFIED_PUBLIC` |
| P4 | Bower et al. 2018, ApJ 868, 101 (polarimetría ALMA de Sgr A\*) | paper | [10.3847/1538-4357/aae983](https://doi.org/10.3847/1538-4357/aae983) | doi.org → IOPscience; Crossref coincide | Citada en `INFORME_H1prima_resumen.md` | `VERIFIED_PUBLIC` |
| P5 | Emami et al. 2021, ApJ 923, 272 (efectos de positrones en imágenes polarizadas) | paper | [10.3847/1538-4357/ac2950](https://doi.org/10.3847/1538-4357/ac2950) | doi.org → IOPscience; Crossref coincide | Citada en `INFORME_H1prima_resumen.md` (lectura física de pares) | `VERIFIED_PUBLIC` |
| P6 | EHT Collaboration 2019, ApJL 875, L1 (M87\* Paper I) | paper | [10.3847/2041-8213/ab0ec7](https://doi.org/10.3847/2041-8213/ab0ec7) | doi.org → IOPscience; Crossref coincide | No citada con DOI en el paquete; respaldo bibliográfico de la masa de M87\* ("EHT 2019/2022" en `estimators.py`) | `VERIFIED_PUBLIC` (paper); ver C2 |
| P7 | EHT Collaboration 2022, ApJL 930, L12 (Sgr A\* Paper I) | paper | [10.3847/2041-8213/ac6674](https://doi.org/10.3847/2041-8213/ac6674) | doi.org → IOPscience; Crossref coincide | No citada con DOI en el paquete; respaldo bibliográfico de la masa de Sgr A\* | `VERIFIED_PUBLIC` (paper); ver C2 |

## 3. Métodos

| # | Método | Tipo | DOI / URL | Verificación | Uso en el paquete | Etiqueta |
|---|---|---|---|---|---|---|
| M1 | Benjamini & Hochberg 1995, JRSS-B 57, 289–300 (control de FDR) | método | [10.1111/j.2517-6161.1995.tb02031.x](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x) | doi.org → academic.oup.com; Crossref coincide | `estimators.bh_fdr`, columna `q_BH` en covarianza cruzada, diagnósticos y control M87\*. El paquete nombra el método pero no da el DOI (sí está en `refs.bib` de la nota) | `VERIFIED_PUBLIC` |
| M2 | Rice, "Mathematical Analysis of Random Noise", Bell Syst. Tech. J. 23 (1944) y 24 (1945) | método | [10.1002/j.1538-7305.1944.tb00874.x](https://doi.org/10.1002/j.1538-7305.1944.tb00874.x), [10.1002/j.1538-7305.1945.tb00453.x](https://doi.org/10.1002/j.1538-7305.1945.tb00453.x) | Ambos resuelven en doi.org → IEEE Xplore; Crossref: "Mathematical Analysis of Random Noise" | "Sesgo de Rice" de \|V\| (README, `estimators.py`, `HISTORY.md`). El paquete no cita el DOI; la atribución es estándar | `VERIFIED_PUBLIC` |
| M3 | Blackburn et al. 2019, ApJ 882, 23 (pipeline EHT-HOPS) | método / pipeline | [10.3847/1538-4357/ab328d](https://doi.org/10.3847/1538-4357/ab328d) | doi.org → IOPscience; Crossref coincide | Describe el pipeline HOPS de los productos usados como control. No citado en el paquete; está en `refs.bib` | `VERIFIED_PUBLIC` |
| M4 | Janssen et al. 2019, A&A 626, A75 (rPICARD, pipeline basado en CASA) | método / pipeline | [10.1051/0004-6361/201935181](https://doi.org/10.1051/0004-6361/201935181) | doi.org → aanda.org; Crossref coincide | Describe el pipeline CASA de los productos. No citado en el paquete; está en `refs.bib` | `VERIFIED_PUBLIC` |
| M5 | Covarianza y función de estructura cruzadas entre sub-bandas hi/lo, libres de sesgo de ruido | método | — | Sin referencia externa en el paquete; se presenta como método propio validado en el informe H1′ (28-nov-2026) y en `tests/test_cross_estimator_null.py` | Núcleo del estimador | `MISSING_VERIFIED_SOURCE` (método propio; no hay paper externo que lo ancle) |
| M6 | Conversión de Faraday V ∝ ν⁻³, factor (229,1/227,1)⁻³ ≈ 0,974 | método / constante | — | El paquete remite al "informe H1′"; no hay DOI | `null_tests.FARADAY_HI_LO = 0.974`, inyección de ráfagas. Comprobado: (229,1/227,1)⁻³ = 0,97404 | `MISSING_VERIFIED_SOURCE` |
| M7 | Formato UVFITS "random groups" y tablas AIPS AN; FITS Standard 4.0 | método / formato | — | El docstring de `fitsio.py` nombra FITS Standard 4.0 y AIPS, sin URL ni DOI | Lector propio sin astropy | `MISSING_VERIFIED_SOURCE` |
| M8 | Informe interno H1′ (*Cotas a la variabilidad de Stokes V en EHT 2017…*, 28-nov-2026) | informe interno | — | Documento interno de Actimbar SpA; el repositorio solo incluye el resumen `docs/INFORME_H1prima_resumen.md` | Origen de los métodos y de las cotas de referencia | `MISSING_VERIFIED_SOURCE` (interno, sin identificador público) |

## 4. Constantes físicas

| # | Constante | Valor en el código | Fuente declarada | Etiqueta |
|---|---|---|---|---|
| C1 | G, M☉, c | 6,67430×10⁻¹¹; 1,98847×10³⁰ kg; 2,99792458×10⁸ m/s | Ninguna en el código | `MISSING_VERIFIED_SOURCE` |
| C2 | Masas de Sgr A\* y M87\* | 4,0×10⁶ M☉; 6,5×10⁹ M☉ | Comentario "EHT 2019/2022", sin DOI. Dan r_g/c = 19,70 s (Sgr A\*) y 32 017 s ≈ 8,9 h (M87\*) | `MISSING_VERIFIED_SOURCE` (los papers P6 y P7 existen y están verificados, pero el código no los enlaza ni indica de qué tabla salen los valores redondeados) |

## 5. Dependencias de Python

`pyproject.toml` declara cotas inferiores, **no versiones fijadas**; no hay `requirements.txt` ni archivo lock.
La columna "registrada" es la versión que quedó en `run_metadata.json` de la corrida de antix1 (28-nov-2026).

| # | Dependencia | Declarada | Registrada en antix1 | Usada al repetir la auditoría (31-dic-2026) | Fuente | Etiqueta |
|---|---|---|---|---|---|---|
| Y1 | numpy | `>=1.22` | 2.5.5 | 2.6.0 | <https://pypi.org/project/numpy/> (200) | `VERIFIED_PUBLIC` |
| Y2 | scipy | `>=1.8` | 1.18.1 | 1.18.1 | <https://pypi.org/project/scipy/> (200) | `VERIFIED_PUBLIC` |
| Y3 | pandas | `>=1.4` | 3.1.1 | 3.1.2 | <https://pypi.org/project/pandas/> (200) | `VERIFIED_PUBLIC` |
| Y4 | matplotlib | `>=3.5` | 3.11.2 | 3.11.2 | <https://pypi.org/project/matplotlib/> (200) | `VERIFIED_PUBLIC` |
| Y5 | pytest (extra `test`) | `>=7` | 9.2.0 (`runs/install.log`) | 9.2.0 | <https://pypi.org/project/pytest/> (200) | `VERIFIED_PUBLIC` |
| Y6 | astropy (extra opcional, solo contraste del lector) | `>=5` | no instalado en antix1 (test omitido) | 8.0.3 | <https://pypi.org/project/astropy/> (200) | `VERIFIED_PUBLIC` |
| Y7 | setuptools (backend de construcción) | `>=61` en 0.1.0; `>=77` en 0.2.0 | — | — | <https://pypi.org/project/setuptools/> (200) | `VERIFIED_PUBLIC` |

Python: `>=3.9` declarado; 3.13.5 en antix1 y en la repetición del 31-dic-2026.
Aunque numpy y pandas cambiaron de versión, las salidas numéricas repetidas el 31-dic-2026 son idénticas byte a byte
a las de antix1 (cotas, covarianza cruzada, función de estructura, inyección y diagnósticos).

## 6. Repositorios del proyecto

| Referencia | URL | Verificación | Etiqueta |
|---|---|---|---|
| vlbi-pol-audit (público) | <https://github.com/garciaojedajoseignacio/vlbi-pol-audit> | `git ls-remote`: `HEAD`/`main` = `20f3f8d842ae1268f14175f3f5d4e6c10ada381d`; sin tags ni releases. Árbol de GitHub idéntico al clon local de publicación (33/33 archivos) | `VERIFIED_PUBLIC` |
| vlbi-pol-viewer (visor) | <https://github.com/garciaojedajoseignacio/vlbi-pol-viewer> | `git ls-remote`: `main` = `6ea5205` | `VERIFIED_PUBLIC` |
| Copia en antix1 `/home/admin/vlbi-pol-audit` | — | **No verificable hoy**: 10.0.0.19 no respondió (dos intentos, "No route to host") | pendiente de comprobar |

## 7. Nota sobre la Research Note

`refs.bib` de `/workspace/paper_vlbi_pol` contiene 36 entradas y declara haber sido verificado contra Crossref,
DataCite y arXiv el 29-nov-2026. Aquí solo se reverificaron en vivo las entradas relacionadas con el paquete
(P1–P7, M1–M4 y D1–D2). Las demás (Schwinger, Wald, Blandford–Znajek, gaps magnetosféricos, etc.) pertenecen al
marco teórico de la hipótesis descartada y no se usan en el código.
