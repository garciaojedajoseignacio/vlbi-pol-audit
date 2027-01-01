# vlbi-pol-audit

[![licencia MIT](https://img.shields.io/badge/licencia-MIT-blue.svg)](LICENSE)
![python](https://img.shields.io/badge/python-3.13%20probado-blue)

Herramienta reproducible para **auditar la polarización circular (Stokes V con signo) en datos VLBI/EHT**.
Mide la *variabilidad* de la fracción circular neta v_net con un estimador **libre de sesgo de ruido**
(covarianza y función de estructura cruzadas entre las sub-bandas independientes de 227 y 229 GHz), la compara con
una fuente de control instrumental (M87\*), cuantifica la sensibilidad con inyección y recuperación de ráfagas, y
produce **cotas superiores** con todos los metadatos necesarios para reproducirlas (semilla, SHA-256 de las entradas,
versión y commit).

- Resultado de referencia con los datos públicos EHT 2017: **no hay detección**. La rms de δv_net de Sgr A\* en
  escalas de r_g/c (τ = 10–120 s) es **< 0,035–0,044 %** (95 %, combinada) y **< 0,17 %** en el caso conservador;
  Sgr A\* no supera al control M87\* en ninguna escala.
- **Historia del proyecto** (de una hipótesis inicial descartada a esta herramienta): [`docs/HISTORY.md`](docs/HISTORY.md).
- **Resumen del informe científico H1′**: [`docs/INFORME_H1prima_resumen.md`](docs/INFORME_H1prima_resumen.md).
- **Visor gráfico** de las corridas (HTML estático, sin dependencias):
  [garciaojedajoseignacio/vlbi-pol-viewer](https://github.com/garciaojedajoseignacio/vlbi-pol-viewer).
- **Artículo metodológico (inglés, LaTeX):** [`paper/en/main.pdf`](paper/en/main.pdf) (`main.tex`, figuras y metadatos arXiv en [`paper/en/`](paper/en/)).
- Cambios por versión: [`CHANGELOG.md`](CHANGELOG.md).

## Estado y estructura del repositorio (`v0.2.4`)

- **Versión actual:** `0.2.4` (rama `main`). v0.2.4 está publicada en https://github.com/garciaojedajoseignacio/vlbi-pol-audit con el tag [`v0.2.4`](https://github.com/garciaojedajoseignacio/vlbi-pol-audit/tree/v0.2.4). Mantiene las mejoras metodológicas de `0.2.3`: agrupación por `(bl, stage)` en función de estructura e inyección, corrección `--bh-method bonferroni_min` en BH-FDR sobre `(p_perm, p_flip)` (con `--bh-method min_uncorrected` para reproducir los resultados de `v0.2.2`/H1′; en 0.2.4 solo varía además el orden de filas de `inventario.csv` en H1′), propagación de `--tau-max` y `T = t.max() - t.min()`, *type hints* en la API pública y diagnóstico opcional de fuga $Q,U \to V$ (`--diag-leakage`). `0.2.4` reutiliza las marcas de artefactos, muestra en las figuras el control y los pipelines reales de la corrida y ordena `inventario.csv` por nombre base de archivo.
- **Pruebas:** `63/63` pasando con datos reales (`VPA_DATA`) y `astropy` (cobertura `95 %`, CI en GitHub Actions).
- **Reproducción de H1′:** cotas UL95 idénticas byte a byte frente a `validation/validacion_box/` (UL95 combinada `0,0350–0,0438 %`, conservadora `0,1723 %`, `29 937` pares `hi/lo`, `68 503` registros, `24/24` SHA-256); con `--bh-method min_uncorrected`, 4/5 CSV coinciden byte a byte y `inventario.csv` contiene las mismas filas ordenadas por nombre base (con el defecto `bonferroni_min` cambia además la columna `q_BH` de `covarianza_cruzada.csv`, desde `0.2.3`).

| Ruta | Contenido |
|---|---|
| [`paper/articulo_cotas_stokes_v_v021.md`](paper/articulo_cotas_stokes_v_v021.md) | Borrador completo del artículo metodológico de cotas (`v0.2.1`), con cifras reales, DOIs verificados y apéndices SHA-256 |
| [`paper/en/`](paper/en/) | Manuscrito metodológico en inglés listo para arXiv: `main.tex` / `main.pdf`, `references.bib`, `arxiv_metadata.txt`, traducción Markdown histórica de `v0.2.1` y 8 figuras PNG (`sgra_m87_*`, `m87_hops_*`) |
| [`docs/FUENTES.md`](docs/FUENTES.md) | Auditoría de fuentes y dependencias (36 entradas: 32 `VERIFIED_PUBLIC`, 4 `MISSING_VERIFIED_SOURCE`) |
| [`docs/HISTORY.md`](docs/HISTORY.md) | Historia metodológica del proyecto e historial de versiones (`0.1.0`, `0.2.0`, `0.2.1`, `0.2.2`, `0.2.3`, `0.2.4`) |
| [`docs/INFORME_H1prima_resumen.md`](docs/INFORME_H1prima_resumen.md) | Resumen ejecutivo de resultados H1′ y nota de reproducción en `v0.2.1` |
| [`docs/AUDITORIA_0.2.0_20261231.md`](docs/AUDITORIA_0.2.0_20261231.md) | Auditoría científica y de software de `0.2.0` (con nota de resolución de las 3 críticas en `0.2.1`) |
| [`docs/AUDITORIA_CALIBRADORES_2017.md`](docs/AUDITORIA_CALIBRADORES_2017.md) | Informe de auditoría de calibradores EHT 2017 (3C 279 y OJ 287) y referencia instrumental M87\* HOPS |
| [`validation/validacion_box/`](validation/validacion_box/) | Salidas de referencia H1′ (5 CSV, `resultados.json` y `run_metadata.json` con 24 SHA-256) |
| [`resultados_calibradores_2017/referencia_m87_hops/`](resultados_calibradores_2017/referencia_m87_hops/) | Corrida de referencia instrumental M87\* HOPS en `v0.2.1` (CSV, JSON, `series_hi_lo.csv`, 4 figuras PNG y `run_metadata.json` con 8 SHA-256) |
| [`pendientes/REDUCCION_L1_CALIBRADORES_2017.md`](pendientes/REDUCCION_L1_CALIBRADORES_2017.md) | Plan de reducción de datos L1 (`10.25739/kat4-na03`) para 3C 279 y OJ 287 con requisitos de hardware |
| [`src/vlbi_pol_audit/`](src/vlbi_pol_audit/) y [`tests/`](tests/) | Código fuente del paquete y suite de pruebas `pytest` |

## Contenido

1. [Requisitos](#requisitos)
2. [Instalación paso a paso](#instalación-paso-a-paso)
3. [Datos públicos EHT 2017](#datos-públicos-eht-2017)
4. [Uso de la línea de comandos](#uso-de-la-línea-de-comandos)
5. [Pruebas](#pruebas)
6. [Resultados que produce y dónde quedan](#resultados-que-produce-y-dónde-quedan)
7. [Visualizar una corrida](#visualizar-una-corrida)
8. [Qué afirma y qué no](#qué-afirma-y-qué-no)
9. [Fundamentos](#fundamentos)
10. [Limitaciones](#limitaciones)

## Requisitos

| | |
|---|---|
| Sistema | Linux (probado en Debian 13 y antiX Linux); debería funcionar en macOS/Windows con Python, sin probar |
| Python | **≥ 3.9** declarado; **probado con Python 3.13.5** |
| Dependencias | numpy, scipy, pandas, matplotlib (probado con numpy 2.5, scipy 1.18, pandas 3.1, matplotlib 3.11). Para pruebas: pytest. Opcional: astropy (solo para contrastar el lector UVFITS propio) |
| RAM | ~**250 MB** de pico en la auditoría completa de los 24 UVFITS públicos (funciona en un equipo de 1,8 GB) |
| Disco | ~**420 MB** el entorno virtual; ~20 MB los datos públicos; ~2–6 MB cada corrida |
| CPU / tiempo | la auditoría completa tarda ~20 s en un equipo de escritorio y ~2 min en un portátil antiguo de 2 núcleos |

No requiere astropy, CASA ni eht-imaging: los UVFITS se leen con un lector FITS mínimo propio (`fitsio.py`).

## Instalación paso a paso

```bash
# 1. Clonar el repositorio
git clone https://github.com/garciaojedajoseignacio/vlbi-pol-audit.git
cd vlbi-pol-audit

# 2. Crear y activar un entorno virtual
python3 -m venv .venv
source .venv/bin/activate            # en Windows: .venv\Scripts\activate

# 3. Instalar en modo editable, con las dependencias de prueba
python -m pip install --upgrade pip
pip install -e ".[test]"              # opcional: pip install -e ".[test,astropy]"

# 4. Comprobar la instalación
vlbi-pol-audit --version
pytest                                # ver "Pruebas"
vlbi-pol-audit selftest --out runs/selftest
python examples/synthetic_example.py  # ejemplo con datos sintéticos, sin UVFITS
```

Si su distribución no trae `venv` (Debian/Ubuntu/antiX): `sudo apt install python3-venv`.

## Datos públicos EHT 2017

Los datos **no** se incluyen en el repositorio. Se usan dos productos públicos de la colaboración EHT, cada uno con
bandas hi/lo y pipelines CASA y HOPS (UVFITS de 10 s):

| Producto | Fuente | Archivos | Repositorio | DOI |
|---|---|---|---|---|
| `2024-D02-01` | Sgr A\* polarimétrico, 6–7 abr 2017 | 8 UVFITS (~7 MB) | <https://github.com/eventhorizontelescope/2024-D02-01> | [10.25739/k39c-mh27](https://doi.org/10.25739/k39c-mh27) |
| `2023-D01-01` | M87\* polarimétrico, 5, 6, 10, 11 abr 2017 | 24 UVFITS (~12 MB) | <https://github.com/eventhorizontelescope/2023-D01-01> | [10.25739/q46m-m857](https://doi.org/10.25739/q46m-m857) |

Índice general de productos: <https://eventhorizontelescope.org/for-astronomers/data>. Respete la licencia y las
citas indicadas en el README de cada producto (EHT Collaboration 2024, ApJL 964, L25; EHT Collaboration 2023,
ApJL 957, L20).

```bash
# dentro de vlbi-pol-audit/ (la carpeta data/ está en .gitignore)
git clone --depth 1 https://github.com/eventhorizontelescope/2024-D02-01.git data/2024-D02-01
git clone --depth 1 https://github.com/eventhorizontelescope/2023-D01-01.git data/2023-D01-01
```

## Uso de la línea de comandos

```bash
# auditoría completa: Sgr A* como objetivo y M87* (HOPS) como control
vlbi-pol-audit -v audit --data data/2024-D02-01 data/2023-D01-01 --out runs/eht2017

# además, exportar la serie por visibilidad para el visor (opcional)
vlbi-pol-audit audit --data data --out runs/eht2017_series --export-series

# reproducir el emparejamiento hi/lo exacto del informe H1' (solo para comparación)
vlbi-pol-audit audit --data data --out runs/legacy --pairing legacy_round

# autoverificación sintética (sin datos, segundos)
vlbi-pol-audit selftest --out runs/selftest
```

`--data` acepta una o más carpetas y busca `*.uvfits` de forma recursiva (incluyendo nombres de calibradores con `-` y `+`,
p. ej. `J1924-2914`, `0851+202`); las copias idénticas se descartan por SHA-256 y se registran en `run_metadata.json`.
Con `--sf-class intra|corta|larga` (por defecto `intra`) se puede elegir la clase de baseline para la función de estructura
e inyección cuando un calibrador no tenga pares intra-sitio (`AA-AP`). Por defecto se excluye la etapa HOPS `zbl` de M87\*
(`--exclude-stage zbl`). La auditoría también acepta CSV por visibilidad (`--csv`) con las columnas
`source, band (hi|lo), jd, st1, st2, u, v, I_re, I_im, V_re, V_im, sigma_I` (opcionales: `sigma_V, el1, el2, pipeline,
stage, doy, scan, file, freq_GHz`); **V debe venir con signo** (se rechaza un CSV con |V|).

Ayuda completa (salida real de la versión 0.2.0):

```text
$ vlbi-pol-audit -h
usage: vlbi-pol-audit [-h] [--version] [-v] {audit,selftest} ...

Auditoría de Stokes V con signo (VLBI/EHT).

positional arguments:
  {audit,selftest}
    audit           auditoría completa sobre UVFITS (y/o CSV)
    selftest        autoverificación sintética (sin datos)

options:
  -h, --help        show this help message and exit
  --version         show program's version number and exit
  -v, --verbose     registro detallado (INFO) del progreso

Ejemplos:
  vlbi-pol-audit selftest --out runs/selftest
  vlbi-pol-audit -v audit --data 2024-D02-01 2023-D01-01 --out runs/eht2017
Ayuda de cada subcomando: vlbi-pol-audit audit -h

$ vlbi-pol-audit audit -h
usage: vlbi-pol-audit audit [-h] [--data DATA [DATA ...]] [--csv [CSV ...]] --out OUT [--seed SEED]
                            [--target TARGET] [--control CONTROL]
                            [--control-pipelines CONTROL_PIPELINES [CONTROL_PIPELINES ...]]
                            [--exclude-stage EXCLUDE_STAGE] [--snr-min SNR_MIN] [--nperm NPERM]
                            [--nsim NSIM] [--nnull NNULL] [--ninj NINJ] [--tau-max TAU_MAX]
                            [--el-min EL_MIN] [--snr-drop-frac SNR_DROP_FRAC] [--skip-injection]
                            [--skip-crosscov] [--no-plots] [--pairing {nearest,legacy_round}]
                            [--export-series] [--series-max-per-group SERIES_MAX_PER_GROUP]

options:
  -h, --help            show this help message and exit
  --data DATA [DATA ...]
                        directorios donde buscar *.uvfits (recursivo, deduplicado)
  --csv [CSV ...]       CSV por visibilidad con V con signo (ver README)
  --out OUT             carpeta de salida de la corrida (se crea si no existe)
  --seed SEED           semilla maestra de todas las pruebas Monte Carlo (def. 20261128)
  --target TARGET       fuente objetivo según el nombre del UVFITS (def. SGRA)
  --control CONTROL     fuente de control instrumental (def. M87)
  --control-pipelines CONTROL_PIPELINES [CONTROL_PIPELINES ...]
                        pipelines del control (def. hops)
  --exclude-stage EXCLUDE_STAGE
                        regex de etapas a excluir ('' para ninguna)
  --snr-min SNR_MIN     corte de calidad sobre S/N de Stokes I (nunca sobre V; def. 10)
  --nperm NPERM         permutaciones/inversiones del nulo de covarianza cruzada (def. 2000)
  --nsim NSIM           realizaciones del nulo de la función de estructura (def. 500)
  --nnull NNULL         realizaciones del nulo de ráfagas (def. 300)
  --ninj NINJ           inyecciones por amplitud/duración/tasa (def. 60)
  --tau-max TAU_MAX     tau máx [s] para el resumen en escalas de r_g/c
  --el-min EL_MIN       umbral de baja elevación [grados] para diagnósticos (def. 15)
  --snr-drop-frac SNR_DROP_FRAC
                        caída relativa de S/N_I que marca artefacto (def. 0.5)
  --skip-injection      omitir inyección/recuperación de ráfagas
  --skip-crosscov       omitir la covarianza cruzada por grupo
  --no-plots            no generar figuras PNG
  --pairing {nearest,legacy_round}
                        emparejamiento hi/lo: 'nearest' (recomendado) o 'legacy_round' (reproduce el informe
                        H1')
  --export-series       exporta además series_hi_lo.csv (Re(V/I) con signo por visibilidad, pares hi/lo)
                        para el visor
  --series-max-per-group SERIES_MAX_PER_GROUP
                        diezmado determinista de series_hi_lo.csv por (fuente, día, pipeline, clase); 0 =
                        sin diezmar

$ vlbi-pol-audit selftest -h
usage: vlbi-pol-audit selftest [-h] --out OUT [--seed SEED] [--n-seeds N_SEEDS]

options:
  -h, --help         show this help message and exit
  --out OUT          carpeta de salida (selftest.json + run_metadata.json)
  --seed SEED        semilla (def. 20261128)
  --n-seeds N_SEEDS  número de pistas sintéticas del nulo V=0 (def. 200)
```

Ejemplos listos para ejecutar: `examples/synthetic_example.py` (nulo V = 0, función de estructura cruzada y
recuperación de una ráfaga con datos sintéticos) y `examples/cli_example.sh` (selftest + auditoría completa; usa
`DATA=data` por defecto).

## Pruebas

```bash
pytest                                  # 23 pasan y 1 se omite (no encuentra UVFITS reales)
VPA_DATA=data pytest                    # además lee un UVFITS real; sin astropy se informa "23 passed, 1 skipped"
                                        # (solo se omite el contraste con astropy)
pip install -e ".[test,astropy]" && VPA_DATA=data pytest   # 24 pasan
```

Las pruebas cubren: convergencia a cero sin sesgo positivo del estimador cruzado con ruido puro (V = 0, 300
semillas), inyección y recuperación de ráfagas (amplitud ±20 %, duración ±20 s), detección de artefactos de baja
elevación y caídas de S/N_I, lectura/validación de UVFITS y CSV, la CLI (`run_metadata.json` se escribe también si
la corrida falla) y la exportación opcional `--export-series`.

## Resultados que produce y dónde quedan

Todo queda en la carpeta indicada con `--out` (por ejemplo `runs/eht2017/`; `runs/` está en `.gitignore`):

```text
runs/eht2017/
├── run_metadata.json               siempre (también si falla): fecha, host, plataforma, comando, parámetros, semilla,
│                                   ruta + SHA-256 + tamaño de cada entrada, duplicados descartados, versión del
│                                   paquete, commit git (y si el árbol tenía cambios), versiones de dependencias, estado
├── resultados.json                 resumen: diagnósticos, n de pares hi/lo, covarianza cruzada, cotas (combinada,
│                                   por conjunto, conservadora, tabla en escalas de r_g/c) e inyección (A95)
├── cotas_objetivo_vs_control.csv   por bin de τ: D_x objetivo y control, rms, UL95, z, p unilateral, q_BH
├── funcion_estructura_cruzada.csv  D_x(τ) por fuente × día × pipeline × componente (Re/Im), nulo y UL95
├── covarianza_cruzada.csv          C_x hi×lo por grupo, régimen (intra-scan / entre scans), p de permutación e
│                                   inversión de signo, q_BH
├── inyeccion_rafagas.csv           fracción de detección por duración, tasa y amplitud; umbral y p del observado
├── medias_por_scan.csv             Re/Im(V/I) con signo por scan, banda y clase de baseline; elevación, S/N_I, estaciones
├── medias_por_archivo_clase.csv    v_net por archivo y clase (intra-sitio, corta, larga) con χ²ν
├── diag_elevacion.csv              correlación V–elevación por archivo
├── diag_estaciones_por_scan.csv    estaciones presentes/faltantes por scan
├── diag_estaciones_vs_v.csv        correlación V–número de estaciones
├── diag_artefactos.csv             asociación de V con baja elevación y caídas de S/N_I
├── diag_intra_vs_larga.csv         diferencia intra-sitio − líneas largas por archivo
├── inventario.csv                  visibilidades leídas y aceptadas, estaciones y scans por archivo (ordenado por nombre base)
├── series_hi_lo.csv                (solo con --export-series) pares hi/lo por visibilidad con V/I con signo
└── figuras/
    ├── vnet_por_scan.png           v_net por scan
    ├── sf_cruzada_y_cotas.png      funciones de estructura cruzadas y cotas vs τ
    ├── calidad.png                 diagnósticos de calidad
    └── inyeccion_rafagas.png       curvas de inyección y recuperación
```

`git.dirty` en `run_metadata.json` es `true` si el clon tiene cambios o archivos no versionados fuera de las carpetas
ignoradas (`runs/`, `data/`, `.venv/`); para una corrida citable, ejecútela desde un clon limpio.

La CLI imprime al final un resumen JSON con la carpeta de salida, las cotas y los A95. `selftest` escribe
`selftest.json` y `run_metadata.json`.

`validation/validacion_box/` contiene el resumen de la corrida de validación sobre los 24 UVFITS públicos (rutas
reemplazadas por `<DATA>` y host anonimizado; SHA-256 intactos para verificar que se usan los mismos archivos).
Resultado (τ = 10–120 s ≈ 0,5–6 r_g/c de Sgr A\*): cota 95 % a la rms de δv_net **0,035–0,044 % combinada**,
0,039–0,172 % por conjunto, **< 0,17 % conservadora**; Sgr A\* nunca supera al control M87\* HOPS
(q_BH ≥ 0,39 en las 11 escalas de 10 s a 10 h, z ≤ 1,8; q_BH = 0,98 en τ ≤ 120 s). Una segunda corrida en otra máquina, con las mismas entradas
por SHA-256, dio resultados idénticos bit a bit.

## Visualizar una corrida

El visor [**vlbi-pol-viewer**](https://github.com/garciaojedajoseignacio/vlbi-pol-viewer) muestra cualquier carpeta
de salida (resumen y veredicto, series temporales de V/I con signo con elevación y S/N_I, hi vs lo, objetivo vs
control, inyección y figuras) sin reprocesar los UVFITS. Usa solo la biblioteca estándar de Python y un navegador:

```bash
pip install git+https://github.com/garciaojedajoseignacio/vlbi-pol-viewer.git
vlbi-pol-viewer build runs/eht2017 -o sitio_eht2017
firefox sitio_eht2017/index.html
```

## Qué afirma y qué no

- El estimador de varianza cruzada entre sub-bandas es libre de sesgo de ruido (ver Fundamentos y `tests/`).
- Las cifras son **cotas superiores** a la variabilidad de v_net que sobrevive a la calibración; ningún resultado de
  esta herramienta es una detección de pares, gaps ni de la hipótesis H1′.
- **El v_net absoluto no es medible de forma fiable** con los productos públicos EHT 2017 por sistemáticos de
  calibración R/L (el signo cambia entre sub-bandas en 13 de 16 pares). Solo la *variabilidad* dentro de un mismo
  conjunto es accesible, y con un piso instrumental (M87\*).
- Con 227/229 GHz no hay palanca espectral para probar la dependencia λ³; los productos no incluyen calibradores
  (3C 279, OJ 287) para una prueba nula externa; episodios de gaps incoherentes entre muchas celdas no quedan acotados.
- Detalles y contexto: [`docs/HISTORY.md`](docs/HISTORY.md).

## Fundamentos

### Re(V/I) con signo
Con RR, LL calibrados: I = (RR+LL)/2, V = (RR−LL)/2. Para una fuente con fracción circular v
uniforme, V_ij = v·I_ij en toda baseline, y

  r = Re(V/I) = Re(V I\*)/|I|²,  σ_r ≈ σ_V/|I|.

Si |I|/σ_I ≫ 1, E[r] = v **sin sesgo**: el ruido de V entra linealmente y con media cero. En cambio
E[|V|] > 0 aun con V = 0 (sesgo de Rice, ≈ σ√(π/2)), y un corte por S/N de V selecciona fluctuaciones
positivas de |V|. Por eso el corte de calidad se aplica **solo sobre S/N de I** (por defecto > 10).
Im(V/I) es un control: para V ∝ I debe ser ~0 (es sensible a la fase R−L).

En baselines **intra-sitio** (ALMA–APEX, SMA–JCMT; |uv| ~ 10⁶ λ) la fuente no está resuelta y r = v_net.
En baselines largas r mezcla estructura V resuelta y offsets por estación (`diag_intra_vs_larga.csv`).

### Covarianza cruzada hi×lo (libre de sesgo de ruido)
Las sub-bandas hi (229,1 GHz) y lo (227,1 GHz) son bandas disjuntas de 2 GHz con ruido térmico
independiente. Modelo por registro k:

  a_k = s_k + c_k + n_k,   b_k = s′_k + c′_k + m_k,

con s la señal del cielo, c el sistemático común (ganancias R/L, D-terms), n, m ruido independiente
(E[n m] = 0). Entonces

  C_x = Σ w a b / Σ w  ⇒  E[C_x] = Cov(s+c, s′+c′),

**sin término de ruido**: no hay que restar σ² (a diferencia de la varianza auto-banda, E[Var a] = Var(s+c) + σ²).
La conversión de Faraday escala (229/227)⁻³ ≈ 0,974: s′ ≈ s. Pesos w = 1/(σ_a σ_b). Regímenes:
`intra_scan` (residuos respecto de la media del scan: 10 s–~10 min) y `entre_scans` (medias por scan: ~10 min–horas).
Nulos: permutación de b (destruye el orden temporal) e inversión aleatoria de signo por scan de a.

### Función de estructura cruzada

  D_x(τ) = ⟨(a_j − a_i)(b_j − b_i)⟩ / 2,  |t_j − t_i| ∈ bin de τ.

E[D_x(τ)] es la varianza estructural compartida a la escala τ; el ruido no contribuye. Para una señal
estacionaria y τ mayor que su tiempo de correlación, D_x → σ_s², así que √D_x es la amplitud rms de δv_net.
Bins por defecto: 10, 30, 60, 120, 300 … 38 400 s (r_g/c de Sgr A\* = 19,7 s para 4,0×10⁶ M☉; P_ISCO(a=0) ≈ 30 min).
Nulo: inversión de signo por scan (500 realizaciones) ⇒ sd por bin y p unilateral.

### Cotas
Cota unilateral 95 % a la amplitud rms:

  A_95 = √( max(D, 0) + 1,645·sd_nulo ).

- **Combinada**: D y su error combinados 1/sd² entre conjuntos (días × pipelines).
- **Conservadora**: la peor cota de un conjunto individual.
- **En exceso del control**: con D − D_M87 y error en cuadratura.
El resumen "en escalas de r_g/c" usa τ ≤ 120 s (≈0,5–6 r_g/c).

### Control instrumental (M87\*)
r_g/c(M87\*) ≈ 9 h: a τ ≪ 9 h H1′ no predice variabilidad intrínseca, así que D_x de M87\* mide el piso
instrumental compartido entre bandas. Se usa **solo HOPS** por defecto (en CASA de M87\* la calibración R/L
fuerza V ≈ 0 y subestimaría el piso). Prueba: z = (D_SgrA − D_M87)/√(e₁² + e₂²), unilateral, con BH-FDR.

### Inyección y recuperación de ráfagas
Ráfagas cuadradas (duración 20 s y 60 s ≈ 1 y 3 r_g/c), idénticas en ambas bandas (× 0,974), proceso de
Poisson (2 y 10 por hora), sumadas a los **residuos reales**. Estadístico: D_x en τ = 10–120 s; umbral: p95 del
nulo por inversión de signo de los datos sin inyección. A_95 = amplitud mínima detectada en ≥ 95 % de las
inyecciones. Si los datos sin inyección ya superan el umbral (p. ej. Sgr A\* día 097), A_95 no es informativo y se
marca (`umbral_superado_sin_inyeccion`). `recover_burst` estima t₀, duración y amplitud de una ráfaga aislada
por filtro adaptado, con la amplitud cruzada sign·√(A_hi A_lo).

### Semillas
Cada prueba Monte Carlo usa un generador `SeedSequence([seed, crc32(clave)])` (clave = tipo de prueba, fuente,
día, pipeline, componente): el resultado no depende del orden de ejecución ni de qué subconjuntos se corran.

## Emparejamiento hi/lo: diferencia con el informe H1′

El informe emparejaba hi/lo con `round(jd·86400/10)`. Las marcas de tiempo EHT 2017 caen en x5,000 s (±1 ms),
justo en el borde del redondeo: registros vecinos colisionaban en el mismo "tick" y el join generaba productos
cruzados (pares separados 10 s contados varias veces) y perdía pares legítimos. El paquete empareja por
**vecino más cercano, uno a uno, con tolerancia ±5 s** (`--pairing nearest`, por defecto). `--pairing legacy_round`
reproduce el informe (mismos n_pares y D_x a 10⁻⁵ relativo). Las cotas cambian ~10 % y siguen en el rango 0,03–0,17 %.

## Limitaciones

- Solo productos de 1 IF × 1 canal × 4 Stokes (RR, LL, RL, LR), como los UVFITS públicos EHT 2017.
- No separa estructura V resuelta de fugas de D-terms (requiere modelo de imagen); por eso las cotas usan solo
  baselines intra-sitio.
- La calibración R/L de los pipelines (que supone V = 0 en el ajuste) puede atenuar variaciones lentas: las cotas a
  τ ≳ 1 h son menos fiables que a τ ~ r_g/c.
- El nulo por inversión de signo trata cada scan como independiente; residuos con ruido rojo instrumental entre scans
  hacen el p-valor optimista. M87\* como control mitiga esto, pero no lo elimina.
- La traducción a carga de pares (f·ε < A_95/|v̄|) depende de un modelo de juguete y de supuestos de coherencia
  (ver informe H1′ §3.6); no forma parte del núcleo.
- `recover_burst` supone una sola ráfaga cuadrada contenida en tiempo observado (no en huecos entre scans).

## Cómo citar

Si usa esta herramienta, cite el repositorio (versión y commit, que quedan en `run_metadata.json`) y los productos de
datos EHT originales con sus DOI.

## Licencia

MIT (ver [`LICENSE`](LICENSE)).
