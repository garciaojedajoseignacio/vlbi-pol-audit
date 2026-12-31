# Auditoría científica y de software: `vlbi-pol-audit` v0.2.0

**Fecha:** 31 de diciembre de 2026 (hora de Chile, UTC-3)  
**Repositorio auditado:** <https://github.com/garciaojedajoseignacio/vlbi-pol-audit> (commit `20f3f8d842ae1268f14175f3f5d4e6c10ada381d`, rama `main`, versión declarada `0.2.0` en `src/vlbi_pol_audit/__init__.py:11`)  
**Copia auditada:** clon local de publicación `/workspace/vlbi-pol-audit-publish` (33/33 archivos idénticos a GitHub `main`).  
**Conectividad con `antix1` (10.0.0.19):** no respondió en la comprobación única con `ConnectTimeout=15` (`ssh: connect to host 10.0.0.19 port 22: No route to host`). En consecuencia, la auditoría se realizó sobre las copias locales y el estado verificado de GitHub, sin acceso a `/home/admin/vlbi-pol-audit` en `antix1`.  
**Política de cambios:** no se encontró ningún bug crítico en el estimador ni en los resultados publicados de H1′, por lo que **no se modificó código fuente, tests, versión, README ni el repositorio en GitHub**.

> **Nota de actualización (v0.2.1, 31-dic-2026):** Las tres recomendaciones críticas identificadas en este informe (blindaje ante ausencia de baselines intra-sitio/grupos vacíos y parámetro `--sf-class`; generalización de `read_uvfits` por `CTYPEk` y `NAME_RE` con `-`/`+` más aviso por archivos descartados o multicanal; y guardias de grados de libertad en `intra_scan` más manejo de pocos scans en el nulo de inversión de signo) fueron implementadas y verificadas en la versión `0.2.1`, manteniendo reproducción byte a byte de las cotas de H1′. Los hallazgos originales de la auditoría de `0.2.0` se conservan sin modificaciones abajo.

---

## 1. Resumen ejecutivo

`vlbi-pol-audit` 0.2.0 es un paquete Python compacto (~988 sentencias ejecutables en 10 módulos), bien modularizado y metodológicamente honesto para auditar variabilidad de polarización circular (Stokes $V$ con signo) en productos UVFITS del EHT 2017 (Sgr A* y M87*). Su núcleo científico —la razón con signo $\mathrm{Re}(V/I)$, la covarianza cruzada $C_\times$ y la función de estructura cruzada $D_\times(\tau)$ entre sub-bandas disjuntas (`hi` $\approx 229{,}1$ GHz y `lo` $\approx 227{,}1$ GHz), el control instrumental con M87* HOPS y las pruebas de inyección-recuperación de ráfagas— está correctamente formulado y libre de sesgo térmico bajo ruido independiente entre sub-bandas.

La reproducibilidad de la versión 0.2.0 es sobresaliente: la corrida completa sobre los 24 UVFITS públicos del EHT 2017 reproduce **byte a byte** los cinco archivos CSV de `validation/validacion_box/`, el contenido completo de `resultados.json` (salvo `tiempo_s`: 19,1 s frente a 16,2 s) y los 24/24 hashes SHA-256 en `run_metadata.json`, incluso al pasar de `numpy 2.5.5 / pandas 3.1.1` (antix1) a `numpy 2.6.0 / pandas 3.1.2` (box actual). La suite de pruebas pasa al 100 % (**24/24** con UVFITS reales y `astropy`; **23 pasan, 1 omitida** sin datos).

Sin embargo, la auditoría detectó **brechas concretas que impiden calificar la 0.2.0 como lista sin ajustes para auditar calibradores EHT 2017 (3C 279 y OJ 287)**:
1. **Cobertura de pruebas desigual (68 % global):** `audit.py` tiene solo **21 %** de cobertura y `plots.py` **0 %**; el pipeline integrado (`audit.run`), el régimen `entre_scans`, `summarize_bounds`, `reference_control`, `baseline_class_summary` y `discover_uvfits` no están cubiertos por `pytest`.
2. **Rigidez del lector UVFITS y fallos ante grupos vacíos:** `read_uvfits` (`io.py:168-171`) exige exactamente 1 IF × 1 canal × 4 Stokes y lee ejes por índice fijo (`CRVAL4/6/7`), `NAME_RE` (`io.py:34-35`) descarta silenciosamente nombres con `-` o `+`, y la ausencia de baselines intra-sitio (`AA-AP`) provoca un fallo fatal (`AttributeError` en `estimators.py:194` y `StopIteration` en `audit.py:194`).
3. **Aspectos metodológicos finos:** el nulo por inversión de signo por scan se degenera cuando hay pocos scans ($2^{N_{\text{scan}}}$, típico en calibradores y ya visible en M87* días 095/100 con 5–6 scans); la función de estructura cruzada no pondera por $1/(\sigma_a \sigma_b)$ y agrupa sin separar por baseline ni `stage` (`audit.py:149`); `bh_fdr` se aplica a `min(p_perm, p_flip)` sin corrección (`audit.py:139`); y falta la guardia de $<5$ grados de libertad en `intra_scan` (`estimators.py:70-78`).

**Veredicto de madurez:** `0.2.0` califica como **base auditada estable para reproducir y extender el análisis Sgr A* vs M87* (EHT 2017)**, pero **requiere una iteración menor de endurecimiento (p. ej. 0.2.1 o 0.3.0) antes de auditar calibradores 3C 279 y OJ 287**.  
**¿Listo para auditar calibradores 3C 279 y OJ 287 del EHT 2017 con esta versión?** **NO** (ver §9).

---

## 2. Revisión de código

### 2.1 Estructura y modularidad

El paquete sigue el patrón `src/` estándar (`src/vlbi_pol_audit/`) con una separación clara y encomiable entre capas:
- **Núcleo científico:** `estimators.py` (202 líneas), `null_tests.py` (131 líneas), `diagnostics.py` (137 líneas).
- **Ingesta y FITS:** `fitsio.py` (119 líneas, lector FITS puro en `numpy`, sin `astropy`), `io.py` (319 líneas, validación, geometría WGS84/GMST y emparejamiento hi/lo).
- **Orquestación e interfaz:** `audit.py` (221 líneas), `cli.py` (153 líneas), `plots.py` (84 líneas), `synthetic.py` (50 líneas), `__init__.py` (12 líneas).

Las dependencias del núcleo son mínimas (`numpy`, `scipy`, `pandas`, `matplotlib`), sin paquetes superfluos, y `astropy` queda correctamente aislado como extra opcional solo para contraste de lectura.

### 2.2 Hallazgos positivos en el código

- **Lector FITS minimalista y verificado:** `fitsio.py` lee *random groups* (`BITPIX=-32`) y tablas binarias `AIPS AN` en memoria acotada, y `tests/test_io.py:34-47` valida coincidencia numérica (`rtol=1e-6, atol=1e-9`) contra `astropy.io.fits` en un UVFITS real de Sgr A*.
- **Trazabilidad obligatoria:** `cli.py:76-78` garantiza la escritura de `run_metadata.json` incluso si la corrida falla (`except BaseException`), registrando versión, commit git, entorno, parámetros, hashes SHA-256 de entradas y traza de error.
- **Generación de semillas independiente del orden:** `null_tests.py:23-26` (`substream`) deriva cada flujo aleatorio mediante `SeedSequence([int(seed), crc32(clave)])`, evitando acoplamiento por orden de ejecución.
- **Corrección del emparejamiento hi/lo:** `io.py:287-318` (`pair_subbands`) reemplaza el redondeo de H1′ (`pair_subbands_legacy`, líneas 276–284) por `merge_asof(..., direction="nearest", tolerance=grid_s/2)` con unicidad 1-a-1 (`drop_duplicates("_ilo", keep="first")`), evitando colisiones en marcas de tiempo `x5.000 s`.
- **Protección contra sesgo de selección en $V$:** el corte de calidad actúa exclusivamente sobre `snrI` (`io.py:234-235`, `audit.py:67`), y `io.py:265-266` rechaza explícitamente CSV que contengan columnas `absV` o `abs_v`.

### 2.3 Puntos a mejorar en el código (con archivo y línea)

| Severidad | Ubicación | Hallazgo |
|---|---|---|
| **Crítico** (para calibradores) | `estimators.py:190-195`, `audit.py:164-167, 194` | Si `sf_target` queda vacío (p. ej. fuente sin baselines `intra` o con $<20$ pares por bin), `C = pd.DataFrame([])` carece de `tau_hi_s` y lanza `AttributeError`; en `audit.py:194`, `next(iter(a95.values()))` lanza `StopIteration` si `a95` está vacío. |
| **Crítico** (para calibradores) | `io.py:168-171` | `read_uvfits` asume `d.shape[1] == 4` (1 IF × 1 canal × 4 Stokes) y lee `CRVAL4` (frecuencia), `CRVAL6` (RA) y `CRVAL7` (Dec) por índice fijo en lugar de buscar `CTYPEk` (como sí hace con `STOKES` en línea 163). Un UVFITS con otro orden de ejes o múltiples canales fallará o leerá el eje equivocado. |
| **Crítico** (para calibradores) | `io.py:34-35, 73-76` | `NAME_RE` exige `<SOURCE>` puramente alfanumérico (`[A-Z0-9]+`) y prefijo `<TAG>_`. Falla con nombres como `J1924-2914` o `0851+202` (B1950 de OJ 287), y `discover_uvfits` descarta esos archivos en silencio (`except ValueError: continue`) sin registrar advertencia. |
| **Crítico** (borde) | `estimators.py:65, 70-78` | El docstring de `cross_covariance` afirma *"Devuelve dict o None si hay < 5 grados de libertad"*, pero `if len(a) < 5: return None` solo está en la rama `entre_scans` (línea 77). En `intra_scan`, con $N=3$ devuelve un diccionario; con 1 muestra por scan, el centrado anula todos los residuos y devuelve `C_x=0.0, sd_nulo=0.0, z=nan, amp_UL95=0.0` (cota superior falsamente nula). |
| **Importante** | `audit.py:149, 181` | `Mi.groupby(["source", "doy", "pipeline"])` no incluye `bl` ni `stage`. En EHT 2017 no corrompe el resultado porque `AA-AP` es la única intra-sitio con doble polarización (JCMT solo grabó RCP), pero en campañas con dos baselines intra-sitio (p. ej. `AA-AP` + `SM-JC` en 2018+) o dos `stage` por día mezclaría visibilidades de distintas baselines en `lag_pairs`. |
| **Importante** | `audit.py:139` | `X["q_BH"] = est.bh_fdr(np.minimum(X.p_perm, X.p_flip).to_numpy())` toma el mínimo de dos p-valores dependientes sin ajuste (p. ej. factor 2 o FDR separado), volviendo los `q_BH` anti-conservadores. |
| **Importante** | `audit.py:185`, `null_tests.py:65, 72` | `audit.py:185` no pasa `tau_window=(10.0, p["tau_max_s"])` a `burst_detection`, ignorando `--tau-max`. Además, `null_tests.py:65` usa `T = t.max()` en vez de `t.max() - t.min()`, asumiendo `t.min() == 0`. |
| **Importante** | `estimators.py:82` | En `cross_covariance`, la permutación `wcov(a, rng.permutation(b), w)` permuta `b` globalmente entre todos los scans manteniendo fijos los pesos `w = 1/(sa*sb)`. Bajo heterocedasticidad entre scans, empareja residuos ruidosos con pesos altos, distorsionando `sd_nulo`. |
| **Menor** | `audit.py:78-79, 90-91` | `load_records` convierte 9 columnas a `category` y `run` las vuelve inmediatamente a `str` en la línea 91 (trabajo redundante). |
| **Menor** | `audit.py:105, 115, 204` | `dg.artefact_flags` se calcula dos veces (una para diagnósticos y otra para `plots.quality_panel`). |
| **Menor** | `plots.py:47, 51` | La etiqueta `"control (M87* HOPS): |rms compartido|"` está fija en código aunque cambie `--control`; el texto `"r_g/c"` está en `y = 0.02` fijo en eje logarítmico. |
| **Menor** | Todo `src/` | Ausencia de anotaciones de tipo (*type hints*) en firmas de funciones pese a usar `from __future__ import annotations`. |
| **Menor** | `io.py:72`, `audit.py:92` | `inventario.csv` se ordena por ruta completa de descubrimiento; ordenar por nombre de archivo garantizaría invariancia ante directorios raíz distintos. |

---

## 3. Reproducibilidad

Se ejecutó la auditoría completa de la versión `0.2.0` el 31-dic-2026 con:
```bash
PYTHONPATH=/workspace/vlbi-pol-audit-publish/src \
  /workspace/pro75_vlbi/.venv_test/bin/python -m vlbi_pol_audit.cli -v audit \
  --data /workspace/auditoria_kerr_schwinger/datos_uvfits \
  --out /workspace/auditoria_vlbi_20261231/run_repro_0.2.0
```
(archivos de respaldo en `/workspace/auditoria_vlbi_20261231/repro_stdout.txt` y `run_repro_0.2.0/`).

### 3.1 Salida real de la reproducción

```json
{
  "salida": "/workspace/auditoria_vlbi_20261231/run_repro_0.2.0",
  "n_entradas": 24,
  "cotas": {
    "tau_rango_s": [10.0, 120.0],
    "UL95_combinada": [0.00035015605598289574, 0.0004382405568516927],
    "UL95_por_conjunto": [0.00039483545865867604, 0.0017231532892593576],
    "UL95_conservadora": 0.0017231532892593576
  },
  "inyeccion": {
    "dur20s_rate2h": null,
    "dur20s_rate10h": 0.008,
    "dur60s_rate2h": null,
    "dur60s_rate10h": 0.004
  },
  "tiempo_s": 19.1
}
```

### 3.2 Contrastación contra `validation/validacion_box/`

| Artefacto / Métrica | Referencia (`validacion_box`, antix1, 28-nov-2026) | Reproducción 0.2.0 (box, 31-dic-2026) | Estado |
|---|---|---|---|
| `UL95_combinada` (10–120 s) | `0,0350 % – 0,0438 %` (`0.000350156… – 0.000438240…`) | `0,0350 % – 0,0438 %` (exacto) | **Idéntico** |
| `UL95_conservadora` (peor conjunto) | `0,1723 %` (`0.0017231532892593576`) | `0,1723 %` (exacto) | **Idéntico** |
| `n_registros` / `n_pares_hi_lo` | `68 503` / `29 937` | `68 503` / `29 937` | **Idéntico** |
| `resultados.json` (excl. `tiempo_s`) | `tiempo_s = 16.2` | `tiempo_s = 19.1` | **Idéntico (100 %)** |
| `cotas_objetivo_vs_control.csv` | 3 940 bytes | 3 940 bytes | **Idéntico byte a byte** |
| `covarianza_cruzada.csv` | 31 491 bytes | 31 491 bytes | **Idéntico byte a byte** |
| `funcion_estructura_cruzada.csv` | 37 001 bytes | 37 001 bytes | **Idéntico byte a byte** |
| `inyeccion_rafagas.csv` | 7 818 bytes | 7 818 bytes | **Idéntico byte a byte** |
| `inventario.csv` | 2 342 bytes | 2 342 bytes | **Idéntico byte a byte** |
| Hashes SHA-256 + tamaños en `run_metadata.json` | 24 entradas | 24/24 coinciden | **Consistente (24/24)** |

### 3.3 Evaluación del determinismo

- **Robustez ante versiones de dependencias:** la corrida de referencia usó Python 3.13.5, `numpy 2.5.5`, `scipy 1.18.1`, `pandas 3.1.1`, `matplotlib 3.11.2`; la reproducción del 31-dic-2026 usó `numpy 2.6.0` y `pandas 3.1.2` con resultados numéricos idénticos hasta el último bit.
- **Semillas:** deterministas mediante `SeedSequence([seed, crc32(clave)])`. No depende del orden de iteración de grupos.
- **Observación sobre `git.dirty`:** en la corrida de hoy `run_metadata.json` registró `git.dirty: true` por el archivo sin commit `docs/FUENTES.md`, comportamiento esperado y documentado en el README.
- **Falta de fijación de dependencias:** `pyproject.toml` declara solo cotas mínimas (`numpy>=1.22`, etc.) sin *lockfile*, lo que a largo plazo puede introducir cambios en aritmética o APIs (p. ej. futuros cambios en `pandas` 3.x/4.x).

---

## 4. Metodología científica

### 4.1 Estimador de varianza cruzada hi × lo y carácter libre de sesgo

Para cada visibilidad $k$ emparejada entre sub-bandas `hi` (229,1 GHz) y `lo` (227,1 GHz), el modelo implementado (`estimators.py:3-10`) es:
$$a_k = s_k + c_k + n_k, \qquad b_k = s'_k + c'_k + m_k$$
donde $s_k, s'_k$ es la señal astronómica ($s'_k \approx 0{,}974\,s_k$ bajo conversión de Faraday delgada $V \propto \nu^{-3}$), $c_k, c'_k$ son sistemáticos compartidos entre sub-bandas (ganancias R/L, $D$-terms) y $n_k, m_k$ es el ruido térmico.

**Verificación de la esperanza:**
- En `cross_covariance` (`estimators.py:46-88`):
  $$\mathbb{E}[C_\times] = \frac{\sum_k w_k\,\mathbb{E}[\tilde{a}_k \tilde{b}_k]}{\sum_k w_k} = \frac{\sum_k w_k\,\mathbb{E}[(\tilde{s}_k + \tilde{c}_k)(\tilde{s}'_k + \tilde{c}'_k)]}{\sum_k w_k} + \frac{\sum_k w_k\,\mathbb{E}[\tilde{n}_k \tilde{m}_k]}{\sum_k w_k}$$
  donde $\tilde{x}_k$ denota el residuo centrado por scan (`intra_scan`) o el promedio de scan centrado respecto del track (`entre_scans`).
- **Términos que cancela:** al ser las sub-bandas de 2 GHz espectralmente disjuntas, $n_k$ y $m_k$ son independientes con media cero, por lo que $\mathbb{E}[n_k m_k] = 0$ y **también** $\mathbb{E}[\tilde{n}_k \tilde{m}_k] = 0$ tras restar medias por scan o globales. Así desaparece completamente el sesgo positivo $\sigma_n^2$ de la varianza auto-banda y el sesgo de Rice de $|V|$. No requiere gaussianidad estricta para ser insesgado (solo media cero e independencia entre bandas).
- **Términos que NO cancela:**
  1. **Sistemáticos correlacionados entre sub-bandas** ($\mathbb{E}[\tilde{c}_k \tilde{c}'_k] \neq 0$): fugas R/L o $D$-terms comunes a 227 y 229 GHz entran con signo positivo en $C_\times$ y $D_\times(\tau)$. Por ello el paquete los acota mediante el control instrumental (M87* HOPS) en lugar de asumir $c_k = 0$.
  2. **Atenuación de señal intra-scan por centrado:** restar la media de cada scan en `intra_scan` no sesga el nulo, pero atenúa una señal real con tiempo de correlación comparable a la duración del scan (~300 s) en un factor $\sim (1 - 1/m_s)$ o mayor si es coherente dentro del scan.
  3. **No linealidad a bajo $\mathrm{S/N}_I$:** $\mathrm{Re}(V/I)$ es insesgado en el régimen $|I|/\sigma_I \gg 1$. Con el corte por defecto $\mathrm{S/N}_I > 10$, el sesgo de razón de segundo orden es $\mathcal{O}(\mathrm{SNR}_I^{-2}) \lesssim 1\%$ relativo, totalmente despreciable frente a los errores térmicos de $V/I$.
- **Observaciones sobre `cross_structure_function` (`estimators.py:105-137`):**
  1. Para $D_\times(\tau) = \frac{1}{2}\langle (a_j - a_i)(b_j - b_i)\rangle$, si $n$ y $m$ son independientes entre bandas y de media cero, $\mathbb{E}[(n_j - n_i)(m_j - m_i)] = 0$ exactamente. Bajo señal estacionaria de varianza $\sigma_s^2$ y $\tau \gg \tau_{\text{corr}}$, $\mathbb{E}[D_\times(\tau)] \to \mathrm{Cov}(s, s') \approx 0{,}974\,\sigma_s^2$.
  2. **Ausencia de ponderación:** a diferencia de `cross_covariance`, `cross_structure_function` es no ponderada, por lo que visibilidades de baja $\mathrm{S/N}_I$ (cercanas al umbral 10) pesan igual que visibilidades ALMA–APEX de $\mathrm{S/N}_I > 100$.
  3. **Fórmula de cota superior (`estimators.py:140-143`):** $\mathrm{UL}_{95} = \sqrt{\max(D, 0) + 1{,}645\,\mathrm{sd}_{\text{nulo}}}$ es unilateral, real y conservadora cuando $D < 0$ (no permite que fluctuaciones negativas reduzcan la cota por debajo de $\sqrt{1{,}645\,\mathrm{sd}}$), aunque asume aproximación normal del nulo para el cuantil $z = 1{,}645$.

### 4.2 Preservación del signo de $V/I$ y convención de polarización circular

- `io.py:4-5, 163-165, 179-182` verifica explícitamente que el eje FITS `STOKES` tenga `CRVAL = -1, CDELT = -1` (orden AIPS/FITS `RR, LL, RL, LR`) y define:
  $$I = \frac{RR + LL}{2}, \qquad V = \frac{RR - LL}{2}$$
- Esta convención coincide con la convención **IAU / IEEE de radiointerferometría** ($V = \mathrm{RCP} - \mathrm{LCP} > 0$ para polarización circular derecha; Hamaker et al. 1996, `10.1051/aas:1996146`; EHT Collaboration 2023 Paper IX, `10.3847/2041-8213/acff70`) y con `eht-imaging`.
- El signo se preserva en toda la cadena: `r = Re(V/I)` en `io.py:227-231`, `estimators.py:26-31`, `audit.py:39` y `plots.py:22, 40`. Jamás se emplea $|V|$ como estimador principal, y la magnitud de `C_x` / `D_x` se reporta con signo mediante `sign(D) * sqrt(|D|)`.
- **Mejora menor de documentación:** la convención IAU/IEEE está bien documentada en `io.py:3-5`, pero convendría hacer explícita la equivalencia IAU/IEEE (y su oposición a la convención óptica) en `README.md`.

### 4.3 Controles con M87* HOPS

- **Qué controlan realmente:** dado que $r_g/c(\text{M87*}) \approx 3{,}2\times 10^4\text{ s} \approx 8{,}9\text{ h}$, en escalas de $10\text{–}120\text{ s}$ ($\sim 3\times 10^{-4}\text{–}4\times 10^{-3}\,r_g/c$) no se espera variabilidad intrínseca rápida de $v_{\text{net}}$ bajo H1′. Por tanto, $D_\times(\tau)$ en M87* HOPS mide un **piso instrumental realista** de varianza compartida entre bandas (fugas R/L residuales, $D$-terms, variación de elevación/ganancias) procesado con el mismo pipeline HOPS y la misma red EHT 2017. Excluir M87* CASA (`control_pipelines=["hops"]`) es metodológicamente correcto y está justificado por el README de `2023-D01-01`: CASA calibró las ganancias R/L imponiendo $V=0$ por scan/track, lo que suprime artificialmente el piso instrumental.
- **Qué NO controlan:**
  1. M87* y Sgr A* ocupan declinaciones muy distintas ($+12^\circ$ vs $-29^\circ$), por lo que tienen trayectorias de elevación, ángulos paralácticos y coberturas de estaciones diferentes (SPT solo observa Sgr A*, no M87*; en `AA-AP` la elevación y opacidad en Atacama varían distinto).
  2. M87* tiene polarización lineal resuelta diferente de Sgr A* y días de observación parcialmente distintos (días 095, 096, 100, 101 frente a 096 y 097 de Sgr A*).
  3. **Discretización del nulo en días con pocos scans:** en la inspección directa de `Mi`, M87* HOPS tiene solo **5 scans** el día 095 y **6 scans** el día 100 (frente a 21 y 20 en días 096 y 101). Con 5 scans, el nulo por inversión de signo solo posee $2^5 = 32$ configuraciones posibles (16 salvo signo global), mucho menor que `nsim = 500`.

### 4.4 Pruebas de inyección-recuperación y pruebas nulas

- **Inyección de ráfagas (`null_tests.py:53-86`):** suma trenes de ráfagas cuadradas (Poisson de tasa `rate`, duración `dur`, amplitud `A`, escalado por `0.974` en `lo`) sobre los **residuos reales** de Sgr A* (conservando ruido y sistemáticos reales), y evalúa si $D_\times$ en `tau_window = (10, 120) s` supera el percentil 95 del nulo por inversión de signo.
- **Fortaleza clave:** el código detecta explícitamente cuando los datos *sin* inyección ya superan el umbral (`umbral_superado_sin_inyeccion`, verdadero en los conjuntos del día 097 por su varianza compartida al nivel del piso instrumental) y los excluye de `A95_peor_conjunto` (`audit.py:193`), evitando reportar cotas de sensibilidad engañosamente bajas (`0.0005`).
- **Limitaciones estadísticas detectadas:**
  1. `ninj = 60` por punto de la grilla da una incertidumbre binomial apreciable en torno a `frac_detect = 0.95` (error estándar $\sqrt{0{,}95\times 0{,}05 / 60} \approx 2{,}8\text{ pp}$).
  2. Las ráfagas se sortean uniformemente sobre `[0, T]` incluyendo los huecos entre scans (`null_tests.py:72`). Esto es físicamente realista para una tasa astrofísica de Poisson (explica por qué `rate=2/h` no alcanza 95 % de detección: hay $>5\%$ de probabilidad de que ninguna ráfaga caiga dentro de un scan observado), pero debe distinguirse explícitamente de la sensibilidad condicionada a que la ráfaga ocurra durante un scan observado.
  3. En `recover_burst` (`null_tests.py:88-126`), la búsqueda en grilla maximiza $\Delta\chi^2$ sobre la serie promediada `y` (sesgo de selección en `t0, dur` bajo ruido puro si no hay señal), pero el estimador cruzado `A_cross = sign(Ah + Al) * sqrt(max(Ah * Al, 0))` anula falsas recuperaciones con signos opuestos entre bandas.

### 4.5 Diagnósticos de elevación y $\mathrm{S/N}_I$

- `diagnostics.py` implementa cinco comprobaciones bien escogidas: correlación de Spearman $V/I$ vs elevación mínima por scan (`elevation_correlation`), caída de estaciones por scan (`station_dropouts`), banderas de baja elevación ($<15^\circ$) y caída de $\mathrm{S/N}_I$ en dos niveles —scan frente a mediana móvil de 7 scans vecinos, y registro frente a mediana del scan— (`artefact_flags`), prueba de desplazamiento de $V/I$ entre registros marcados y no marcados con error inflado por $\sqrt{\chi^2_{\text{red}}}$ (`artefact_association`), y contraste `intra` vs `larga` (`baseline_class_summary`).
- **¿Son suficientes para descartar todos los artefactos sistemáticos?** Son suficientes para los artefactos de primer orden (opacidad/apuntado a baja elevación, pérdida de fase/decorrelación, cambio de mezcla de estaciones y estructura resuelta vs offsets de estación). **No cubren** fugas de polarización lineal a circular ($Q, U \to V$ acopladas al ángulo paraláctico y $D$-terms), que son moderadas en Sgr A*/M87* pero **cruciales en blazares fuertemente polarizados linealmente como 3C 279 y OJ 287**.

---

## 5. Tests y cobertura

Se ejecutó `pytest` con medición exacta de cobertura de líneas (`coverage.py`) el 31-dic-2026 (salidas guardadas en `/workspace/auditoria_vlbi_20261231/pytest_with_data.txt`, `pytest_no_data.txt` y `coverage_report.txt`):

- **Con UVFITS reales y `astropy` (`VPA_DATA=/workspace/auditoria_kerr_schwinger/datos_uvfits`):** **24 passed in 5.07s** (exit code 0).
- **Sin datos (`VPA_DATA=""`):** **23 passed, 1 skipped in 3.46s** (se omite `tests/test_io.py::test_real_uvfits_reader`).

### 5.1 Cobertura real de líneas por módulo

```text
Name                                Stmts   Miss  Cover   Missing
-----------------------------------------------------------------
src/vlbi_pol_audit/__init__.py          1      0   100%
src/vlbi_pol_audit/audit.py           159    125    21%   46-47, 63-80, 84-210, 214-220
src/vlbi_pol_audit/cli.py             115     11    90%   24, 27-28, 36-37, 65, 69-72, 152
src/vlbi_pol_audit/diagnostics.py      90     24    73%   28, 41, 63-67, 70, 103, 120-136
src/vlbi_pol_audit/estimators.py      118     31    74%   40, 72-80, 97, 153-154, 162, 175-201
src/vlbi_pol_audit/fitsio.py           95      9    91%   45-46, 48, 55-56, 65, 67, 102, 110
src/vlbi_pol_audit/io.py              228     42    82%   43-47, 54, 73-90, 160, 165, 169, 244, 246, 251, 254, 266, 269, 271, 279-284, 306, 315
src/vlbi_pol_audit/null_tests.py       80      7    91%   33-37, 108, 130
src/vlbi_pol_audit/plots.py            70     70     0%   2-83
src/vlbi_pol_audit/synthetic.py        32      0   100%
-----------------------------------------------------------------
TOTAL                                 988    319    68%
```

### 5.2 Evaluación de cobertura de casos críticos

| Caso crítico | Estado en la suite actual | Brecha detectada |
|---|---|---|
| Ruido puro ($V=0$, sesgo de Rice, convergencia $1/\sqrt{N}$) | **Bien cubierto** (`test_cross_estimator_null.py`, 300 semillas) | Solo prueba `intra_scan`; **no prueba `entre_scans`** (`estimators.py:72-80`). |
| Inyección y recuperación de ráfagas | **Bien cubierto** (`test_burst_injection.py`, amplitudes +/- y determinismo) | No prueba `umbral_superado_sin_inyeccion = True` ni `t.min() != 0`. |
| Artefactos de elevación y caída de $\mathrm{S/N}_I$ | **Bien cubierto** (`test_artefacts.py`, con y sin sesgo, corte independiente de $V$) | No prueba `baseline_class_summary` ni Spearman en `station_dropouts`. |
| Pipeline end-to-end y gráficos | **Sin cobertura** | `audit.run()` (21 % en `audit.py`) y `plots.py` (0 %) nunca se ejecutan en `pytest`. |
| Casos de borde (pocos pares, sub-bandas desbalanceadas, grupos vacíos, duplicados UVFITS, `absV`) | **Insuficiente** | No existen pruebas para `<5` muestras, 1 muestra/scan, ausencia de `intra`, sub-bandas con cadencia distinta, `discover_uvfits` ni rechazo de `absV`. |

---

## 6. Documentación y fuentes

- **`README.md` (375 líneas):** claro, honesto y muy bien estructurado. Incluye requisitos medidos, instalación, descarga de datos EHT 2017, ayuda real de la CLI, árbol de salidas, sección explícita *"Qué afirma y qué no"*, fundamentos matemáticos y limitaciones. Los conteos de `pytest` declarados (23/1 sin datos y 24 con UVFITS + `astropy`) coinciden exactamente con nuestra ejecución real.
- **`docs/HISTORY.md` y `docs/INFORME_H1prima_resumen.md`:** documentan con transparencia el origen del proyecto, la hipótesis descartada, la corrección del emparejamiento hi/lo y la sensibilidad a la elección del control M87* (HOPS vs CASA).
- **`docs/FUENTES.md` (creado hoy, sin commit):** inventaría 27 entradas: **20 `VERIFIED_PUBLIC`** y **7 `MISSING_VERIFIED_SOURCE`** (índice web del EHT con 403, método propio del estimador cruzado, factor de Faraday `0.974`, estándar FITS/UVFITS, informe interno H1′, constantes $G/M_\odot/c$, y masas de Sgr A* / M87* citadas en `estimators.py:21` solo como `"EHT 2019/2022"` sin DOI).
- **Vacíos de cita resolubles de inmediato (DOIs verificados en vivo vía Crossref el 31-dic-2026, HTTP 200):**
  - Convención de polarimetría radiointerferométrica IAU/IEEE: **Hamaker et al. (1996)**, A&AS 117, 137 — DOI [`10.1051/aas:1996146`](https://doi.org/10.1051/aas:1996146).
  - Conversión de Faraday en fuentes sincrotrón ($V \propto \nu^{-3}$): **Jones & O'Dell (1977)**, ApJ 214, 522 — DOI [`10.1086/155278`](https://doi.org/10.1086/155278).
  - Procesamiento y calibración EHT 2017: **EHT Collaboration (2019, Paper III)**, ApJL 875, L3 — DOI [`10.3847/2041-8213/ab0c57`](https://doi.org/10.3847/2041-8213/ab0c57).
  - Especificación del estándar FITS: **Pence et al. (2010)**, A&A 524, A42 — DOI [`10.1051/0004-6361/201015362`](https://doi.org/10.1051/0004-6361/201015362).
  - Masas de M87* y Sgr A*: ya verificadas en `FUENTES.md` (P6 `10.3847/2041-8213/ab0ec7`, P7 `10.3847/2041-8213/ac6674`), solo falta enlazarlas explícitamente en `estimators.py:21`.

---

## 7. Limitaciones y riesgos científicos

Qué **puede** afirmar el software:
- Acotar la variabilidad temporal *compartida entre sub-bandas* (227 y 229 GHz) de $v_{\text{net}} = \mathrm{Re}(V/I)$ en baselines intra-sitio que **sobrevive a la calibración R/L** del producto UVFITS.
- Contrastar dicha varianza compartida frente a una fuente de control instrumental (M87* HOPS) y frente a inyecciones sintéticas de ráfagas cuadradas con semilla fija.
- Detectar asociaciones estadísticas entre desplazamientos de $V/I$ y artefactos de baja elevación, caídas de $\mathrm{S/N}_I$, pérdida de estaciones o diferencias entre baselines cortas y largas.

Qué **NO puede** afirmar el software:
1. **Nivel absoluto de $v_{\text{net}}$:** la calibración de ganancias R/L en `2024-D02-01` (y CASA en `2023-D01-01`) impone $V_{\text{intrínseco}} = 0$, y el piso sistemático absoluto entre bandas/pipelines es $\sim 0{,}8\text{–}1\,\%$.
2. **Variabilidad absorbida por la calibración R/L:** cualquier variación lenta de $V$ (en escalas $\gtrsim$ tiempo de solución de ganancia R/L) puede quedar parcial o totalmente absorbida por la calibración; el paquete no modela la función de transferencia de la calibración.
3. **Degeneración entre $V$ intrínseca y fugas instrumentales compartidas:** el estimador cruzado cancela ruido térmico independiente entre `hi` y `lo`, pero **no distingue** señal del cielo $s(t)$ de una fuga instrumental $c(t)$ común a ambas sub-bandas (p. ej. fugas $I \to V$ o $Q, U \to V$ por $D$-terms y ángulo paraláctico).
4. **Ausencia de calibradores en los productos públicos usados en H1′:** `2024-D02-01` y `2023-D01-01` no traen 3C 279 ni OJ 287; además, 3C 279 y OJ 287 son blazares con alta polarización lineal y posible $V$ intrínseca, por lo que no son "nulos de $V=0$ garantizados", sino controles de fugas $Q, U \to V$ y estabilidad instrumental.
5. **Dependencia espectral $\lambda^3$:** con una separación de 2 GHz (227 vs 229 GHz), el factor de Faraday es 0,974 (2,6 % relativo), sin palanca espectral para confirmar conversión de Faraday.
6. **Episodios incoherentes o fuera de scans:** la sensibilidad a ráfagas incoherentes en $N$ celdas decae como $1/\sqrt{N}$, y ráfagas a baja tasa (p. ej. 2/h) escapan en los huecos entre scans.

---

## 8. Recomendaciones priorizadas

### Críticas (3) — resolver antes de auditar calibradores EHT 2017 (3C 279 y OJ 287)

1. **Blindar el pipeline frente a ausencia de baselines intra-sitio o grupos vacíos (`estimators.py:190-195`, `audit.py:164-167, 194`):** manejar `sf_target` vacío sin `AttributeError` ni `StopIteration`, y ofrecer una opción explícita (p. ej. `--sf-clase intra|corta|larga`) si un calibrador carece de pares `AA-AP`.
2. **Generalizar `read_uvfits` y `NAME_RE` para archivos de calibradores (`io.py:34-35, 73-76, 163-171`):** resolver `FREQ`, `RA` y `DEC` por `CTYPEk` en vez de índices fijos `CRVAL4/6/7`; soportar (o promediar explícitamente con advertencia) archivos con $>1$ canal/IF; ampliar `NAME_RE` para fuentes con `-`/`+` (`J1924-2914`, `0851+202`) y emitir `log.warning` por cada `.uvfits` descartado.
3. **Corregir las guardias de grados de libertad y nulo degenerado con pocos scans (`estimators.py:65, 70-78, 123-128`, `null_tests.py:62-64`):** aplicar el mínimo de grados de libertad también en `intra_scan` (evitando `amp_UL95 = 0.0` con 1 muestra/scan), y advertir o enumerar exactamente las $2^{N_{\text{scan}}}$ combinaciones cuando $N_{\text{scan}} \le 9$.

### Importantes (6) — rigor científico y calidad de software

4. **Agrupar por `(source, doy, pipeline, stage, bl)` en `cross_structure_function` e inyección (`audit.py:149, 181`):** evita mezclar baselines intra-sitio con distintos offsets R/L en campañas futuras (p. ej. EHT 2018+ con `SM-JC` dual-pol) o múltiples etapas de calibración.
5. **Revisar `min(p_perm, p_flip)` en BH-FDR (`audit.py:139`), permutación heterocedástica (`estimators.py:82`) y ponderación de `cross_structure_function` (`estimators.py:117-128`):** reportar `q_BH` separados para `p_perm` y `p_flip` (o aplicar corrección de Bonferroni $\times 2$); permutar `(b, sb)` dentro de cada scan en `intra_scan`; y ofrecer/evaluar ponderación $1/(\sigma_a \sigma_b)$ en $D_\times(\tau)$.
6. **Propagar `--tau-max` a `burst_detection` y usar `T = t.max() - t.min()` (`audit.py:185`, `null_tests.py:65, 72`):** asegura coherencia entre la ventana de cotas y la de sensibilidad a ráfagas.
7. **Aumentar la cobertura de `pytest` del 68 % a $\ge 85\,\%$:** añadir una prueba de integración sintética de `audit.run()` (cubriendo `audit.py` y `plots.py`), y pruebas unitarias para `entre_scans`, `summarize_bounds`, `reference_control`, `baseline_class_summary`, `discover_uvfits` (duplicados y conflicto SHA-256), rechazo de `absV` y casos de borde.
8. **Fijar entorno reproducible y publicar tag/release en GitHub:** agregar un archivo lock (`requirements-lock.txt` o similar) con las versiones verificadas y crear el tag anotado en GitHub cuando se cierre la versión.
9. **Cerrar los vacíos de citas en código y `docs/FUENTES.md`:** incorporar los DOIs verificados (Hamaker et al. 1996, Jones & O'Dell 1977, EHT Paper III 2019, Pence et al. 2010, EHT Paper I 2019/2022) en los docstrings de `io.py`, `fitsio.py`, `estimators.py` y `null_tests.py`.

### Menores (5) — limpieza y ergonomía

10. **Eliminar redundancias en `audit.py`:** quitar la doble conversión `category -> str` (`audit.py:78-79, 90-91`) y la doble llamada a `dg.artefact_flags` (`audit.py:105, 204`).
11. **Parametrizar etiquetas en `plots.py`:** reemplazar `"control (M87* HOPS)"` (`plots.py:47`) por el nombre real del control y posicionar la etiqueta `"r_g/c"` (`plots.py:51`) en coordenadas relativas del eje.
12. **Añadir *type hints* en funciones públicas** y explicitar la convención IAU/IEEE en `README.md`.
13. **Ordenar `inventario.csv` por nombre de archivo base** (`io.py:72`, `audit.py:92`) para garantizar orden de filas idéntico independientemente del árbol de directorios.
14. **Incorporar diagnóstico opcional de fuga $Q, U \to V$ (correlación de $V/I$ con polarización lineal $|P|/I$ y ángulo paraláctico)** para futuros estudios de blazares calibradores.

---

## 9. Madurez y estado final: ¿listo para calibradores EHT 2017 (3C 279 y OJ 287)?

### Evaluación de madurez de la versión 0.2.0

| Criterio | Estado en 0.2.0 | Evaluación |
|---|---|---|
| Corrección del estimador y controles (H1′) | Sin bugs críticos; insesgado bajo ruido puro | **Cumple** |
| Reproducibilidad numérica y trazabilidad | 5/5 CSV y `resultados.json` idénticos byte a byte; 24/24 SHA-256 | **Cumple** |
| Suite de pruebas y cobertura | 24/24 pasan, pero 68 % de cobertura (`audit.py` 21 %, `plots.py` 0 %) | **Parcial** |
| Robustez ante nuevos blancos / calibradores | Falla sin `AA-AP`, ejes FITS fijos, `NAME_RE` rígido, nulo discreto con pocos scans | **No cumple** |
| Documentación y referencias | README excelente; 7 vacíos de cita en código/FUENTES.md; sin tags ni lockfile | **Parcial** |

**Veredicto de madurez:** `0.2.0` es una **versión base auditada y reproducible para el análisis Sgr A* / M87* del EHT 2017**, pero **no califica aún como versión general estable** para nuevos blancos o calibradores sin resolver las 3 recomendaciones críticas.

### Respuesta explícita: ¿Listo para auditar calibradores 3C 279 y OJ 287 del EHT 2017 con esta versión?

**NO.** Aunque el estimador cruzado y los diagnósticos básicos son científicamente válidos, ejecutar `vlbi-pol-audit 0.2.0` directamente sobre los UVFITS de 3C 279 y OJ 287 enfrenta tres bloqueadores inmediatos:
1. Riesgo de rechazo silencioso o error de lectura en `io.py` (`NAME_RE`, `CRVAL4/6/7` fijos y restricción a 1 IF × 1 canal).
2. Fallo fatal (`AttributeError` / `StopIteration`) si algún conjunto del calibrador no dispone de baselines intra-sitio `AA-AP` con $\ge 20$ pares por bin.
3. Degeneración del nulo por inversión de signo si el calibrador tiene pocos scans por día ($\le 6$), sumada a la necesidad científica de considerar fugas $Q, U \to V$ propias de blazares con alta polarización lineal (3C 279 y OJ 287 no son nulos triviales de $V=0$).

Implementando las **3 recomendaciones críticas** (más la prueba de integración end-to-end), el paquete quedará listo para ejecutar la auditoría de 3C 279 y OJ 287 de forma segura y reproducible.

---

## Anexo: archivos de apoyo generados

Guardados en `/workspace/auditoria_vlbi_20261231/` (fuera del repositorio git):
- `pytest_with_data.txt` — salida completa de `pytest -v` con UVFITS reales y `astropy` (24/24 passed).
- `pytest_no_data.txt` — salida completa de `pytest -v` sin datos (23 passed, 1 skipped).
- `coverage_report.txt` — reporte línea por línea de `coverage.py` (68 % total).
- `repro_stdout.txt`, `repro_stderr.txt` y `run_repro_0.2.0/` — corrida completa de reproducción de H1′ con `vlbi-pol-audit 0.2.0`.
