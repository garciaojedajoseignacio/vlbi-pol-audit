# Método de acotamiento libre de sesgo de ruido para variabilidad rápida de Stokes V en datos VLBI del EHT 2017 (`vlbi-pol-audit` v0.2.1)

**Autor:** José Ignacio García Ojeda (Actimbar SpA, Osorno, Chile — investigador independiente)
**Software y versión:** `vlbi-pol-audit` `v0.2.1` ([github.com/garciaojedajoseignacio/vlbi-pol-audit](https://github.com/garciaojedajoseignacio/vlbi-pol-audit), código base en commit `50a2530d29c975e934f4b49c88df5de2ec15f7d4`)
**Fecha de corte:** 31 de diciembre de 2026 (UTC-3)
**Naturaleza del trabajo:** Borrador metodológico de acotamiento y validación reproducible. **No constituye un descubrimiento astrofísico** ni una detección positiva de emisión circular variable.

---

## Resumen

Presentamos la metodología, validación numérica y límites de interpretabilidad de `vlbi-pol-audit` `v0.2.1`, un paquete Python reproducible diseñado para establecer cotas superiores sobre la variabilidad de corta escala ($\tau \in [10, 120]\,\mathrm{s}$) en la polarización circular neta ($v_{\text{net}} = \mathrm{Re}(V/I)$) de visibilidades VLBI de líneas de base intra-sitio del Event Horizon Telescope (EHT) 2017. El estimador principal explota la covarianza y función de estructura cruzadas entre sub-bandas independientes (`hi` y `lo`, centradas en $229{,}1$ y $227{,}1\,\mathrm{GHz}$), eliminando el sesgo de varianza térmica y evitando el sesgo de Rice asociado al módulo $|V|$.

Sobre los 24 archivos UVFITS públicos de Sgr A\* (`2024-D02-01`, DOI [`10.25739/k39c-mh27`](https://doi.org/10.25739/k39c-mh27)) y M87\* (`2023-D01-01`, DOI [`10.25739/q46m-m857`](https://doi.org/10.25739/q46m-m857)), `v0.2.1` reproduce byte a byte las cotas de referencia H1′: con 68 503 registros y 29 937 pares `hi/lo`, la cota superior al 95 % (UL95) combinada en $\tau \in [10, 120]\,\mathrm{s}$ ($0{,}88\text{–}4{,}31\,r_g/c$ para Sgr A\*) es **$0{,}0350\text{–}0{,}0438\,\%$** y la cota conservadora (peor conjunto día-pipeline) es **$0{,}1723\,\%$**, sin exceso significativo sobre el control instrumental M87\* HOPS ($q_{\text{BH}} = 0{,}9767$ en los tres bins). Como referencia instrumental adicional corrida con `v0.2.1`, los 8 UVFITS HOPS `ALMArot` de M87\* arrojan una UL95 combinada de **$0{,}1250\text{–}0{,}1661\,\%$** y conservadora de **$0{,}2702\,\%$**, con cambios de signo en $v_{\text{net}}$ medio entre bandas `hi` y `lo` compatibles con offsets residuales de ganancia R/L. Documentamos además el bloqueo actual de una auditoría análoga sobre calibradores EHT 2017 (3C 279 y OJ 287) por ausencia de UVFITS públicos calibrados en polarización completa, junto con las salvedades físicas que impone su alta polarización lineal ($m_L \sim 5\text{–}15\,\%$).

---

## 1. Introducción

La polarimetría circular (Stokes $V$) en interferometría de muy larga línea de base (VLBI) a $230\,\mathrm{GHz}$ es sensible a la composición del plasma, la geometría magnética y la conversión de Faraday cerca del horizonte de eventos de agujeros negros supermasivos (EHT Collaboration 2023, DOI [`10.3847/2041-8213/acff70`](https://doi.org/10.3847/2041-8213/acff70); EHT Collaboration 2024, DOI [`10.3847/2041-8213/ad2df0`](https://doi.org/10.3847/2041-8213/ad2df0); Emami et al. 2021, DOI [`10.3847/1538-4357/ac2950`](https://doi.org/10.3847/1538-4357/ac2950)). Sin embargo, medir o acotar variabilidad rápida en $V/I$ sobre productos públicos calibrados del EHT enfrenta tres obstáculos instrumentales y estadísticos bien conocidos:

1. **Sesgo de Rice en el módulo $|V|$:** operar sobre $|V|/I$ en régimen de baja razón señal a ruido introduce un sesgo positivo de orden $\sigma_V \sqrt{\pi/2}$ (Rice 1944, DOI [`10.1002/j.1538-7305.1944.tb00874.x`](https://doi.org/10.1002/j.1538-7305.1944.tb00874.x); Rice 1945, DOI [`10.1002/j.1538-7305.1945.tb00453.x`](https://doi.org/10.1002/j.1538-7305.1945.tb00453.x)) que depende de la sensibilidad instantánea y puede confundirse con variabilidad real.
2. **Piso de calibración R/L y fugas polarimétricas:** las ganancias relativas entre polarizaciones derecha e izquierda ($g_R/g_L$) y los términos de fuga instrumental (*D-terms*, Hamaker et al. 1996, DOI [`10.1051/aas:1996146`](https://doi.org/10.1051/aas:1996146); EHT Collaboration 2019 Paper III, DOI [`10.3847/2041-8213/ab0c57`](https://doi.org/10.3847/2041-8213/ab0c57)) mezclan Stokes $I$, $Q$ y $U$ dentro de $V$. En los productos públicos EHT 2017, la calibración de ganancias R/L de Sgr A\* y de M87\* CASA supone $V_{\text{intrínseco}} = 0$, lo cual atenúa variaciones lentas y fija un piso sistemático de $\sim 0{,}8\text{–}1\,\%$ entre sub-bandas y pipelines.
3. **Ruido térmico en auto-varianzas:** la varianza temporal estándar de $v(t)$ en una sola banda contiene el término aditivo $\langle \epsilon^2 \rangle > 0$, cuyo descuento depende de la exactitud de los pesos de visibilidad.

El objeto de este trabajo es **estrictamente metodológico**: documentar un estimador cruzado libre de sesgo de ruido implementado en `vlbi-pol-audit` `v0.2.1`, verificar su reproducibilidad exacta sobre los datos públicos EHT 2017, cuantificar la referencia instrumental M87\* HOPS y explicitar qué puede y qué no puede afirmarse con el software y los datos disponibles.

---

## 2. Metodología

### 2.1 Datos públicos y trazabilidad

El análisis principal emplea exclusivamente productos calibrados públicos del EHT 2017 bajo licencia ODC-PDDL 1.0:

- **Sgr A\* (objetivo):** producto `2024-D02-01` (DOI [`10.25739/k39c-mh27`](https://doi.org/10.25739/k39c-mh27); EHT Collaboration 2024, DOI [`10.3847/2041-8213/ad2df0`](https://doi.org/10.3847/2041-8213/ad2df0)), 8 archivos UVFITS correspondientes a los días 096 y 097, sub-bandas `hi` ($229{,}1\,\mathrm{GHz}$) y `lo` ($227{,}1\,\mathrm{GHz}$), pipelines CASA (rPICARD; Janssen et al. 2019, DOI [`10.1051/0004-6361/201935181`](https://doi.org/10.1051/0004-6361/201935181)) y EHT-HOPS (Blackburn et al. 2019, DOI [`10.3847/1538-4357/ab328d`](https://doi.org/10.3847/1538-4357/ab328d)).
- **M87\* (control instrumental):** producto `2023-D01-01` (DOI [`10.25739/q46m-m857`](https://doi.org/10.25739/q46m-m857); EHT Collaboration 2023, DOI [`10.3847/2041-8213/acff70`](https://doi.org/10.3847/2041-8213/acff70)), 16 archivos UVFITS (días 095, 096, 100 y 101; `hi`/`lo`; CASA y HOPS `ALMArot`). Los 8 archivos HOPS `zbl-dtcal+selfcal` se excluyen por defecto (`--exclude-stage zbl`) porque la autocalibración de línea de base cero absorbe señal intra-sitio.

Cada corrida genera `run_metadata.json` con los hashes SHA-256 de todos los UVFITS de entrada, las versiones de dependencias, los parámetros de CLI y la semilla pseudoaleatoria. El Apéndice A lista los 24 hashes SHA-256 verificados. El lector propio (`fitsio.py`) implementa la especificación FITS/UVFITS de grupos aleatorios y tablas AIPS AN (Pence et al. 2010, DOI [`10.1051/0004-6361/201015362`](https://doi.org/10.1051/0004-6361/201015362)) sin requerir `astropy` en tiempo de ejecución, contrastándose contra `astropy` en la suite de pruebas.

### 2.2 Preservación de signo y convención IAU/IEEE

Siguiendo la convención IAU/IEEE de radiointerferometría (Hamaker et al. 1996, DOI [`10.1051/aas:1996146`](https://doi.org/10.1051/aas:1996146)), a partir de las correlaciones circulares $RR$ y $LL$ se construyen:

$$I = \frac{RR + LL}{2}, \qquad V = \frac{RR - LL}{2}, \qquad v_{\text{net}} = \mathrm{Re}\!\left(\frac{V}{I}\right).$$

En una línea de base intra-sitio de separación casi nula (ALMA–APEX, `AA-AP`), la visibilidad mide el flujo integrado sin resolver la estructura de escala de microsegundos de arco, por lo que $\mathrm{Re}(V/I)$ preserva el signo de la polarización circular neta y $\mathrm{Im}(V/I)$ sirve como canal de control de ruido y errores de fase. Las escalas temporales físicas se expresan en unidades de tiempo gravitacional $r_g/c = GM/c^3$, usando $M_{\text{Sgr A*}} = 4{,}0 \times 10^6\,M_\odot$ ($r_g/c = 19{,}70\,\mathrm{s}$; EHT Collaboration 2022 Paper I, DOI [`10.3847/2041-8213/ac6674`](https://doi.org/10.3847/2041-8213/ac6674)) y $M_{\text{M87*}} = 6{,}5 \times 10^9\,M_\odot$ ($r_g/c = 32\,017\,\mathrm{s} \approx 8{,}9\,\mathrm{h}$; EHT Collaboration 2019 Paper I, DOI [`10.3847/2041-8213/ab0ec7`](https://doi.org/10.3847/2041-8213/ab0ec7)).

### 2.3 Emparejamiento `hi/lo`

Los registros de las sub-bandas `hi` y `lo` se emparejan por defecto mediante vecino más cercano uno a uno con tolerancia $\pm 5\,\mathrm{s}$ (`--pairing nearest`), evitando las colisiones de redondeo en bordes de $x5{,}000\,\mathrm{s}$ observadas en el emparejamiento histórico `round(jd·86400/10)` (`--pairing legacy_round`).

### 2.4 Estimador cruzado libre de sesgo de ruido

Si el ruido térmico $\epsilon_{\text{hi}}(t)$ y $\epsilon_{\text{lo}}(t)$ de las dos sub-bandas es independiente y de media cero, mientras que una señal real $s(t)$ aparece con igual signo en ambas bandas ($v_{\text{hi}} = s + \epsilon_{\text{hi}}$, $v_{\text{lo}} = s + \epsilon_{\text{lo}}$), entonces la covarianza cruzada y la función de estructura cruzada satisfacen:

$$\mathrm{Cov}_{\times}(v_{\text{hi}}, v_{\text{lo}}) = \mathrm{Var}(s), \qquad D_{\times}(\tau) = \left\langle \big(v_{\text{hi}}(t+\tau) - v_{\text{hi}}(t)\big)\big(v_{\text{lo}}(t+\tau) - v_{\text{lo}}(t)\big) \right\rangle = 2\,\mathrm{Var}(s)\big(1 - \rho_s(\tau)\big),$$

sin término de sesgo térmico. La amplitud RMS equivalente se define como $\sigma_{\times} = \sqrt{\max(0, D_{\times}/2)}$ y la cota superior unilateral al 95 % (`UL95`) se calcula como $\sqrt{\max(0, (D_{\times} + 1{,}645\,\mathrm{SE}(D_{\times}))/2)}$, donde el error estándar se estima sobre bloques de scans independientes (o pares intra-scan con guardia de grados de libertad). Este estimador cruzado es un método original de `vlbi-pol-audit` (etiquetado `MISSING_VERIFIED_SOURCE` en `docs/FUENTES.md` por carecer de publicación previa con DOI; su insesgamiento bajo ruido térmico está verificado en `tests/test_cross_estimator_null.py`).

### 2.5 Control instrumental, pruebas nulas, inyección y diagnósticos

- **Control instrumental:** M87\* HOPS (`ALMArot`) opera como control de la misma campaña y arreglo cuya escala dinámica ($r_g/c \approx 8{,}9\,\mathrm{h}$) es $\sim 1\,625$ veces mayor que la de Sgr A\* ($19{,}7\,\mathrm{s}$), por lo que en $\tau \in [10, 120]\,\mathrm{s}$ cualquier variación observable en M87\* domina por piso instrumental. M87\* CASA se excluye del control porque su calibración R/L imponiendo $V=0$ subestima el piso.
- **Control de falsos descubrimientos (FDR):** corrección de Benjamini–Hochberg (`q_BH`; Benjamini & Hochberg 1995, DOI [`10.1111/j.2517-6161.1995.tb02031.x`](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x)).
- **Inyección y recuperación de ráfagas:** se inyectan ráfagas cuadradas de duración $20\,\mathrm{s}$ y $60\,\mathrm{s}$ a tasas de $2\,\mathrm{h}^{-1}$ y $10\,\mathrm{h}^{-1}$ aplicando la razón de conversión de Faraday entre bandas $(229{,}1/227{,}1)^{-3} = 0{,}97404$ (`FARADAY_HI_LO = 0.974`; Jones & O'Dell 1977, DOI [`10.1086/155278`](https://doi.org/10.1086/155278)), buscando la amplitud $A_{95}$ de recuperación al 95 %.
- **Diagnósticos instrumentales:** correlaciones de $v_{\text{net}}$ con elevación de ALMA, número de estaciones por scan, caídas de $\mathrm{SNR}_I$ y contraste `intra` vs. líneas `larga`.
- **Reproducibilidad de semillas:** cada prueba Monte Carlo deriva su generador mediante `SeedSequence([seed, crc32(clave)])`, haciéndola invariante al orden de ejecución.

### 2.6 Correcciones críticas implementadas en `v0.2.1`

Tras la auditoría formal de `v0.2.0` (`docs/AUDITORIA_0.2.0_20261231.md`), la versión `0.2.1` (commit `50a2530`) incorporó exclusivamente tres correcciones críticas sin alterar la lógica del estimador ni los resultados de H1′:

1. **Blindaje ante ausencia de baselines intra-sitio o grupos vacíos:** `summarize_bounds` y `audit.run` degradan explícitamente con tabla vacía bien formada y aviso en lugar de fallar con `AttributeError`/`StopIteration`, y la CLI añade `--sf-class intra|corta|larga`.
2. **Generalización de `io.py` para calibradores:** resolución de ejes FITS (`STOKES`, `FREQ`, `IF`, `RA`, `DEC`) por `CTYPEk` en lugar de índices fijos `CRVAL4/6/7`; ampliación de `NAME_RE` para aceptar `-` y `+` (como `J1924-2914` y `0851+202`); aviso `log.warning` por cada `.uvfits` descartado; y rechazo explícito con aviso de archivos con $>1$ canal o $>1$ IF (evitando promediado no controlado que contaminaría $V$ por rotación de Faraday o paso de banda).
3. **Guardias de grados de libertad y nulo degenerado:** aplicación del mínimo de grados de libertad también en `intra_scan` (evitando `amp_UL95 = 0.0` con 1 muestra por scan), advertencia cuando $N_{\text{scan}} \le 9$, y enumeración exacta de las $2^{N_{\text{scan}}}$ inversiones de signo en `burst_detection` cuando $N_{\text{scan}} \le 9$.

---

## 3. Resultados

### 3.1 Reproducción exacta de H1′ (Sgr A\* objetivo vs. M87\* HOPS control)

La corrida completa de `vlbi-pol-audit v0.2.1` (31-dic-2026) sobre los 24 UVFITS públicos reproduce **byte a byte** los 5 CSV de `validation/validacion_box/`, el archivo `resultados.json` (salvo `tiempo_s`) y los 24/24 hashes SHA-256 de `run_metadata.json`. La suite de pruebas pasa completa: **36/36** con datos reales y `astropy` (`35` pasan + `1` omitida sin datos).

- **Volumen procesado:** $68\,503$ registros y $29\,937$ pares `hi/lo`.
- **Cotas UL95 de Sgr A\* en $\tau \in [10, 120]\,\mathrm{s}$ (clase `intra` AA-AP):**
  - **UL95 combinada:** **$0{,}0350\,\% \text{–} 0{,}0438\,\%$** (`0.0003502 – 0.0004382`).
  - **UL95 por conjunto (rango):** **$0{,}0395\,\% \text{–} 0{,}1723\,\%$** (`96_casa`: `0,0395–0,0725 %`; `96_hops`: `0,0414–0,0540 %`; `97_casa`: `0,1221–0,1723 %`; `97_hops`: `0,1128–0,1392 %`).
  - **UL95 conservadora (peor conjunto):** **$0{,}1723\,\%$** (`0.0017232`).

| Bin $\tau$ (s) | $\tau / (r_g/c)$ (Sgr A\*) | UL95 combinada Sgr A\* (%) | UL95 máx. por conjunto (%) | Control M87\* HOPS RMS (%) | UL95 exceso (%) | $z_{\text{obj}-\text{ctrl}}$ | $q_{\text{BH}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| $10\text{–}30$ | $0{,}88$ | $0{,}0350$ | $0{,}1221$ | $0{,}0855$ | $0{,}0916$ | $-1{,}71$ | $0{,}9767$ |
| $30\text{–}60$ | $2{,}15$ | $0{,}0438$ | $0{,}1373$ | $0{,}0865$ | $0{,}0958$ | $-1{,}20$ | $0{,}9767$ |
| $60\text{–}120$ | $4{,}31$ | $0{,}0388$ | $0{,}1723$ | $0{,}1198$ | $0{,}1155$ | $-1{,}78$ | $0{,}9767$ |

En los tres bins de $\tau$, el estadístico de diferencia $z_{\text{obj}-\text{ctrl}}$ es negativo ($-1{,}20$ a $-1{,}78$, $q_{\text{BH}} = 0{,}9767$): Sgr A\* no muestra exceso de variabilidad intra-scan sobre el control instrumental M87\* HOPS.

- **Covarianza cruzada:** 80 de 130 pruebas arrojan $q_{\text{BH}} < 0{,}05$, reflejando estructura instrumental y offsets entre scans. Las medianas de amplitud RMS intra-sitio en $\mathrm{Re}(V/I)$ son $0{,}0700\,\%$ (`intra_scan`) y $0{,}3245\,\%$ (`entre_scans`) en Sgr A\*, frente a $0{,}1346\,\%$ (`intra_scan`) y $0{,}1206\,\%$ (`entre_scans`) en M87\* (en el canal de control $\mathrm{Im}(V/I)$: $0{,}0477\,\%$ intra-scan en Sgr A\* y $0{,}0342\,\%$ en M87\*).
- **Inyección de ráfagas ($A_{95}$):** los conjuntos del día 097 (`97_casa`, `97_hops`) ya superan el umbral sin inyección (`umbral_superado_sin_inyeccion = true`). Sobre los conjuntos del día 096 que no superan el umbral basal, el peor conjunto alcanza $A_{95} = 0{,}8\,\%$ para ráfagas de $20\,\mathrm{s}$ a $10\,\mathrm{h}^{-1}$ (`0,4 %`, en `96_casa` y `0,8 %` en `96_hops`) y $A_{95} = 0{,}4\,\%$ para ráfagas de $60\,\mathrm{s}$ a $10\,\mathrm{h}^{-1}$; a tasa de $2\,\mathrm{h}^{-1}$ ninguna amplitud del grillado alcanzó el 95 % de recuperación (`null`).
- **Diagnósticos instrumentales:** dependencia con elevación significativa ($q_{\text{BH}} < 0{,}05$) en 5/24 archivos, con número de estaciones en 1/24, fracción de baja elevación $2{,}80\,\%$, fracción de caídas de $\mathrm{SNR}_I$ $0{,}49\,\%$, artefactos $0/9$, y diferencia significativa `intra` vs. `larga` ($|z|>3$) en 14/24 archivos.

### 3.2 Referencia instrumental M87\* HOPS corrida con `v0.2.1`

Los artefactos completos (CSV, `resultados.json`, `run_metadata.json` sanitizado con los 8 SHA-256 de los UVFITS `ALMArot`, `series_hi_lo.csv` y 4 figuras PNG) se almacenan en `resultados_calibradores_2017/referencia_m87_hops/` y su informe detallado en `docs/AUDITORIA_CALIBRADORES_2017.md`.

- **Cotas UL95 de M87\* HOPS** ($\tau \in [10, 120]\,\mathrm{s}$, clase `intra` AA-AP):
  - **UL95 combinada:** **$0{,}1250\,\% \text{–} 0{,}1661\,\%$** (`0.001250 – 0.001661`).
  - **UL95 por conjunto:** **$0{,}1177\,\% \text{–} 0{,}2702\,\%$** (`95_hops`: `0,2216–0,2560 %`; `96_hops`: `0,2317–0,2702 %`; `100_hops`: `0,1177–0,1605 %`; `101_hops`: `0,1473–0,2427 %`).
  - **UL95 conservadora:** **$0{,}2702\,\%$** (`0.002702`).
- **$v_{\text{net}}$ medio por banda (clase `intra`):**
  - DOY 95: `−0,6792 %` (`hi`) vs. `+0,8825 %` (`lo`)
  - DOY 96: `−0,4567 %` (`hi`) vs. `+1,3284 %` (`lo`)
  - DOY 100: `−0,0074 %` (`hi`) vs. `+1,6748 %` (`lo`)
  - DOY 101: `−0,9723 %` (`hi`) vs. `+1,0755 %` (`lo`)
  El cambio sistemático de signo entre `hi` y `lo` evidencia offsets instrumentales residuales de ganancia R/L dependientes de banda del orden de $\sim 1\,\%$.
- **Varianza cruzada `hi/lo` en $\mathrm{Re}(V/I)$ (clase `intra`):** `intra_scan` entre **$0{,}1312\,\%$** (DOY 100) y **$0{,}3262\,\%$** (DOY 96); `entre_scans` entre **$0{,}3161\,\%$** (DOY 95) y **$0{,}8357\,\%$** (DOY 100).
- **Diagnósticos en DOY 96:** correlación significativa de `lo` con elevación ($\rho = +0{,}684$, $q_{\text{BH}} = 0{,}0070$) y de `hi` con estaciones por scan ($\rho = +0{,}740$, $q_{\text{BH}} = 4{,}39\times 10^{-4}$).
- **Validación en producción de la corrección #3 de `v0.2.1`:** DOY 95 ($N_{\text{scan}} = 5$) y DOY 100 ($N_{\text{scan}} = 6$) dispararon el aviso de espacio nulo discreto y ejecutaron la enumeración exacta de inversiones de signo ($2^5 = 32$ y $2^6 = 64$ combinaciones, respectivamente).

### 3.3 Estado de la auditoría de calibradores EHT 2017 (3C 279 y OJ 287)

La verificación en vivo del 31-dic-2026 sobre los repositorios oficiales del EHT en GitHub y DataCite (prefijo `10.25739`) confirmó que **no existen UVFITS públicos calibrados en polarización completa (full-Stokes)** para 3C 279 ni OJ 287 de la campaña EHT 2017:

- **3C 279 (`J1256-0547`):** la liberación pública `2020-D01-01` (DOI [`10.25739/vty0-ve39`](https://doi.org/10.25739/vty0-ve39); Kim et al. 2020, A&A 640, A69, DOI [`10.1051/0004-6361/202037493`](https://doi.org/10.1051/0004-6361/202037493)) contiene 8 UVFITS HOPS `netcal`, pero su polarización fue eliminada deliberadamente (`RL = LR = 0`, `RR = LL = I`, luego $V \equiv 0$). Es inutilizable para acotar Stokes $V$.
- **OJ 287 (`0851+202`):** no existe liberación calibrada pública (ni en Stokes $I$ ni full-Stokes) en GitHub ni en CyVerse Data Commons.
- **Datos L1 crudos:** los únicos datos públicos de ambos blancos son las salidas de correlador Nivel 1 de la liberación EHT 2017 (DOI [`10.25739/kat4-na03`](https://doi.org/10.25739/kat4-na03), proyectos ALMA `2016.1.01176.V` y `2016.1.01114.V`), que requieren una reducción VLBI completa con calibración polarimétrica (EHT-HOPS o CASA/rPICARD) antes de ser ingeribles. El plan técnico y de hardware se documenta en `pendientes/REDUCCION_L1_CALIBRADORES_2017.md`.

---

## 4. Discusión

### 4.1 Qué respalda y qué no respalda el método

Lo que `vlbi-pol-audit v0.2.1` **sí respalda** con evidencia reproducible:
- Un estimador cruzado `hi/lo` insesgado bajo ruido térmico independiente que preserva el signo de $v_{\text{net}} = \mathrm{Re}(V/I)$ y reproduce byte a byte las cotas de Sgr A\* ($0{,}0350\text{–}0{,}0438\,\%$ combinada; $0{,}1723\,\%$ conservadora) en $\tau \in [10, 120]\,\mathrm{s}$.
- Una cuantificación explícita del piso instrumental en M87\* HOPS ($0{,}1250\text{–}0{,}1661\,\%$ combinada; $0{,}2702\,\%$ conservadora) y de los offsets R/L entre bandas ($\sim 1\,\%$).
- Ausencia de exceso estadísticamente significativo de Sgr A\* sobre M87\* HOPS en escalas de $1\text{–}4\,r_g/c$ ($q_{\text{BH}} = 0{,}9767$).

Lo que el método **no permite afirmar**:
- No constituye evidencia positiva de emisión circular variable ni de producción de pares $e^+e^-$ en gaps magnetosféricos.
- No descarta variabilidad intrínseca que haya sido absorbida por la calibración R/L (especialmente en escalas lentas $\tau \gtrsim 1\,\mathrm{h}$), ni ráfagas de baja tasa ($2\,\mathrm{h}^{-1}$) donde la recuperación no alcanzó el 95 %.
- No prueba la dependencia $\nu^{-3}$ de la conversión de Faraday con los datos de $227{,}1 / 229{,}1\,\mathrm{GHz}$ (la separación espectral de $2{,}6\,\%$ exige una precisión muy superior al piso sistemático actual).

### 4.2 Impacto del bloqueo de calibradores y salvedad física sobre blazares

La imposibilidad actual de auditar 3C 279 y OJ 287 **no debilita** las cotas ya obtenidas para Sgr A\*, porque estas ya cuentan con M87\* HOPS de la misma campaña y arreglo como control instrumental; simplemente impide sumar por ahora un control adicional independiente.

Más importante aún, cuando se disponga de UVFITS full-Stokes calibrados de 3C 279 y OJ 287, debe aplicarse una **salvedad física central**: ambos objetos son **blazares con alta polarización lineal** ($m_L \sim 5\text{–}15\,\%$; Goddi et al. 2021, DOI [`10.3847/2041-8213/abee6a`](https://doi.org/10.3847/2041-8213/abee6a)), **no nulos garantizados de $V = 0$**. Sus mediciones de $V/I$ mezclarán inevitablemente:
1. Fuga instrumental $Q, U \to V$ mediada por D-terms residuales y rotación de ángulo paraláctico (Hamaker et al. 1996).
2. Posible polarización circular intrínseca de chorros relativistas (conversión de Faraday en plasma magnetizado; Jones & O'Dell 1977).
3. Inestabilidades de ganancia R/L.

En consecuencia, una UL95 mayor en 3C 279 u OJ 287 no invalidaría por sí sola las cotas de Sgr A\*, sino que pondría una cota conservadora a la suma de esos tres términos; inversamente, hallar cotas intra-scan comparables a M87\* HOPS ($\sim 0{,}12\text{–}0{,}27\,\%$) reforzaría la estabilidad instrumental de corto plazo en $10\text{–}120\,\mathrm{s}$.

---

## 5. Limitaciones

1. **Piso de calibración R/L:** los productos públicos de Sgr A\* y M87\* CASA se calibraron asumiendo $V_{\text{intrínseco}} = 0$. Todas las cotas reportadas son estrictamente **cotas a la variabilidad que sobrevive a la calibración**.
2. **Ausencia de calibradores full-Stokes utilizables en 2017:** 3C 279 (`2020-D01-01`) tiene $V \equiv 0$ y OJ 287 carece de liberación calibrada pública; resolver esto requiere reducir datos L1 crudos (`10.25739/kat4-na03`).
3. **Degeneración entre $V$ intrínseca y fugas instrumentales:** sin un modelo de imagen polarimétrica, el paquete no separa estructura $V$ resuelta de fugas de D-terms; por ello restringe las cotas a líneas intra-sitio (`AA-AP`).
4. **Restricción de formato:** `v0.2.1` acepta únicamente UVFITS colapsados a 1 IF × 1 canal × 4 Stokes (rechazando archivos multicanal/multi-IF con advertencia).
5. **Cobertura de pruebas automatizadas:** la cobertura de líneas medida en la auditoría de `0.2.0` es de **68 %** (669/988 sentencias), con huecos en `audit.py` (21 %) y `plots.py` (0 %); los 12 tests agregados en `0.2.1` cubren las tres correcciones críticas, pero falta una prueba de integración sintética completa de `audit.run()`.
6. **Recomendaciones abiertas de la auditoría (`docs/AUDITORIA_0.2.0_20261231.md`):**
   - *Importantes (6 abiertas):* (i) agrupar por `(source, doy, pipeline, stage, bl)` en `cross_structure_function` e inyección para campañas futuras con múltiples baselines intra-sitio; (ii) revisar `min(p_perm, p_flip)` en BH-FDR, permutación heterocedástica intra-scan y ponderación $1/(\sigma_a \sigma_b)$ en $D_\times(\tau)$; (iii) propagar `--tau-max` a `burst_detection` y usar $T = t_{\max} - t_{\min}$; (iv) elevar la cobertura de `pytest` a $\ge 85\,\%$; (v) fijar entorno reproducible con lockfile y publicar tags/releases en GitHub; (vi) incorporar los DOIs ya verificados en los docstrings del código fuente (ya cerrados en `docs/FUENTES.md`).
   - *Menores (5 abiertas):* (i) eliminar redundancias de conversión `category -> str` y doble llamada a `artefact_flags` en `audit.py`; (ii) parametrizar etiquetas en `plots.py` según el control real; (iii) añadir *type hints* en funciones públicas; (iv) ordenar `inventario.csv` por nombre base; (v) añadir diagnóstico opcional de fuga $Q, U \to V$ (correlación con $|P|/I$ y ángulo paraláctico) para futuros estudios de blazares.

---

## 6. Referencias verificadas

Todas las referencias externas con DOI fueron verificadas en vivo el 31-dic-2026 contra Crossref y DataCite (detalle completo y estado de las 32 entradas en `docs/FUENTES.md`: **28 `VERIFIED_PUBLIC`**, **4 `MISSING_VERIFIED_SOURCE`**).

### Datos observacionales
- **D1:** EHT Collaboration (2024), *EHT Sagittarius A\* Polarized Data* (`2024-D02-01`), DOI: [`10.25739/k39c-mh27`](https://doi.org/10.25739/k39c-mh27).
- **D2:** EHT Collaboration (2023), *EHT M87 Polarized Data* (`2023-D01-01`), DOI: [`10.25739/q46m-m857`](https://doi.org/10.25739/q46m-m857).
- **D4:** EHT Collaboration (2020), *First 3C279 EHT Results: Calibrated Data* (`2020-D01-01`, solo Stokes $I$), DOI: [`10.25739/vty0-ve39`](https://doi.org/10.25739/vty0-ve39).
- **D5:** EHT Collaboration (2022), *Public Data Release of the Event Horizon Telescope 2017 Observations* (L1), DOI: [`10.25739/kat4-na03`](https://doi.org/10.25739/kat4-na03).

### Literatura científica y métodos
- **P1:** EHT Collaboration (2024), *First Sagittarius A\* Event Horizon Telescope Results. VII. Polarization of the Ring*, ApJL 964, L25, DOI: [`10.3847/2041-8213/ad2df0`](https://doi.org/10.3847/2041-8213/ad2df0).
- **P2:** EHT Collaboration (2023), *First M87 Event Horizon Telescope Results. IX. Detection of Near-horizon Circular Polarization*, ApJL 957, L20, DOI: [`10.3847/2041-8213/acff70`](https://doi.org/10.3847/2041-8213/acff70).
- **P3:** Goddi, C. et al. (2021), ApJL 910, L14, DOI: [`10.3847/2041-8213/abee6a`](https://doi.org/10.3847/2041-8213/abee6a).
- **P4:** Bower, G. C. et al. (2018), ApJ 868, 101, DOI: [`10.3847/1538-4357/aae983`](https://doi.org/10.3847/1538-4357/aae983).
- **P5:** Emami, R. et al. (2021), ApJ 923, 272, DOI: [`10.3847/1538-4357/ac2950`](https://doi.org/10.3847/1538-4357/ac2950).
- **P6:** EHT Collaboration (2019), *First M87 Event Horizon Telescope Results. I. The Shadow of the Supermassive Black Hole*, ApJL 875, L1, DOI: [`10.3847/2041-8213/ab0ec7`](https://doi.org/10.3847/2041-8213/ab0ec7).
- **P7:** EHT Collaboration (2022), *First Sagittarius A\* Event Horizon Telescope Results. I. The Shadow of the Supermassive Black Hole in the Center of the Milky Way*, ApJL 930, L12, DOI: [`10.3847/2041-8213/ac6674`](https://doi.org/10.3847/2041-8213/ac6674).
- **P8:** Hamaker, J. P., Bregman, J. D. & Sault, R. J. (1996), *Understanding radio polarimetry. I. Mathematical foundations*, A&AS 117, 137–147, DOI: [`10.1051/aas:1996146`](https://doi.org/10.1051/aas:1996146).
- **P9:** EHT Collaboration (2019), *First M87 Event Horizon Telescope Results. III. Data Processing and Calibration*, ApJL 875, L3, DOI: [`10.3847/2041-8213/ab0c57`](https://doi.org/10.3847/2041-8213/ab0c57).
- **P10:** Kim, J.-Y. et al. (2020), *Event Horizon Telescope imaging of the archetypal blazar 3C 279 at an extreme 20 microarcsecond resolution*, A&A 640, A69, DOI: [`10.1051/0004-6361/202037493`](https://doi.org/10.1051/0004-6361/202037493).
- **M1:** Benjamini, Y. & Hochberg, Y. (1995), JRSS-B 57, 289–300, DOI: [`10.1111/j.2517-6161.1995.tb02031.x`](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x).
- **M2:** Rice, S. O. (1944, 1945), *Mathematical Analysis of Random Noise*, Bell Syst. Tech. J. 23 & 24, DOIs: [`10.1002/j.1538-7305.1944.tb00874.x`](https://doi.org/10.1002/j.1538-7305.1944.tb00874.x), [`10.1002/j.1538-7305.1945.tb00453.x`](https://doi.org/10.1002/j.1538-7305.1945.tb00453.x).
- **M3:** Blackburn, L. et al. (2019), *EHT-HOPS Pipeline for Millimeter VLBI Data Reduction*, ApJ 882, 23, DOI: [`10.3847/1538-4357/ab328d`](https://doi.org/10.3847/1538-4357/ab328d).
- **M4:** Janssen, M. et al. (2019), *rPICARD: A CASA-based calibration pipeline for VLBI data*, A&A 626, A75, DOI: [`10.1051/0004-6361/201935181`](https://doi.org/10.1051/0004-6361/201935181).
- **M6:** Jones, T. W. & O'Dell, S. L. (1977), *Transfer of polarized radiation in self-absorbed synchrotron sources. I*, ApJ 214, 522, DOI: [`10.1086/155278`](https://doi.org/10.1086/155278).
- **M7:** Pence, W. D. et al. (2010), *Definition of the Flexible Image Transport System (FITS), version 3.0*, A&A 524, A42, DOI: [`10.1051/0004-6361/201015362`](https://doi.org/10.1051/0004-6361/201015362).

### Entradas sin DOI público (`MISSING_VERIFIED_SOURCE`)
- **D3:** Portal índice `eventhorizontelescope.org/for-astronomers/data` (HTTP 403 a consultas automatizadas; no afecta a D1–D5).
- **M5:** Estimador cruzado `hi/lo` libre de sesgo de ruido (método original de `vlbi-pol-audit`, sin publicación previa con DOI).
- **M8:** Informe interno H1′ (documento interno de Actimbar SpA del 28-nov-2026; resumen público en `docs/INFORME_H1prima_resumen.md`).
- **C1:** Constantes físicas $G$, $M_\odot$, $c$ en `estimators.py` (valores estándar sin cita de DOI en el código fuente).

---

## Apéndice A. Hashes SHA-256 de los 24 UVFITS públicos de entrada

Extraídos de `validation/validacion_box/run_metadata.json` y verificados de forma idéntica en la corrida de `v0.2.1` (los 8 archivos marcados "Sí" en la última columna coinciden byte a byte con `resultados_calibradores_2017/referencia_m87_hops/run_metadata.json`).

| # | Archivo UVFITS | Dataset (DOI) | Bytes | SHA-256 | En ref. M87\* HOPS |
|---:|---|---|---:|---|---|
| 1 | `ER6_SGRA_2017_096_hi_casa_netcal_LMTcal_10s_ALMArot_dtermcal.uvfits` | D1 (`10.25739/k39c-mh27`) | 838080 | `28bf68413c52cbcaa549769fc48a73b5233ed3c39df2227d782b4648e4d9a4bf` | No |
| 2 | `ER6_SGRA_2017_096_lo_casa_netcal_LMTcal_10s_ALMArot_dtermcal.uvfits` | D1 (`10.25739/k39c-mh27`) | 800640 | `a69bcf3651c998cd8711255dbaa265ce5da8667a8ae24c8e1bf88959b4e3ed1f` | No |
| 3 | `ER6_SGRA_2017_097_hi_casa_netcal_LMTcal_10s_ALMArot_dtermcal.uvfits` | D1 (`10.25739/k39c-mh27`) | 950400 | `57f9ce424ea7e6e69e25c8e5ba24c681ba9b5ec673deb615d9a496123e960409` | No |
| 4 | `ER6_SGRA_2017_097_lo_casa_netcal_LMTcal_10s_ALMArot_dtermcal.uvfits` | D1 (`10.25739/k39c-mh27`) | 1088640 | `526d08cc794d103e0250e316bac951e70327561e77807d29d4b92eee0120ced2` | No |
| 5 | `ER6_SGRA_2017_096_hi_hops_netcal_LMTcal_10s_ALMArot_dtermcal.uvfits` | D1 (`10.25739/k39c-mh27`) | 806400 | `eed1a91d3dbe0fb04d0c7420fd05b08d76c888f8e6e1f445d346625ecfb83bf9` | No |
| 6 | `ER6_SGRA_2017_096_lo_hops_netcal_LMTcal_10s_ALMArot_dtermcal.uvfits` | D1 (`10.25739/k39c-mh27`) | 766080 | `bcd7dcf8503f07eb45a43fe968aafdfb44830c94aec063f9c79868028b57382a` | No |
| 7 | `ER6_SGRA_2017_097_hi_hops_netcal_LMTcal_10s_ALMArot_dtermcal.uvfits` | D1 (`10.25739/k39c-mh27`) | 941760 | `dfb0c8ff76444a65de6c7d6cb032a064d771f9955698d4e95987033f35778040` | No |
| 8 | `ER6_SGRA_2017_097_lo_hops_netcal_LMTcal_10s_ALMArot_dtermcal.uvfits` | D1 (`10.25739/k39c-mh27`) | 1088640 | `5690caebc7a15fb874f5f45782f85dae0bd35da500cb27c8cb98e93e9be95c36` | No |
| 9 | `SR2_M87_2017_095_hi_casa_EVPA_rotation+dcal+ampscale+netcal+10s-avg+RLgain-amp.uvfits` | D2 (`10.25739/q46m-m857`) | 527040 | `bb3c00e4beb6005f46ef76973483ebed7fbae3eca9afc3375fc84ea9b9fd5022` | No |
| 10 | `SR2_M87_2017_095_lo_casa_EVPA_rotation+dcal+ampscale+netcal+10s-avg+RLgain-amp.uvfits` | D2 (`10.25739/q46m-m857`) | 521280 | `1a20613ca6d5b4a1fa1938932066132ec3e99d09a99addafc4ba94a14e4b60e6` | No |
| 11 | `SR2_M87_2017_096_hi_casa_EVPA_rotation+dcal+ampscale+netcal+10s-avg+RLgain-amp.uvfits` | D2 (`10.25739/q46m-m857`) | 812160 | `508446a506de0eb54e051417b00a9bd9efe603023a7b61297c0d0643d411ae60` | No |
| 12 | `SR2_M87_2017_096_lo_casa_EVPA_rotation+dcal+ampscale+netcal+10s-avg+RLgain-amp.uvfits` | D2 (`10.25739/q46m-m857`) | 774720 | `e89eea7d42a61d90a797660c0282da2713b57667b693563b567e785028e209e8` | No |
| 13 | `SR2_M87_2017_100_hi_casa_EVPA_rotation+dcal+ampscale+netcal+10s-avg+RLgain-amp.uvfits` | D2 (`10.25739/q46m-m857`) | 256320 | `7e5dcb16ba9584a3614a87ba6347baa758120e2bddbf62b4bbd20c4ee1dc6d96` | No |
| 14 | `SR2_M87_2017_100_lo_casa_EVPA_rotation+dcal+ampscale+netcal+10s-avg+RLgain-amp.uvfits` | D2 (`10.25739/q46m-m857`) | 236160 | `9d368785dd319f7490ed603f8521c78290d57c27e82532e8495ecdc105efe2ad` | No |
| 15 | `SR2_M87_2017_101_hi_casa_EVPA_rotation+dcal+ampscale+netcal+10s-avg+RLgain-amp.uvfits` | D2 (`10.25739/q46m-m857`) | 711360 | `7bc1d6e32a20b50464ef6e065e6a4930ee54fb553b6c123805dc62827c5efc3a` | No |
| 16 | `SR2_M87_2017_101_lo_casa_EVPA_rotation+dcal+ampscale+netcal+10s-avg+RLgain-amp.uvfits` | D2 (`10.25739/q46m-m857`) | 688320 | `66d484195999d98e5bd6bd76495914c69f4b7e9783c539d641144eff36c94f9b` | No |
| 17 | `SR2_M87_2017_095_hi_hops_ALMArot.uvfits` | D2 (`10.25739/q46m-m857`) | 573120 | `26aaff4ec83d6a4bba76c984625acb1ce6756d71d77653961c05679139dc9527` | Sí |
| 18 | `SR2_M87_2017_095_lo_hops_ALMArot.uvfits` | D2 (`10.25739/q46m-m857`) | 573120 | `fa2646cf92e0647e493b5d879c0c27704cba055b06090b13d201eca472f7fab6` | Sí |
| 19 | `SR2_M87_2017_096_hi_hops_ALMArot.uvfits` | D2 (`10.25739/q46m-m857`) | 792000 | `c0313dc7dfc3041e64e3e8aad6ac3fcd7cc2b3408505da54a6179758b682906d` | Sí |
| 20 | `SR2_M87_2017_096_lo_hops_ALMArot.uvfits` | D2 (`10.25739/q46m-m857`) | 757440 | `c5711720e0a5a8549eaeb7cc3ecf59fae201c676735c6cee121ac4604a45c3f4` | Sí |
| 21 | `SR2_M87_2017_100_hi_hops_ALMArot.uvfits` | D2 (`10.25739/q46m-m857`) | 250560 | `4ff8316173899f30c2b4df8c6e38a7531d0cd58f387163bae443b305ef6f20da` | Sí |
| 22 | `SR2_M87_2017_100_lo_hops_ALMArot.uvfits` | D2 (`10.25739/q46m-m857`) | 230400 | `1d4390ea67db8ecb2ac660159229e8831a40781013611870d18ab343904f5dfc` | Sí |
| 23 | `SR2_M87_2017_101_hi_hops_ALMArot.uvfits` | D2 (`10.25739/q46m-m857`) | 708480 | `184c203e275b0abd13ef8112148cec60d4304c7d841ba051de8d088cbf64b842` | Sí |
| 24 | `SR2_M87_2017_101_lo_hops_ALMArot.uvfits` | D2 (`10.25739/q46m-m857`) | 656640 | `cdfb0dff2da40ecb7914160c80446d7584b1708e44cccd3fe30b25447c1324fd` | Sí |

---

## Apéndice B. Hashes SHA-256 de artefactos de resultados en este repositorio

| Ruta en el repositorio | SHA-256 |
|---|---|
| `validation/validacion_box/cotas_objetivo_vs_control.csv` | `a14691214145ee9f4f20eaf6e22a0fc4b9c311ff5986ff77b714064f169a16ca` |
| `validation/validacion_box/covarianza_cruzada.csv` | `10746a8fa7d2ba703bf2a5dda8127dd3e47e4524f1b34ddaf567d4b99e6b213f` |
| `validation/validacion_box/funcion_estructura_cruzada.csv` | `5ad30f3094ab58158f518580bed40d25ba350dba0d9f8bdb3be825f448412422` |
| `validation/validacion_box/inventario.csv` | `defa4fe03b1ad8ce1157b7d06965e4fade7812a7c00eca9015b80e6f99edc20d` |
| `validation/validacion_box/inyeccion_rafagas.csv` | `79b00fd4c113639be8140b8dc2e9089500ce1d1c960cb2f8b00d5460d8873a12` |
| `validation/validacion_box/resultados.json` | `f3e751b0d29dae53b770de802895d8cf90f0d80a31aec125dd337d94ec1d7e45` |
| `validation/validacion_box/run_metadata.json` | `8b6937cd529194d5c2921bc3d9d116444228e730d970f6ed7940ab5fd956f454` |
| `resultados_calibradores_2017/referencia_m87_hops/cotas_objetivo_vs_control.csv` | `54af8b6f1399ff680abb845ae4c80d83cb413eeb28b1727177cb89365742b620` |
| `resultados_calibradores_2017/referencia_m87_hops/covarianza_cruzada.csv` | `4662fcae58e961e97eca4895283571906208b3b36b93029d995dcfcd9092f6a7` |
| `resultados_calibradores_2017/referencia_m87_hops/diag_artefactos.csv` | `4d0f3d7249b80d1d90086864e4566df0444a8cf1afd32ac52bc7f696fdb07534` |
| `resultados_calibradores_2017/referencia_m87_hops/diag_elevacion.csv` | `c7ee7b388ed0844bbc2c1d060292c4eae32ebe08fc11489447ec598d0ac7da7b` |
| `resultados_calibradores_2017/referencia_m87_hops/diag_estaciones_por_scan.csv` | `78eb4b07db48f2fe79a5b4cb2852070b404c93580a44028262e935dd26e2ae11` |
| `resultados_calibradores_2017/referencia_m87_hops/diag_estaciones_vs_v.csv` | `daf3b63227c3e26a574ff10e74b2f5300d20d3554b32beeb1857a3d07aa23bde` |
| `resultados_calibradores_2017/referencia_m87_hops/diag_intra_vs_larga.csv` | `2a699fe580833da6b877401fdf3f3adccedd0cea5c5e8c4ca43d79dc1c1e11af` |
| `resultados_calibradores_2017/referencia_m87_hops/funcion_estructura_cruzada.csv` | `4a9e0069ad77d2933e938c90065750db1b727d696376e262ec2215ed5668fffb` |
| `resultados_calibradores_2017/referencia_m87_hops/inventario.csv` | `484527211408499e58b43dc12148946f254a75166e48e88989fa0bde951e8a51` |
| `resultados_calibradores_2017/referencia_m87_hops/inyeccion_rafagas.csv` | `10d256c1b471d757ec1317a0b61d178b05a523ee50a843572aff1e29831b91f4` |
| `resultados_calibradores_2017/referencia_m87_hops/medias_por_archivo_clase.csv` | `4090d2a7960529cd4aae1e1ef8489ace33c8a9cbfc0b5d2838ce45b33354db7f` |
| `resultados_calibradores_2017/referencia_m87_hops/medias_por_scan.csv` | `7982bc6c794ffc546c6b7d2807119c7d0334e9a85a664da1a6dd7b2f5926f3c7` |
| `resultados_calibradores_2017/referencia_m87_hops/series_hi_lo.csv` | `628521c02b58d15651d743d8d504442ca3fd3f4cbeea3e463b34deabae62d92c` |
| `resultados_calibradores_2017/referencia_m87_hops/resultados.json` | `173f3abead21e8ec3fcf0027879e1f38eabfc1e60ceee634cfc8fc8f59dc76b1` |
| `resultados_calibradores_2017/referencia_m87_hops/run_metadata.json` | `0dd19b55ea8d1aa3426ac6540f180deb85dda653ec96804cf21a68120d2a28cd` |
| `resultados_calibradores_2017/referencia_m87_hops/figuras/calidad.png` | `ee833941601e5c54e0d63ccc3baed7c0b19bb70a24d4ddba6a7af80cd8352a13` |
| `resultados_calibradores_2017/referencia_m87_hops/figuras/inyeccion_rafagas.png` | `df31f1d8b4ad8ef4d2156c739c0a1967406f835be42dfe769a9126f5981539c1` |
| `resultados_calibradores_2017/referencia_m87_hops/figuras/sf_cruzada_y_cotas.png` | `a6d7f26d1f9b44e929b098b3fe231f9daf7e2d940209d1462fbae63c9a299cb2` |
| `resultados_calibradores_2017/referencia_m87_hops/figuras/vnet_por_scan.png` | `6962928eb7c45cc00002f1199b4c9e2094e3351a9bb5a85197d6fd4f3b1ba029` |

---

## Apéndice C. Reproducción desde cero

Con el entorno virtual instalado (`pip install -e ".[test]"`) y los productos públicos D1 (`2024-D02-01`) y D2 (`2023-D01-01`) descargados en `data/`:

```bash
# 1. Ejecutar la suite completa de pruebas (35+1 sin datos; 36/36 con VPA_DATA y astropy)
pytest -q

# 2. Reproducir la corrida H1' (Sgr A* objetivo vs. M87* HOPS control)
vlbi-pol-audit audit --data data/ --out runs/h1_v021

# 3. Reproducir la referencia instrumental M87* HOPS
vlbi-pol-audit audit \
  --data data/2023-D01-01/hops_data \
  --out runs/ref_m87_hops \
  --target M87 --control M87 --control-pipelines hops --export-series
```

Los CSV y `resultados.json` (salvo `tiempo_s`) deben coincidir byte a byte con `validation/validacion_box/` y `resultados_calibradores_2017/referencia_m87_hops/`.
