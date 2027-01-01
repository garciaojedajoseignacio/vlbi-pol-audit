# Auditoría de calibradores EHT 2017 (3C 279 y OJ 287) vs. referencia instrumental M87* HOPS

**Fecha:** 31 de diciembre de 2026 (hora de Chile, UTC-3)  
**Paquete y versión:** `vlbi-pol-audit` **0.2.1** (commit `50a2530d29c975e934f4b49c88df5de2ec15f7d4`, rama `main`, árbol limpio)  
**Estado de la auditoría de calibradores:** **BLOQUEADA POR AUSENCIA DE UVFITS PÚBLICOS CALIBRADOS EN POLARIZACIÓN COMPLETA (FULL-STOKES)** para 3C 279 y OJ 287 del EHT 2017. Se completó la corrida de referencia instrumental de **M87* HOPS** con la versión 0.2.1 y la auditoría exhaustiva de disponibilidad de datos públicos. No se inventó ni interpoló ningún dato de calibradores.

---

## 1. Disponibilidad real de datos de calibradores EHT 2017 (verificación en vivo)

### 1.1 Copias locales
Se inspeccionó `<DATA>` y el directorio local de datos:
- Total de archivos `.uvfits` locales: **36** (24 entradas únicas tras deduplicación por la CLI).
- Fuentes presentes localmente: **solo M87*** (`2023-D01-01`, DOI `10.25739/q46m-m857`) y **Sgr A*** (`2024-D02-01`, DOI `10.25739/k39c-mh27`).
- Archivos de **3C 279** (`3C279`, `J1256-0547`) o **OJ 287** (`OJ287`, `0851+202`, `J0854+2006`): **0**.

### 1.2 Liberaciones públicas del EHT 2017 consultadas en vivo
1. **Portal web del EHT** (`https://eventhorizontelescope.org/for-astronomers/data`): devolvió **HTTP 403** tanto mediante consulta HTTP directa como mediante `curl`.
2. **Organización oficial en GitHub** (`github.com/eventhorizontelescope`, 23 repositorios listados vía `gh api`) y **DataCite / CyVerse Data Commons** (prefijo `10.25739`, **15/15 DOIs** del EHT listados en vivo):
   - **3C 279 — `2020-D01-01` (DOI `10.25739/vty0-ve39`, Kim et al. 2020, A&A 640, A69):** existen 8 UVFITS calibrados HOPS `netcal` (`SR1_3C279_2017_{095,096,100,101}_{hi,lo}_hops_netcal_StokesI.uvfits`), pero **toda la información de polarización fue eliminada explícitamente**. Tanto el `README.md` como `uvfits/convert_StokesI.py` del repositorio confirman que `RL = LR = 0` y `RR = LL = I`, por lo que $V = (RR - LL)/2 \equiv 0$ de forma idéntica. **Inutilizable para una auditoría de Stokes $V$.**
   - **OJ 287 (EHT 2017):** **no existe liberación pública de UVFITS calibrados (ni Stokes $I$ ni full-Stokes)** en `github.com/eventhorizontelescope` ni en CyVerse Data Commons (`10.25739`). El artículo polarimétrico de OJ 287 del EHT 2017 (A&A, DOI `10.1051/0004-6361/202555831`) no cuenta con un paquete calibrado público indexado en CyVerse ni GitHub.
   - **Liberación L1 del EHT 2017 — DOI `10.25739/kat4-na03`** (ALMA Science Portal: `https://almascience.eso.org/alma-data/eht-2017`): contiene los datos crudos de correlador **Nivel 1 (L1)** + tablas QA2 de ALMA para los códigos de proyecto `2016.1.01176.V` (**3C 279**) y `2016.1.01114.V` (**OJ 287**). Son salidas de correlador sin *fringe-fitting*, sin calibración polarimétrica ni colapso a 1 IF × 1 canal; no son ingesta directa de `vlbi-pol-audit` y requieren ejecutar un pipeline completo de reducción VLBI (EHT-HOPS o CASA/rPICARD + calibración de D-terms y ganancias R/L).

---

## 2. Referencia instrumental M87* HOPS (corrida real con `vlbi-pol-audit` v0.2.1)

Salida completa (CSV, JSON, figuras PNG y `run_metadata.json` con hashes SHA-256) en:
`resultados_calibradores_2017/referencia_m87_hops/`

- **Entradas:** 8 UVFITS `SR2_M87_2017_{095,096,100,101}_{hi,lo}_hops_ALMArot.uvfits` (los 8 archivos `zbl-dtcal+selfcal` fueron descartados automáticamente con aviso explícito según la regla `--exclude-stage zbl`).
- **Cotas UL95 de referencia M87* HOPS** ($\tau \in [10, 120]$ s, clase `intra` AA-AP):
  - **UL95 combinada:** `0,1250 % – 0,1661 %` (`0.001250 – 0.001661`)
  - **UL95 por conjunto:** `0,1177 % – 0,2702 %` (`0.001177 – 0.002702`)
  - **UL95 conservadora:** `0,2702 %` (`0.002702`)
  - **Inyección de ráfagas:** ninguna combinación del grillado alcanzó recuperación en M87* HOPS (`null` en las 4 celdas de resumen).

### 2.1 $v_{\text{net}}$ medio por banda (clase `intra`, AA-AP)
| DOY | Banda | $N$ | $\mathrm{Re}(V/I)$ medio (%) | Error (%) | $\chi^2_{\text{red}}$ |
|---:|:---:|---:|---:|---:|---:|
| 95 | hi | 191 | -0.6792 % | 0.0237 % | 1.96 |
| 95 | lo | 191 | 0.8825 % | 0.0232 % | 1.64 |
| 96 | hi | 603 | -0.4567 % | 0.0122 % | 3.53 |
| 96 | lo | 516 | 1.3284 % | 0.0128 % | 2.92 |
| 100 | hi | 186 | -0.0074 % | 0.0216 % | 4.80 |
| 100 | lo | 139 | 1.6748 % | 0.0228 % | 6.30 |
| 101 | hi | 767 | -0.9723 % | 0.0121 % | 18.63 |
| 101 | lo | 645 | 1.0755 % | 0.0119 % | 1.70 |

Se observa un cambio de signo entre `hi` y `lo` en los días 095 y 096 (p. ej. día 095: `-0,6792 %` en `hi` frente a `+0,8825 %` en `lo`), consistente con offsets instrumentales residuales de ganancia R/L dependientes de banda.

### 2.2 Covarianza cruzada `hi/lo` en $\mathrm{Re}(V/I)$ (clase `intra`)
| DOY | Régimen | $N$ | $C_\times$ | $\mathrm{UL}_{95}$ amplitud (%) | $q_{\text{BH}}$ |
|---:|:---|---:|---:|---:|---:|
| 95 | intra_scan | 191 | 2.580e-6 | 0.2049 % | 0.0080 |
| 95 | entre_scans | 5 | 3.616e-6 | 0.3161 % | 0.1817 |
| 96 | intra_scan | 432 | 2.015e-6 | 0.3262 % | 0.0306 |
| 96 | entre_scans | 21 | 1.487e-5 | 0.4665 % | 0.0014 |
| 100 | intra_scan | 139 | 7.528e-7 | 0.1312 % | 0.1378 |
| 100 | entre_scans | 6 | 4.033e-5 | 0.8357 % | 0.0033 |
| 101 | intra_scan | 613 | 4.147e-6 | 0.2520 % | 0.0052 |
| 101 | entre_scans | 20 | 4.915e-6 | 0.4022 % | 0.1275 |


### 2.3 Diagnósticos de elevación y número de estaciones en M87* HOPS
- **Elevación (`diag_elevacion.csv`):** correlación significativa tras BH-FDR solo en DOY 096 `lo` ($\rho = +0{,}684$, $p = 8{,}77 \times 10^{-4}$, $q_{\text{BH}} = 0{,}0070$); el resto de días/bandas queda con $q_{\text{BH}} > 0{,}11$.
- **Estaciones por scan (`diag_estaciones_vs_v.csv`):** correlación significativa tras BH-FDR en DOY 096 `hi` ($\rho = +0{,}740$, $p = 5{,}49 \times 10^{-5}$, $q_{\text{BH}} = 4{,}39 \times 10^{-4}$). En DOY 095 ($N_{\text{scan}} = 5$) y DOY 100 ($N_{\text{scan}} = 6$) el código 0.2.1 emitió el aviso de espacio nulo degenerado y aplicó enumeración exacta ($2^5 = 32$ y $2^6 = 64$ estados) en `burst_detection`.

---

## 3. Tabla comparativa de cotas: calibradores EHT 2017 vs. M87* HOPS

| Fuente | Datos públicos full-Stokes 2017 | UL95 combinada (%) | UL95 conservadora (%) | Diferencia vs. M87* HOPS |
|:---|:---|---:|---:|:---|
| **M87* HOPS** (referencia) | Sí (`10.25739/q46m-m857`, 8 UVFITS `ALMArot`) | 0,1250 – 0,1661 % | 0,2702 % | Referencia (0,0000 pp) |
| **3C 279** (`J1256-0547`) | **No** (`2020-D01-01` / `10.25739/vty0-ve39` es solo Stokes $I$, $V \equiv 0$; L1 crudo en `10.25739/kat4-na03`, `2016.1.01176.V`) | N/D | N/D | No calculable sin UVFITS full-Stokes calibrados |
| **OJ 287** (`0851+202`) | **No** (sin release calibrado público; L1 crudo en `10.25739/kat4-na03`, `2016.1.01114.V`) | N/D | N/D | No calculable sin UVFITS full-Stokes calibrados |

---

## 4. Valoración científica: ¿fortalece o debilita el paper de cotas?

1. **No debilita las cotas de Sgr A* ya obtenidas, pero impide sumar por ahora un control adicional independiente de calibradores 2017:** la auditoría actual ya descansa en M87* HOPS (`2023-D01-01`) como control instrumental de la misma campaña EHT 2017, con el mismo arreglo y la misma base intra-sitio AA-AP. La ausencia de UVFITS públicos full-Stokes para 3C 279 y OJ 287 es una limitación del archivo público del EHT, no un fallo del estimador ni del software `vlbi-pol-audit` 0.2.1.
2. **Advertencia metodológica crítica cuando existan datos full-Stokes de 3C 279 y OJ 287:** ambos objetos son **blazares con alta polarización lineal** ($m_L \sim 5\text{–}15\,\%$), **no nulos garantizados de $V = 0$**. Por lo tanto:
   - Existe fuga instrumental $Q, U \to V$ acoplada a los errores residuales de D-terms y ángulos paralácticos variables con la elevación, además de una posible componente intrínseca de Stokes $V$ (conversión de Faraday en el jet relativista).
   - En consecuencia, **una cota UL95 más alta o una varianza cruzada `hi/lo` significativa en 3C 279 u OJ 287 NO invalidaría por sí sola las cotas sobre Sgr A*** ni probaría un sesgo instrumental no controlado; solo pondría una cota superior conservadora a la suma de (fuga $Q,U \to V$ + $V$ intrínseca + inestabilidad de ganancia R/L).
   - A la inversa, si al obtenerse datos calibrados full-Stokes sus cotas intra-scan resultaran comparables a M87* HOPS ($\sim 0{,}12\text{–}0{,}27\,\%$), eso **fortalecería** el argumento de estabilidad instrumental de corto plazo en escalas de 10–120 s.
3. **Qué falta para ejecutar la auditoría completa de calibradores:** obtener UVFITS calibrados en polarización completa (RR, LL, RL, LR con calibración D-term y ganancia R/L) de 3C 279 y/o OJ 287 —ya sea esperando una liberación L2 polarimétrica oficial del EHT o reduciendo los datos L1 públicos de `10.25739/kat4-na03` (`2016.1.01176.V` y `2016.1.01114.V`) mediante EHT-HOPS o rPICARD— y luego correr `vlbi-pol-audit audit` v0.2.1 (con `--sf-class` si faltara AA-AP).
