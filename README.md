# vlbi-pol-audit

Auditoría reproducible de **polarización circular (Stokes V con signo)** en datos VLBI/EHT.
Encapsula los métodos validados en el informe H1′ (`resultados_gaps_H1prima`, 28-nov-2026):

| Método | Módulo |
|---|---|
| Re(V/I) **con signo** (nunca \|V\| como estimador principal) | `estimators.signed_ratio`, `io.finalize` |
| Covarianza cruzada hi×lo, **libre de sesgo de ruido** | `estimators.cross_covariance` |
| Función de estructura cruzada D_x(τ) | `estimators.cross_structure_function` |
| Cotas superiores 95 % a la variabilidad | `estimators.upper_limit`, `summarize_bounds` |
| M87\* como control instrumental | `null_tests.reference_control` |
| Inyección/recuperación de ráfagas con semilla fija | `null_tests.burst_detection`, `recover_burst` |
| Calidad: elevación, estaciones, caídas de S/N_I, intra-sitio vs largas | `diagnostics` |

Dependencias del núcleo: numpy, scipy, pandas, matplotlib. **No requiere astropy**: el UVFITS se lee
con un lector FITS mínimo propio (`fitsio.py`), contrastado en los tests contra astropy cuando está instalado.

## Contexto científico (lo que la herramienta **no** afirma)

- El estimador de varianza cruzada entre sub-bandas es libre de sesgo de ruido (ver abajo y `tests/`).
- Las cotas a la variabilidad de v_net de Sgr A\* en escalas de r_g/c (≈20 s) son ~0,03–0,16 % (informe H1′).
- Los picos antiguos de \|V/I\| no sobreviven al uso de V con signo ni a los controles.
- **El v_net absoluto no es medible de forma fiable** con los productos públicos EHT 2017 por sistemáticos de
  calibración R/L (el signo cambia entre sub-bandas en 13 de 16 pares). Solo la *variabilidad* dentro de un
  mismo conjunto es accesible, y con un piso instrumental (M87\*).
- Ningún resultado de esta herramienta es una detección de pares/gaps (H1′): son cotas.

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

## Instalación reproducible

Requiere Python ≥ 3.9. Probado con Python 3.13, numpy 2.5, scipy 1.18, pandas 3.1, matplotlib 3.11
(Debian 13 y antiX Linux, 1,8 GB de RAM: la auditoría completa usa ~250 MB).

```bash
git clone https://github.com/garciaojedajoseignacio/vlbi-pol-audit.git
cd vlbi-pol-audit
python3 -m venv .venv
.venv/bin/pip install -e ".[test]"          # opcional: ".[test,astropy]" para contrastar el lector UVFITS
.venv/bin/pytest                             # 22 pruebas; la de UVFITS real se omite si no hay datos
```

Para que `pytest` también pruebe el lector con un UVFITS real, defina `VPA_DATA=/ruta/a/los/uvfits`.

### Datos

Productos públicos EHT 2017 (no incluidos en el repositorio):
- Sgr A\* polarimétrico: EHT Collaboration 2024, data release `2024-D02-01` (bandas hi/lo, pipelines CASA y HOPS).
- M87\* polarimétrico 2017 (EHT Collaboration 2021/2023), bandas hi/lo, CASA y HOPS.

### Corrida de auditoría

```bash
.venv/bin/vlbi-pol-audit -v audit --data /ruta/a/los/uvfits --out runs/validacion --seed 20261128
```

### Ejemplos

- `examples/synthetic_example.py`: nulo V = 0, función de estructura cruzada y recuperación de una ráfaga, con
  datos sintéticos (no requiere UVFITS).
- `examples/cli_example.sh`: `selftest` y auditoría completa por CLI.

### Validación incluida

`validation/validacion_box/` contiene el resumen de la corrida de validación sobre los 24 UVFITS públicos
(Sgr A\* + M87\*): `resultados.json`, `cotas_objetivo_vs_control.csv`, `funcion_estructura_cruzada.csv`,
`covarianza_cruzada.csv`, `inyeccion_rafagas.csv`, `inventario.csv` y `run_metadata.json` (rutas reemplazadas
por `<DATA>`; SHA-256 de cada entrada intactos para verificar que se usan los mismos archivos).

Resultado (τ = 10–120 s ≈ 0,5–6 r_g/c de Sgr A\*, emparejamiento `nearest`): cota 95 % a la rms de δv_net
**0,035–0,044 % combinada**, 0,039–0,172 % por conjunto, **< 0,17 % conservadora**; Sgr A\* nunca supera al control
M87\* HOPS (z ≤ 1,8; q_BH ≥ 0,40). Con `--pairing legacy_round` se reproducen las cifras del informe H1′
(0,031–0,053 % combinada, < 0,16 % conservadora). **No hay detecciones.** Una segunda corrida en otra máquina
(antiX, mismas entradas por SHA-256) dio resultados idénticos bit a bit.

## Uso

```bash
# auditoría completa (busca *.uvfits recursivamente; deduplica copias idénticas por SHA-256)
vlbi-pol-audit -v audit --data ~/eht-data ~/Descargas/2024-D02-01-main --out runs/2017

# reproducir bit a bit el emparejamiento del informe H1' (ver "Diferencias con el informe")
vlbi-pol-audit audit --data ... --out runs/legacy --pairing legacy_round

# autoverificación sin datos
vlbi-pol-audit selftest --out runs/selftest
```

Opciones: `--target SGRA --control M87 --control-pipelines hops --exclude-stage zbl --snr-min 10 --seed 20261128
--nperm 2000 --nsim 500 --nnull 300 --ninj 60 --tau-max 120 --el-min 15 --snr-drop-frac 0.5 --skip-injection
--skip-crosscov --no-plots`. También acepta `--csv` con columnas `source, band (hi|lo), jd, st1, st2, u, v, I_re,
I_im, V_re, V_im, sigma_I` (opcionales: `sigma_V, el1, el2, pipeline, stage, doy, scan, file, freq_GHz`); V debe venir
con signo.

Salidas en `--out`: `run_metadata.json` (siempre, también si falla: fecha, comando, parámetros, semilla, SHA-256 y
tamaño de cada entrada, duplicados descartados, versión, commit git y si el árbol está sucio, versiones de
dependencias), `resultados.json`, `inventario.csv`, `medias_por_archivo_clase.csv`, `medias_por_scan.csv`,
`covarianza_cruzada.csv`, `funcion_estructura_cruzada.csv`, `cotas_objetivo_vs_control.csv`, `inyeccion_rafagas.csv`,
`diag_*.csv` y `figuras/*.png`.

## Diferencias con el informe H1′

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
