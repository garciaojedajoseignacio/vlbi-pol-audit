# Historia del proyecto

Este documento explica, de forma transparente, cómo se llegó a `vlbi-pol-audit`: de una hipótesis inicial que
**no se sostuvo** a una herramienta de auditoría que produce **cotas** reproducibles. Se mantiene a propósito el
registro de lo que falló, porque explica cada decisión de diseño del paquete.

Fechas de noviembre de 2026. Todas las cifras provienen de las auditorías y del informe H1′ (resumen en
[`INFORME_H1prima_resumen.md`](INFORME_H1prima_resumen.md)).

## 1. Origen: hipótesis de Schwinger directo y picos de |V/I|

El trabajo partió de un borrador que proponía **producción de pares por efecto Schwinger electromagnético directo**
cerca del horizonte de agujeros negros de Kerr, con una firma observable en la polarización circular (Stokes V) a
230 GHz. El borrador reportaba, con los datos públicos EHT 2017:

- picos de **|V/I| ≈ 23–25 % en Sgr A\***, en una "ventana anómala" al final de la pista del 6 de abril;
- picos de **|V/I| ≈ 36–41 % en M87\***;
- un "nivel base" de 5–15 %, presentado como límite *inferior* y como persistente entre pipelines independientes.

## 2. Por qué no se sostuvo

Una auditoría independiente (física y de datos/código) encontró problemas de fondo:

**Física.**
- Con los campos magnéticos inferidos cerca del horizonte (10–560 G en Sgr A\*, 1–30 G en M87\*), E ≈ cB queda en
  **E/E_c ~ 10⁻¹¹–10⁻¹⁴** respecto del campo crítico de Schwinger (1,3×10¹⁸ V/m). La tasa va como exp(−πE_c/E), es
  decir, una supresión del orden de exp(−10¹¹) o más: el mecanismo está **excluido**, no "en el borde".
- Además, el plasma de la acreción supera la densidad de Goldreich–Julian en ~10⁷–10¹¹, lo que apantalla el E∥.

**Observaciones publicadas.** Las cifras chocaban con mediciones independientes: EHT (M87\*) ⟨|v|⟩ < 3,7 %;
ALMA (M87\*) |v| < 1 %; EHT (Sgr A\*) picos locales resueltos de 5–10 % y v integrado ≈ 0; ALMA (Sgr A\*)
V/I ≈ −1,0 a −1,5 %, con signo estable por años.

**Método.**
- **Se usaba |V|, no V con signo.** |V| está sesgado hacia arriba por el ruido (sesgo de Rice): con V = 0 y S/N de I
  = 5, el valor esperado de |V/I| es ~16 % y su percentil 99 ~52 %. Un "nivel base" de 5–15 % es lo que produce el
  ruido puro.
- **Corte de selección SNR_V > 1,5**: retenía solo las visibilidades donde |V| ya fluctuaba por encima de 1,5σ, lo
  que infla |V| por construcción (la mediana de SNR_V en los bins era ~2,2, justo lo esperado de ruido condicionado).
- **Máximo sobre 72 ventanas** (6 por archivo, 24 + 48), sin corrección por número de ensayos.
- **Sin errores, sin controles, sin promedios ponderados**; mezcla de líneas de base cortas y largas en la misma
  mediana de cocientes (no comparable con valores integrados de EHT o ALMA).
- **Sin verificación HOPS**: los bins de los picos existían solo para CASA, de modo que "persiste entre pipelines" no
  estaba respaldado.
- **Un nulo con V = 0 reproduce los picos**: con los mismos cortes, la simulación sin señal da 22–24 % frente al
  23–25 % observado en la ventana de Sgr A\*, donde el ruido de V es ~13 veces mayor y el S/N de I cae de ~47 a ~9.
  Con las visibilidades de SNR_V > 5, la misma ventana da 1,2–1,6 %, consistente con ALMA.
- **Coincidencia instrumental**: los bins más altos de Sgr A\* son los finales de pista de los días 096 y 097 (baja
  elevación, menos estaciones); los picos de M87\* se repiten a la misma hora UT en días consecutivos, lo que apunta a
  geometría del arreglo o calibración, no a un proceso en el horizonte (r_g/c de M87\* ≈ 9 h).

Conclusión de la auditoría: los picos eran **ruido más selección**, y la física propuesta estaba excluida por
órdenes de magnitud.

## 3. Reencuadre: H1′ (gaps magnetosféricos y cascadas) y cotas de variabilidad

La hipótesis se reformuló como **H1′**: el arrastre de marco en agujeros negros de Kerr de alto spin puede inducir
E∥ en regiones con falta de carga (*gaps*), acelerar leptones y disparar cascadas de pares (γγ, curvatura o IC) de
forma intermitente; la carga de pares modula la conversión de Faraday y, por tanto, podría producir **variabilidad**
de Stokes V a 230 GHz en escalas de r_g/c (~20 s en Sgr A\*, ~9 h en M87\*).

En lugar de buscar picos, el análisis pasó a **acotar la variabilidad** con un método que no tiene los defectos
anteriores:

- Re(V/I) **con signo**, selección solo por S/N de I (independiente del ruido de V);
- baselines **intra-sitio** (ALMA–APEX), donde la fuente no está resuelta y r = v_net;
- **covarianza y función de estructura cruzadas entre las sub-bandas** de 227 y 229 GHz, cuyo ruido térmico es
  independiente: el ruido no entra en el valor esperado, así que no hay que restar ni corregir sesgo;
- nulos por permutación e inversión de signo, Im(V/I) como control instrumental, **M87\* como control** (a τ ≪ 9 h
  H1′ no predice variabilidad intrínseca en M87\*), corrección Benjamini–Hochberg declarando el número de ensayos;
- **inyección y recuperación** de ráfagas tipo gap sobre los residuos reales.

`vlbi-pol-audit` encapsula exactamente esos métodos validados, con semillas fijas y metadatos por corrida.

## 4. Resultados finales (datos públicos EHT 2017)

- **Sin detección.** Sgr A\* no supera al control M87\* (HOPS) en ninguna de las 11 escalas de 10 s a 10 h
  (q_BH ≥ 0,39; z ≤ 1,8; q_BH = 0,98 en τ ≤ 120 s).
- **Cota a la rms de δv_net de Sgr A\* en τ = 10–120 s (≈ 0,5–6 r_g/c), 95 %:** 0,035–0,044 % combinada;
  0,039–0,172 % por conjunto (día × pipeline); **< 0,17 % conservadora**.
- **Inyección de ráfagas (A95, peor conjunto informativo):** 0,8 % para ráfagas de 20 s y 0,4 % para 60 s, a
  10 por hora; las ráfagas raras (2 por hora) no quedan acotadas en la grilla probada. El día 097 ya supera el
  umbral sin inyectar nada (al nivel del piso instrumental del control), por lo que se marca como no informativo y
  se excluye; no se interpreta como detección.
- **v_net absoluto:** cambia de signo entre sub-bandas en 13 de 16 pares (M87\* HOPS: diferencias de 1,6–2,1 %,
  40–80 veces lo que predice la conversión de Faraday): es instrumental (calibración R/L).
- **Lectura física (modelo de juguete):** una modulación coherente de la carga de leptones cumpliría f·ε < 0,03–0,16
  en escalas de r_g/c; si los episodios son incoherentes entre ~100 celdas, la cota no restringe.

## 5. Corrección del emparejamiento hi/lo respecto del informe H1′

El informe H1′ emparejaba registros hi y lo con `round(jd·86400/10)`. Las marcas de tiempo EHT 2017 caen en
x5,000 s (±1 ms), justo en el borde del redondeo: registros vecinos colisionaban en el mismo "tick", el *join*
generaba pares cruzados separados 10 s y perdía pares legítimos. El paquete empareja por **vecino más cercano, uno a
uno, con tolerancia ±5 s** (`--pairing nearest`, por defecto). Con `--pairing legacy_round` se reproducen las cifras
del informe (0,031–0,053 % combinada, < 0,16 % conservadora); con la corrección las cotas cambian ~10 %
(0,035–0,044 % y < 0,17 %). Ninguna conclusión cambia.

## 6. Qué puede y qué no puede hacer el paquete

**Puede:**
- leer UVFITS públicos EHT 2017 (1 IF × 1 canal × RR, LL, RL, LR) o CSV por visibilidad con V con signo;
- calcular Re(V/I) con signo, covarianza y función de estructura cruzadas hi×lo, cotas 95 % (combinada, por
  conjunto, conservadora y en exceso sobre el control);
- comparar con una fuente de control, aplicar nulos y corrección por ensayos, inyectar y recuperar ráfagas;
- diagnosticar elevación, pérdida de estaciones, caídas de S/N_I y diferencias intra-sitio vs líneas largas;
- dejar cada corrida reproducible (`run_metadata.json` con semilla, SHA-256, versión y commit).

**No puede:**
- **medir el v_net absoluto** en los productos 2017: la calibración R/L de los pipelines supone V = 0 y deja
  sistemáticos de ~1 % entre sub-bandas y ~0,8 % entre pipelines;
- **probar la dependencia λ³** de la conversión de Faraday: 227/229 GHz difieren solo 2,6 %; haría falta una
  precisión ~170 veces mejor que el piso sistemático (o datos a 86/345 GHz);
- hacer una **prueba nula con calibradores** (3C 279, OJ 287): no están en los productos públicos usados;
- acotar **episodios de gaps incoherentes** entre muchas celdas dentro del haz, ni ráfagas raras;
- separar estructura V resuelta de fugas de D-terms (requiere un modelo de imagen), ni cuantificar cuánta
  variabilidad absorbe la calibración: las cotas son cotas a la variabilidad **que sobrevive a la calibración**.

## 7. Próximos pasos sugeridos

Función de transferencia de la calibración R/L; modelado de V resuelta (dipolo del anillo) por scan; cantidades de
cierre en V; cruce preregistrado de V con signo con curvas de rayos X; y un protocolo preregistrado (estadístico,
bins de τ, control y umbral fijados de antemano) para los datos EHT 2018 y posteriores.

## 8. Historial de versiones publicadas

| Versión | Fecha (UTC-3) | Commit base | Resumen de cambios reales |
|---|---|---|---|
| `0.1.0` | 28-nov-2026 | `b74584c` | Versión inicial pública de `vlbi-pol-audit`: lector UVFITS propio sin `astropy`, estimador cruzado `hi/lo` libre de sesgo de ruido, preservación de signo en $\mathrm{Re}(V/I)$, control con M87\* HOPS, inyección y recuperación de ráfagas, diagnósticos de elevación/SNR, `run_metadata.json` con SHA-256 y validación H1′ en `validation/validacion_box/`. |
| `0.2.0` | 29-nov-2026 | `e83883a` / `20f3f8d` | Opción `--export-series` (`series_hi_lo.csv` con pares `hi/lo` y $V/I$ con signo para `vlbi-pol-viewer`), textos de ayuda en toda la CLI, documentación ampliada (`README.md`, `docs/HISTORY.md`, `docs/INFORME_H1prima_resumen.md`, `CHANGELOG.md`) y licencia SPDX (`setuptools>=77`). |
| `0.2.1` | 31-dic-2026 | `50a2530` | Implementación exclusiva de las 3 correcciones críticas de la auditoría `0.2.0`: (1) blindaje ante grupos vacíos o ausencia de baselines intra-sitio y nueva opción `--sf-class intra|corta|larga`; (2) resolución dinámica de ejes FITS por `CTYPEk`, ampliación de `NAME_RE` para guiones y signos más (`J1924-2914`, `0851+202`), aviso por UVFITS descartados y rechazo explícito de $>1$ canal/IF; (3) guardia de grados de libertad en `intra_scan` y enumeración exacta del nulo por inversión de signo cuando $N_{\text{scan}} \le 9$ en detección de ráfagas. +12 pruebas unitarias (36/36 pasan con datos y `astropy`; 35 pasan + 1 omitida sin datos). Reproducción de H1′ idéntica byte a byte. |
| `0.2.2` | 1-ene-2027 | `c49a8ce` | Parámetro opcional `lang` en `plots.py` (etiquetas ES/EN) y correcciones visuales de figuras; manuscrito inglés en `paper/en/` (LaTeX + PDF + 8 PNG). Estimadores y H1′ sin cambios numéricos. |
| `0.2.3` | 1-ene-2027 | `ac949b9` | Cinco mejoras científicas de la auditoría: agrupación por `(bl, stage)` en SF e inyección; corrección `--bh-method bonferroni_min` sobre `(p_perm, p_flip)` (BH 1995); propagación de `--tau-max` y `T = t.max() - t.min()`; *type hints* en API pública; diagnóstico opcional `--diag-leakage` ($Q,U\to V$, Hamaker/Sault 1996, EHT M87 VII/IX). Cotas UL95 de H1′ y M87* HOPS inalteradas; reproducción byte a byte disponible vía `--bh-method min_uncorrected`. |
| `0.2.4` | 1-ene-2027 | `df21d21` (tag `v0.2.4`) | Mejoras menores de la auditoría (#10, #11, #13): una sola llamada a `artefact_flags`, etiquetas del control real en las figuras e `inventario.csv` ordenado por nombre base; más pruebas de `plots.py`. Estimadores y cotas UL95 sin cambios; solo varía el orden de filas de `inventario.csv` en H1′. |
