# Cambios del manuscrito inglés para vlbi-pol-audit 0.2.4

Fecha: 1 de enero de 2027 (hora de Chile).

Se actualizó `paper/en/` para que describa el software publicado 0.2.4 (commit de software `df21d21`). No se modificó el código ni las salidas de referencia de H1′ y M87* HOPS. No se regeneraron figuras: ninguna muestra los valores `q_BH` de la covarianza cruzada que cambiaron.

## Inconsistencias corregidas

- La versión citada era v0.2.1 en el título, la línea de software, el resumen, el objetivo, los resultados, la leyenda de la tabla de cotas, la discusión, las limitaciones y la disponibilidad de código. Ahora se cita v0.2.4. v0.2.4 está publicada en https://github.com/garciaojedajoseignacio/vlbi-pol-audit con el tag v0.2.4, que apunta a df21d21e97928ef1034607604b0bf4899035a172.
- El método FDR solo decía «corrección de Benjamini–Hochberg». Se describe el defecto `--bh-method bonferroni_min`: `p_comb = min(1, 2 min(p_perm, p_flip))` y luego BH. Se mencionan las opciones heredadas `min_uncorrected` y `separate`. Se aclara que el `q_BH = 0.9767` de la comparación objetivo–control no es una combinación de dos nulos y no cambia.
- El conteo de covarianza cruzada de H1′ decía 80/130. Con el defecto es 70/130; 80/130 queda como el resultado de la regla heredada. En la referencia M87* HOPS se añade 23/42 frente a 26/42 de la regla heredada. Las cotas UL95 no cambian.
- Se documentan la agrupación por `(baseline, stage)`, la propagación de `--tau-max` con `T = t.max() - t.min()`, y el diagnóstico opcional `--diag-leakage`. En M87* HOPS, la modulación 2ψ tiene `q_BH < 0.05` en 7/8 archivos y la correlación con |P|/I en 5/8.
- La afirmación de coincidencia byte a byte con los archivos archivados se matiza: con el defecto cambian la columna `q_BH` de `covarianza_cruzada.csv` y, solo en H1′, el orden de filas de `inventario.csv` (20 de 24 filas, mismo contenido). Con `min_uncorrected`, la covarianza cruzada coincide y el inventario de H1′ sigue diferiendo solo en el orden.
- Se actualizan el conteo de pruebas (63) y la cobertura registrada (95 %), y se deja de presentar como abiertas las recomendaciones ya cerradas en 0.2.2–0.2.4.
- Se añadieron tres referencias con DOI verificado en Crossref: Sault, Hamaker & Bregman 1996 (10.1051/aas:1996100), Hamaker & Bregman 1996 (10.1051/aas:1996147) y Benjamini & Yekutieli 2001 (10.1214/aos/1013699998). Benjamini & Hochberg 1995 y Hamaker, Bregman & Sault 1996 ya estaban en la bibliografía.
- `arxiv_metadata.txt`: versión 0.2.4 y 23 páginas. El resumen solo cambia la versión; 1722 caracteres ASCII.

## Verificación numérica

Reejecuciones en `/tmp/paper024`, fuera del repositorio:

- H1′ defecto: 70/130 con `q_BH < 0.05`; solo cambia la columna `q_BH` de `covarianza_cruzada.csv`, además del orden de `inventario.csv`.
- H1′ `min_uncorrected`: 80/130; `covarianza_cruzada.csv` idéntico al archivo; inventario distinto solo en orden.
- M87* HOPS defecto: 23/42; solo cambia `q_BH` en `covarianza_cruzada.csv`.
- M87* HOPS `min_uncorrected`: 26/42; CSV idénticos, incluido el inventario.
- M87* HOPS con `--diag-leakage`: `fuga_pol_2pa_q_lt_0p05 = 7/8`, `fuga_pol_pa_q_lt_0p05 = 7/8`, `fuga_pol_mlin_q_lt_0p05 = 5/8`.

## Revisión para la publicación

- El manuscrito y los metadatos indican que v0.2.4 está publicada en https://github.com/garciaojedajoseignacio/vlbi-pol-audit con el tag `v0.2.4`.
- Se actualizó a v0.2.4 la mención del aviso de nulos degenerados, se añadió v0.2.4 a la verificación de los hashes de entrada y se precisó que la ventana de 10--120 s de la inyección de ráfagas es la predeterminada.
- Se actualizaron README y `docs/HISTORY.md`. La traducción Markdown anterior (`stokes_v_bounds_v021_en.md`) conserva su contenido histórico e incluye un aviso que remite al manuscrito actual.
