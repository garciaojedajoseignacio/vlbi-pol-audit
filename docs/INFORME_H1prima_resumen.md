# Resumen del informe H1′

**Título original:** *Cotas a la variabilidad de Stokes V en EHT 2017 (Sgr A\* y M87\*) y su lectura en términos de
gaps y cascadas de pares* (28 de noviembre de 2026). Este es un resumen fiel del informe; las cifras del paquete
(versión ≥ 0.1) difieren ~10 % por la corrección del emparejamiento hi/lo (ver [`HISTORY.md`](HISTORY.md) §5).

## Datos

| Producto | Fuente | Archivos | Calibración R/L (según el README del producto) |
|---|---|---|---|
| `2024-D02-01` | Sgr A\* | 8 (CASA y HOPS × días 096/097 × hi/lo), 10 s | ganancias R/L calibradas suponiendo V intrínseco = 0 |
| `2023-D01-01` | M87\* | 24 (CASA, HOPS-ALMArot y HOPS-zbl × 4 días × hi/lo), 10 s | CASA: V = 0 supuesto; HOPS: ajuste global multi-fuente |

En total, 200 455 visibilidades. Los productos no incluyen calibradores (3C 279, OJ 287), así que esa prueba nula no
fue posible.

## Métodos

1. **Estadístico sin sesgo:** r = Re(V/I) = Re(V I\*)/|I|², σ_r = σ_V/|I|; selección **solo** por S/N de I > 10.
   Im(V/I) como control instrumental.
2. **Baseline intra-sitio** ALMA–APEX (|uv| ≈ 2 Mλ): no resuelve las fuentes, r mide v_net.
3. **Varianza y función de estructura cruzadas** entre hi (≈ 229 GHz) y lo (≈ 227 GHz), con ruido independiente:
   estiman la varianza compartida sin restar ruido y sin el sesgo de |V|.
4. **Nulos:** permutación temporal (2000), inversión de signo por scan (2000; 500 en la función de estructura), ruido
   simulado para Lomb-Scargle, Im(V/I), **M87\* HOPS como control instrumental** (en CASA V se fuerza a ~0),
   jackknife de pipeline y de banda, inyección y recuperación de ráfagas.
5. **Ensayos:** Benjamini–Hochberg por familia con el número de ensayos declarado (128, 143, 252 y 11 × 2).
6. **Modelo de juguete** para la traducción física: v ∝ N_lep por conversión de Faraday; un episodio aumenta N_lep en
   ε en una región con fracción f del flujo convertido: δv ≈ f·ε·|v̄| con |v̄| = 1 %; incoherencia en N celdas debilita
   la cota en √N.

## Resultados

1. **Ninguna firma de H1′ sobrevive a los controles.** Ninguna variabilidad de V/I en Sgr A\* supera el piso de M87\*
   (q_BH ≥ 0,40 en las 11 escalas de 10 s a 10 h); no hay periodicidades distinguibles del ruido rojo instrumental.
2. **Cota en escalas de r_g/c (10–120 s ≈ 0,5–6 r_g/c):** día 096, rms δv_net < 0,04–0,07 %; día 097, varianza
   compartida de 0,08–0,12 % al nivel del piso de M87\* (0,06–0,19 %); **combinada < 0,03–0,05 %**; **conservadora
   < 0,16 %**.
3. **Ráfagas tipo gap:** excluidas las de 60 s con amplitud ≥ 0,4 % y las de 20 s con ≥ 0,8 %, a 10 por hora; las de
   2 por hora no quedan acotadas.
4. **Lectura física:** f·ε < 0,03–0,05 (combinado) o < 0,16 (conservador) para modulación coherente; sin poder
   restrictivo si es incoherente en ~100 celdas.
5. **v_net absoluto no medible:** en M87\* HOPS cambia de signo entre bandas los 4 días (diferencia 1,6–2,1 %,
   |z| = 20–56); Sgr A\* CASA hi desplazada ~−2 %. Faraday predice solo un 2,6 % relativo: las diferencias son
   instrumentales (piso ≈ 1 % entre bandas, ≈ 0,8 % entre pipelines). El signo es inconsistente en 13 de 16 pares.
6. **λ³ no comprobable** con 227/229 GHz (haría falta ~170 veces más precisión).
7. **"Ventana anómala" de Sgr A\*** con V con signo: cambio de +0,2 a +0,6 % (no 20 %), coincidente con la caída de
   elevación de ALMA; lo más parsimonioso es un efecto instrumental.
8. **V depende de la estación** (homogeneidad rechazada en 16 de 24 archivos): offsets de ganancia R/L por estación
   dominan la V en líneas largas.
9. **Elección del control (transparencia):** con M87\* CASA + HOPS como control, un exceso de Sgr A\* en 40 min–5 h
   salía con q_BH ≈ 0,006; desaparece al excluir CASA (donde el piso está subestimado). Es el tipo de decisión que
   conviene preregistrar.

## Valoración

No hay un hallazgo positivo a favor de H1′ ni una refutación fuerte. Lo defendible es una **nota de cotas y
método**: (i) el estimador cruzado entre bandas, libre de sesgo, aplicado a v_net intra-sitio; (ii) la cota a la
variabilidad de v_net de Sgr A\* en escalas de r_g/c; (iii) la cuantificación del piso sistemático de V en los
productos públicos 2017. No alcanza para afirmar evidencia de pares ni de gaps. Las cotas son cotas a la
variabilidad que **sobrevive a la calibración R/L** (que supone V = 0).

## Análisis adicionales propuestos

Función de transferencia de la calibración; modelado de V resuelta por scan; cantidades de cierre en V; cruce con
rayos X preregistrado; variabilidad correlacionada de EVPA/RM y v; HOPS-zbl frente a ALMArot como jackknife de
fugas; preregistro antes de aplicar el método a los datos 2018 y posteriores.

## Referencias

- EHT Collaboration 2024, ApJL 964, L25 (Sgr A\* Paper VII) — doi:10.3847/2041-8213/ad2df0
- EHT Collaboration 2023, ApJL 957, L20 (M87\* Paper IX) — doi:10.3847/2041-8213/acff70
- Goddi, C. et al. 2021, ApJL 910, L14 — doi:10.3847/2041-8213/abee6a
- Bower, G. C. et al. 2018, ApJ 868, 101 — doi:10.3847/1538-4357/aae983
- Emami, R. et al. 2021, ApJ 923, 272 — doi:10.3847/1538-4357/ac2950
- Productos EHT 2024-D02-01 (doi:10.25739/k39c-mh27) y 2023-D01-01 (doi:10.25739/q46m-m857)

## Nota de reproducción en v0.2.1 (31-dic-2026)

La corrida completa de H1′ fue repetida con `vlbi-pol-audit 0.2.1` (commit `50a2530`) el 31-dic-2026 sobre los mismos 24 UVFITS públicos (8 de Sgr A\* `2024-D02-01` y 16 de M87\* `2023-D01-01`). Los cinco CSV de `validation/validacion_box/` (`cotas_objetivo_vs_control.csv`, `covarianza_cruzada.csv`, `funcion_estructura_cruzada.csv`, `inventario.csv`, `inyeccion_rafagas.csv`), el archivo `resultados.json` (salvo `tiempo_s`) y los 24/24 hashes SHA-256 de `run_metadata.json` coinciden **byte a byte** con la referencia original (68 503 registros, 29 937 pares `hi/lo`, UL95 combinada `0,0350–0,0438 %`, conservadora `0,1723 %`).
