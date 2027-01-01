# Pendiente — Reducción L1 de calibradores del EHT 2017 (3C 279 y OJ 287)

**Estado:** documentado, no iniciado. No ejecutar hasta orden expresa del usuario.
**Fecha:** 31 de diciembre de 2026

---

## 1. Contexto

`vlbi-pol-audit` 0.2.1 está publicada en GitHub (commit `50a2530d`), con las 3 correcciones críticas de la auditoría implementadas y la suite en verde: 36 tests con datos reales y 35 más 1 omitido sin datos. Las cotas de H1′ se mantienen idénticas byte a byte (UL95 combinada 0,0350–0,0438 %, conservadora 0,1723 %).

La auditoría de calibradores está **bloqueada**: no existen UVFITS full-Stokes públicos calibrados para 3C 279 ni para OJ 287 de la campaña EHT 2017. La liberación `2020-D01-01` de 3C 279 (DOI `10.25739/vty0-ve39`) tiene la polarización eliminada a propósito (`RL = LR = 0`, `RR = LL = I`, es decir `V ≡ 0`), y de OJ 287 no hay release calibrado público.

## 2. Objeto

Reducir los datos L1 crudos del DOI `10.25739/kat4-na03` (ALMA Science Portal, https://almascience.eso.org/alma-data/eht-2017) para los proyectos `2016.1.01176.V` (3C 279) y `2016.1.01114.V` (OJ 287), con EHT-HOPS o CASA/rPICARD, hasta obtener UVFITS full-Stokes calibrados (`RR`, `LL`, `RL`, `LR`, con D-terms y ganancias R/L) que `vlbi-pol-audit` 0.2.1 pueda ingerir.

## 3. Requisitos de máquina

- `antix1` accesible por la VPN (`10.0.0.19`). A la fecha lleva días sin responder.
- Cientos de GB de disco libre para los L1 y los productos intermedios.
- RAM suficiente para el *fringe-fitting* (antix1, con ~1,8 GB, es insuficiente: hay que evaluar otra máquina).
- Al menos un día de cómputo continuo por fuente.

## 4. Requisitos mínimos de hardware

- Al menos **16 GB de RAM**.
- Procesador de **4 núcleos o más**.
- **1 TB de disco libre** para los datos L1 y los productos intermedios.
- Sistema operativo **Linux**, preferentemente Ubuntu o Debian, porque EHT-HOPS está pensado para ese entorno.
- Si se usa rPICARD con CASA, sumar **8 GB adicionales de RAM** para Java y el sobrecosto de CASA.

Una workstation de escritorio de hace cinco años cumple de sobra; no se necesita un servidor.

## 5. Pasos concretos

1. Descargar los L1 del portal ALMA para ambos proyectos.
2. Instalar y configurar EHT-HOPS o rPICARD con las tablas QA2 de ALMA.
3. *Fringe-fitting* y calibración polarimétrica por fuente (D-terms y ganancias R/L).
4. Colapsar a 1 IF × 1 canal.
5. Validar con `vlbi-pol-audit` 0.2.1 que los archivos son ingeribles; `NAME_RE` ya acepta guiones y signos más (`J1256-0547`, `0851+202`).
6. Correr la auditoría con `--sf-class intra` contra la referencia M87* HOPS.
7. Comparar las cotas UL95 y documentar las diferencias.

## 6. Salvedad científica

3C 279 y OJ 287 son blazares de alta polarización lineal (5–15 %), no nulos garantizados de `V = 0`. Sus cotas mezclarán fuga `Q,U → V` por D-terms residuales con posible `V` intrínseca, así que una cota alta no prueba por sí sola una falla instrumental. Interpretar en consecuencia.

## 7. Criterios de éxito

- UVFITS full-Stokes válidos por fuente.
- Cotas UL95 comparables con la referencia M87* HOPS (0,12–0,27 %).
- Reporte en `resultados_calibradores_2017/` con `run_metadata.json` y hashes SHA-256.
