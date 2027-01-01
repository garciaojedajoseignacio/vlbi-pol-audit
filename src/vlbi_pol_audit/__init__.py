"""vlbi-pol-audit: auditoría de polarización circular (Stokes V) en datos VLBI/EHT.

Métodos validados en el informe H1' (resultados_gaps, 28-nov-2026):
  * Re(V/I) con signo (nunca |V| como estimador principal),
  * covarianza cruzada entre sub-bandas independientes (hi x lo), libre de sesgo de ruido,
  * función de estructura cruzada D_x(tau),
  * cotas superiores 95 % a la variabilidad,
  * fuente de referencia (M87*) como control instrumental,
  * inyección/recuperación de ráfagas con semilla fija.
"""
__version__ = "0.2.3"
