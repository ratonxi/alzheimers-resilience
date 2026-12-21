[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Cómo se reprodujo la selección en prefrontal

21 de diciembre de 2026 · [Grados de libertad](R84_GRADOS.md) · [Escala y lote](R84_PFC_ESCALA.md) · [Comprobación en clases adicionales](R84_PFC_REPRODUCIR.md)

Se puede recuperar la lista completa de 270 asociaciones del ARN con la edad en la tabla S3 de [Catching y colaboradores](https://pmc.ncbi.nlm.nih.gov/articles/PMC13137218/) a partir del [archivo procesado](https://zenodo.org/records/20834804). El criterio que reproduce la selección contiene un umbral sobre el tamaño de la pendiente. Es relevante al buscar genes poco abundantes, que quedan en desventaja en una escala de cuentas por millón.

## De 53 a 270

La ruta de [código disponible](https://github.com/NIH-CARD/scMAVERICS/blob/0ddde6e6b27e6116ce48a6a31066a16170801bea/scripts/linear_regression_genes.py) y las covariables descritas en el texto permiten varias interpretaciones del ajuste. Las primeras 260 combinaciones probadas con dos definiciones de edad no reprodujeron el conjunto de 53 genes de las neuronas inhibitorias. La columna de edad truncada del objeto y la de la tabla S1 difieren en las edades más altas. La reconstrucción emplea la edad de S1, tiempo post mortem, sexo, banco y lote. La cohorte queda recogida por el banco. En estas 357 muestras el diseño con intercepto y edad tiene rango 15 y 342 grados de libertad residuales.

Una comprobación interna fue reconstruir para los 53 genes la variación de la edad que no explican los otros factores. Para regresión lineal con error convencional la suma de cuadrados del ARN centrado multiplicada por (1 − R²) y dividida por los grados de libertad y por el cuadrado del error típico de la pendiente debe dar el mismo número para todos los genes. Con cuentas agregadas por persona y clase, expresadas por millón, se obtuvo 66.301,09 y una discrepancia relativa máxima inferior a 6 × 10⁻⁸. Los indicadores de diez lotes y cuatro bancos permiten reproducirlo.

Se sumaron 1.501.089 núcleos en siete clases. Con esa especificación y doble precisión, 215 de las otras 217 filas superan el criterio de concordancia de 10⁻⁶ absoluto. ANKS1B y PTPRD difieren en 1,016 y 1,238 millonésimas en la pendiente. Con recuentos en precisión simple divididos por el total en millones calculado también en precisión simple se recuperan las 270, con diferencia máxima de pendiente 2,43 × 10⁻⁷. Se conservan las seis variantes de cálculo ensayadas. La codificación concreta de los indicadores no queda identificada de forma única.

Comprobación de escala (`r84_pfc_escala_invariante.tsv`) · Efecto del lote (`r84_pfc_escala_lote.tsv`) · Dimensiones por clase (`r84_pfc_suma_clase.tsv`) · Resultados de 270 filas (`r84_pfc_repro_270.tsv`) · [Redondeo](../../tables/reversion19/res/r84_pfc_repro_escalas.tsv)

## La frontera de la lista

El texto de métodos indica q < 0,05 y R² ajustado > 0,30 para los genes. Al analizar todos los genes, la razón entre la q de S3 y la calculada sobre 38.606 genes permite inferir 37.949 pruebas por clase. Ese número coincide con los genes con alguna variación en al menos una clase. La máxima diferencia absoluta de q para los 270 resultados es inferior a 3,5 × 10⁻⁹. Con solo los dos umbrales de métodos se obtienen 923 filas. La tabla publicada se recupera íntegramente aplicando también **|pendiente| > 0,5 CPM por año**.

| Clase | q y R² | Con umbral de pendiente | S3 | También pasan con error HC3 entre las de S3 |
|---|---:|---:|---:|---:|
| Astrocitos | 9 | 9 | 9 | 9 |
| Neuronas excitatorias | 428 | 91 | 91 | 90 |
| Neuronas inhibitorias | 325 | 53 | 53 | 43 |
| Microglía | 24 | 18 | 18 | 14 |
| Precursores de oligodendrocitos | 88 | 65 | 65 | 65 |
| Oligodendrocitos | 48 | 33 | 33 | 29 |
| Vasculares | 1 | 1 | 1 | 1 |

La mayor pendiente absoluta excluida entre las que pasan los dos primeros filtros es 0,49763. La menor incluida es 0,50009. El corte de 0,5 se dedujo viendo la frontera. Es una reconstrucción posterior, y cualquier corte dentro del intervalo adecuado daría el mismo censo. La igualdad numérica no permite asegurar cómo se seleccionaron las filas en el laboratorio original. Los otros 653 pares gen y clase son candidatos estadísticos bajo la definición más amplia. La selección por R² refleja el ajuste del modelo entero, incluida la parte técnica. Sería incorrecto interpretar ese R² como la varianza explicada por la edad sola.

En las inhibitorias VGF (−0,607 CPM/año), SCG2 (−1,047) y RUNX2 (+0,903) aparecen en S3 y pasan también con errores HC3. Ninguno de los tres pasa en el conjunto de excitatorias. Estas son comparaciones transversales. Una pendiente con la edad a lo largo de toda la muestra no permite estimar la velocidad de pérdida de una persona mayor.

[Regla y márgenes](../../tables/reversion19/res/r84_pfc_regla.tsv) · Candidatos y genes seleccionados (`r84_pfc_regla_perfiles.tsv`) · [Otros cortes](../../tables/reversion19/res/r84_pfc_regla_control.tsv) · [Controles por familia de pruebas](../../tables/reversion19/res/r84_pfc_barrido_control.tsv)

## Qué no quedó reproducido

La tabla S3 tiene también 555 intervalos de cromatina. Los 555 se solapan con el catálogo de 521.217 intervalos de consenso, pero ninguno tiene exactamente los mismos límites. Solo uno queda íntegramente cubierto por la unión de los correspondientes intervalos de consenso. En VGF se recuperan 500 de las 1.093 bases. Las asociaciones de accesibilidad se estudiarán como medidas propias con la ventana indicada en cada caso.

Solapamientos (`r84_pfc_repro_555.tsv`) · [Sumas](../../code/reversion19/r84_pfc_suma.py) · [Regresión y comprobación independiente](../../code/reversion19/r84_pfc_repro.py) · [Barrido](../../code/reversion19/r84_pfc_barrido.py) · [Reconstrucción de la selección](../../code/reversion19/r84_pfc_regla.py)
