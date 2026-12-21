[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Qué cambia al corregir una de las seis comparaciones

[Artículo de Morgan y colaboradores](https://pmc.ncbi.nlm.nih.gov/articles/PMC10966065/) · [Tabla 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC10966065.1/41598_2024_57104_MOESM4_ESM.csv) · [Tabla 2](https://pmc-oa-opendata.s3.amazonaws.com/PMC10966065.1/41598_2024_57104_MOESM5_ESM.csv) · [Código de modelos](https://github.com/MScNeuroscienceStudentOxford/PeptidomicMSCode/blob/main/C2-%20Models.Rmd#L46-L93)

## Comprobación directa

D indica demencia con patología alta, R cognición conservada con patología alta, F demencia con patología baja y C cognición conservada con patología baja. Los autores llaman «fragilidad» al grupo F. No es una escala de fragilidad física. Se comparan personas distintas en una autopsia.

Para cada una de las 3.696 formas, los cinco campos numéricos de la fila con etiqueta F−R son idénticos a los de F−D. Se puede obtener el coeficiente correcto como (F−C) − (R−C), o como (F−D) − (R−D). Las dos operaciones coinciden a menos de 3,1 × 10⁻¹⁵. Cambian los 3.696 coeficientes con respecto a la fila F−R y 627 cambian de signo. Ya se había descartado el uso directo de esta columna en el primer análisis local de péptidos. El error no cambia los coeficientes de R−D y F−C. Sí puede cambiar sus valores p ajustados.

En la versión pública de C2, la línea 46 establece D como referencia de `nice_table2$class1`. La línea 58 cambia la referencia a R en otra columna de otra tabla. Las líneas 60–62 usan todavía la primera tabla y columna, la línea 66 les asigna la etiqueta R y la línea 83 selecciona F. Es una explicación comprobable de la coincidencia. Conviene pedir a los autores la versión de producción y recalcular desde su modelo. La solución directa es obtener los seis contrastes y sus errores a partir de un mismo ajuste usando la matriz de covarianza de los coeficientes.

**No se pueden restar errores estándar ni valores p.** El módulo independiente `verificar_morgan.py` usa solo la biblioteca estándar y se limita a la parte que se comprueba directamente en los dos CSV.

## Las dos selecciones de la figura 5

El ajuste Benjamini–Hochberg (BH) observado en el archivo coincide, con discrepancia máxima de 2,3 × 10⁻¹⁶, con tratar los seis contrastes como familia dentro de cada forma en la tabla de grupos y los dos términos como familia dentro de cada forma en la continua. Eso deja abierta la selección entre miles de formas. Aplicar BH a todas las formas de una pregunta es otra elección de familia y responde a esa otra cuestión. No prueba que cada asociación sea falsa.

| Filtro de cognición con la tabla de grupos sin tocar | Formas de cognición | También F−C | También R−D | Formas distintas en la unión | Nombres de origen distintos |
|---|---:|---:|---:|---:|---:|
| p nominal < 0,05 | 146 | 22 | 17 | 38 | 24 |
| BH impreso en la tabla continua < 0,05 | 95 | 15 | 15 | 29 | 19 |
| BH entre 3.696 formas, por pregunta | 0 | 0 | 0 | 0 | 0 |

La primera línea reproduce los tamaños de las dos listas, 14 y 11 nombres de origen, los seis descensos y 16 aumentos en F−C, y 17 aumentos en R−D. MAP2_HPPE_17 interviene en las dos. En la segunda se mantienen las siete formas de VGF en R−D y SST-14. Sale TAC1. Con ajuste entre formas se mantienen 37 asociaciones con la medida de patología y ninguna con R−D, F−C ni cognición. Los nombres se cuentan a partir del prefijo de FullPeptideID. La unidad que se cruza es FullPeptide.

El [filtro del programa de análisis](https://github.com/MScNeuroscienceStudentOxford/PeptidomicMSCode/blob/main/C2-%20Models.Rmd#L246-L292) trata juntos dos términos en una sección y deja solo cognición en otra. Si se mantiene la agrupación por péptido, BH sobre un solo término da la p nominal. El [programa de cruce](https://github.com/MScNeuroscienceStudentOxford/PeptidomicMSCode/blob/main/C3-%20Clustering%20analysis.Rmd#L350-L352) lee una tabla intermedia y usa el identificador abreviado. La coincidencia de recuentos no certifica que sea exactamente el archivo usado para la figura. Se ha preparado una consulta técnica en inglés (`MORGAN_Consulta.md`) sin enviar.

## Qué se puede estimar de los errores sin los registros clínicos

Las cifras que siguen son reconstrucciones condicionadas a regresión lineal ordinaria, errores clásicos, mismas filas por respuesta en ambos modelos y mismo ajuste por edad, sexo, intervalo post mortem y educación. La señal y el diseño de las 1.727 formas completas se comprueban además contra las tablas públicas de [Quinn](https://pmc.ncbi.nlm.nih.gov/articles/PMC10080684/). Se trabaja con las medidas publicadas, efectos y productos cruzados de grupo. No se estiman características personales ausentes.

1. **Tamaño.** El estadístico t y la p bilateral de cada fila identifican un único número entero de observaciones entre 82 y 102 usando n−8 grados de libertad para la tabla discreta y n−7 para la continua. Los ocho resultados concuerdan para cada forma. Hay 1.727 con n = 102, 911 con n = 85 y 177 con n = 101.
2. **Cotas independientes de la otra tabla.** Tratar los errores de D−C, F−C y R−C como las longitudes de tres vectores de estimación. Los errores de F−D y R−D fijan las dos proyecciones sobre D−C. Si sus proyecciones son a y b, y las longitudes ortogonales u y v, el cuadrado del error F−R está entre (a−b)² + (u−v)² y (a−b)² + (u+v)². Es lo único que se necesita para las columnas de cotas geométricas.
3. **Dos tablas.** En bloques de al menos ocho formas que tienen el mismo n e idénticas razones de los errores conocidos, exigir que la suma de cuadrados residual del modelo reducido a covariables sea idéntica por ambas vías. Para cada modelo equivale a su suma residual más βᵀK⁻¹β, con K el bloque de la inversa del producto cruzado del diseño correspondiente a los efectos clínicos. Tras normalizar por el primer error, la única incógnita de la tabla de grupos es el ángulo entre las componentes ortogonales. En la continua faltan la correlación y la escala. Se resuelve en cinco parámetros lineales y se comprueban las dos restricciones no lineales, la estabilidad y la predicción al reservar filas. Los detalles están en `system` y `fitblocks` de `vf_tablas.py`. Pasan 16 bloques con 2.740 formas.
4. **Una observación menos.** En n = 101 el cambio de la inversa de diseño respecto a la de 102 es semidefinido positivo de rango uno bajo los supuestos. El factor de escala de dos submatrices coincide y permite completar el elemento ausente. En 114 formas coincide con el método anterior. Añade 63. En 893 formas permanecen solo cotas.
5. **Comprobación independiente en las completas.** En la matriz pública se calculan los tres efectos sobre edad y sexo. La diferencia Δ al añadir dos regresores comunes tiene rango dos. Para el vector ortogonal a esas diferencias se cumple (K−K₀)v = 0. Esto, con cinco errores relativos, identifica el bloque K. La reducción del producto residual EᵀE al añadir las dos variables es Δᵀ(K−K₀)⁺Δ, con ⁺ la seudoinversa. Se obtiene la suma residual de combinaciones de respuestas y, por el mismo ajuste reducido, la del modelo continuo. En `vf_proyeccion.py` se calibra con las primeras 128, las últimas 128, una de cada cinco y todas las formas. Los errores estándar de todos los términos publicados coinciden a menos de 2 × 10⁻¹³ y los de F−R entre procedimientos a menos de 3 × 10⁻¹⁴. En 20 simulaciones de 237 medidas y 48 combinaciones, la mayor discrepancia del error estándar frente a una regresión directa queda por debajo de 6 × 10⁻¹². Estas verificaciones evalúan la aritmética. No comprueban que los errores reales sean homocedásticos ni que el diseño sea causal.

## Magnitud del cambio estimado

Al sustituir F−R y volver a ajustar BH por seis contrastes dentro de cada forma, usando el mismo umbral de 0,05, resulta lo siguiente.

| Subconjunto | F−R antes y después | F−C antes y después | R−D antes y después |
|---|---:|---:|---:|
| 1.727 completas | 288 → 143 | 30 → 31 | 38 → 33 |
| 2.803 con estimación, incluidas las completas | 465 → 218 | 51 → 51 | 58 → 52 |

Entre las completas salen 179 y entran 34 para F−R. TAC1_ALNS_16 pasa de +0,27868 a −0,02698 en log₂, con p nominal de 0,00458 a 0,781. SST_AGCK_14 pasa de +0,71420 a +0,31688, con p nominal recalculada de 0,02625. En las 3.696, el total F−R compatible con las cotas y las reconstrucciones abarca 218 a 1.090, frente a los 641 impresos. **No se conoce el recuento total corregido.** La generación de hipótesis de la figura y los tamaños de sus dos listas deben comprobarse de nuevo en el análisis original.
