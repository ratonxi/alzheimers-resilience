[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Qué deja fuera la puntuación de barrera hematoencefálica

**En un conjunto seleccionado de 1.502 estructuras de roedores, 56 de las 112 que puntuaban por debajo de 0,20 superaban o igualaban la razón cerebro/plasma de 0,1.** El 50 % se refiere a las descartadas en este conjunto. De las 1.282 que alcanzaron el umbral, se habrían perdido 56, un 4,37 %. El filtro enriquece la selección, pero puede eliminar estructuras con distribución medible. Usaría la puntuación para organizar la revisión de evidencias. No equipararía un valor bajo a imposibilidad de paso al cerebro.

Es una prueba complementaria de la [auditoría de R8](R8_RESULTADOS.md). La regla global de cada ronda combina varios filtros. Aquí se aísla solo el clasificador BBB y el estimador de logBB. No se puede equiparar el umbral de una base de datos a actividad en neuronas, beneficio o seguridad.

## Aplicación a nuestra búsqueda

Del catálogo histórico R2 hay 24 coincidencias por clave completa fuera del aprendizaje de ambos modelos. De ellas, 23 alcanzan el criterio de 0,1 y una queda por debajo. Dos con puntuación inferior a 0,20 lo alcanzan. Ambas quedan fuera de la regla histórica y de la corrección informática. El rechazo no siempre obedece a un solo criterio. En la selección de 520 filas químicas de R8 quedan solo cinco filas, cuatro claves distintas, con estos datos externos. El solapamiento es insuficiente para juzgar toda la selección en esta escala. Cruce (`r8_BPR_enlace.tsv`)

| Ejemplo descartado en R2 | Puntuación BBB | Razón observada | Lectura |
|---|---:|---:|---|
| [Verubecestat](https://www.ebi.ac.uk/chembl/explore/compound/CHEMBL3301601) | 0,1470 | 0,23 en rata | ChEMBL, actividad 24794226, ensayo CHEMBL5133267. Se conserva el dato curado del [estudio de inhibidores de BACE](https://pubmed.ncbi.nlm.nih.gov/34838652/). No se ha comprobado el número contra la tabla íntegra del original. |
| [Enasidenib](https://www.ebi.ac.uk/chembl/explore/compound/CHEMBL3989908) | 0,1726 | 0,14 en ratón | ChEMBL, actividad 18979544, ensayo CHEMBL4338884. Los autores del [estudio original](https://doi.org/10.1021/acsmedchemlett.9b00509) describen como baja esa distribución. El catálogo indica una determinación a las 24 horas. |

Verubecestat ilustra el problema de inferir utilidad desde la distribución. El [ensayo de alzhéimer leve o moderado](https://pubmed.ncbi.nlm.nih.gov/29719179/) no encontró que redujera el deterioro clínico. En el [ensayo prodrómico](https://pubmed.ncbi.nlm.nih.gov/30970186/) algunas medidas de cognición y funcionamiento diario fueron peores con el fármaco. No hay motivo aquí para recomendar ninguno de los dos ejemplos.

## Cómo se obtuvo la referencia

Se revisaron 7.063 actividades procedentes de 1.605 documentos de [ChEMBL 37](https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/releases/chembl_37/chembl_37_sqlite.tar.gz). Separamos relaciones no exactas, unidades, especie, matrices, áreas bajo la curva y medidas con fracción libre indicada. Antes de cruzarlas con las predicciones se retuvieron 3.486 en cinco conjuntos. El principal contiene 2.140 razones cerebro/plasma en rata o ratón con etiqueta BPR y valor positivo, en escala lineal. Se excluyeron las conectividades de las estructuras originales, parentales y puntuadas que aparecían en el aprendizaje de cualquiera de los dos modelos. Esta definición de externo no garantiza que las publicaciones, autores, series o condiciones sean independientes de todos los datos de entrenamiento.

Quedaron **2.079 actividades, 1.066 ensayos, 585 trabajos y 1.502 estructuras completas**. Hay 1.480 conectividades y 1.041 familias estructurales. Las medianas de log10 se calculan primero dentro de documento y estructura y luego entre documentos por estructura. A cada estructura se le da igual peso. Se conservan juntas las publicaciones que comparten compuestos directa o indirectamente, 553 grupos para remuestrear. Entre las 297 estructuras con determinaciones repetidas, 25 tienen valores a ambos lados de 0,1. Hay 46 empatadas exactamente con el corte en la mediana. Solo 23 actividades de 20 estructuras dicen de forma explícita que la concentración es total. En el resto no está especificada la fracción. No se pueden reclasificar por defecto como exposición libre.

[Protocolo](R8_DISTRIBUCION.md) · Criterios y flujo (`r8_distribucion_flujo.tsv`) · Actividades incluidas (`r8_distribucion_origen.tsv`) · Decisión por actividad (`r8_distribucion_decisiones.tsv`) · Muestras y repeticiones (`r8_BPR_muestras.tsv`)

La referencia de 0,1 procede de la categoría A de [B3DB](https://pmc.ncbi.nlm.nih.gov/articles/PMC8556334/), equivalente a log10 igual a −1. No todas las fuentes del clasificador usaron esa definición. La fracción elevada de positivos (85,35 %) y las condiciones heterogéneas impiden interpretar las proporciones como probabilidades individuales. Importan la fracción sin unir, el tiempo, el denominador y las diferencias entre especies. [Referencia sobre el transporte y la fracción libre](https://pmc.ncbi.nlm.nih.gov/articles/PMC9246790/).

## Cuánto depende del corte

| Corte del clasificador | Descartadas | De ellas, con razón ≥ 0,1 | Proporción e intervalo del 95 % | Fracción perdida de las 1.282 positivas |
|---:|---:|---:|---:|---:|
| 0,20 | 112 | 56 | 50,0 % (37,3 a 63,4) | 4,37 % |
| 0,25 | 144 | 80 | 55,6 % (44,3 a 67,2) | 6,24 % |
| 0,50 | 451 | 315 | 69,8 % (62,5 a 76,7) | 24,57 % |

Al retirar los empates con 0,1 quedan 47 de 103 en el primer corte. Al retirar familias de entrenamiento completas quedan 55 de 108. En trabajos posteriores a 2021 hay 18 de 29. En las ratas hay 32 de 50 y en los ratones 24 de 62. Son subconjuntos, algunas estructuras están en ambos. Cortes con 4.999 remuestreos agrupados (`r8_BPR_cortes.tsv`) · Resultados por banda de puntuación (`r8_BPR_probabilidades.tsv`)

La amplitud de las razones declaradas, de 0,0001 a 420, aconseja comprobar unidades en los originales. En un control posterior eliminé documentos enteros si alguna razón era mayor que 10. Siguen alcanzando la referencia 51 de 107 descartadas. Si se divide toda la serie de cada uno de esos documentos por 100 como escenario hipotético quedan 54 de 112. No he sustituido datos originales por esa transformación. Al retirar todas las conectividades de R2 y R8 quedan 54 de 110. Escenarios (`r8_BPR_extremos.tsv`)

## Qué miden los dos modelos

| Modelo y decisión | Verdaderos positivos | Falsos positivos | Verdaderos negativos | Falsos negativos | AUC e intervalo del 95 % |
|---|---:|---:|---:|---:|---:|
| Clasificador BBB, 0,50 | 967 | 84 | 136 | 315 | 0,760 (0,705 a 0,809) |
| Estimador de logBB, −1 | 1.276 | 210 | 10 | 6 | 0,788 (0,718 a 0,845) |

Aunque el estimador continuo ordena razonablemente parte de las estructuras, al convertirlo en una decisión identifica solo 10 de los 220 negativos. Su error cuadrático medio en escala log10 tiene raíz de 0,637. El R² es 0,246 y el factor mediano de error es 2,66 (intervalo de 2,46 a 2,82). Restaurar el recorte de descriptores del entrenamiento cambia tres decisiones del clasificador a 0,50 y ninguna del estimador a −1 en esta muestra. El cambio informático es real, y su magnitud aquí es pequeña.

En los 82 ensayos con casos positivos y negativos se pueden comparar 731 parejas dentro del mismo ensayo. Ponderando cada pareja por igual, las AUC son 0,654 y 0,664. Si cada ensayo tiene el mismo peso dan 0,770 y 0,752. Las series más grandes cambian cuánto pesa cada pregunta. No he entrenado otro clasificador con estas etiquetas de evaluación.

Métricas (`r8_BPR_metricas.tsv`) · Comparaciones dentro de estudio (`r8_BPR_interna.tsv`) · Influencia del recorte (`r8_BPR_limites.tsv`) · [Comprobaciones posteriores](../../code/reversion19/r8_distribucion_enlace.py)

Datos derivados de EMBL-EBI ChEMBL, versión 37, licencia [CC BY-SA 3.0](https://creativecommons.org/licenses/by-sa/3.0/). Se han seleccionado y combinado actividades, vinculado estructuras y efectuado cálculos propios. [Documentación de ChEMBL](https://chembl.gitbook.io/chembl-interface-documentation/frequently-asked-questions/chembl-data-questions).
