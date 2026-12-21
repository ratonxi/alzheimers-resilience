[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Qué sigue distinguiendo a las neuronas del hipocampo cuando desconocemos las parejas

**Lectura de datos públicos. 20 de diciembre de 2026.** La diferencia más estable que encontramos separa dos formas de seleccionar grupos de neuronas en el hipocampo humano. Incluye proteínas habituales de la capa donde se concentran los cuerpos de las neuronas. Una explicación abierta es cuánto soma, neuropilo y otras células recogió el láser. El resultado no demuestra por sí solo pérdida de neuronas, reversibilidad, protección de la memoria ni respuesta a una terapia.

## El problema

[Hondius y colaboradores](https://pmc.ncbi.nlm.nih.gov/articles/PMC7882576/) estudiaron CA1 y subículo. El depósito [PXD023199](https://www.ebi.ac.uk/pride/archive/projects/PXD023199) contiene 12 muestras de alzhéimer seleccionadas por cuerpos granulovacuolares (GVD, CK1δ), 11 seleccionadas por tau fosforilada (AT8) y 12 de control. Cada muestra reúne unas 3.000 neuronas. Las señales pueden coexistir. No se puede observar el cambio de estado de una neurona ni considerar estos grupos como etapas sucesivas necesarias.

Falta una correspondencia inequívoca entre los pares en la tabla de este depósito. La diferencia se estudia bajo la hipótesis de que las once AT8 tienen una GVD de la misma persona y sobra una GVD. Se conserva la fracción de datos faltantes y se condiciona a ella, sin intentar recuperar identidades. Si la ausencia depende del efecto, la inferencia de población puede sesgarse.

## Una referencia tomada de otro experimento

En un [atlas proteómico de ratón](https://pmc.ncbi.nlm.nih.gov/articles/PMC12381143/) se midió cuánto se enriquece cada proteína en el estrato piramidal SP de CA1 respecto a las otras capas. Usamos el log2fc_SP de cada gen y equivalencias conservadoras de [MGI](https://www.informatics.jax.org/downloads/reports/index.html). La tabla `pesos_SP.tsv` conserva los 8.134 pesos transferibles, sin usar el contraste humano para calcularlos. Es un mapa de capa, no un marcador puro de soma.

Para cada conjunto comparable de genes se tipifican sus pesos con la desviación estándar muestral. La pendiente es la covarianza entre esos pesos tipificados y la diferencia AT8 menos GVD en intensidades log₂. Una pendiente negativa significa que, al subir una desviación el peso SP, el cociente AT8/GVD tiende a disminuir. Si se indica un porcentaje, es 100 × (2 elevado a la pendiente − 1). No equivale al porcentaje de proteínas, células o sinapsis que se perdieron.

- En grupos de proteínas se conserva objetivo T con Q < 0,01 y gen inequívoco. Se calcula por gen la mediana de log₂ de intensidad. Se usan primero los genes presentes en todas las 23 muestras con lesión y, como prueba más restrictiva de cobertura, los presentes también en los 12 controles. Se comprueba el campo vacío adicional al final de las filas de la tabla de grupos para evitar un desplazamiento de columnas.
- En la lectura directa se exige la misma secuencia y modificación con tipo de detección MSMS en las dos muestras de cada posible par. Se excluye la transferencia de picos MBR. Se eliminan asignaciones ambiguas y se toma por gen la mediana de las diferencias log₂ de los péptidos. Los genes cambian entre pares, lo que introduce otra posible selección. En los cruces dentro de cada tanda, las medianas de cobertura son 203 y 586,5 genes, con mínimos de 98 y 456. Los tres análisis usan las mismas personas.

## Qué resiste

Se permiten 6 × 5 × 4 × 3 × 2 = 720 correspondencias en la tanda con cinco AT8 y 6! = 720 en la otra. Se recorren sus 518.400 combinaciones. Para cada una se prueba la media con las 2.048 inversiones de signo de los once pares, asumiendo intercambiabilidad dentro de cada par bajo el nulo y personas independientes. La tabla da la p bilateral más alta. Los 66 cruces comparables no son 66 personas.

| Lectura | AT8 menor en cruces | Pares negativos en cualquier asignación | Extremos de la pendiente media | p máxima |
|---|---:|---:|---:|---:|
| 859 genes, presentes en 23 muestras | 65/66 | 10 a 11 de 11 | −0,1316 a −0,1184 | 0,00195 |
| 797 genes, presentes en 35 muestras | 66/66 | 11 de 11 | −0,1280 a −0,1147 | 0,00098 |
| Péptidos MSMS compartidos por par | 63/66 | 9 a 11 de 11 | −0,1635 a −0,0925 | 0,00391 |

En la tercera fila el gradiente relativo equivale a entre −10,7 % y −6,2 % por desviación del peso. Es un intervalo entre emparejamientos, no de confianza. Para la primera y tercera filas, Holm sobre las cuatro referencias externas da 0,00781 y 0,0156. Si se incluyen además las variantes metodológicas exploradas en el análisis de péptidos directos, el valor de la tercera fila es 0,117. Para la segunda, al considerar 26 perfiles de la comparación con controles, el valor ajustado es 0,0254. Ninguno corrige toda la búsqueda previa. Las firmas alternativas, variantes y controles están en `adicional`.

Se mantiene la dirección al eliminar cada gen por turno y al excluir las 22 proteínas ribosómicas anotadas en el panel de 797. Con las 775 restantes se ven 64 cruces negativos de 66. Esta estructura más amplia no se resume en la cantidad de ribosomas.

## Qué cambia si las parejas pueden atravesar las tandas

Se permiten 479.001.600 asignaciones. Los instrumentos o la cromatografía difieren. Se evalúan tres escenarios, con centrado por proteína o péptido en cada tanda cuando hay al menos dos referencias válidas. Las p en este supuesto solo sirven para ver la sensibilidad del cálculo de signos. Intercambiar las etiquetas de dos muestras de tandas diferentes requiere suponer que la diferencia técnica ya no las distingue bajo el nulo.

| Lectura | Sin corrección | Centrado por controles | Centrado por las muestras con lesión |
|---|---:|---:|---:|
| 859 genes, p máxima | 0,01172 | 0,00195 | 0,00195 |
| 797 genes, p máxima | 0,01270 | 0,00098 | 0,00098 |
| MSMS por par, p máxima | 0,15723 | 0,03125 | 0,00684 |

En los nueve escenarios la media sigue siendo negativa en todas las asignaciones. La menos negativa en péptidos directos sin corrección es −0,0645, con al menos siete de once pares negativos. Permitir cruces indiscriminados entre tandas debilita la prueba más estricta.

La comprobación usa asignación óptima para extremos de medias y signos. Si la suma T de las diferencias es negativa, al cambiar el signo de un subconjunto S la suma pasa a T − 2 suma(S). La cola bilateral es dos veces el número de subconjuntos de suma no negativa dividido por 2 elevado al número de pares. Se puede acotar ese número en cada rama de la búsqueda sustituyendo los valores pendientes por los máximos por fila y, por separado, por columna, conservando las mejores columnas disponibles. Ninguna asignación puede superar el menor de esos dos techos. Se poda cuando ya se ha alcanzado el techo. Los límites inferior y superior coinciden para las nueve comparaciones y el método se comprobó frente a enumeración completa en 120 matrices pequeñas. No fue necesario enumerar 479 millones de matrices.

## Límite biológico

La dirección y la extensión anatómica merecen una comprobación independiente con imágenes de tamaño del soma y subregión, control del tejido capturado y una medida dinámica de función. La puntuación SP trasladada a tejido mezclado no distinguió de forma convincente la cognición entre personas con patología alta tras los ajustes. En Banner, ROSMAP, BA37 de Chicago y temporal de Washington las r parciales fueron +0,117, +0,060, +0,012 y −0,302. Hay solapamiento entre algunas series. Una diferencia sólida entre grupos de neuronas en autopsia no constituye una indicación para tratar a una persona.

## Reproducción local

El archivo solo contiene código, pesos externos, datos agregados y sumas de comprobación. Se necesita Python 3 con numpy, pandas, scipy y openpyxl. Los tres originales públicos de [PRIDE](https://ftp.pride.ebi.ac.uk/pride/data/archive/2021/09/PXD023199/) son [sample_metadata.xlsx](https://ftp.pride.ebi.ac.uk/pride/data/archive/2021/09/PXD023199/sample_metadata.xlsx), [AllProteinGroups.tsv](https://ftp.pride.ebi.ac.uk/pride/data/archive/2021/09/PXD023199/AllProteinGroups.tsv) y [AllQuantifiedPeptides.tsv](https://ftp.pride.ebi.ac.uk/pride/data/archive/2021/09/PXD023199/AllQuantifiedPeptides.tsv). Se verifican por SHA256 antes de leer.

```text
python auditar_gvd.py RUTA_ORIGINALES --output nueva_lectura.json
python auditar_lotes.py RUTA_ORIGINALES --output nuevas_tandas.tsv
```

El primer programa vuelve a calcular la tabla dentro de cada tanda por sumas parciales con una implementación independiente. El segundo comprueba los resultados entre tandas con el mismo algoritmo de poda y otro lector de los datos. Comparar con `resultado.json` y `tandas.tsv` con tolerancia numérica de 10⁻⁹. Las tablas de sensibilidad adicionales documentan el análisis ampliado.

El programa opcional `python auditar_pesos.py RUTA_ORIGINALES` verifica los pesos frente al [suplemento de CA1](https://pmc-oa-opendata.s3.amazonaws.com/PMC12381143.1/41467_2025_63119_MOESM4_ESM.xlsx) y dos ficheros de MGI, [HOM_AllOrganism.rpt](https://www.informatics.jax.org/downloads/reports/HOM_AllOrganism.rpt) y [HOM_ProteinCoding.rpt](https://www.informatics.jax.org/downloads/reports/HOM_ProteinCoding.rpt). MGI actualiza la nomenclatura, por lo que versiones posteriores pueden cambiar la correspondencia. Se conservan las huellas de las versiones utilizadas.
