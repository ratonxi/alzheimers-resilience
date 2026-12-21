[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Seattle · Qué permiten concluir los 249 pares de núcleos

**Hay señal residual alrededor de VGF. Todavía no sabemos qué núcleos mantienen un promotor funcional ni si podrían volver a liberar péptidos.** La diferencia de ARN que mejor resiste los controles es una menor abundancia de SCG2 al sumar los recuentos por persona. También aparece con patología baja o ausente. Conviene estudiar por qué se da ese patrón general antes de atribuirlo a un mecanismo exclusivo del alzhéimer.

[Atlas SEA‑AD](https://registry.opendata.aws/allen-sea-ad-atlas/) · [Plan de contraste](R75_CONTRATO.md) · [Sensibilidad posterior sobre ventanas y comparaciones](R75_SELECCION.md) · [Procedencia](R75_FUENTES.md)

## 1. De los archivos a las parejas

* En 231.107 núcleos de la subclase Sst se comprobaron 36.601 genes. La matriz de recuentos contiene 3.900.876.658 identificadores moleculares únicos, o UMI. La otra matriz, X, ya contiene el logaritmo natural de uno más las UMI por 10.000. El error máximo al reconstruir X desde las cuentas es menor que 9 × 10⁻¹⁶. Aplicar de nuevo la operación como si X contuviera recuentos cambia en más de 10⁻⁶ cada uno de sus 1.016.978.475 valores positivos. El error absoluto medio entre esos positivos es 0,402. Comprobación de escala (`r75_escala.tsv`)
* En 102.243 núcleos del archivo de cromatina de la misma subclase se verificaron 1.026.842.433 entradas. Hay 45.982 cambios de orden dentro de las filas y ninguna columna duplicada dentro de un núcleo. Se ordenó la matriz antes de calcular subconjuntos. El número de columnas con señal coincide con el metadato de este archivo. Esta comprobación se limita al catálogo de la subclase. El archivo regional de MTG usa otros intervalos aunque conserve ese metadato en los núcleos compartidos. Comprobación estructural (`r75_atac_estructura.tsv`)
* El cruce por identificador de muestra encuentra 45.982 núcleos con ambas técnicas. Quedan 27.746 tras exigir de 4.000 a 35.000 UMI, al menos 1.500 genes y 5.000 fragmentos. En el análisis de pares se contrasta detección de ambos ARN, SST y VGF, frente a ninguna detección de los dos. La etiqueta de subclase Sst procede de la anotación del atlas. Un cero en un núcleo puede deberse al muestreo.
* Se conserva el orden del algoritmo original para reproducir su elección. Dentro de persona, zona y subtipo se busca el núcleo disponible más próximo sin reutilización. Las diferencias máximas en logaritmo decimal son 0,12 en UMI, 0,10 en genes y 0,18 en fragmentos. Se exige un mínimo de dos parejas por persona. La tecnología de cada pareja coincide. Los resultados corresponden a este subconjunto emparejable. El orden, las restricciones y la pérdida de núcleos limitan la generalización.

| Carga neuropatológica | Donantes | Parejas | Ínsula frontal | Entorrinal lateral | Temporal medio | Hipocampo | Angular | Prefrontal | Visual |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Intermedia o alta | 20 | 151 | 58 | 32 | 23 | 14 | 12 | 9 | 3 |
| Baja o ausente | 7 | 98 | 22 | 24 | 10 | 7 | 16 | 10 | 9 |

No hay parejas de temporal inferior en este cruce. La comparación de carga no sustituye al contraste dentro del temporal inferior. La estratificación se basa en los hallazgos de la autopsia, sin clasificar a las personas por memoria conservada. Una persona puede aportar varias regiones. Se resume dentro de cada persona y después se da el mismo peso a cada donante. Soporte (`r75_soporte.tsv`)

## 2. Qué señal de ARN se sostiene

Para cada gen se compara la media del lado sin detecciones de SST y VGF con la media del lado con ambas. El 100 % significaría igualdad. La tabla principal muestra cocientes de medias en la escala logarítmica correcta, con intervalos percentiles de 19.999 remuestreos de personas. Un cociente del 73 % en esa escala no equivale a una pérdida del 27 % de proteína ni de sinapsis.

| Gen | Intermedia o alta, resultado e IC del 95 % | Baja o ausente | q entre 30 genes en el primer grupo |
|---|---:|---:|---:|
| SCG2 | 60,6 % · 43,3–80,1 | 42,8 % | 0,0349 |
| SYP | 73,0 % · 60,3–86,3 | 96,5 % | 0,0305 |
| GAD2 | 84,8 % · 74,8–95,4 | 85,5 % | 0,1289 |
| RPH3A | 96,0 % · 87,3–105,8 | 82,9 % | 0,5699 |
| SYT1 | 101,1 % · 98,7–103,5 | 104,1 % | 0,4861 |
| SLC32A1 | 55,4 % · 22,9–123,5 | 46,7 % | 0,2656 |

Se ajustan por Benjamini y Hochberg los contrastes de Wilcoxon de los 30 genes que no se usaron para formar los grupos. Las incertidumbres de la tabla son individuales. Al ajustar las 60 pruebas que incluyen ambos estratos, q es 0,0610 para SYP y 0,0698 para SCG2 en el primero. Las diferencias entre estratos se evaluaron sobre las diferencias por persona, con prueba de Welch. Los valores p sin ajuste son 0,149 para SYP y 0,170 para SCG2. Una señal en un grupo y mayor incertidumbre en otro no demuestran efectos distintos. Comparación entre estratos (`r75_interaccion.tsv`)

Las tres lecturas de ARN responden a preguntas diferentes. Se estudiaron la media de los logaritmos normalizados por núcleo, la fracción de núcleos positivos y las UMI sumadas por persona por 10.000 UMI totales del grupo correspondiente. Al sumar, SCG2 vale 53,2 % (37,4–70,8 %) y SYP 67,6 % (55,3–81,7 %) en el grupo de mayor carga. En el grupo de menor carga dan 29,2 % y 85,3 %. Al ampliar el ajuste a 180 comparaciones, 30 genes por tres medidas y dos grupos, solo la suma de SCG2 en el primer grupo conserva p de Holm inferior a 0,05 (0,0378). SYP da 0,1048. Este panel de genes fue escogido previamente por interés biológico. El ajuste no cubre todas las exploraciones del proyecto.

Selección y familias (`r75_seleccion.tsv`) · Cambios al corregir la escala (`r75_escala_cambios.tsv`) · Todas las medidas (`r75_multioma.tsv`)

## 3. Dónde se detecta cromatina

Para VGF se usó el transcrito NM_003378.4, de 3.061 bases, en la anotación del proyecto. La ventana amplia abarca el gen y 50.000 bases más a cada lado. Se incluye un intervalo si su punto medio está dentro de la ventana. Son ocho intervalos. Solo uno solapa el gen. Ese mismo intervalo de **12.466 bases** engloba el gen completo y partes de AP1S1 y NAT16. Es el único cuyo centro entra en las ventanas de ±2.000 y ±500 bases del inicio. Una cuenta en él podría estar a miles de bases de la zona buscada.

| Primer grupo · 151 núcleos por lado | Con los dos ARN | Sin los dos ARN |
|---|---:|---:|
| Señal en cualquier intervalo de la ventana grande | 138 | 133 |
| Señal en el intervalo que toca el gen | 126 | 106 |
| Señal exclusivamente en otros intervalos | 12 | 27 |
| Detección amplia, media por persona | 94,1 % | 90,7 % |
| Detección en el intervalo que toca el gen, media por persona | 85,1 % | 72,3 % |

La diferencia en la última fila es −12,8 puntos porcentuales. Wilcoxon da p = 0,0545 y Holm para 32 genes da 1. El intervalo percentil de la diferencia media roza cero, de −25,7 a −0,05 puntos. Las dos medidas de incertidumbre usan procedimientos distintos. En el grupo de menor carga se detectan 97 de 98 frente a 67 de 98 en el intervalo que toca el gen, con medias por persona de 99,3 % y 73,1 %. La p es 0,0313 sin ajuste y 1 con Holm. Los resultados se deben leer con la resolución del intervalo.

Para RPH3A, un intervalo de 12.476 bases toca el inicio aunque su punto medio cae fuera de ±2.000 bases. La regla antigua deja sin columnas la selección de promotor. En la tabla nueva la estimación ausente queda vacía y se distingue de una medición de cero. En los ajustes se reserva su lugar como p = 1. Geometría de las ventanas (`r75_anchura.tsv`) · Recuentos y pruebas (`r75_ventanas.tsv`)

## 4. Actividad y replicación del cálculo

En otro conjunto de la misma base, con ≥6.000 UMI y al menos 25 núcleos por donante en cuatro regiones, se compararon correlaciones de Spearman dentro de persona. La diferencia media entre la correlación de FOS con VGF y la de FOS con SCG2 es 0,0176, y con SCG3 es 0,0406, ambas en 81 personas. Con ocho comparaciones, Holm da 0,0347 y menos de 0,001. El resultado análogo para NPAS4 es 0,0185 y 0,0389 en 53 personas, con p ajustadas de 0,7224 y 0,0121. Las diferencias son pequeñas y pueden cambiar al controlar composición o calidad. La actividad eléctrica y la liberación de péptidos no se midieron. Diferencias de correlaciones (`r75_actividad_cambios.tsv`)

Recalcular los rangos desde fracciones enteras de UMI detecta 462 posiciones alteradas por la forma de redondear empates en el control de X. Dos procedimientos concuerdan en las 384 estimaciones, 192 interacciones y 28 resultados de actividad hasta un error máximo inferior a 5 × 10⁻¹¹ en los campos comparados. Esta concordancia confirma el cálculo sobre los mismos datos, sin añadir donantes. Rangos (`r75_rangos.tsv`) · Cotejo (`r75_pruebas_seattle.tsv`)

El [análisis regional de 142 contrastes](R75_TRAYECTORIAS.md) y el cotejo del pico de SST con un catálogo regional de mayor resolución se tratan por separado. Ningún resultado de este informe identifica por sí mismo una sinapsis desconectada, una neurona recuperada o el efecto de un tratamiento.
