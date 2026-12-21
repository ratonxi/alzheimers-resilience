[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Coincidencia de SCG2 y VGF frente a la memoria en Seattle

**Encontramos una señal molecular que se repite al comparar neuronas. La misma medida resulta muy inestable para ordenar a las personas.** En el temporal medio, al repetir la medición en la otra mitad de las neuronas de cada persona, la correlación de los rangos es solo 0,03. En corteza frontal es 0,17. Ninguna de las cuatro pruebas de memoria supera la corrección por comparaciones múltiples.

21 de diciembre de 2026 · [Datos de SEA-AD](https://brain-map.org/consortia/sea-ad/our-data) · [Plan anterior al cruce clínico de SCG2](R84_SCG2_MEMORIA.md) · [Análisis de cromatina](R84_SECRECION_RESULTADOS.md) · [Código y pruebas](../../code/reversion19/r84_scg2_memoria.py).

## El resultado molecular se mantiene con otra técnica

Tomamos los núcleos de Pvalb del estudio de ARN. Para cada uno se calculó la probabilidad exacta de detectar los dos ARN al leer 4.000 moléculas sin reemplazo. Cuando se detecta VGF se compara la probabilidad de encontrar SCG2 en el mismo núcleo con la de encontrarlo en otro de la misma persona, región, carga de laboratorio y subtipo. Para esta comparación se cuentan las detecciones esperadas de VGF. Las diferencias de este apartado están en puntos porcentuales, con intervalos de remuestreo por persona.

| Región | Personas | Núcleos comparables | Mismo núcleo | Otro núcleo | Diferencia, IC 95 % | p ajustada entre 16 |
|---|---:|---:|---:|---:|---:|---:|
| Temporal medio | 76 | 67.928 | 15,03 % | 11,62 % | +3,41 [2,52 a 4,46] | 0,00016 |
| Frontal dorsolateral | 78 | 101.801 | 14,82 % | 11,49 % | +3,33 [1,98 a 4,48] | 0,00016 |
| Temporal inferior | 41 | 23.679 | 12,18 % | 9,49 % | +2,70 [1,10 a 4,28] | 0,0257 |
| Temporal superior | 42 | 32.205 | 7,90 % | 6,96 % | +0,94 [0,27 a 1,85] | 0,0904 |

En las dos primeras regiones se empleó 10Xv3.1 y en las dos últimas HT. Los intervalos son individuales y los valores de p proceden de una prueba de inversión de signo por persona seguida de Holm. El contraste también aparece en otras clases. En temporal medio alcanza +6,28 puntos en Sst y +9,39 en Vip. **No se ha establecido que sea exclusivo de Pvalb.** Además, el suplemento de ARN y el multioma de un atlas pueden proceder de las mismas personas.

El filtro de identidad más exigente deja en frontal 9.263 núcleos comparables y una diferencia de +3,15 puntos, p ajustada de 0,214 en la serie de filtros. En temporal medio quedan 3.189 núcleos y solo 24,3 detecciones esperadas de VGF, insuficientes según el criterio de soporte. En temporal inferior quedan 775 núcleos y 4,05 detecciones esperadas. Las diferencias directas entre los filtros no son concluyentes. [Las cuatro clases](../../tables/reversion19/res/r84_scmem_coincidencia.tsv) · [Filtros de identidad](../../tables/reversion19/res/r84_scmem_identidad.tsv) · [Diferencias directas](../../tables/reversion19/res/r84_scmem_diferencias.tsv).

## Repetir la medición en células distintas

Se dividieron los núcleos en dos mitades disjuntas dentro de cada estrato y se repitió la partición 100 veces. Se midió en qué grado una mitad mantiene el orden de las personas observado en la otra. Se muestran las medianas de la correlación de Spearman. Los límites de las particiones informan de la sensibilidad a elegir otras células del mismo tejido. No son intervalos de una población externa.

| Rasgo | Temporal medio, 39 personas | Frontal, 46 personas |
|---|---:|---:|
| Detección de SCG2 | 0,932 | 0,955 |
| Detección de VGF | 0,882 | 0,905 |
| Detección de ambos | 0,822 | 0,826 |
| Exceso conjunto por núcleo | 0,327 | 0,401 |
| Exceso por detección de VGF, medida principal | **0,027** | **0,171** |

La medida principal resta dos cantidades parecidas y divide por un número de detecciones pequeño. En temporal medio el 95 % central de los repartos va de −0,181 a 0,251 y en frontal de 0,020 a 0,374. Una media precisa en el conjunto no asegura que se pueda asignar a cada persona un valor estable. Las dos mitades proceden de la misma autopsia y comparten posibles efectos técnicos. Una correlación alta en esa prueba tampoco garantiza que se reproduzca en otra región o en vida. [Todas las particiones resumidas](../../tables/reversion19/res/r84_scmem_estabilidad.tsv).

## Frente a la trayectoria de memoria

Se exigieron al menos 50 núcleos comparables y tres detecciones esperadas de VGF por persona. Hay 33 participantes presentes en las dos regiones y 52 distintos entre las dos. Comparé el rango de la medida con la pendiente de memoria previa al fallecimiento. Un valor positivo representa una trayectoria relativamente mejor. La estimación corresponde a medio recorrido del rango y los intervalos a errores HC3. El ajuste clínico contiene edad, sexo, escolaridad, Braak, CERAD, hemisferio, volumen cortical y volumen del temporal inferior. La versión ampliada añade los rangos de detección de cada ARN por separado.

| Región y modelo | Diferencia de pendiente, IC 95 % | p ajustada | Cambio del error al añadir la coincidencia |
|---|---:|---:|---:|
| Temporal medio, clínico | +0,0141 [−0,0203 a 0,0484] | 1 | +1,67 % |
| Temporal medio, ampliado | +0,0343 [−0,0060 a 0,0747] | 0,369 | −7,50 % |
| Frontal, clínico | −0,0074 [−0,0420 a 0,0272] | 1 | +5,88 % |
| Frontal, ampliado | +0,0103 [−0,0196 a 0,0403] | 1 | +2,09 % |

El mejor cambio aparente de −7,50 % puede inducir a error. Es una mejora frente a un modelo en el que los dos ARN por separado ya habían aumentado el error. En esas mismas 39 personas el error cuadrático al retirar a cada persona por turno pasa de 0,00379 con las variables clínicas a 0,00444 al incluir los dos ARN y queda en 0,00410 al añadir la coincidencia. **El modelo clínico solo sigue siendo mejor en temporal medio.** En frontal el modelo ampliado sin coincidencia obtiene 0,00301 frente a 0,00319 del clínico. La comparación es interna y con pocas personas.

Las sensibilidades por umbral, índices y ajustes no dan resultados claros tras su corrección respectiva. En los modelos ampliados con señal de tau medida en temporal inferior quedan, antes de exigir grados de libertad, 20 personas en temporal medio y 26 en frontal. Se conservan las filas no estimables o con soporte limitado. Como control de implementación se reprodujeron los censos y estimaciones de RUNX2 de los análisis anteriores y se verificó en datos simulados la retirada de cada persona.

[Resultados principales](../../tables/reversion19/res/r84_scmem_principal.tsv) · Abundancias (`r84_scmem_indices.tsv`) · [Comprobaciones clínicas](../../tables/reversion19/res/r84_scmem_ajustes.tsv) · Solapamiento (`r84_scmem_solapamiento.tsv`) · [Siguiente comprobación sin seleccionar por VGF](R84_SCG2_ESCALAS.md).

La evidencia actual no justifica usar el grado de coincidencia para estimar la memoria, la capacidad de recuperación o la respuesta a un fármaco de una persona. Tampoco descarta que un programa de estas neuronas tenga importancia funcional.
