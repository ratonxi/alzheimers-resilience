[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Qué añade la segunda revisión de la Ronda 6

**20 de diciembre de 2026 · Informe de contraste actualizado**

El otro equipo consiguió reproducir las dos tablas del primer paquete con los mismos datos públicos. Su reproducción coincide con la que hice en una carpeta limpia. La comprobación de las cuentas es útil. La cuestión biológica que proponéis resolver tiene dos partes distintas. Una se refiere a qué cambia en un soma que contiene un ovillo. La otra es si una interneurona que conserva su identidad consigue inhibir a la siguiente neurona. El paso entre ambas requiere evidencia adicional.

## El cambio que más importa para interpretar el primer paquete

El primer cálculo utiliza la matriz de expresión depositada en [GSE4757](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE4757). La comprobación posterior parte de dos archivos diferentes, con las intensidades originales de las 20 muestras. Verifiqué la igualdad de las **27.097.920 intensidades** entre el formato binario y el de texto y la correspondencia de las veinte columnas con la matriz. Cambié el cálculo que resume las sondas en una expresión. El [artículo asociado](https://pmc.ncbi.nlm.nih.gov/articles/PMC2259291/) describe MAS 5 y dos plataformas, con diez y nueve casos respectivamente. El depósito que reproduzco tiene diez pares de la plataforma Plus 2.0. No he supuesto que sean un subconjunto identificado de esos diecinueve.

| Cálculo entorrinal | RSRP1 | Descensos en EC | LONP1 | Aumentos en EC | RSRP1/LONP1 |
|---|---:|---:|---:|---:|---:|
| Matriz de GEO y cuantiles | −34,4 % | 10/10 | +22,7 % | 9/10 | −46,6 % |
| Intensidades originales y cuantiles | −13,0 % | 8/10 | +15,9 % | 8/10 | −24,9 % |
| Con una estimación del fondo | −22,9 % | 7/10 | +19,3 % | 7/10 | −35,3 % |
| Sin normalización por cuantiles | −12,8 % | 8/10 | +12,5 % | 6/10 | −22,5 % |

En los tres cálculos nuevos se usaron las sondas de coincidencia perfecta y medianas iterativas por sonda y muestra. El cálculo del fondo es una aproximación. Entre las dos sondas de RSRP1, la correlación de sus cambios por persona pasa de −0,65 en la matriz a +0,70 y +0,81 en las dos primeras reconstrucciones. No basaría una hipótesis de empalme alternativo en la correlación de las sondas. Con la selección frontal amplia **el 27 de 28 por gen baja a 24–25 para RSRP1 y 24–26 para LONP1**. La coincidencia exacta del primer ZIP y la sensibilidad al procesamiento son compatibles.

## La pista que sí resiste ese cambio

Hice una búsqueda entre 17.181 genes comunes. Comparé el cambio de cada uno con el de todos los demás. Para dar por bueno un descenso exijo que aparezca en la misma persona con cada cálculo disponible, que los dos genes tengan lecturas en ambos lados del par y que una diferencia dependa de la señal y no de la constante 0,5. En corteza frontal se exige coincidencia entre las neuronas de capas 2/3 y la preparación sin etiquetas. En entorrinal se usan las cuatro versiones. El temporal superior se refiere a una zona de tejido, no a una neurona aislada.

Hay 147.584.790 parejas de genes posibles. De ellas, 16.701.310 disponen de los dos genes medidos en los dos lados de los 28 pares de personas. Muchísimas parejas no tienen posibilidad de alcanzar 27 aciertos cuando se exige concordancia de los métodos.

| Cociente | BA9 | Entorrinal | Temporal superior | Caída ≥1 % | ≥5 % | ≥10 % | ≥20 % |
|---|---:|---:|---:|---:|---:|---:|---:|
| CAP2 / DDIT3 | 8/8 | 10/10 | 9/10 | 27 | 24 | 20 | 16 |
| FBXW7 / DDIT3 | 8/8 | 9/10 | 10/10 | 26 | 25 | 22 | 17 |
| RSRP1 / LONP1 | 8/8 | 10/10 | 9/10 | 26 | 24 | 24 | 15 |

Estos son los únicos tres cocientes con 27 coincidencias. Dos programas distintos obtuvieron las mismas tres parejas. Los dos también obtuvieron exactamente 196.590 de 268.435.456 intercambios con algún resultado tan extremo al cambiar en bloque las dos etiquetas de cada persona. Si se usa solo la preparación frontal sin etiquetas quedan treinta parejas y 8.276.130 intercambios. Es importante ver cuánto depende el resultado de exigir acuerdo entre dos preparaciones. En el subconjunto completo, para el corte del 1 % en al menos 27, la fracción ajustada por 25 criterios de magnitud y frecuencia de este análisis es 0,00052. Los cálculos presuponen intercambiabilidad conjunta bajo una nulidad global. Se han elegido estudios, métodos y preguntas después de análisis anteriores. Esa fracción no estima la probabilidad de que el mecanismo sea verdadero ni corrige toda la investigación.

**Por qué hay que mirar cada componente.** En todos los somas frontales que pasan calidad, CAP2 aumenta un 20 %, FBXW7 un 15 % y DDIT3 un 142 %. En las neuronas excitadoras de capas 2/3 son +26 %, −5 % y +213 %. Así, CAP2/DDIT3 disminuye aunque aumente CAP2. En la matriz entorrinal y en el tejido temporal superior sí disminuye CAP2. Los datos no permiten decir que todos los tejidos tengan una carencia de CAP2 o que debamos inhibir DDIT3.

## Lo que aparece en las mismas células

En [los somas frontales](https://pmc.ncbi.nlm.nih.gov/articles/PMC9509477/) hay 14.756 AT8+ con el control de calidad elegido. De ellos, 874 reciben una clasificación de alta confianza como excitadores de capas 2/3, 13 como Sst y 9 como Pvalb. Al exigir al menos cinco somas por persona y por grupo para comparar tau positiva y negativa dentro de la clase, quedan ocho personas para los excitadores, una para Sst y ninguna para Pvalb. Una clasificación más permisiva aumenta las cifras. En ella, 80 de 150 AT8+ asignados a Sst contienen lecturas de SLC17A7, un marcador excitador, frente a 37 con GAD1 o GAD2. Hay incertidumbre de clasificación y de mezcla celular. Ningún cálculo permite estimar la prevalencia de ovillos en el tejido original a partir de las proporciones en una preparación enriquecida.

En [Seattle](https://brain-map.org/consortia/sea-ad/our-data), en los mismos núcleos de interneuronas Sst, comparé 238 parejas de veinte personas, con la misma región y subtipo. Para la primera columna se exige ausencia de lectura de SST y VGF y para la segunda se exigen los dos. Por construcción no se puede usar su diferencia en esos dos genes como resultado independiente.

| Medición en los 238 núcleos de cada lado | Sin SST ni VGF detectados | Con ambos |
|---|---:|---:|
| Alguna lectura de GAD2 | 212 | 227 |
| Alguna de GAD1 | 223 | 227 |
| Alguna de RSRP1 | 166 | 177 |
| Alguna de LONP1 | 48 | 51 |
| Alguna de NRXN3 | 238 | 238 |
| Alguna de SLC32A1, transportador vesicular de GABA | 24 | 63 |
| Al menos un pico en la zona amplia de SST | 171 | 192 |
| Al menos un pico en la zona amplia de VGF | 202 | 219 |
| Pico próximo al inicio de VGF | 166 | 200 |

Los porcentajes 77,8 y 77,3 % de la revisión original comparan **cantidades medias** de señal de cromatina en zonas amplias. Las frecuencias reales de observar al menos un pico, ponderando por persona, son 75,0 % frente al 81,3 % para SST y 86,1 % frente al 92,6 % para VGF. Cerca del inicio de VGF son 70,2 % frente al 85,6 %. El pico cubre unas 12.500 bases. El ARN y la accesibilidad de una misma célula se midieron una vez. Ni la lectura de un pico ni su ausencia aseguran que el gen pueda volver a producir una proteína.

En los agregados por persona de estas parejas, RSRP1/LONP1 varía −4,2 %, CAP2/DDIT3 +35,1 % y FBXW7/DDIT3 +32,1 %, con gran incertidumbre. No se repite de forma clara la señal de los ovillos. SLC32A1 baja un 56,6 % y GAD2 un 23,6 %, con p de Holm de 0,338 y 1 dentro de la pantalla ampliada. Tras emparejar también el número de genes detectados, en 209 parejas, bajan un 44,3 % y un 23,1 %. El transporte a vesículas merece una prueba separada de la síntesis, la liberación y la sensibilidad de receptores.

## Otras correcciones a la interpretación

- **NRXN3.** El r = 0,448 con volumen de la corteza corresponde a NRXN3 en relación con NRXN1 y NRXN2. La r de NRXN3 solo es 0,334 (Holm = 1). El gradiente de tau entre temporal inferior y superior sí corresponde a NRXN3 solo, r = 0,425. El +238 % de VGF y el +47 % de STMN2 son de todos los somas seleccionados por calidad. La muestra de alta confianza de capas 2/3 da +76 % y +57 %. Ninguna de estas medidas lee directamente el [empalme alternativo de NRXN3](https://pmc.ncbi.nlm.nih.gov/articles/PMC3756801/).
- **RSRP1.** Hay antecedentes de [alteración de componentes nucleares por tau](https://pmc.ncbi.nlm.nih.gov/articles/PMC8141031/) y de [uso diferencial de transcritos de RSRP1](https://pmc.ncbi.nlm.nih.gov/articles/PMC7782705/) en las tablas suplementarias temporales. No he podido verificar una cadena directa de tau a RSRP1, a una isoforma de NRXN3 y de ahí al fallo de inhibición en neuronas de personas con alzhéimer. En [doce personas con lecturas largas](https://pmc.ncbi.nlm.nih.gov/articles/PMC11863200/), ninguno de los cuatro transcritos de interés supera el ajuste. En 35 de los 36 cruces caso y control la longitud N50 es menor en el caso. Al ajustar por longitud cambia la dirección del mayor contraste de fracciones.
- **LONP1.** Una subida de ARN cerca de ovillos es compatible con respuesta al estrés. Un [estudio de proteína en tejido humano y modelos de amiloide](https://pmc.ncbi.nlm.nih.gov/articles/PMC10740390/) observó menos LONP1 y problemas de actividad. Hay que medir la proteína y la función de la proteasa antes de concluir compensación efectiva.
- **CellGemma.** Las 126 variaciones guardadas de SST son iguales. La permutación por molécula para esa variable da p = 1. La p = 0,206 mide el desplazamiento global residual de nueve perfiles. Tampoco hay datos para convertir el corte del 35 % del simulador en umbral clínico. [Ver auditoría de la red](R6_NOTA_RED.md).

## La pregunta de función

En los [estudios de receptores de membranas humanas](https://pmc.ncbi.nlm.nih.gov/articles/PMC9925531/) se observa desequilibrio y disociación entre cantidad de proteína y función. En [otro estudio de exposición aguda a tau soluble](https://pmc.ncbi.nlm.nih.gov/articles/PMC12982573/) aumentó la respuesta de receptores de GABA en una preparación de membranas humanas trasplantadas a ovocitos. Ninguno mide la descarga de la interneurona original y la respuesta de su pareja dentro de un circuito humano intacto.

Mi prioridad sería averiguar si las interneuronas con menos transcritos de neuropéptidos mantienen síntesis de GABA pero fallan al empaquetarlo o liberarlo. Al mismo tiempo, estudiaría la diferencia entre el esfuerzo de respuesta al estrés y el mantenimiento de proteínas sinápticas en excitadores. La [preservación mediante CAP2 en ratón](https://pubmed.ncbi.nlm.nih.gov/41388626/) empezó antes de los síntomas. [FBXW7 en ratón](https://pmc.ncbi.nlm.nih.gov/articles/PMC12648003/) tiene evidencia experimental y [el papel causal de DDIT3 o CHOP](https://pmc.ncbi.nlm.nih.gov/articles/PMC9072347/) sigue discutido. No hay aquí una intervención demostrada en personas ni fundamento para cambiar la medicación.
