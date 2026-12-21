[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# ARN y cromatina en un mismo núcleo de Chicago

21 de diciembre de 2026. **La asociación más reproducible es que SCG2 y VGF suelen tener ARN detectable en la misma interneurona.** También se observa en núcleos sin medida de cromatina. En esta tercera colección, conocer el ARN de SCG2 aporta muy poca información adicional sobre la accesibilidad de la zona de VGF que examinamos. Esta diferencia importa para decidir qué mirar en neuronas vivas.

En células excitatorias hay una segunda pista, mucho menor. La ventana que contiene el comienzo de un transcrito de ATP8B1 y la variante rs2437035 se asocia con la detección de ARN de ATP8B1. Esa observación se refiere a **una ventana de 500 bases**, sin información sobre el alelo de cada donante. No permite atribuir el cambio a la variante, ni identificar un efecto sobre cognición.

[Estudio de Liu y colaboradores](https://pmc.ncbi.nlm.nih.gov/articles/PMC12573303/) · [Objetos públicos procesados por el MIT](https://compbio.mit.edu/AD_Multiomic_MultiRegion/) · [Planes de emparejamiento](R84_LIU_PAREJAS.md), [modelo](R84_LIU_ESTIMACION.md), [región 18](R84_CROMATINA_18.md) y [selección](R84_LIU_SELECCION.md)

## Cuánto se puede comparar

Los dos objetos procesados contienen 2.263.395 núcleos de ARN y 1.217.165 de cromatina. Tienen 111 donantes, de los que 38 aportan pares de medidas en un mismo núcleo. En las 62 bibliotecas con parejas se enlazaron **288.480 núcleos** únicos mediante la muestra y el código de núcleo, exactamente la cifra publicada. Se verificaron región, persona, patología, edad, sexo y tiempo post mortem. La primera pasada exigió la misma cadena de texto para la referencia bibliográfica y apartó todos los pares prefrontales. La segunda solo reconoce la distinta puntuación y orden en la cita de Xiong 2023 en 97.071 núcleos. No se buscaron correspondencias con personas de otras publicaciones.

De los 364.395 núcleos de cromatina marcados como Multiome se conserva el 79,17 %. De los 454.241 de ARN, el 63,51 %. Hay una biblioteca más de ARN sin ninguna pareja. Entre las parejas hay ocho cambios de clase, 119 de subclase y 360 de subtipo entre etiquetas. El alto grado de acuerdo puede reflejar la transferencia de etiquetas en el procesamiento de los atlas. No lo contamos como validación independiente de la identidad celular. Se comprobó que la matriz de ARN tiene recuentos enteros no negativos y que la suma y el número de genes detectados coinciden con las anotaciones en todos los núcleos.

Para los contrastes principales se comparan núcleos de una misma biblioteca y subtipo. Se ajusta por las profundidades de las dos modalidades, el número de genes y el de picos. Se retiran los genes de la comparación al calcular la profundidad de ARN. Se repite retirando a cada persona con todas sus regiones. Los intervalos son individuales del 95 % alrededor del efecto completo, con error jackknife por persona. El valor p principal se centra en el promedio de los pseudovalores. Está disponible también el centrado en el efecto completo. Las pruebas sin 30 personas informativas o con menos de 50 detecciones en alguno de los lados se apartan del filtro y ocupan su plaza en la corrección múltiple.

Recuentos y pérdidas (`r84_liu2_recuperacion.tsv`) · Controles de enlace (`r84_liu2_filtros.tsv`) · ARN (`r84_liu_arn_medidas.tsv`) · Covariables (`r84_liu_variables_enlace.tsv`)

## Resultado principal en neuronas inhibitorias

El cambio es la diferencia estimada, en puntos porcentuales, en la probabilidad de detectar la segunda señal al detectar la primera. El valor p de Holm incluye las cinco hipótesis en las cuatro clases.

| Clase y predictor | Medida de VGF | Núcleos | Con ambas | Diferencia [IC 95 %] | p de Holm |
|---|---|---:|---:|---:|---:|
| PVALB, SCG2 | ARN | 6.536 | 83 | +4,96 [2,60 a 7,31] | 0,00275 |
| PVALB, SCG2 | Acceso al ADN | 6.536 | 31 | +0,12 [−0,91 a 1,16] | 1 |
| SST, SCG2 | ARN | 6.976 | 102 | +5,55 [2,25 a 8,85] | 0,0381 |
| SST, SCG2 | Acceso al ADN | 6.976 | 52 | +0,01 [−1,19 a 1,22] | 1 |
| LAMP5, SCG2 | ARN | 5.040 | 21 | +0,20 [−0,63 a 1,03] | Sin soporte |
| VIP, SCG2 | ARN | 9.821 | 204 | +1,64 [0,15 a 3,14] | 0,612 |

En PVALB solo 190 núcleos tienen VGF detectable por ARN. En los 915 con SCG2 aparecen 83 de esos 190. El resultado ajustado de +4,96 pasa a +4,90 al añadir calidad de cromatina, dobletes y ARN mitocondrial, y a +5,02 al exigir concordancia estricta de subtipo. En SST el efecto ajustado es parecido. Las dos asociaciones de ARN pasan el filtro de 20 pruebas fijado. La prueba de PVALB pasa a p = 0,0857 al corregir además por todas las variantes del análisis y la de SST a 1. Es importante distinguir las dos familias.

En la propia pareja ARN de VGF y accesibilidad de su inicio, el resultado de PVALB es +6,70 [2,46 a 10,93], con solo 19 coincidencias y 28 personas informativas. No cumple el mínimo fijado. Las relaciones de RUNX2 con el ARN de VGF tienen signo negativo en PVALB y SST, pero ninguna supera la corrección principal. El [resultado conjunto de Seattle y prefrontal](R84_SECRECION_RESULTADOS.md) sobre SCG2 y dos señales de VGF **solo se reproduce aquí con claridad en su parte de ARN**. Las ventanas comparten 485 de 500 bases con el otro estudio prefrontal. La escasez de lecturas, la región y el procesamiento son diferencias importantes entre atlas. No se ha demostrado una diferencia entre estudios por comparar el nivel de significación.

[Tabla completa de asociaciones](../../tables/reversion19/res/r84_liu_enlace_7.tsv) · [Regiones y subtipos](../../tables/reversion19/res/r84_liu_enlace_7_estratos.tsv) · [Controles de accesibilidad](../../tables/reversion19/res/r84_liu_enlace_7_control.tsv)

## Qué sucede en el material excluido

En las 62 bibliotecas elegibles hay 10.575 núcleos clasificados como PVALB por ARN. Con un mismo ajuste de ARN, SCG2 se asocia con +4,87 puntos [2,51 a 7,24] de detección de VGF en los 6.536 emparejados y con +2,98 [0,85 a 5,10] en los 4.039 restantes. La diferencia es +1,90 [−0,58 a 4,38]. El resultado de los restantes no pasa la familia de 40 pruebas. En las bibliotecas de ARN sin cromatina, con **50.115 núcleos y 99 personas informativas**, el cambio es +3,81 [2,77 a 4,85]. En SST se obtiene +3,86 [2,98 a 4,75] entre 41.997 núcleos sin medida simultánea. Puede haber personas comunes entre grupos.

Ninguno de los 26 predictores de entrar en la muestra emparejada supera el ajuste de Holm con las covariables de calidad. En PVALB, el ARN de SCG2 sí se asocia nominalmente con menor probabilidad de entrar, −4,10 puntos, p ajustada 0,173. Es un aviso de incertidumbre. Como prueba de sensibilidad extrema, si se deja variar libremente la accesibilidad que falta, la diferencia bruta SCG2 frente al pico de VGF en los estratos con datos de ambos grupos admite desde −36,9 a +38,0 puntos. No hay forma de observar con estos datos las neuronas ausentes de los dos objetos.

[Selección por marcador](../../tables/reversion19/res/r84_liu_entrada_seleccion.tsv) · [ARN con y sin pareja](../../tables/reversion19/res/r84_liu_entrada_arn.tsv) · [Límites sin imputación](../../tables/reversion19/res/r84_liu_entrada_limites.tsv)

## Segunda pregunta en neuronas excitatorias

La pista viene de [un estudio de resiliencia y educación en personas sin deterioro cognitivo](https://pmc.ncbi.nlm.nih.gov/articles/PMC7447518/). El marcador publicado, rs2571244, está en desequilibrio de ligamiento con rs2437035 en la referencia europea evaluada. Una forma transcrita de ATP8B1 empieza en la ventana de rs2437035. [Anotación y límites del análisis genético](R84_LIU_RESULTADOS.md).

En 86.613 núcleos excitatorios, la región chr18 [57802826, 57803326) tiene señal en 3.174 y el ARN de ATP8B1 en 38.797. Hay 1.928 con las dos medidas positivas. Tras el ajuste, al detectar esa ventana cambia en +2,17 puntos [0,64 a 3,69] la probabilidad de detectar el ARN de ATP8B1. La correlación parcial es **0,010**, muy pequeña. Este es el único de los seis contrastes principales del cromosoma 18 que supera el ajuste. Los valores con cada una de las 38 personas excluida por turno están entre +1,85 y +2,53 puntos. 

| Región reguladora detectada | Cambio en ATP8B1, puntos | p de Holm por 6 | Cambio en NEDD4L, puntos | p de Holm por 6 |
|---|---:|---:|---:|---:|
| Abarca rs2571244 | +0,65 | 1 | +0,53 | 1 |
| Abarca rs2571221 | +2,79 | 0,210 | +0,59 | 1 |
| Abarca rs2437035 | +2,17 | 0,0395 | +0,87 | 0,210 |

La asociación con ATP8B1 se mantiene con control adicional de calidad (+2,15), con la otra clasificación de tipos (+2,16) y con concordancia estricta (+2,17). Sin ajustar por profundidad es +4,36. Al corregir por las subclases además de la clase completa, el valor de p de +2,17 pasa a 0,711. En L6b, la clase señalada por el trabajo genético, hay 68 positivos de cromatina entre 2.144 núcleos y solo 26 personas informativas. El efecto puntual es +11,8 puntos y queda fuera del filtro. Las regiones no son réplicas independientes. La mayor parte de los núcleos procede de prefrontal, giro angular y temporal medio.

La especificidad sigue abierta. En la búsqueda secundaria el cambio para SEC11C es de tamaño parecido, +2,21 puntos sin confirmación tras el ajuste amplio. NEDD4L está presente en alrededor del 90 % de estos núcleos, lo que deja poco margen en un análisis de detección. Al permitir que el ARN no observado tome valores arbitrarios, la diferencia bruta de ATP8B1 dentro de los estratos comparables admite desde −4,60 hasta +12,61 puntos. La asociación de una ventana accesible con expresión en un núcleo y la asociación de un alelo con expresión entre personas son contrastes distintos. La combinación por sí sola no determina qué gen intervendría en la resiliencia.

[Resultados del cromosoma 18](../../tables/reversion19/res/r84_liu_enlace_18.tsv) · [Otras regiones y subtipos](../../tables/reversion19/res/r84_liu_enlace_18_estratos.tsv) · [Genes de la zona](../../tables/reversion19/res/r84_liu_enlace_18_vecinos.tsv) · Ventanas (`r84_liu_ventanas_matriz.tsv`)

## Qué dato puede cambiar la interpretación

Una medición de ARN común a varios estudios puede reflejar un estado general de actividad, costos de transcripción, un programa de secreción o el material que sobrevive al aislamiento. Queda por ver si **VGF y SCG2 cambian juntos a las mismas horas** cuando se mide actividad en neuronas humanas en condiciones experimentales. Para el cromosoma 18 interesan la especificidad local y la relación de las dos señales de expresión con la variante de resiliencia. Ningún análisis de esta entrega permite estimar una recuperación de memoria ni orientar una intervención farmacológica.

[Pregunta de actividad](R90_ACTIVACION.md) · [Segunda señal genética](R84_SEGUNDA_SENAL.md) · [Lectura de ARN](../../code/reversion19/r84_liu_rna.py) · [Emparejamiento](../../code/reversion19/r84_liu_enlace_v2.py) · [Modelo](../../code/reversion19/r84_liu_modelo.py) · [Análisis de pares](../../code/reversion19/r84_liu_parejas.py) · [Análisis de pérdidas](../../code/reversion19/r84_liu_seleccion.py)
