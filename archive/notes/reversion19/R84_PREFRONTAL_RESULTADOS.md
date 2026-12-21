[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# VGF en corteza prefrontal humana. Qué se repite y qué cambia

**La coincidencia del ARN de VGF con una región accesible del ADN se reproduce en otra colección humana y se localiza cerca del inicio del gen.** En núcleos clasificados como SST, detectar VGF se asocia a **4,95 puntos porcentuales más** de probabilidad de detectar la ventana de 500 bases. El intervalo del 95 % va de 3,69 a 6,24. La región supera las otras cuatro ventanas vecinas de la misma anchura. Las cuatro también contienen señal. Una región accesible no permite saber si esa neurona recuperaría una función perdida.

## La comprobación y sus límites

Usé el [depósito público de Catching y colaboradores](https://zenodo.org/records/20834804), que reúne corteza prefrontal de 357 muestras de dos colecciones, HBCC y NABEC. El [estudio publicado en Cell Reports](https://doi.org/10.1016/j.celrep.2026.117110) relacionó la edad con la expresión de VGF y RUNX2 y con la accesibilidad de una zona próxima a VGF. Nuestro análisis comprueba si el ARN y la accesibilidad coinciden en el **mismo núcleo dentro de cada muestra**, y revisa cómo influye el subtipo. Este estudio aborda envejecimiento y no constituye una comparación entre personas con alzhéimer y controles.

Se enlazaron las dos modalidades y las etiquetas por muestra y código del núcleo. Las 1.501.089 filas coinciden después de ese enlace. Al unir por posición solo coincidirían 299. El recuento directo de ARN verifica las cantidades y el número de genes de cada una de las 1.501.089 filas. Hay 197.917 núcleos inhibidores. Se dispone de un solo lote por muestra. Los totales de ARN y fragmentos se correlacionan débilmente dentro de SST, r = 0,183. Al desplazar las filas dentro de muestra y clase, queda r = −0,007. Las etiquetas transferidas entre modalidades no son una confirmación biológica independiente.

La matriz común no contiene el pico de 1.093 bases del artículo con sus límites exactos. Contiene 500 bases en su interior, desde 101.165.341 hasta 101.165.841 del cromosoma 7 en notación semiabierta. **La prueba primaria exacta queda sin realizar.** El resultado corresponde a la aproximación fijada en el [plan prefrontal](R84_PREFRONTAL.md). [Cobertura y anotación](R84_RESOLUCION.md) · Correspondencia (`r84_pfc_enlace.tsv`) · Cuentas de ARN (`r84_pfc_arn.tsv`) · Cromatina (`r84_pfc_qc_atac.tsv`) · Control al desplazar las filas (`r84_pfc_desplazar.tsv`).

## Localización de la señal

La comparación principal da igual peso a cada muestra con estimación posible. Ajusta por ARN de SST, cantidad de ARN y diversidad de genes descontando SST y VGF, fragmentos y picos de cromatina. Se calcularon los cambios de detección de la ventana local al detectar VGF. El intervalo se obtuvo con 19.999 remuestreos de muestras. Los núcleos de cada muestra se remuestrean juntos.

| Clase | Muestras | Núcleos | Cambio e intervalo del 95 %, puntos porcentuales |
|---|---:|---:|---:|
| SST | 255 | 50.414 | +4,95 [3,69 a 6,24] |
| PVALB | 252 | 45.525 | +7,21 [6,09 a 8,37] |
| LAMP5 | 179 | 26.372 | +7,34 [5,54 a 9,17] |
| VIP | 178 | 31.834 | +5,59 [4,23 a 7,01] |

El efecto en SST aparece por separado en HBCC (+4,20 puntos, 110 muestras) y NABEC (+5,52, 145). Se conserva con un modelo que agrupa los núcleos y calcula el error por muestra (+5,28), al retirar SST del ajuste (+5,28) y al introducir términos cuadrados de calidad (+4,90). En 36 muestras de 65 años o más que cumplen el criterio uniforme el estimador es +3,88 puntos. Su intervalo por remuestreo es [0,14 a 7,60] y el contraste de signos aleatorios de las estimaciones da p = 0,051 antes de corregir. En la prueba directa de cambio por década se obtiene p = 0,327. **No se ha establecido que el vínculo se debilite con la edad.** La asociación de edad con la frecuencia media del pico es una pregunta diferente.

* Entre las 50 ventanas externas, el mayor efecto en SST es +1,01 puntos. La diferencia respecto a su media es +4,95 [3,69 a 6,24]. En 9.999 permutaciones restringidas de los residuos dentro de cada muestra, el intervalo central de referencia va de −1,00 a +1,02 puntos y la prueba da p = 0,0001. Intercambiar residuos es una aproximación y sirve de control adicional.
* En las otras cuatro ventanas locales se observan +1,88, +2,19, +0,88 y +3,32 puntos en orden genómico. La del inicio supera su **media** en +2,88 [1,58 a 4,21], p ajustada por cinco = 0,00012. Incluso frente a la más próxima en magnitud quedan +1,63 [0,14 a 3,11], p ajustada = 0,036. Este último contraste es el menos preciso.
* Si se cuenta cualquier detección en la **unión** de las otras cuatro ventanas, que abarca 2.000 bases, el aumento es +6,40 puntos. La diferencia con la de 500 bases es −1,45 [−3,20 a 0,31]. El resultado de comparar ventanas de igual tamaño no se extiende a toda la región circundante.

Resultados por muestra agregados (`r84_pfc_por_muestra.tsv`) · Resultados agrupados (`r84_pfc_agrupada.tsv`) · Coordenadas (`r84_pfc_seleccion_atac.tsv`) · Ventanas locales (`r84_pfc_local_muestras.tsv`) · Controles externos (`r84_pfc_comparadores.tsv`) · Permutación (`r84_pfc_permutacion.tsv`) · [Criterios](R84_LOCALIZACION_500.md).

## La señal de RUNX2 depende de la clase y del tipo de medición

Se igualó la lectura a 4.000 moléculas de ARN por núcleo mediante la probabilidad exacta de muestreo sin reemplazo. Dado que se detecta VGF, se compara la probabilidad de detectar RUNX2 en ese mismo núcleo con la de otro núcleo del mismo subtipo de la misma muestra. Al combinar los resultados, las muestras contribuyen en proporción a las detecciones esperadas de VGF. Los intervalos se calculan remuestreando muestras completas. La tabla no usa cada núcleo como una persona independiente.

| Clase | Muestras | Mismo núcleo | Otro núcleo | Diferencia en puntos, intervalo del 95 % |
|---|---:|---:|---:|---:|
| SST | 316 | 15,28 % | 18,18 % | −2,90 [−3,52 a −2,30] |
| PVALB | 321 | 52,21 % | 57,08 % | −4,86 [−5,53 a −4,19] |
| LAMP5 | 282 | 15,79 % | 24,34 % | −8,54 [−9,59 a −7,48] |
| VIP | 327 | 5,87 % | 5,96 % | −0,09 [−0,34 a 0,16] |

Entre las 310 muestras que permiten comparar directamente PVALB y VIP, la diferencia entre ambos efectos es −4,75 puntos [−5,45 a −4,03]. En cada banco es −4,20 y −4,96. Se conserva al leer 2.000 o 8.000 moléculas y con otro emparejamiento por profundidad y diversidad. En [Seattle](R84_SEATTLE_RESULTADOS.md) la separación por tipo fue menos estable. La clasificación prefrontal es más gruesa. La mezcla de subtipos más finos y las diferencias de técnica siguen siendo posibles explicaciones.

Al comparar **promedios de 248 muestras** con representación suficiente de las cuatro clases, la correlación parcial de RUNX2 con VGF en PVALB baja en magnitud de −0,578 a −0,192 al añadir la información de las otras clases. La segunda no supera el ajuste global. Hay señal compartida a nivel de muestra. Tampoco se debe atribuir toda la asociación entre núcleos a esa señal compartida.

Al examinar el **ADN**, detectar RUNX2 manteniendo VGF en el ajuste se asocia con −0,73 puntos en SST, −2,07 en PVALB, −1,83 en LAMP5 y +0,61 en VIP. Tras corregir por toda la tabla de 400 contrastes por muestra, los valores de p son 1, 0,058, 0,0146 y 1. Al introducir además SST en el ajuste cambian tanto el efecto como las muestras que cumplen los requisitos. En la tabla agrupada se distinguen PVALB y LAMP5. En las regiones más amplias de Seattle no se reprodujo ese patrón. La hipótesis de que RUNX2 actúe localmente es plausible en algunas clases y no identifica unión al ADN, dirección causal ni reversibilidad.

Comparación dentro de muestra (`r84_pfc_interna.tsv`) · Comparación PVALB y VIP (`r84_pfc_pvalb_vip.tsv`) · Ajuste por otras clases (`r84_pfc_compartida.tsv`) · Picos por muestra (`r84_pfc_local_muestras.tsv`) · Picos agrupados (`r84_pfc_local_agrupada.tsv`) · [Resultados de Seattle](R84_CROMATINA_RESULTADOS.md) · Reanudación en Colab (`R88_COLAB.md`).
