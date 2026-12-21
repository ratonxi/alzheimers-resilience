[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Qué queda de la huella neuronal al mirar registros humanos

**21 de diciembre de 2026 · Reanálisis de tres conjuntos públicos de neuronas individuales.**

En una red simulada, una señal anterior podía recuperarse provocando una respuesta **menor** en las neuronas activadas antes. ¿Hay un equivalente medible en registros humanos? En estos datos solo aparece un indicio cuando la prueba vuelve a presentar el propio material. No hemos demostrado una memoria que permanezca oculta tras el silencio, que la actividad dependa de la bomba de sodio ni que restaurar una corriente mejore el recuerdo. Las personas participaron con motivo de la evaluación de epilepsia, sin selección por alzhéimer. Las tareas y las zonas no reproducen la prueba de la red.

## 1. ¿La primera imagen deja una huella ante otra imagen distinta?

El test principal se fijó [antes de medir las respuestas](R73_HISTORIA_HUMANA.md). En cada sesión aprendimos la respuesta de las unidades del hipocampo cuando solo había que recordar una imagen. En otras listas con tres imágenes A, B y C, comparamos la actividad al aparecer C, manteniendo B y C y variando A. En el [conjunto de Daume](https://doi.org/10.48324/dandi.001187/0.240904.2347) se emparejan categorías y en el de [Kyzar](https://doi.org/10.48324/dandi.000469/0.240123.1806) imágenes. La proyección expresa cuánto se parece la respuesta al patrón aprendido. Cero indica ausencia de proyección lineal media. Un valor negativo apunta a una respuesta en dirección opuesta.

| Patrón aprendido y momento de lectura | Daume, 35 personas | Kyzar, 16 personas |
|---|---:|---:|
| A al ver C, pregunta principal | −0,050 [−0,164 a +0,058] | +0,210 [−0,012 a +0,508] |
| A al ver A, comprobación | +0,114 [−0,015 a +0,237] | −0,009 [−0,448 a +0,284] |
| C al ver C, comprobación | +0,204 [+0,101 a +0,312] | −0,019 [−0,572 a +0,358] |
| C al ver A, control de futuro | +0,045 [−0,060 a +0,140] | −0,111 [−0,278 a +0,031] |

Se usaron 2.834 y 532 ensayos para el primer contraste. Las pruebas bilaterales por persona dan p = 0,396 y 0,124. La tercera imagen sí se reconoce en la señal contemporánea de Daume, p ajustada por Holm = 0,0168. Con Kyzar, incluso ese control tiene poca precisión. La diferencia de signos entre conjuntos no permite dar por reproducida una supresión. La lectura humana es a **200–600 ms desde el principio de C**, con la imagen visible. La red recibe una sonda equilibrada que estimula directamente las dos alternativas y su lectura tardía se hace después de retirarla. Cambiar de tarea puede cambiar el resultado. Todas las ventanas y controles (`d73_historia.tsv`).

## 2. ¿Y si vuelve la imagen?

Medimos cuánto más descargaban las unidades que preferían la imagen o la categoría visible que las que preferían otra. Luego comparamos esa ventaja entre imágenes de la lista actual y las ajenas a ella, manteniendo la carga y la imagen o categoría de prueba. Las preferencias se calculan en los primeros estímulos de otros ensayos con carga diferente. En la tarea con dos imágenes de Kyzar se entrena con una. Exigimos un ganador sin empates en las fracciones exactas de disparos. Para contribuir hacen falta unidades de ambos tipos y comparación dentro del estrato.

| Hipocampo, 200–600 ms | Personas | Diferencia en disparos por segundo, IC del 95 % | p bilateral | p de Holm en el barrido |
|---|---:|---:|---:|---:|
| Daume, preferidas menos las demás | 32 | −0,354 [−0,548 a −0,161] | 0,00124 | 0,285 |
| Kyzar, preferidas menos las demás | 14 | −0,528 [−1,015 a −0,132] | 0,0132 | 1 |
| Daume, todas las unidades | 35 | −0,020 [−0,104 a +0,071] | 0,660 | 1 |
| Kyzar, todas las unidades | 16 | −0,015 [−0,205 a +0,182] | 0,888 | 1 |

La coincidencia de signo en la medida selectiva merece atención. Surgió en un barrido de muchas medidas. En Daume, el cambio procede tanto de las preferidas (−0,203) como del resto (+0,151). La literatura ya describe [cambios con la repetición en neuronas del temporal medial](https://journals.physiology.org/doi/full/10.1152/jn.91323.2008). La novedad de una explicación concreta requeriría distinguirla de esa respuesta conocida. Barrido completo (`d73_sonda.tsv`).

**Tres controles recortan la interpretación.**

* **Qué vio la persona frente a qué contestó.** Estimando ambas cosas a la vez quedan +0,196 [−0,473 a +0,859] para la pertenencia real en 27 personas de Daume y −0,068 [−0,576 a +0,399] en 14 de Kyzar. Para separar pertenencia y respuesta hacen falta ensayos con errores. Son escasos. La elección puede ser consecuencia del proceso de memoria. El ajuste no identifica una causa. En las sondas que pertenecen a la lista, la comparación de posiciones primera y tercera tampoco queda resuelta.
* **La misma imagen como su propio control.** Para la parte de Daume donde se puede localizar su primera aparición, la diferencia del cambio de la ventaja entre la primera y la segunda aparición, fijando categoría y ambas cargas, es +0,005 [−0,314 a +0,299], 33 personas. Se excluyeron del aprendizaje el ensayo actual y el anterior relevante. Se compara repetición de la lista actual con repetición de una lista previa. Se confunden recencia y pertenencia. Controles y verificación independiente (`d73_controles_sonda.tsv`).
* **Material compartido.** Había 552 apariciones ajenas a la lista actual que estaban entre los ejemplos usados para aprender la preferencia. Con un ejemplo menos de la misma categoría en ambos grupos, la diferencia es −0,259 al quitar el ejemplo exacto frente a −0,262 al quitar otro. El efecto atribuible a permitir el solapamiento es −0,003 [−0,037 a +0,024], 33 personas. El resultado previo con un entrenamiento distinto (actualizado a −0,157) cambiaba también el tamaño y las posiciones disponibles para aprender preferencias. [Diseño de control](R73_SOLAPAMIENTO.md) · Censo (`d73_solapa_n.tsv`) · Resultados (`d73_solapa.tsv`).

## 3. ¿Se ve al reconocer imágenes más tarde?

El [contraste de generalización](R73_REPETICION.md) se fijó después de los dos resultados de la sonda inmediata y antes de calcular el de [Chandravadia](https://doi.org/10.48324/dandi.000004/0.220126.1852). Usamos 50 particiones equilibradas de la fase de estudio. Una imagen evaluada nunca se usa para fijar la preferencia en esa partición. En 47 participantes con soporte en hipocampo, la estimación es **−0,050 [−0,220 a +0,105] disparos/s**, p = 0,558. Al eliminar tanto archivos de aprendizaje incompletos como cualquier sesión con algún tren completo compartido entre archivos, queda −0,071 [−0,254 a +0,096] en 43. El reconocimiento diferido de otra tarea no aporta confirmación clara. No se puede atribuir la discrepancia exclusivamente a los segundos transcurridos. Cálculos (`d73_demora04.tsv`) · Exclusión más estricta (`d73_exclusion04.tsv`).

## 4. ¿Importa cómo se distribuyen los disparos?

En otra comparación, una ráfaga significa aquí dos disparos consecutivos separados por al menos 1,5 y menos de 10 ms durante la exposición inicial, de 200 a 1.000 ms. Comparamos el recuerdo posterior de imágenes con y sin ese par **dentro de la misma unidad, con el mismo número exacto de disparos**, la misma carga y la misma cantidad de exposiciones. Quedan fuera las celdas que no contienen ambos casos. No se infiere que sean ráfagas producidas por un canal concreto.

| Hipocampo | Personas | Unidades que aportan comparaciones | Imágenes en las sesiones | Diferencia de reconocimiento, puntos porcentuales |
|---|---:|---:|---:|---:|
| Daume | 33 | 275 | 4.935 | +0,49 [−2,45 a +3,36] |
| Chandravadia | 45 | 379 | 2.223 | −1,30 [−6,35 a +3,89] |
| Chandravadia con exclusión más estricta | 41 | 357 | 2.061 | −2,22 [−7,13 a +2,63] |

No se detecta un aumento consistente del recuerdo por la mera presencia de pares cortos. Las imágenes se cuentan una vez en cada sesión. La incertidumbre depende del número de participantes. Al exigir el mismo número de disparos en cada mitad de los 800 ms, un resultado exploratorio de +7,36 puntos en Daume cambia a −5,61 en Chandravadia. Los intervalos son amplios y la primera estimación no resiste el ajuste múltiple. El resultado depende del criterio de comparación. [Plan inicial](R73_RAFAGAS.md) · [Segunda comprobación](R73_RAFAGAS_04.md) · Sensibilidades (`d73_rafagas.tsv`) · Comparación (`d73_rafagas_comparacion.tsv`).

La pregunta por la **cantidad** de disparos es distinta. Entre las unidades de amígdala en Chandravadia, una imagen posteriormente reconocida se asoció con 0,091 [0,032 a 0,153] disparos adicionales por unidad en esos 800 ms frente a una que se olvida, manteniendo categoría (51 personas, Holm = 0,0416 dentro de las 12 pruebas de recuento en este conjunto). La estimación de Daume es 0,035 [−0,014 a +0,084]. No se ha establecido que difieran los dos conjuntos. El promedio del hipocampo no tiene un signo estable. Esto motivó [otra comprobación de tiempo y actividad compartida](R73_CUENTA.md). Resultados de recuento (`d73_tasa_memoria.tsv`).

### Control de tiempo y heterogeneidad de las unidades

En la amígdala de Chandravadia la diferencia de recuento en los 800 ms previos ya era +0,089 [0,018 a 0,167]. En los mismos ensayos, comparar el incremento posterior frente a la fase previa deja **+0,002 [−0,075 a +0,080]**. Al tener en cuenta el orden temporal de presentación y prueba queda −0,002 [−0,085 a +0,083]. En Daume, el incremento da +0,043 [−0,002 a +0,087]. Durante la imagen, comparando amígdala menos hipocampo en los mismos ensayos y personas, quedan +0,118 [−0,003 a +0,262] en 42 participantes de Chandravadia y +0,044 [−0,027 a +0,121] en 29 de Daume. El tiempo previo no es siempre reposo. No se puede atribuir a la imagen una diferencia ya presente antes de verla ni identificar el estado responsable de la diferencia. Recuento, covariación y tiempo (`d73_cuenta.tsv`).

También comprobamos si respuestas positivas y negativas fuertes en unidades distintas se anulan al promediar. Por unidad y a igual recuento, categoría, carga y repetición, se calculó la diferencia asociada a un par corto. Exigimos variabilidad y dos unidades informativas por sesión. Para comparar la dispersión de esos coeficientes barajamos las respuestas entre imágenes de la misma categoría, carga y repetición dentro de sesión 4.999 veces, **la misma permutación para todas sus neuronas**. El desvío entre unidades hipocampales en Daume fue 0,258 frente a 0,287 de media en la distribución permutada (30 participantes, p bilateral = 0,252). En Chandravadia, 0,351 frente a 0,381 (35, p = 0,302). No identificamos subgrupos estables con este método. Las pruebas asumen que, bajo la hipótesis nula, las respuestas son intercambiables dentro de cada estrato. Dispersiones y controles (`d73_heterogeneidad.tsv`).

Las 19 tablas de este informe se han obtenido también con una segunda descarga desde las versiones públicas, sin compartir la caché del primer cálculo. Coinciden byte a byte las 55.621 celdas y las cabeceras. Comprobación (`R73_REPRODUCCION.tsv`) · [Guía de reproducción](R73_LEEME.md).

## Qué conservaría en la plataforma

1. En un circuito, probar que se distingue la historia previa cuando el estímulo de prueba es idéntico y la decisión no lo delata. Separar si la prueba facilita recuperar la primera imagen o interfiere con la que viene después. En los datos humanos la categoría anterior y la actual no son intercambiables.
2. En registros de personas, exigir generalización a ensayos distintos y comprobar el recuerdo junto a la fisiología. Una respuesta menor puede significar familiaridad, adaptación o cambio atencional. Un patrón identificable por el analista puede no estar disponible para la persona.
3. En alzhéimer harían falta observaciones de los mismos circuitos bajo condiciones comparables con una medida clínica y funcional. Estos archivos no permiten situar un fallo en interneuronas SST, en corteza temporal inferior ni en la liberación de neuropéptidos. No permiten predecir la respuesta individual a una intervención.

Los intervalos son de remuestreo por persona, sin ajuste simultáneo. Los valores p del texto son bilaterales y se indica expresamente cuándo se presenta una corrección por multiplicidad. Las anotaciones, exclusiones y agrupaciones están en [control de calidad](R73_CONTROL.md).
