[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Cuando la señal anticipa un acierto, ¿qué ha reconocido?

**21 de diciembre de 2026 · Actividad intracraneal durante una tarea con parejas de palabras**

En los registros de una misma persona hay algo de información sobre qué pareja acabará recordando y ante cuál no producirá una palabra. El resultado más claro aparece mientras ve la pareja. **Al comparar dos respuestas en las que sí se produjo una palabra, la señal no distingue con claridad la acertada de la equivocada.** Tampoco se ha podido trasladar con confianza la predicción a otras personas. Esta diferencia importa para la plataforma. Una red que se vuelve más propensa a contestar podría seguir equivocándose de asociación.

La tarea procede de [PAL1, OpenNeuro](https://doi.org/10.18112/openneuro.ds005059.v1.0.6). Las personas estudian seis parejas por lista, resuelven problemas aritméticos y reciben una palabra como pista para decir la que falta. Los electrodos intracraneales se colocaron en un contexto clínico. La muestra no se seleccionó por enfermedad de Alzheimer. No se midieron sueño, patología de tau, tipo de interneurona, liberación de péptidos ni efectos de intervención. [Diseño de la tarea](https://nemar.org/dataset/on005059) · [Qué respuestas dieron](PAL74_NOTA.md) · [Método y reproducción](PAL74_SENAL_LEEME.md).

## 1. Qué anticipa la actividad durante el estudio de la pareja

Imagina dos preguntas de una misma lista. En una se produjo la palabra correcta, en otra no quedó anotada una palabra. Un programa que solo conoce los registros de las **otras sesiones de esa persona** da una puntuación a cada presentación. Suma un acierto si asigna mayor puntuación a la primera y medio si empatan. Las preguntas comparadas tenían el mismo tipo de posición, ambas pares o ambas impares, para eliminar el [atajo de orden de la tarea](PAL74_NOTA.md). Se excluyeron listas con secuencia repetida en otra sesión de la persona.

| Comparación en la sesión reservada | Personas | Pares | Proporción e intervalo del 95 % | p con Holm |
|---|---:|---:|---:|---:|
| Al estudiar, acierto frente a omisión | 28 | 3.122 | **56,0 % (52,7 a 59,5)** | 0,0088 |
| Al estudiar, error con palabra frente a omisión | 22 | 1.267 | 53,3 % (48,4 a 58,0) | 0,832 |
| Al estudiar, acierto frente a error con palabra | 23 | 713 | 54,6 % (48,8 a 60,6) | 0,769 |
| Al preguntar, acierto frente a omisión | 24 | 2.198 | 50,9 % (47,2 a 55,0) | 1 |
| Al preguntar, error con palabra frente a omisión | 21 | 1.035 | 50,3 % (46,0 a 54,5) | 1 |
| Al preguntar, acierto frente a error con palabra | 15 | 440 | 49,3 % (42,3 a 55,9) | 1 |

La puntuación de azar es 50 %. La tabla no indica cuántas palabras recordó cada persona. El número de pares que tiene cada una es distinto y cada participante pesa igual. La fase de pregunta usa un periodo más corto y excluye las respuestas con una marca vocal temprana, de modo que las filas no son directamente equivalentes. En la primera fila hubo 22 personas por encima de 50 %, cinco por debajo y una en el punto medio. El intervalo al comparar dos respuestas con palabra todavía admite un efecto útil y también admite el azar. La diferencia entre las dos comparaciones no establece que hablar y acertar dependan de mecanismos distintos. Seis contrastes (`pal74_eje_seis.tsv`) · Diferencias en las mismas personas (`pal74_eje_comparar.tsv`).

El eje de predicción se obtiene restando la actividad media de las omisiones a la de los aciertos en otras sesiones. La lectura principal utiliza la potencia de alta frecuencia durante el estudio, entre 0,2 y 1 segundo después de presentar la pareja. La comparación con la actividad de antes de presentarla da 49,6 %. Al excluir del entrenamiento las cuatro palabras examinadas da 57,0 %. Si solo se entrena con sesiones de número anterior, 55,2 %. Descontar la posición por separado en cada fase da 54,6 %. Entrenar directamente la diferencia entre acierto y error con palabra y enfrentar esas dos clases en otra sesión da 49,7 % en 19 personas. El control que exige además un tiempo de respuesta parecido conserva solo cuatro personas en estudio y una en consulta. Controles (`pal74_eje_anexo.tsv`).

## 2. Qué añade una vez conocido el orden

La posición en la lista facilita la predicción. Al comparar dos ensayos de listas diferentes con **idénticos lugares de estudio y pregunta y el mismo lado de la palabra**, se obtiene 56,3 % en 6.057 comparaciones de 28 personas. La señal previa da 50,2 %. El contraste entre ambas es de 6,08 puntos, con intervalo de 3,52 a 8,69 y p ajustada de 0,00029. Si cada observación solo se usa una vez, da 56,4 %. Restringir a listas que difieren a lo sumo en tres posiciones reduce el cálculo a 1.419 comparaciones de 26 personas y el resultado a 51,9 % (47,8 a 56,0).

En una misma lista, con un modelo que ya recibe las posiciones, dirección, longitudes y lugar de la lista, la tasa pasa de 54,7 a 56,9 % al añadir la señal. La diferencia de 2,25 puntos tiene un intervalo de −0,06 a +4,91 y p ajustada de 0,173. La probabilidad asignada a la opción correcta en escala logarítmica cambia en −0,0053 (−0,034 a +0,026). La penalización de los coeficientes importa mucho. Con más penalización hay una pequeña mejoría descriptiva y con menos el modelo se equivoca con mucha confianza. He mantenido la penalización decidida inicialmente. Cuatro pruebas (`pal74_anadido_cuatro.tsv`) · Sensibilidades (`pal74_anadido_todo.tsv`).

Al comparar dos parejas y dos listas con todos esos lugares idénticos y acierto y omisión en sentidos opuestos, solo nueve personas admiten al menos diez comparaciones. Se obtiene 54,4 % (43,7 a 66,1). Si se pide acierto y error con palabra, las 13 comparaciones disponibles en total no dejan a una sola persona con diez. Contraste en dos listas (`pal74_rectangulos.tsv`).

## 3. ¿Se trata de momentos buenos y malos?

Una correlación entre la puntuación media de las seis parejas y los aciertos de una lista puede aparecer incluso si cada estímulo solo anticipa su resultado. Una misma palabra contribuye a ambas medias. Comprobé por separado las seis relaciones de una pareja con su resultado y las treinta de una pareja con los resultados de otras.

* Al retirar por persona los efectos aditivos de cada lista y de cada combinación de sesión, posición de presentación, posición de consulta y lado, la correlación residual con acierto frente a omisión es **0,076** (0,039 a 0,112, 29 personas, p ajustada 0,0024). Con acierto frente a error verbal es 0,020 (−0,026 a 0,065, 22 personas). En ninguno de estos dos casos queda clara la diferencia frente a la misma prueba anterior al estímulo, una vez ajustada la multiplicidad. Seis contrastes (`pal74_contexto_seis.tsv`).
* La correlación de las medias por lista es 0,116. En los cambios de lista a lista es 0,147, de lo que 0,068 corresponde a las propias parejas y 0,079 a las relaciones cruzadas. Estas son contribuciones a una correlación, no fracciones de la memoria. Con las tres parejas de una mitad para medir la señal y las otras tres para puntuar la conducta, promediando todos los repartos, la correlación entre cambios es 0,053 (0,021 a 0,086, 27 personas, p ajustada 0,017). Separación de efectos (`pal74_diagonal_seis.tsv`).
* Si se entrena solo con sesiones anteriores, la estimación entre cambios de mitades es 0,020 (−0,024 a 0,063). Medir solo las tres primeras para anticipar las tres últimas en la prueba de cambios da −0,001 (−0,067 a 0,068) con entrenamiento en ambas direcciones. La correlación del resultado con la señal de la lista precedente es −0,001. El efecto observado no justifica suponer una tendencia lenta, ni atribuirlo a alerta, cansancio o respuesta al sueño. Controles temporales (`pal74_diagonal_anexo.tsv`) · Listas próximas (`pal74_contexto_anexo.tsv`).

## 4. Qué se traslada a otras personas

Las 29 personas con un único registro utilizable no pudieron entrenar el clasificador individual. Se reservaron para el traslado entre personas. Ya habían contribuido a las pruebas de similitud de la sección siguiente. Como la colocación de electrodos es diferente en cada una, entrené en los otros 36 participantes pesos regionales usando etiquetas anatómicas comunes. Las 28 con soporte regional y las 22 que alcanzan el mínimo de pares ofrecen una prueba del conjunto de decisiones, incluido ese cambio de representación.

* Acierto frente a omisión, 51,4 % (47,2 a 55,1), 827 pares de 22 personas.
* Acierto frente a error con palabra, 52,5 % (43,1 a 62,1), 139 pares de diez personas.
* Correlación de cambios entre mitades disjuntas, 0,008 (−0,062 a 0,075), 454 cambios de 22 personas.

Las seis p ajustadas son 1. Una comprobación secundaria entre listas con posiciones iguales da 54,1 % (51,0 a 57,4). Es una de varias sensibilidades. En el temporal inferior solo hay 13 personas para acierto frente a omisión en la lista y seis para acierto frente a error oral. El control sin temporal inferior tiene 52,1 % en la primera comparación. Las coberturas y participantes varían. No se puede afirmar que la señal proceda del temporal inferior ni que eliminarlo mejore nada. Seis contrastes (`pal74_traspaso_seis.tsv`) · Cobertura (`pal74_traspaso_soporte.tsv`) · Controles (`pal74_traspaso_anexo.tsv`).

## 5. ¿Vuelve el patrón de la palabra que falta?

El análisis de similitud fue el primero de toda esta serie. Para dos presentaciones y sus preguntas comparé la suma de las similitudes de los emparejamientos correctos con la suma de los dos emparejamientos invertidos, dividida por dos. Una puntuación positiva favorece la asociación real.

| Prueba de similitud continua | Personas | Ventaja media e intervalo del 95 % | p con Holm |
|---|---:|---:|---:|
| Todas las comparaciones de la misma sesión | 65 | **0,00569 (0,00296 a 0,00852)** | 0,00048 |
| Dos aciertos menos dos omisiones | 45 | 0,00827 (−0,00473 a 0,0220) | 0,974 |
| Esa misma diferencia en temporal inferior | 34 | −0,00662 (−0,0403 a 0,0252) | 1 |
| Palabra oculta en otra sesión, dos aciertos | 26 | −0,00027 (−0,0080 a 0,0071) | 1 |
| Palabra oculta, dos aciertos menos dos omisiones | 25 | −0,00070 (−0,0128 a 0,0118) | 1 |
| Palabra visible en otra sesión, todos los pares | 32 | 0,00202 (−0,0009 a 0,0046) | 0,882 |

La primera fila corresponde a una elección correcta según el signo en el 51,67 % de las comparaciones, contando medio punto en empates. **El ajuste estadístico de esa fila es para la magnitud continua.** La diferencia frente al periodo previo al estímulo se reduce a 0,00352 (−0,00041 a 0,00767). De 36 personas con dos sesiones, la correlación lineal de las puntuaciones de las dos primeras utilizables es −0,396 (−0,699 a 0,059, remuestreo de personas). No queda demostrada una medida individual estable. Seis contrastes (`pal74_seis.tsv`) · Signo (`pal74_asimetria.tsv`) · Controles temporales (`pal74_ocho_controles.tsv`) · Repetibilidad (`pal74_repeticion.tsv`).

En la sesión de estudio se ve A junto a B. Cuando se enseña A de nuevo, que el patrón sea parecido puede reflejar que se ha visto A dos veces. Por eso también comparé la pregunta A con **B presentada en otra sesión junto a una palabra distinta de A**. Solo se aceptaron referencias que separasen las cuatro palabras examinadas. La tabla incluye lo que sucede en los casos con dos aciertos, donde esta hipótesis de recuperación resulta más comprobable. Al juntar también omisiones, mezclas y respuestas equivocadas aparece una ventaja exploratoria de 0,00366 (0,00047 a 0,00733) en 32 personas. Esa señal en el conjunto no autoriza a atribuir la semejanza al recuerdo correcto. Resultados entre sesiones (`pal74_otra_sesion.tsv`) · [Reglas de la comparación](PAL74_PALABRA_OCULTA.md).

Las comparaciones son estrechas. Que esta medida no identifique con claridad la palabra recuperada es compatible con que otras características de la señal contengan información. Ya se ha estudiado [la recuperación de patrones en tareas de pares](https://pubmed.ncbi.nlm.nih.gov/25512550/), [la compresión temporal de la actividad recuperada](https://pmc.ncbi.nlm.nih.gov/articles/PMC5413185/) y [la potencia de distintas bandas durante el aprendizaje de asociaciones](https://pmc.ncbi.nlm.nih.gov/articles/PMC4446176/). Los análisis aquí son cálculos propios con un archivo público. No los presento como una réplica exacta o independiente de esas publicaciones, ni como primicia científica.

## Decisión para la plataforma

Conservaría por separado el número de oportunidades, la fracción de respuestas con palabra, las correctas entre respuestas con palabra, los dos aciertos de una misma prueba y los casos sin salida. Requeriría un control de posición y una lectura en que la actividad medida no comparta elementos con la respuesta puntuada cuando se quiera hablar de un estado general. A cada puntuación añadiría la misma prueba en una sesión futura y en personas distintas. Reservaría la afirmación de reversibilidad para observaciones del mismo sistema antes de perder una función, durante la pérdida y después de recuperarla.

Estos cálculos no establecen que una neurona sobreviva desconectada, que falte un mensajero concreto o que una molécula pueda restituir la función. Aportan una forma de detectar cuándo un indicador de memoria puede confundir disponibilidad, orden, percepción y recuerdo correcto.
