[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Qué recuerda el circuito y qué le revela la pregunta

**Cambiar las conexiones aprendidas invierte la respuesta, pero la red depende mucho de cómo se le indican las opciones.** En dos series de 128 redes, indicar solo las dos candidatas produjo 64 y 63 dobles aciertos de 512. Repartir la misma ayuda entre tres candidatas dejó 7 y 8. La tercera era también una pista aprendida. Hace falta separar la pérdida de apoyo a las dos primeras de la interferencia de la tercera.

Esta es una auditoría de las ecuaciones locales de la ronda 8 del equipo. No es una medición de neuronas humanas ni demuestra que una asociación siga almacenada en el cerebro de una persona con alzhéimer. Las repeticiones sintéticas de Colab se describen por separado (`R8_GPU_LEEME.md`).

## Por qué un 89,9 % puede coexistir con 12 dobles aciertos

La referencia usa cuatro historias por arquitectura. Cada historia contiene dos asociaciones mayoritarias, con diez coincidencias frente a seis. Se pregunta por A y por C. Las respuestas correctas son B y D en dos historias, y D y B en las dos restantes. Un doble acierto exige las dos respuestas correctas tras la misma experiencia. Dos decisiones opuestas a las correctas forman una doble inversión. La ventaja doble resta estas últimas y divide por las 512 historias. Una red que escoge siempre la misma respuesta no puede sumar dobles aciertos.

Se reprodujeron los nueve contadores de 15.360 registros por arquitectura, incluidos los dos controles de la publicación interna. Con la corriente original, en la ventana principal de 200 a 600 ms después de la pregunta, los recuentos fueron los siguientes.

| Referencia | Consultas | Aciertos | Fallos | Empates con actividad | Silencios | Dobles aciertos |
|---|---:|---:|---:|---:|---:|---:|
| Sin ayuda | 1.024 | 201 | 30 | 6 | 787 | 12 / 512 |
| Con ayuda | 1.024 | 745 | 95 | 3 | 181 | 275 / 512 |

Sin ayuda, 32 de 128 arquitecturas nunca respondieron. El 89,91 % es la media de acierto **entre redes que responden, condicionada dentro de cada red a que responda**, con medio acierto por empate activo. Al juntar todas las respuestas sale 86,08 % con la misma convención. Los aciertos estrictos por oportunidad son el 19,63 %. Son cantidades diferentes. La última tampoco valora por sí misma el coste de un fallo frente a un silencio.

[Protocolo](R8_MEMORIA.md) · Reproducción (`r8_reproduccion_equipo.tsv`) · Respuestas originales y controles (`r8_respuestas_equipo.tsv`).

## Tres decisiones cambian el resultado

1. **El calendario de aprendizaje.** En el diseño original la segunda posición de 16 ms revela qué alternativa corresponde a A en las cuatro historias. También existen otras posiciones informativas. Eso permite un atajo aunque no prueba que la red lo utilice. Al variar el orden por arquitectura y conservar los extremos y los márgenes comunes, los 275 dobles asistidos pasan a 177. La diferencia en la ventaja doble es de −19,14 puntos, con intervalo de −25,00 a −13,28.
2. **La duración de la ayuda.** Hay corriente adicional sobre las dos alternativas durante la clave y queda un 10 % de ese apoyo tras acabar la clave, incluso en la medición principal. Retirar solo esa cola deja 178 dobles. La ventaja cae 18,95 puntos, con intervalo de −23,64 a −14,06.
3. **El signo de las conexiones.** En los puntos de integración auditados en la referencia, la variable de conductancia AMPA fue negativa el 25,86 % de las veces y la de NMDA el 19,41 %. El signo de la corriente puede depender del potencial de membrana. Aquí se comprobó el coeficiente que multiplica la fuerza impulsora en la ecuación. Para interpretar los términos como conductancias sinápticas convencionales se comprobó un suelo de cero al peso total por enlace y receptor, permitiendo depresión hasta ese límite. La ventaja aumentó 6,84 puntos, con intervalo de 3,13 a 10,55 y p ajustada de 0,0108. Llegó a 310 dobles. Eliminar toda la depresión dio 307. [Modelo de conductancias de referencia](https://neuronaldynamics.epfl.ch/online/Ch3.S1.html).

Son cambios uno a uno. No se pueden sumar sin medir las interacciones. Los intervalos se calculan sobre redes. Ver calendario (`r8_calendarios.tsv`), conductancias (`r8_corrientes_media.tsv`), tareas (`r8_tareas.tsv`) y efectos (`r8_efectos.tsv`).

## Qué parte está en las conexiones al preguntar

Con extremos comunes, suelo de cero y asistencia limitada a la pregunta, en las primeras 128 redes reservadas la ventaja con ayuda supera al control de ocho frente a ocho en 12,11 puntos, con intervalo de 8,01 a 16,41. Sin ayuda hubo tres dobles y el contraste ajustado frente a los controles fue inconcluyente. En los dos grupos de redes siguientes se usa el mismo esquema, con 128 redes por serie. El primero reutiliza esa reserva y el segundo usa semillas nuevas.

Después de los 600 ms de espera se sustituye únicamente la matriz de cambios aprendidos por la que produjo otra historia de la misma arquitectura. Se conserva el resto del estado. En las 128 redes nuevas, bajo ayuda binaria y corriente original, el recuento frente a la solución del estado receptor es el siguiente.

| Matriz recibida | Dobles aciertos | Dobles inversiones |
|---|---:|---:|
| Propia | 63 | 0 |
| Otra historia con la misma solución | 62 | 0 |
| Primera historia con solución opuesta | 0 | 71 |
| Segunda historia con solución opuesta | 0 | 68 |

Al borrar los cambios de peso queda un doble acierto. En el cruce completo, el efecto de la asignación de los pesos es de 12,89 puntos. El resto del estado no da una señal clara una vez equilibrada esa asignación. Durante la espera, cada estado ya había recibido la influencia de sus propios pesos. Este control localiza la información que orienta la salida en el momento de preguntar y no identifica todo lo que fue necesario para conservarla antes.

[Reserva](R8_RESERVA.md) · Contrastes (`r8_reserva_efectos.tsv`) · [Intercambio](R8_INTERCAMBIO.md) · Consultas (`r8_intercambio_nueva_consultas.tsv`) · Efectos del cruce (`r8_intercambio_nueva_pesos.tsv`).


## Una pista que da respuestas equivocadas

La ayuda binaria estimula B y D. La evaluación principal de esta sección admite además la otra clave como posible respuesta. Al añadir la otra clave como tercera opción, se puede errar eligiendo la otra respuesta o la nueva candidata. Se conservan todos los ensayos, incluidos los silencios. En la serie nueva, con corriente original y tres alternativas evaluadas, los recuentos son los siguientes.

| Apoyo durante la pregunta | Aciertos | Fallos | Empates activos | Silencios | Dobles aciertos | Inversiones |
|---|---:|---:|---:|---:|---:|---:|
| A las dos respuestas | 312 | 26 | 1 | 685 | 63 | 0 |
| Repartido entre tres grupos | 243 | 398 | 5 | 378 | 8 | 1 |
| A los tres, conservando la intensidad por grupo | 235 | 483 | 2 | 304 | 0 | 1 |

Con la misma corriente total se obtienen muchas más respuestas, a cambio de **372 fallos adicionales por 1.024 preguntas**. Se pierde una ventaja de 10,94 puntos sobre 512 pares de preguntas. El resultado ajustado por ocho comparaciones da p = 0,000042. En la primera serie la pérdida fue de 11,13 puntos. Con la intensidad individual conservada quedan cero dobles en ambas series. Incluso al volver a puntuar la salida mirando solo B y D, en la serie nueva quedan ocho y cero.

La prueba identifica una dependencia de la ayuda. Aquí la tercera alternativa tiene una historia que apunta a la respuesta contraria y se la está estimulando. No se puede extender este resultado a cualquier distractor. Se ha fijado [otro control](R8_CLAVES.md) para separar la intensidad de la tercera pista y la asociación que aprendió.

Primera serie (`r8_candidatas_inicial_decisiones.tsv`) · Segunda serie (`r8_candidatas_nueva_decisiones.tsv`) · Diferencias (`r8_candidatas_nueva_efectos.tsv`) · Ocho frente a ocho y congelación (`r8_candidatas_nueva_controles.tsv`).

## Señal global después de preguntar

Se añadió una corriente igual a los cuatro grupos durante los primeros 110 ms después de la clave. La suma de corrientes por el tiempo de aplicación se igualó a la ayuda binaria. Ya no hay apoyo cuando se mide la respuesta entre los 200 y los 600 ms. La intervención se exploró en la primera serie de 128 redes. La rama de consulta sin ayuda se reprodujo y se verificó la igualdad de las dos copias durante la clave.

Con corriente original, los dobles aciertos pasaron de 3 sin apoyo a 12 con apoyo posterior, frente a los 64 con ayuda binaria. Ninguna de las tres produjo dobles inversiones en esas condiciones. La señal posterior ganó 1,76 puntos de ventaja doble frente a la consulta sola, con intervalo de 0,39 a 3,32 y p ajustada de 0,033. Perdió 10,16 puntos frente a la ayuda binaria. El margen también fue superior al de historias equilibradas y al de pesos congelados. Con corriente reducida hubo 14 dobles y una inversión.

¿Qué se paga por esos nueve pares adicionales? De las 1.024 consultas con la corriente original, hubo 372 aciertos, 511 fallos, cinco empates y 136 silencios. Sin la señal hubo 87 aciertos, 46 fallos, siete empates y 884 silencios. El cálculo deja **285 aciertos y 465 errores adicionales**. La señal común conserva parte de la discriminación del simulador, pero el balance es desfavorable si se penaliza tanto una respuesta equivocada como se premia una correcta y se asigna cero al silencio.

Decisiones (`r8_posterior_decisiones.tsv`) · Diferencias (`r8_posterior_efectos.tsv`) · Controles (`r8_posterior_controles.tsv`).

## Qué se recupera al cambiar el circuito

Con el calendario y la asistencia originales, la referencia produce 275 dobles de 512. La condición alterada cambia varias funciones a la vez. Deshacer por separado una parte de esas modificaciones da este resultado.

| Cambios desde la condición alterada | Aciertos | Fallos | Empates | Silencios | Dobles aciertos |
|---|---:|---:|---:|---:|---:|
| Ninguno | 308 | 297 | 0 | 419 | 0 |
| Llenado de las vesículas pequeñas | 368 | 360 | 1 | 295 | 0 |
| Cuatro parámetros de plasticidad | 412 | 399 | 1 | 212 | 6 |
| Ambos bloques | 431 | 395 | 0 | 198 | 10 |

Volver a llenar las vesículas añade 60 aciertos y 63 errores. La mejora del número de respuestas no informa por sí sola de si la red eligió la asociación correcta.

En las 16 combinaciones de los cuatro parámetros de plasticidad, con la corriente original y ayuda, se calculó la aportación marginal de cada uno en los 24 órdenes de restitución. El tope positivo del cambio de peso, de 2,5 a 16, aporta en promedio 0,55 puntos porcentuales de los 1,17 que separan cero de seis dobles. Su intervalo va de 0,23 a 0,94 puntos, p ajustada por ocho de 0,0078. Solo 11 de las 128 redes explican esta aportación positiva, las otras 117 no cambian su media. Con menor corriente no se distingue el efecto tras la corrección. La duración de la señal de elegibilidad, la ganancia y el tope negativo aportan en promedio otros 0,42, 0,13 y 0,07 puntos en la corriente original. La descomposición depende de los valores elegidos, y se reparte también el efecto de sus interacciones. No es una estimación de eficacia biológica.

Parámetros (`r8_factores.tsv`) · [Plan de plasticidad](R8_PLASTICIDAD.md) · Aportaciones (`r8_plasticidad_aportacion.tsv`) · Verificación de las sumas (`r8_plasticidad_cierre.tsv`).

## Dos límites al atribuir los resultados a RPH3A

* En estas ecuaciones, la escala de la vía de vesículas densas y un factor llamado `rph3a_girk_mult` entran solo como producto. El término interviene también en la amortiguación presináptica. Se comparó 0,6 × 0,7 con 1 × 0,42 y con 0,42 × 1. Los 105.984 elementos de salida comparados fueron idénticos bit a bit. Esto hace **imposible separar esos dos parámetros observando la salida de esta versión del modelo**, incluso si el ajuste fuese perfecto. No alcanza a todos los parámetros que llevan el nombre de la proteína.
* La reserva de vesículas densas de la condición alterada antes de preguntar es 0,9267. Multiplicar solo la probabilidad de liberación por 2,9 la deja en 0,8858. Al cambiar también el gasto de 0,008 a 0,065 y la recuperación de 2.000 a 4.500 ms queda en 0,3172. El segundo descenso depende del cambio conjunto de supuestos. Además, estos valores corresponden al final de 600 ms de espera. Inmediatamente después de la presentación de 512 ms se miden 0,9513, 0,9150 y 0,4634, respectivamente.

Equivalencia (`r8_no_identificable.tsv`) · Estados de la red (`r8_estados.tsv`) · [Diseño de cinco factores](R8_CINCO.md).

## Criterio para interpretar la siguiente prueba

Conservar la proporción de preguntas correctas, el número de errores, los silencios y el acierto de las dos asociaciones en la misma historia. Comprobar si la red conserva la asignación al cambiar cómo se presentan las opciones antes de atribuir una mejora a un mecanismo molecular. La incertidumbre indicada mide variación entre arquitecturas dentro de un modelo fijo. Nada aquí valida una combinación farmacológica ni mide efectos clínicos sobre la memoria.
