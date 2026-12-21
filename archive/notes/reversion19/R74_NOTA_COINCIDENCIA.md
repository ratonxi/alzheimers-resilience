[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# ¿Dónde se pierde una asociación nueva?

**21 de diciembre de 2026 · Simulación de la plataforma, con dos tandas de 64 redes.** La misma red puede recibir una señal que permite reconstruir la relación entre dos entradas y quedar indecisa cuando se le pregunta por ella. En este ejercicio un algoritmo externo puede conservar esa información y resolver ambas preguntas en 484 de 512 historias. La red por sí sola no responde correctamente a ambas en ninguna de las 512.

La diferencia es útil para probar una explicación. Si se quiere atribuir una recuperación a una intervención, hay que demostrar qué se aprendió durante la presentación, qué sobrevivió durante la espera y qué se pudo expresar al preguntar. El lector que programamos tiene su propia memoria. Un éxito suyo no acredita que la red haya aprendido.

## Una prueba que se puede resolver a partir de lo que entra

En el primer diseño, invertir un convenio conocido por el investigador invertía las 512 respuestas correctas sin cambiar ninguno de los 6.963.200 valores de entrada. También se mantenían las preguntas y las poblaciones de respuesta. **Retiramos esa prueba como argumento de pérdida de la asociación.** [Control de identificación](R74_POLARIDAD.md) · Cotejo (`r74_polaridad_entradas.tsv`).

La nueva tarea propone cuatro grupos, A, B, C y D. Una de las dos relaciones posibles es A con B y C con D. La otra es A con D y C con B. En la presentación, las parejas correctas se encienden juntas diez veces, las otras seis. Cada grupo recibe el mismo tiempo de estimulación y el mismo centro temporal. Los primeros y últimos bloques coinciden entre asignaciones. Basta contar coincidencias para reconstruir la solución, sin un código secreto.

| Momento | Duración | Qué se observa |
|---|---:|---|
| Antes de presentar | 150 ms | Actividad espontánea |
| Presentación | 544 ms | 16 ms comunes, 32 intervalos de 16 ms y otros 16 ms comunes |
| Espera | 600 ms | Sin corriente de la tarea. Continúa la dinámica |
| Consulta | Dos ramas del mismo estado | En una se pregunta por A y en otra por C, con el mismo ruido de consulta |
| Decisión | De 200 a 600 ms tras la consulta | Se cuentan disparos de 11 unidades por grupo, diferentes de las 16 estimuladas en la presentación y las 8 del sondeo |

Cada red ve cuatro historias. Cada historia tiene dos preguntas alternativas. Se informan 1.024 decisiones y 512 éxitos dobles posibles. Los intervalos se estiman remuestreando arquitecturas. Esas preguntas, historias y neuronas no equivalen a 1.024 réplicas independientes. [Diseño](R74_COINCIDENCIA.md) · Cuentas (`r74_coincidencia_cuentas.tsv`).

## Separar lo que entra de lo que se conserva

* **Lectura propia de la red.** En la salida B frente a D, 17 decisiones son correctas, 18 erróneas y 989 empatadas. Un empate puede ser silencio. Dar medio punto por empate acerca el porcentaje al 50 % aunque apenas haya respuestas distintas. Por eso también exigimos dos aciertos estrictos.
* **Mientras se presenta.** Si un programa observa los disparos de los grupos de entrada, guarda su coincidencia y luego lee la consulta, acierta ambas en 462 historias. En las 44 unidades reservadas para observar la respuesta hay muy pocos disparos al presentar. Al usar solo sus disparos en esos 32 intervalos, el rendimiento individual con pregunta conocida es 50,0 % y 50,2 %. Al usar el voltaje dendrítico medio de esos mismos grupos, 77,0 % y 75,0 %. [Prueba del voltaje](R74_SUBUMBRAL.md) · Diferencias (`r74_subumbral_pruebas.tsv`).
* **Durante la espera.** Se añadió una memoria al observador. Si la borramos al empezar la espera, su precisión individual tardía cae a 47,6 % y 48,1 %. No se descarta que queden otras representaciones en la red. Ese lector concreto necesitó la presentación.

### Qué operación se añadió

Cada milisegundo el lector compara el voltaje medio de cada grupo con su propia media exponencial de los instantes anteriores, con constante de 16 ms. Multiplica los cambios de dos grupos, conserva la suma de esos productos y la va atenuando con constante de 900 ms. El registro comienza antes de la presentación y continúa hasta la pregunta, sin avisos de cambio de pulso. Si el lector conoce qué dos grupos son las preguntas y cuáles las respuestas, compara el apoyo a los dos emparejamientos. Después estima qué se le preguntó usando los disparos tardíos de la red. Esta memoria de coincidencias se programó fuera de las neuronas y de las conexiones simuladas.

| Fuente y regla | Tanda 88.000 | Tanda 89.000 | Historias con dos aciertos estrictos |
|---|---:|---:|---:|
| Voltaje, papeles conocidos, consulta leída | 97,56 % | 97,36 % | 484 / 512 |
| Mismo lector con disparos en lugar de voltaje | 49,12 % | 50,68 % | 238 / 512 |
| Voltaje sin papeles conocidos, exigir dos parejas completas | 95,70 % | 96,29 % | 484 / 512 |
| Voltaje sin papeles conocidos, cada fila escoge por su cuenta | 88,09 % | 87,11 % | 398 / 512 |

Las dos primeras filas incluyen medio punto por empate. En la primera se contaron 983 aciertos, 11 errores y 30 empates. En la tercera hubo 983 aciertos y 41 errores, sin empates. Las tasas de las dos últimas filas también cambian de espacio de elección. Al conocer la consulta perfecta en la tercera se aciertan las 1.024 decisiones. La comparación de la tercera y cuarta filas aísla la ayuda de exigir un reparto completo. Una regla que aprende una asociación binaria y su complemento puede resolver las dos preguntas o fallar ambas a la vez. Adivinar un reparto de dos opciones ya daría en promedio 256 éxitos dobles. [Lector](R74_SIN_DISPAROS.md) · Resultados e intervalos (`r74_sin_disparos_resultados.tsv`) · [Auditoría de papeles](R74_LIBRE.md) · Todas las variantes (`r74_libre.tsv`).

### Dos controles que limitan la interpretación

1. **Silencio.** En 425 de 512 historias no hay disparos en las 44 unidades de observación durante los 544 ms de presentación. La regla de voltaje con pregunta ideal identifica la relación en las 425. Ninguna historia cumple el criterio de silencio que incluye también los 600 ms de espera. No se puede afirmar que el circuito haya mantenido una memoria en silencio. Relectura independiente de las entradas y de las decisiones (`r74_independiente.tsv`).
2. **Tiempo.** Desfasar 8 ms uno de los dos lados de la relación mantiene el acierto con pregunta ideal por encima del 97 %. Desfasarlo 16 ms lo deja entre 41,4 % y 52,3 %. Cruzar señales de redes diferentes da 50,1 % y 50,4 %. Estos tiempos dependen de la construcción de los pulsos. No son un umbral biológico ni una frecuencia para estimular. Desplazamientos (`r74_romper.tsv`).

## Relación con la investigación sobre memoria

El almacenamiento por [matrices de correlación de Kohonen](https://doi.org/10.1109/TC.1972.5008975), los [modelos de plasticidad dependiente del voltaje](https://pubmed.ncbi.nlm.nih.gov/21423511/), las [trazas sinápticas de elegibilidad](https://pubmed.ncbi.nlm.nih.gov/30108488/) y la [teoría sináptica de la memoria de trabajo](https://pubmed.ncbi.nlm.nih.gov/18339943/) tienen precedentes. Aquí medimos algo más limitado. Podemos detectar la información conjunta en un grupo concreto de variables, quitarla al lector y cuantificar qué errores reaparecen. El algoritmo observa el promedio de grupos definidos de antemano y puede resolver un reparto global. No se ha demostrado una operación equivalente en una sinapsis real.

Quedan separadas dos comprobaciones. La [reserva del estado final](R74_CONFIRMACION.md) pregunta si un modelo entrenado en otras redes puede recuperar la asociación con una sola fotografía del final de la espera. La [tarea de ocho grupos](R74_OCHO.md) cambia las duraciones y ofrece 105 repartos posibles al lector que sí conserva la historia. Ambas son pruebas de ingeniería. Los [registros eléctricos en personas](PAL74_SENAL_NOTA.md) miden señales de otra escala y no validan este mecanismo en alzhéimer.
