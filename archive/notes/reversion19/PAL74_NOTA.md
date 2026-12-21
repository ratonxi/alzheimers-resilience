[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Recordar las dos asociaciones y resistir una respuesta antigua

**21 de diciembre de 2026 · Prueba humana de referencia para una plataforma de memoria**

La red simulada puede acertar qué grupo se activó hace poco y fallar al preguntar por dos asociaciones. Aparece un problema equivalente al evaluar algoritmos con registros de personas. En la tarea que he revisado, una regla de orden que no usa palabras obtiene 80 puntos sobre 100 en una comparación mal controlada. Las personas obtienen 75,4. Una vez retirado el atajo de orden, la regla queda en 50 y las personas en 75,7. **La prueba que incorporaría además a la plataforma exige dos respuestas correctas, informa los silencios y conserva el orden de las alternativas en el control.**

En el recuento conservador hay 4.572 aciertos dobles. Si se conservan todas las palabras pronunciadas y se cambia su correspondencia con las preguntas de las maneras permitidas, se esperan 769. El detalle interesante para la investigación es distinguir **poder generar las palabras** de **saber a qué pregunta pertenecen cuando están disponibles**. El segundo análisis está condicionado al primero. Por sí solo puede esconder una pérdida enorme de oportunidades de respuesta.

Son tareas humanas de memoria verbal con registros intracraneales por motivos clínicos. No se ha seleccionado a las personas por alzhéimer, no se ha probado una intervención para restaurar memoria. [Tarea de origen](https://nemar.org/dataset/on005059) · [Cómo repetir los cálculos](PAL74_LEEME.md).

## Una respuesta, dos respuestas y ninguna

Al estudiar una lista se muestran seis parejas. Tras un intervalo con tarea distractora se presenta una de las palabras de cada pareja y se pide la otra. Se reconstruyeron las correspondencias por la palabra y el instante de presentación. Las posiciones indicadas por el archivo sirvieron de comprobación. Todas las palabras de cada lista completa son distintas. El número de preguntas y el de comparaciones de igual paridad coinciden por diseño. Hay seis preguntas y también seis combinaciones de dos preguntas con la misma paridad.

| Criterio tras contar una sola vez la sesión duplicada | Recuento conjunto | Media de 71 personas e intervalo del 95 % |
|---|---:|---:|
| Palabra correcta en una pregunta | 7.690 / 19.356 | 35,97 % (30,10 a 42,01) |
| Palabra correcta en la primera pregunta de la lista | 1.331 / 3.226 | 37,44 % (31,28 a 43,77) |
| No hay palabra en la respuesta anotada | 9.173 / 19.356 | 50,00 % (44,88 a 55,16) |
| Asignación favorable, con medio punto por empate | 15.023 / 19.356 | 75,68 % (72,30 a 79,11) |
| Ambas respuestas correctas, sin medio punto | 4.572 / 19.356 | 20,01 % (14,74 a 25,66) |
| Dos respuestas intercambiadas literalmente | 0 / 19.356 | 0 observaciones |

No se debe interpretar el 75,68 % como porcentaje de palabras recordadas. Los recuentos están sumados entre sesiones. Para las medias se calcula primero cada proporción en una persona y después la media entre personas. Los intervalos se obtuvieron remuestreando participantes 19.999 veces. Las comparaciones reutilizan preguntas. Una misma respuesta puede aparecer en dos contrastes. Cada persona pesa lo mismo aunque haya participado en más sesiones. Tabla de resultados y sensibilidades (`pal74_sin_repetir.tsv`).

El techo conjunto de aciertos dobles compatible con esas palabras dichas y esos órdenes es de 4.589. Se observaron 4.572. La señal se concentra en disponer de dos palabras candidatas. Este techo condicionado tiene una limitación importante. Exige que las palabras pertenezcan al grupo de respuestas de las tres preguntas compatibles y elimina la mayoría de los casos. También se seleccionan palabras por facilidad de evocación. De hecho, en estas tareas hay evidencia previa de [diferencias de memorabilidad entre palabras](https://www.nature.com/articles/s41562-020-0901-2). La cercanía al techo condicionado no prueba que una memoria asociativa esté intacta. Cálculo por permutación y fórmula exacta (`pal74_recuerdo_control.tsv`).

## La trampa de las posiciones

En 3.251 listas completas de la revisión inicial aparecieron los 36 órdenes que conservan las posiciones impares entre impares y las pares entre pares, sin observar ninguno de los otros 684. Cada uno de los 36 apareció entre 76 y 111 veces. El resultado se obtiene ordenando por tiempo tanto las presentaciones como las consultas y localizando la pareja por su contenido. No depende de aceptar una columna con la posición correcta en la fila de la pregunta. Describe la versión archivada y no establece la causa de la pauta. Órdenes (`pal74_orden.tsv`) · Comprobación de anotaciones (`pal74_calidad.tsv`).

Para dos preguntas se suman los apoyos a sus dos respuestas verdaderas y se restan los apoyos a las cruzadas. Un total positivo vale 1, uno negativo 0 y un empate ½. Decir una palabra correcta y callar ante la otra pregunta puede dar 1. Una regla que asigna más apoyo si coinciden posiciones pares o impares gana las nueve comparaciones entre paridades y empata las otras seis. Obtiene (9 + 6 × ½) / 15 = 0,80.

| Lectura inicial, incluidas todas las sesiones válidas | 15 comparaciones por lista | 6 de igual paridad |
|---|---:|---:|
| Solo paridad | 80,00 % | 50,00 % |
| Orden aprendido en otras personas del mismo formato | 67,13 % | 50,52 % |
| Palabra anotada | 75,40 % | 75,68 % |
| Decir siempre la misma respuesta | 50,00 % | 50,00 % |

En las comparaciones de igual paridad, añadir la información del lado que se muestra y aprender en otras personas da 49,38 %. La primera palabra transcrita da 75,00 %. En PAL2, los 20 participantes de las listas seleccionadas también aparecen en PAL1. En esas 113 listas de PAL2 sin estimulación anotada se obtiene 75,30 %. Es una repetición condicionada y los efectos del contexto anterior pueden persistir. Las 71 personas de PAL1 y las 20 de PAL2 superan medio punto en su media de igual paridad. Se usó una prueba de signos bilateral con corrección de Holm en estos dos contrastes. Tablas de asignación (`pal74_asociacion.tsv`) · Doble acierto y lado (`pal74_doble.tsv`) · Nulo según el orden (`pal74_aleatorio.tsv`).

Hay un segundo atajo. Las 10.274 respuestas con palabra anotada figuran ya en el registro de la presentación anterior porque la tabla se completó después. Están todas entre las transcripciones por pregunta y 9.818 son su primera palabra. No hay un campo oficial de acierto válido en PAL1 para corroborar la corrección literal. En PAL2 coincidió en las 678 preguntas elegibles. Ordenar las vocalizaciones por tiempo sin consultar su etiqueta y tomar la primera palabra reproduce 4.537 aciertos dobles de la primera transcripción, con cuatro primeras respuestas discordantes en el archivo inicial de 19.506 preguntas. Una omisión anotada puede incluir un sonido, una palabra no interpretada o ausencia de transcripción. Control de voz (`pal74_transcripcion.tsv`) · Control por reloj (`pal74_reloj_voz.tsv`).

## Qué ocurre al cambiar la pareja

Se comparó una palabra que regresa en otra sesión con una pareja distinta. Se usó el último emparejamiento anterior observado. El orden es el del número de sesión, verificado en el archivo y la carpeta, sin deducir días exactos. El análisis se limita a listas completas y puede haber otras exposiciones fuera de los registros.

* En 7.963 preguntas de 35 personas con cambio de pareja hubo 3.230 aciertos y 14 palabras que coinciden con la pareja previa. Nueve personas tuvieron alguna de esas coincidencias. Al retirar a la que más contribuyó quedan diez. En doce de las catorce se había acertado la asociación anterior. Si se toma la primera palabra en vez de la anotada, quedan once.
* En las 14 ocasiones, esa palabra vuelve a aparecer en esa sesión. Siete veces ya había aparecido, tres veces se encontraba en la misma lista y cuatro veces estaba en una lista posterior. El control de intercambiar palabras antiguas entre otras pistas espera 2,34. Al considerar su posición respecto a la nueva pregunta espera 2,15. Si se exige además igual sesión anterior, papel y acierto previo, se conservan 12 de 14, frente a 2,65 esperadas. La diferencia media en este último control tiene un intervalo que incluye cero. Controles de disponibilidad (`pal74_nulos_voz.tsv`).
* El control rotatorio espera 2,40. Esa diferencia parece difícil de explicar con ese control sencillo. Las rotaciones no garantizan la misma facilidad léxica, relación semántica y exposición de cada palabra. La prueba de signos prevista dio 9 personas por encima, 23 por debajo de lo esperado y tres empates. El valor ajustado de 0,040 **va en sentido contrario a la diferencia media**. Con sucesos raros y un valor esperado positivo, un cero siempre queda por debajo. No usaría esa prueba para sostener un incremento general. Rotaciones exactas (`pal74_rotacion.tsv`) · Pruebas previstas (`pal74_interferencia.tsv`).
* En la dirección contraria se cuentan 3 coincidencias con una pareja futura entre 7.944 preguntas. En 3.169 preguntas con ambas posibilidades y compañeros diferentes hubo 9 coincidencias pasadas y 1 futura. Solo cinco personas inclinaron la diferencia hacia el pasado y una hacia el futuro, de 17 evaluables. Al invertir las diferencias por persona, p bilateral = 0,156. Con la primera palabra, 6 frente a 1 y p = 0,50. Este control limita la interpretación de las 14 coincidencias. Es una pista que requiere más datos. Dirección temporal (`pal74_futuro.tsv`).
* En 1.854 de las 1.877 ocasiones de repetición de una pareja se repitió la lista entera. Solo 23 repeticiones se combinaron con parejas cambiadas dentro de sesión y ninguna persona alcanzó el mínimo de diez de cada tipo en sesiones compatibles. La comparación principal de ventaja por repetición queda sin estimación. Una diferencia simple entre sesiones confundiría la repetición de una pareja con la de una lista. Soporte (`pal74_exposicion.tsv`).

La interferencia entre asociaciones se conoce desde hace tiempo. Existe investigación que la examina [en adultos jóvenes y mayores](https://pmc.ncbi.nlm.nih.gov/articles/PMC6548190/). Esta comprobación aporta controles concretos para estas tablas y la plataforma. No demuestra una forma nueva de alzhéimer ni explica un cambio observado tras descansar.

## Control de duplicados y decisión técnica

De los 149 archivos de conducta de PAL1, 148 tienen listas válidas de 71 personas. Se excluyeron 24 listas de práctica y 56 incompletas. Dos sesiones de una misma persona comparten las 2.081 filas de conducta y de eventos en todos los campos salvo sesión y 174 etiquetas de lista del bloque de cálculo. Los tiempos de cada una, las palabras, los 150 sondeos y todos los índices de muestra coinciden. Se contó una vez, con preferencia por la sesión de número menor. Retirando ambas, la puntuación baja o sube menos de 0,01 puntos porcentuales respecto al primer cálculo. Los dos registros eléctricos tienen huellas globales diferentes. El cotejo conductual no prejuzga la causa ni la coincidencia del voltaje. Auditoría (`pal74_duplicada.tsv`) · Comparación entre archivos (`pal74_contraste_archivos.tsv`).

Para una IA, reservar personas completas y evitar repetir palabras o listas entre entrenamiento y prueba cuando se pretenda medir generalización a material desconocido. Una partición aleatoria de filas puede introducir respuestas, orden y duplicados. Para el circuito, exigir que cambie lo que sale al preguntar algo distinto al **mismo estado**, comprobar que se obtengan los dos aciertos, repetirlo al invertir las asociaciones, medir cuánta actividad queda y separar las tareas de recordar, ignorar y actualizar. Las tareas humana y simulada difieren en número de alternativas, duración, ruido, lenguaje y disponibilidad de la respuesta. No compararía sus porcentajes de forma directa.
