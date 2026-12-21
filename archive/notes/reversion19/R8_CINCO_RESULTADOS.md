[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Qué cambia al restaurar la plasticidad y la señal lenta en R8

21 de diciembre de 2026. **En la simulación, la señal atribuida a vesículas densas y la plasticidad funcionan mejor juntas para contestar dos preguntas distintas. Ese efecto depende fuertemente de que el simulador active también las dos respuestas candidatas.** El resultado más favorable en la prueba exigente queda en 66 historias resueltas de 512. Sin la ayuda quedan 3. Por tanto, las ecuaciones describen una red con gran dependencia de la ayuda para recuperar lo aprendido.

[Plan de cinco factores](R8_CINCO.md) · [Prueba de reserva](R8_RESERVA.md) · [Auditoría posterior de las respuestas](R8_TRANSICIONES.md) · [Simulación que separa las dos acciones lentas](R89_DOS_RAMAS.md)

## Lo que se ve al contar todas las preguntas

Cada una de 128 arquitecturas recibe cuatro historias y dos preguntas por historia. Para acertar ambas necesita contestar correctamente a las dos claves que le tocan en esa historia. Las respuestas posibles son B y D. Con ayuda reciben excitación simultánea durante la pregunta. La ayuda no indica cuál de las dos es la correcta pero limita las posibilidades y cambia la dinámica. Se mantienen los empates y los silencios. Los siguientes resultados corresponden a corriente original, entradas equilibradas y sin ayuda durante la espera ni después de la pregunta.

| Configuración con apoyo | Aciertos / 1.024 | Fallos | Empates | Silencios | Dobles aciertos / 512 | Dobles inversiones |
|---|---:|---:|---:|---:|---:|---:|
| Alterada (0) | 287 | 288 | 0 | 449 | 0 | 0 |
| Solo vesículas densas (4) | 256 | 187 | 1 | 580 | 14 | 6 |
| Solo plasticidad (16) | 333 | 347 | 0 | 344 | 0 | 0 |
| Vesículas densas y plasticidad (20) | 323 | 140 | 0 | 561 | 41 | 0 |
| Llenado y plasticidad (24) | 306 | 314 | 0 | 404 | 0 | 0 |
| Los tres anteriores (28) | 328 | 64 | 4 | 628 | 62 | 0 |
| Referencia completa (31) | 323 | 47 | 0 | 654 | 66 | 0 |

El paso de la red alterada a la referencia suma **36 aciertos y 205 silencios** y resta 241 errores. Las dos ejecuciones usan la misma arquitectura, historia y ruido. En 90 preguntas se conserva el acierto, en 233 aparece un acierto nuevo y se pierden otros 197. Entre los aciertos nuevos, 79 eran fallos y 154 eran silencios. Entre los aciertos perdidos, 193 pasan a silencio. Por eso el cociente de aciertos entre las respuestas emitidas puede dar una impresión exagerada.

A la vez, el doble acierto no se explica solo por ignorar los silencios. De las 66 historias que lo ganan, 32 ya tenían una respuesta correcta y **34 no tenían ninguna**. La red de referencia contestó las dos preguntas en 97 historias, frente a 285 en la alterada. Al no dar ayuda la referencia solo contesta 129 de las 1.024 preguntas, con 88 aciertos, 33 fallos y 8 empates. Las restantes 895 se quedan sin respuesta.

[Las 32 combinaciones de cada serie](../../tables/reversion19/evidencia_colab/r8/r8_cinco_vertices.tsv) · [Qué cambia de una a otra](../../tables/reversion19/evidencia_colab/r8/r8_trans_balance.tsv) · [Todas las transiciones observadas](../../tables/reversion19/evidencia_colab/r8/r8_trans_flujos.tsv)

## Cuánto se puede atribuir a cada bloque del modelo

El margen doble es la diferencia entre historias con ambas preguntas acertadas y las que tienen ambas invertidas, dividida por las 512 historias. Se comparan las ganancias al cambiar un solo bloque en todos los órdenes posibles. Son puntos porcentuales del margen en el simulador. Los intervalos son percentiles del 95 % al remuestrear arquitecturas.

| Bloque, prueba exigente con ayuda | Corriente original | Corriente reducida |
|---|---:|---:|
| Vesículas densas | +6,38 [4,47 a 8,39] | +6,03 [4,00 a 8,24] |
| Plasticidad | +5,29 [3,33 a 7,39] | +5,20 [3,10 a 7,45] |
| Llenado | +0,75 [−0,16 a 1,67] | +0,88 [0,01 a 1,88] |
| ATP | +0,27 [−0,15 a 0,71] | +0,10 [−0,29 a 0,50] |
| Vesículas pequeñas | +0,21 [−0,24 a 0,65] | +0,49 [0,11 a 0,91] |
| Cambio total | +12,89 | +12,70 |

Solo las dos primeras filas superan la corrección por los 20 contrastes principales del diseño de cinco factores en ambas corrientes de esta serie. Los intervalos individuales no incluyen la corrección. La suma exacta se verifica antes de redondear para cada arquitectura y sobre los 120 órdenes. Este reparto de Shapley depende de las amplitudes elegidas. Aquí los factores pequeños de ATP y vesículas pequeñas pasan de 0,96 a 1 y el producto de las dos constantes de la vía densa pasa de 0,42 a 1. Los valores no ordenan la importancia fisiológica de esas vías.

Cuando se parte de una red con llenado y plasticidad ya restaurados, la contribución atribuida a las vesículas densas es +12,17 puntos [8,17 a 16,44] en el diseño exigente y +48,57 [43,03 a 54,10] en el original. Cambian también semillas, cotas y forma de ayuda entre esos diseños. No se puede atribuir toda la diferencia a una sola de esas decisiones.

[Cinco factores](../../tables/reversion19/evidencia_colab/r8/r8_cinco_aportacion.tsv) · [Tres factores](../../tables/reversion19/evidencia_colab/r8/r8_tres_aportacion.tsv) · [Cierre exacto](../../tables/reversion19/evidencia_colab/r8/r8_cinco_cierre.tsv) · [Efectos por contexto](../../tables/reversion19/evidencia_colab/r8/r8_cinco_marginales.tsv)

## La interacción que importa y sus límites

Para estimar la interacción, se resta la ganancia por vesículas densas con plasticidad alterada de la ganancia por vesículas densas con plasticidad restaurada. Se promedian los ocho contextos formados por ATP, vesículas pequeñas y llenado. En la prueba exigente con apoyo, la interacción en el margen doble es de **+9,57 puntos [5,76 a 13,67]**, p de Holm = 0,000044, y con corriente reducida +9,59 [5,66 a 13,89], p de Holm = 0,000067. La interacción ya se reparte en la tabla anterior. No hay que sumarla una segunda vez.

* Sin apoyo, la interacción en el margen doble baja a +0,27 y +0,15 puntos. La diferencia entre con y sin apoyo sí es clara en la auditoría posterior, +9,30 y +9,45 puntos después del redondeo, ambas con p de Holm < 0,001.
* Al mirar las respuestas de una en una con apoyo se ve sobre todo la reducción de fallos. La interacción supone −10,12 y −9,55 puntos en errores. Para los aciertos, los aumentos de +8,26 y +6,46 no cruzan el umbral corregido de 0,05 en la familia de seguimiento de 180 pruebas. Los cambios de silencio en esta interacción tienen gran incertidumbre. No confundir la interacción de los dos bloques con la diferencia entre los extremos 0 y 31.
* Como control descriptivo, se pueden intercambiar entre las cuatro historias de cada arquitectura las etiquetas de éxito de la segunda pregunta. En la referencia exigente con ayuda se esperaría así el 13,92 % de dobles aciertos y se observa el 12,89 %. En la alterada se esperaría 13,18 % y se observa cero. La gran diferencia entre extremos también refleja que los dos éxitos dejan de excluirse con tanta frecuencia. Esta permutación no es un test de memoria al azar. Las asociaciones correctas varían entre historias. El intercambio causal de los pesos aprendidos y las pruebas con claves rivales son controles distintos.

[Interacciones del cruce](../../tables/reversion19/evidencia_colab/r8/r8_cinco_interacciones.tsv) · [180 comprobaciones posteriores](../../tables/reversion19/evidencia_colab/r8/r8_trans_interaccion.tsv) · [Emparejamiento esperado y observado](../../tables/reversion19/evidencia_colab/r8/r8_trans_puntos.tsv) · [Aportaciones a las medidas secundarias](../../tables/reversion19/evidencia_colab/r8/r8_trans_efectos.tsv)

## Qué significa para la investigación

Esta señal pertenece a un circuito artificial. En las ecuaciones, la misma constante modifica una conductancia lenta postsináptica y una modulación presináptica. Se desconoce cuál domina hasta probarlas por separado. El modelo no representa la concentración de VGF, SCG2, RPH3A o un fármaco en un cerebro. No existe aquí una conversión entre un multiplicador y una dosis. Tampoco modela la respuesta de una persona.

La tanda Linux se ha calculado por separado en una sesión de Colab. Mantiene el código y las opciones fijadas en el protocolo original. En Windows hubo 275 dobles aciertos con la prueba original asistida y 64 con la exigente. Esta repetición dio 274 y 66. Los pequeños cambios de coma flotante pueden acabar cambiando decisiones discretas. Son dos ejecuciones sobre las mismas semillas. Las cifras de este documento son de Linux y mantienen un solo denominador.

[Motor y condiciones](../../code/reversion19/r8_cinco.py) · [Cálculos de Shapley](../../code/reversion19/r8_cinco_medidas.py) · [Código de transiciones](../../code/reversion19/r8_transiciones.py) · [Condiciones sin ayuda y controles](../../tables/reversion19/evidencia_colab/r8/r8_reserva_efectos.tsv) · [Próxima prueba de los términos separados](R89_DOS_RAMAS.md)
