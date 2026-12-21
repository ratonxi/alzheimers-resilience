# Cuando una respuesta se repite aunque no haya una pareja preferente

En las 1.024 redes de prueba, la misma opción ganó dos veces en 92.311 de 131.072 consultas de control, el 70,43 %. Las dos lecturas tenían ruido independiente. La historia de estudio había emparejado las opciones por igual en número de coincidencias. Una regla puede preferir de manera estable una alternativa por cómo pondera el tiempo, por los pesos concretos del circuito o por la interacción entre ambos. El experimento muestra por qué la repetición de una respuesta por sí sola resulta insuficiente para juzgar qué se aprendió.

## Qué se probó

En cada red se contraponen historias que requieren respuestas opuestas ante una misma pregunta. La medida D es la fracción de pares donde la red acierta ambas veces menos la fracción de inversiones dobles. Una abstención impide que el par puntúe como acierto o como inversión. Hay 65.536 pares y 131.072 preguntas por condición de prueba. La unidad de incertidumbre es la red.

La regla principal pide que se repita la opción ganadora y que su ventaja sobre la segunda sea de al menos 15 pulsos en cada lectura. Antes de probar las 1.024 redes se eligió ese margen en otras 256, con un límite del 5 % de elecciones ante dos controles. El tercer control usa una clave con estructura temporal distinta y quedó aparte durante el ajuste.

| En la reserva | Máximo único | Dos máximos iguales sin exigir margen | Acuerdo con margen |
|---|---:|---:|---:|
| Preguntas con clave pura que obtienen una respuesta | 98,71 % | 94,15 % | 64,79 % |
| Elecciones sin pista mayoritaria, mezcla a partes iguales | 67,61 % | 49,41 % | 0,32 % |
| Elecciones con idéntico número de coincidencias de estudio | 91,24 % | 70,43 % | 3,77 % |
| Elecciones ante la clave de control separada del ajuste | 90,62 % | 67,46 % | 2,09 % |

En las tres filas de control se pide abstención. Se denominan falsas elecciones bajo esa definición concreta. El descuento temporal puede producir preferencias reales de la ecuación aun cuando la asociación objetivo esté equilibrada.

## El coste de exigir confianza

Con clave pura y sin margen hubo 119.305 aciertos y 10.073 errores. Con acuerdo y margen hubo 84.508 aciertos y 418 errores. La precisión entre respuestas sube del 92,21 % al 99,51 % mientras que D baja del 83,66 % al 43,18 %. Se pierden 26.525 pares bien distinguidos. El cambio en D fue de −40,47 puntos, con intervalo del 95 % de −41,31 a −39,65. Las doce diferencias de la familia predefinida frente al máximo único tienen p ajustada de 0,00024 en la prueba de inversión de signo. La prueba compara reglas que aceptan cantidades distintas de respuestas.

| Peso de la clave dominante | D del máximo único | D del acuerdo con margen | Aciertos individuales con margen | Errores individuales con margen |
|---|---:|---:|---:|---:|
| 100 % | 83,66 % | 43,18 % | 84.508 | 418 |
| 87,5 % | 76,78 % | 22,63 % | 60.148 | 216 |
| 75 % | 66,04 % | 5,72 % | 29.988 | 58 |
| 62,5 % | 44,79 % | 0,25 % | 6.580 | 6 |

La última fila ilustra el sesgo de juzgar solo las respuestas emitidas. De las 131.072 preguntas, la regla deja 124.486 sin responder y acierta el 99,91 % de las que contesta. Solo resuelve 165 de 65.536 pares de historias opuestas.

Con una lectura y ventaja mínima de 16 pulsos, D fue 45,87 % con pista pura. Sumando dos lecturas y exigiendo 31 pulsos fue 46,88 %. Ambos aceptan más respuestas en el control equilibrado que el acuerdo con margen, 4,55 %, 4,57 % y 3,77 % respectivamente. La comparación entre ellos requiere fijar la misma tolerancia real de falsas elecciones.

## Alcance

Se trata de redes sintéticas con un objetivo definido por construcción. El modelo no incluye Alzheimer, sueño, lenguaje ni la fisiología de una persona. Esta prueba no permite clasificar como acierto o error una conversación, ni valorar un tratamiento. Para probar recuperación en un modelo interesa que la misma pregunta produzca respuestas diferentes y adecuadas cuando cambia lo aprendido. También interesa que el control sin asociación no produzca elecciones automáticas.

Se usó una T4 para procesar únicamente el [programa autónomo](r83_sintetico.py). Se verificaron ambas descargas por SHA-256, se cerró la sesión y se cotejaron 229.376 entradas en CPU con cero discrepancias. Este cotejo cubre 16 redes. Otra implementación comprobó el cómputo de los márgenes de todas las salidas.

[Protocolo previo](R83_ABSTENER.md) · [Segundo experimento](R82_RESULTADOS.md) · [Recuento](r83_leer.py) · [Datos de decisión](res/r8_umbral_resultados.tsv) · [Repetición](res/r8_umbral_repeticion.tsv) · [Diferencias](res/r8_umbral_contrastes.tsv) · [CPU](res/r8_umbral_CPU.tsv) · [Huellas](res/r8_umbral_huellas.tsv).
