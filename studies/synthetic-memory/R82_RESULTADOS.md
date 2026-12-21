# Repetir la pista, activar toda la red o dejarla en silencio

**En este modelo las conexiones aún contienen la asociación después de que cese la respuesta.** La misma pregunta repetida consigue que el circuito invierta correctamente su elección en el 59,25 % de pares de historias opuestas. Un estímulo común de amplitud 0,26 consigue un 0,15 % y produce una elección en el 70,75 % de las pruebas sin pregunta. La pista repetida vuelve a pasar por la vía aprendida. El estímulo común se aplica directamente al relevo, con idéntica amplitud para todos los grupos. Esta diferencia de vías es crucial para interpretar el experimento.

[Plan previo](R82_RELEER.md) · [Primera simulación y cota](R8_GPU_RESULTADOS.md) · [Motor independiente](r82_sintetico.py) · [Análisis](r82_leer.py) · [Recuentos completos](res/r8_leer_respuestas.tsv)

## Qué cuenta como recordar

Se comparan dos historias de una misma red. Tienen el mismo estímulo de estudio en el grupo preguntado y se interroga al mismo grupo con idéntico ruido. La diferencia es con quién coincidió ese grupo en la parte central del estudio. Una red que siempre conteste lo mismo nunca gana el par. Acertar ambas versiones suma uno, invertir las dos respuestas resta uno y cualquier otro resultado vale cero. Esa puntuación por par se denomina D. Es diferente de acertar las dos direcciones de una asociación en una única historia.

Hay 64 pares por red. El control de coincidencias equilibradas usa el mismo esquema con igual cantidad de coincidencias entre las dos alternativas. Aparte se reproducen las entradas sin preguntas y se penaliza cualquier elección única entre los siete destinos, descontando una vez su frecuencia. El indicador U resta a D el D de control y esa frecuencia. El coste elegido es convencional. Se muestran las tres medidas para permitir otras valoraciones. Una respuesta fuera de contexto en esta tarea de ingeniería no mide falsos recuerdos clínicos.

En las 256 redes de exploración se seleccionó la repetición completa a 128 ms y, en las otras dos familias, ninguna ayuda global. Los siguientes resultados proceden solo de 1.024 redes nuevas, con 131.072 consultas de asociación, 65.536 pares y 8.192 pruebas sin pregunta por condición. La lectura empieza 128 ms después del fin de la primera pista y dura 192 ms, con intervención durante sus primeros 64 ms.

| Actuación | Acierto simple | Error único | Empate | Silencio | Pares ganados | Elecciones sin pregunta |
|---|---:|---:|---:|---:|---:|---:|
| Esperar | 0 | 0 | 0 | 131.072 | 0 | 0 |
| Estímulo común 0,26 | 16.397 | 76.476 | 37.759 | 440 | 97 | 5.796 |
| Repetición al 20 % | 8 | 0 | 0 | 131.064 | 0 | 0 |
| Repetición al 20 % y estímulo común 0,26 | 53.058 | 54.181 | 23.826 | 7 | 11.897 | 5.796 |
| Repetición completa | 98.695 | 15.455 | 10.674 | 6.248 | 38.833 | 0 |

No hubo parejas invertidas en estas cinco filas. La primera pregunta del mismo grupo de redes, de mayor duración, obtuvo 54.610 pares de 65.536. Los ocho aciertos de la repetición débil conviven con 131.064 silencios. Informar solo del acierto entre las elecciones daría una impresión equivocada de la capacidad de esa condición.

La repetición completa mejora U en 0,5927, intervalo del 95 % de 0,5829 a 0,6024, frente a esperar. Las 1.024 redes mejoran. A 0,26 el impulso común empeora U en 0,7060 cuando actúa solo y en 0,5264 cuando se suma a la repetición débil. Los tres contrastes dan p ajustada de 0,0002 en la familia de diez pruebas. Si se quita toda la penalización por respuestas sin pregunta, la diferencia de D frente al control de la combinación es 0,1812, frente a 0,5927 para la repetición completa. El orden entre ambas se conserva. La comparación no iguala energía, duración frente a la pista original ni número de unidades estimuladas por vía. Las puntuaciones de intensidad cero elegidas en las otras dos familias son empates estructurales.

[Selección en exploración](res/r8_leer_seleccion.tsv) · [Primera pregunta](res/r8_leer_primera.tsv) · [Falsas respuestas](res/r8_leer_alertas.tsv) · [Contrastes e intervalos](res/r8_leer_contrastes.tsv) · [Medidas separadas](res/r8_leer_utilidad.tsv)

## De dónde sale la elección

Justo antes de intervenir intercambié entre las dos historias el estado de actividad (potencial y tasa), las proyecciones aprendidas que usa la segunda pista, o ambos. Una puntuación negativa indica preferencia por la asociación de la historia gemela.

| Condición | D intacta | D al cambiar la actividad | D al cambiar la proyección | D al cambiar ambas |
|---|---:|---:|---:|---:|
| Estímulo común | 0,00148 | −0,00148 | 0,00148 | −0,00148 |
| Repetición débil y estímulo común | 0,18153 | 0,13385 | −0,13385 | −0,18153 |
| Repetición completa | 0,59254 | 0,56862 | −0,56862 | −0,59254 |

Con el estímulo común solo quedaba una pequeña huella en la actividad de 16 de las 1.024 redes. Como esa vía no consulta los pesos, cambiarlos tiene que dejar el resultado intacto. Es una comprobación prevista del código. Con la combinación, el cambio de actividad desplaza D en 0,04768 y el de proyecciones en 0,31538. La diferencia frente a la condición intacta está dentro de la familia primaria para esos dos intercambios. Los intercambios de la repetición completa son descriptivos.

Al cambiar ambos elementos, el signo tiene que invertirse por simetría. Los dos efectos individuales no son dos confirmaciones independientes. Cuando actividad y proyección discrepan, la dirección que gana es la de la proyección. No se pueden convertir esos cambios en porcentajes biológicos de memoria almacenada.

## Cuánto dura y qué queda pendiente

| Espera tras la primera pregunta | Sin estímulo | Estímulo común | Combinación fija | Repetición completa |
|---|---:|---:|---:|---:|
| 0 ms | 0,41644 | 0,75436 | 0,83504 | 0,83958 |
| 64 ms | 0 | 0,05191 | 0,34146 | 0,64554 |
| 128 ms | 0 | 0,00148 | 0,18153 | 0,59254 |
| 256 ms | 0 | 0 | 0,14952 | 0,58060 |
| 512 ms | 0 | 0 | 0,14931 | 0,57593 |

Se muestra D sin descontar el control. Las cinco ventanas son lecturas alternativas de las mismas redes. La espera de 128 ms es la comparación primaria. Al comenzar la intervención inmediatamente aún hay actividad del estímulo anterior. Variar la espera modifica mucho más el efecto del estímulo común que el de repetir la pregunta.

El sistema conserva por diseño sus proyecciones durante la espera y carece de mecanismos de daño progresivo. El control sin pregunta para la repetición completa omite ambas claves y toda intensidad. Por eso la baja tasa de respuestas espontáneas no dice si una pregunta irrelevante, parecida o inesperada provocaría una elección equivocada. Esa es una prueba más exigente. El cálculo no identifica una intervención médica, un recuerdo latente ni la reversibilidad de la disfunción en una persona.

## Verificación

Se comprobaron la carga y los tiempos, los histogramas por grupo, el intercambio de parejas con el estímulo preguntado idéntico, la simetría de D con doble intercambio y la igualdad de las soluciones cuando no se usa la proyección. Se guardó la selección antes de la reserva. Se compararon 47.880 números de doce redes, incluidos los valores de U, en T4 y CPU sin discrepancias. Se descargaron las dos matrices y se cotejaron las huellas SHA-256 con la salida remota. La segunda sesión quedó cerrada, con cero asignaciones y consumo instantáneo cero. Solo se envió el programa autónomo de simulación. El saldo mostrado no permite estimar el coste final facturado.

[Huellas](res/r8_leer_huellas.tsv) · [Cotejo de CPU](res/r8_leer_CPU.tsv)
