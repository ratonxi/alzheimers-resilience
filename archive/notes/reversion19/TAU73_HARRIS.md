[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Cuando una neurona pierde la ráfaga y aún responde

**21 de diciembre de 2026 · Reanálisis de Harris y colaboradores, Cell (2025).** [Artículo](https://doi.org/10.1016/j.cell.2025.04.006) · [Datos](https://zenodo.org/records/15044305) · [Código original](https://zenodo.org/records/15044381) · Preguntas pendientes (`TAU73_CONSULTA.md`).

**La pista que seguiría es la diferencia entre poder contestar, contestar a tiempo y organizar varios disparos seguidos.** El artículo ya describe que la tau de alto peso molecular reduce las ráfagas. En las tablas se puede aislar algo que importa para investigar el rescate. Muchas respuestas con la etiqueta de primer disparo aislado tienen cero eventos contabilizados en la ventana breve. Desconocemos la latencia exacta. La misma observación admite explicaciones distintas. Ensayar una recuperación exige medir esas tres propiedades por separado.

### 1. La diferencia se ve desde la primera serie

En la figura 5 se estudian células de ratón y fracciones de tejido humano. El material de alzhéimer usado en esta comparación procede de **un donante**. Las hojas conservan siete series y cinco escalones por célula. La figura 5B usa un control de volumen bajo. La comparación más cercana de la figura 5E enfrenta la fracción de alto peso molecular (HMW) con su preparación tratada con HT7 para retirar tau, con volumen correspondiente. LMW designa la fracción de bajo peso molecular.

En el escalón final de 400 pA, cada una de las tres columnas de primer evento es excluyente. Las dos últimas columnas son otras lecturas de esos mismos registros.

| Grupo | Células | Sin disparo | Aislado | Ráfaga | Algún evento en el recuento de 50 ms | Aislado inicial con recuento cero |
|---|---:|---:|---:|---:|---:|---:|
| HMW | 11 | 4 | 71 | 2 | 32/77 | **41/77** |
| HMW tras HT7 | 7 | 1 | 11 | 37 | 46/49 | **2/49** |
| Control de 5B | 11 | 0 | 29 | 48 | 73/77 | 4/77 |
| LMW | 9 | 4 | 25 | 34 | 55/63 | 4/63 |
| LMW tras HT7 | 8 | 0 | 9 | 47 | 53/56 | 3/56 |

* En la **primera serie**, 1 de las 11 células HMW empezó en ráfaga. En las dos referencias lo hicieron 7 de 7 y 11 de 11. El déficit ya se ve ahí. La primera serie se registró con la preparación presente.
* En las siete series, las 11 células HMW tuvieron algún primer evento. Las cuatro etiquetas de ausencia se concentran en una sola célula. Las dos ráfagas también se concentran en una célula. Nueve de las once dieron al menos un recuento positivo en el intervalo breve. Las neuronas que no siguieron viables durante todo el protocolo quedaron fuera por diseño.
* Al promediar primero por célula, la diferencia de fracción de primeras respuestas en ráfaga HMW menos HMW tras HT7 es **−72,9 puntos**. Al retirar una célula cada vez, queda entre −80,7 y −68,8. Para cualquier primera respuesta, la diferencia es de −3,2 puntos, con intervalo de remuestreo de −15,6 a +4,1. La cercanía de las medias no demuestra equivalencia.
* Aquí se comparan grupos distintos. Eliminar tau de la preparación **antes** de observar otras células deja abierta la pregunta de si una neurona que ya fallaba podría recuperar su función. No se asigna a estas células la identidad de interneuronas SST de Seattle.

Medias y sumas (`tau73_medias5.tsv`) · Primera serie y presencia por célula (`tau73_presencia5.tsv`) · Contrastes (`tau73_grupos5.tsv`) · Secuencia de siete series (`tau73_tiempo5.tsv`).

### 2. Qué puede esconder un cero

Los autores especifican 50 ms para los recuentos y describen por separado el primer evento después del inicio del escalón. Con las tablas públicas no he identificado una duración inequívoca para esta segunda clasificación. Las 41 respuestas de la última columna en HMW se dan en 10 de las 11 células. Pasan de 2 de 11 en la primera serie a 8 de 11 en la última. Una respuesta fuera de la ventana y una clasificación que precise dos instantes para calcular un intervalo darían interpretaciones distintas. Ambas podrían coexistir. Para distinguirlas necesitamos los tiempos de disparo o el código que los convirtió en esas etiquetas.

**Controles de lectura.** Dos bibliotecas distintas, Calamine y xlrd, coinciden en los 16.695 campos enteros de cinco libros y sus cabeceras. Las 11 filas de HMW de 5B, 5E y S7A son idénticas en los 105 campos de cada una. Contarlas una sola vez deja 137 perfiles diferentes de los 159 originales y 4.795 escalones. Los perfiles no sustituyen a una clave de célula o animal. De esos escalones, 574 registran un primer evento aislado y 113 una primera ráfaga con ambos recuentos a cero. Nunca hay exactamente un disparo aislado contabilizado sin una ráfaga. Ninguna reordenación de las filas dentro de cada grupo, intensidad y serie puede eliminar la diferencia de totales. No infiero un error de los autores.

**Prueba de sensibilidad, elegida después de ver la diferencia.** En HMW menos su control, la diferencia de disparos aislados por escalón es +0,096. Si cada una de las respuestas ambiguas fuese un disparo omitido dentro de los 50 ms, sería +0,588. Si solo se admite de cero a una omisión por respuesta ambigua, el margen de esa diferencia va de +0,056 a +0,629, antes de incorporar incertidumbre muestral. Si las ventanas son distintas, esa reconstrucción carece de base. Para eventos totales la diferencia observada de −0,633 se reduciría a −0,141 bajo el primer supuesto. No he sustituido datos en los archivos.

La interacción pregunta si la diferencia frente a HT7 es mayor en HMW que en LMW. En la tabla principal de 5E, con un promedio de siete series por célula, obtengo lo siguiente.

| Medida | Interacción HMW menos LMW | p con varianza común | p con varianzas separadas | p de Holm sobre 13 pruebas con varianza común |
|---|---:|---:|---:|---:|
| Disparos aislados | +0,188 | 0,704 | 0,707 | 1 |
| Ráfagas | −0,430 | 0,037 | 0,0504 | 0,370 |
| Fracción de primer aislado y recuento cero | +0,482 | 0,00091 | 0,00032 | 0,0118 |

El último intervalo de remuestreo de células es de +0,274 a +0,691. Es una pista sobre **qué aclarar en la medición**. Elegimos esa comparación después de detectar la discordancia. La corrección de Holm por momento no abarca todas las pruebas, definiciones o decisiones de esta investigación. Las células pueden compartir animal y preparación. Las probabilidades y los intervalos calculados por célula son condicionales y no informan de la variabilidad entre donantes. En 5B se recuperan también los estadísticos F de interacción con la intensidad, 0,960 para aislados y 6,620 para ráfagas. Con el ajuste conservador al límite inferior de esfericidad corresponden a p de 0,420 y 0,00089.

Datos compartidos (`tau73_coincidencias5.tsv`) · Cotejo por intensidad y serie (`tau73_discordancias5.tsv`) · Combinaciones de eventos (`tau73_conteos5.tsv`) · Sensibilidad (`tau73_sensibilidad5.tsv`) · Interacciones (`tau73_factorial5.tsv`) · Medidas repetidas (`tau73_repetida5.tsv`).

### 3. La pérdida relativa y la cantidad absoluta contestan a preguntas distintas

En la figura 2 se comparan animales despiertos APP/PS1‑rTg4510 con controles WT. La fracción de intervalos entre disparos menores de 10 ms pasa de 15,0 % a 6,16 % en reposo y de 12,79 % a 5,32 % en movimiento. En ambos contrastes, la p bilateral por diferencia de medias es 1 de 462 asignaciones posibles de los cinco y seis animales. Los datos de 2C y 2D son los mismos. En la figura 3, con otros grupos y condiciones, la dirección varía según el modelo y los tamaños por grupo son de tres o cuatro animales.

Esta es la reconstrucción en Hz de la suma usada en **2H**, aplicando la exponencial a los logaritmos de 2F antes de calcular medias de grupo.

| Componente | WT, 6 | APP/PS1‑rTg4510, 5 | Reducción relativa | Diferencia absoluta | Parte de la diferencia |
|---|---:|---:|---:|---:|---:|
| Disparos aislados | 1,759 | 0,805 | 54,2 % | 0,953 | **80,6 %** |
| Disparos en ráfagas | 0,282 | 0,052 | 81,4 % | 0,230 | **19,4 %** |
| Suma | 2,041 | 0,858 | 58,0 % | 1,183 | 100 % |

La proporción de las ráfagas varía entre 17,2 % y 24,1 % al quitar un animal cada vez. En 99.999 remuestreos separados por grupo, el intervalo percentil nominal del 95 % es de 14,0 % a 37,3 %. El denominador no es positivo en un 0,15 % de las réplicas. Es una razón con pocos animales. La evidencia estadística es mayor para el descenso de ráfagas que para el de aislados, particularmente en escala logarítmica. **El 19,4 % descompone la suma publicada. No representa cuánto se recuperaría al intervenir.** Si un mecanismo común afecta a ambos componentes, el efecto de modificarlo puede ser distinto.

* La frecuencia global de 2E no se reconstruye sumando los dos términos de 2F en 9 de las 11 filas con tolerancia del 1 %. La diferencia de medias de 2E es 1,485 Hz. Por eso he limitado la descomposición a la suma de 2H. Pueden diferir la agregación por neurona, el tratamiento de los ceros y los periodos usados. Sin identificadores comunes no se puede certificar un emparejamiento independiente.
* En 2G, al modelar el logaritmo de la tasa de disparos en ráfaga ajustando por el de 2E, el coeficiente de grupo es −1,079. La prueba de máxima verosimilitud con 8 grados de libertad da t de −3,482 y p de 0,00829, que reproduce la leyenda. El cálculo con estimación residual ordinaria da p de 0,0179 y el de error robusto HC3 da 0,0117. Las 86.400 correspondencias posibles de 2E dentro de los dos genotipos conservan el signo y dan p ordinaria de hasta 0,0186. No son experimentos separados. El ajuste no establece mediación causal.
* Con una fila por animal en 2G solo es identificable la suma de varianzas residual y de intercepto individual. Los puntos graficados se reconstruyen al sumar a cada predicción fija la mitad del residuo individual en escala logarítmica. Esa división no puede inferirse de estas 11 filas sin supuestos. La estimación fija sí se puede reconstruir.
* Las cinco parejas observadas y ajustadas de 2H se reproducen numéricamente. Allí la variable a predecir contiene a su predictor. Al omitir de una en una las filas de los animales y evaluar las 11 predicciones, el R² de ráfagas para la suma baja de 0,808 a 0,502. Con aislados como predictor de esa misma suma da 0,984. Al predecir únicamente aislados a partir de ráfagas, el R² al omitir uno es 0,316. Hay asociación adicional entre los sumandos. Al permutar los aislados dentro de grupo, p bilateral de 0,031 para la correlación. Una asociación puede ser informativa y a la vez insuficiente para explicar el origen de la diferencia.

Contrastes por figura (`tau73_animales.tsv`) · Aportaciones (`tau73_aportaciones.tsv`) · Modelos de 2G (`tau73_modelo2g.tsv`) · Órdenes (`tau73_orden2g.tsv`) · Validación de 2H (`tau73_modelo2h.tsv`) · Permutaciones (`tau73_permutacion2h.tsv`).

### 4. Qué enseña realmente la curva de seis ratones

En la figura 4 hay dos tipos de evidencia. Primero, la comparación de grupos. En animales jóvenes, la cantidad normalizada de CaV2.3 es 0,678 frente a 1 en WT, cuatro por grupo, p t de 0,0419 y p exacta de 0,0857. A los seis meses, entre transgénicos, es 1,690 en los tratados para suprimir la producción de tau frente a 1 en los controles, seis frente a cinco, p exacta de 0,0476. La medida de la fracción pesada pasa de 252,4 a 103,3 en los grupos de seis, p exacta de 0,00216. Son comparaciones de grupos independientes en la escala de cada figura y se modifican varias formas de tau. La doxiciclina regula el transgén en ese modelo. Los datos no proponen tratar a pacientes con ese antibiótico.

Segundo, la relación dentro del grupo tratado. Las 216 filas de 4I corresponden **a seis curvas de 36 puntos**, con umbrales de 4 a 12 ms y etiquetas 2, 3, 4 y 5, donde la última agrupa cinco o más disparos. Se corresponden uno a uno con las parejas de medidas de tau de los seis tratados de 4FG. En ellos la correlación de CaV2.3 con HMW es −0,122. Las medidas HMW y LMW correlacionan +0,544. No hay aquí un seguimiento de las mismas células antes y después.

* Se reproducen las 36 correlaciones y las 36 probabilidades de 4J. La mayor correlación en valor absoluto es de −0,939 a 4 ms y ≥5 disparos. Permutando las seis curvas como unidades, p bilateral de 4/720 para ese punto. Al considerar el máximo de los 36, 39/720 alcanzan esa magnitud, **p de 0,0542**. La leyenda original señala que sus p se presentan sin corregir. La correlación persiste al retirar un animal, de −0,974 a −0,921. Por rangos es −0,829, p exacta de 0,0583. El coeficiente entre HMW y la media de las 36 probabilidades brutas por animal es +0,049.
* La regresión especificada en el [programa de los autores](https://zenodo.org/records/15044381) incluye las interacciones con longitud y umbral. He reconstruido su ecuación a partir del programa. No he cotejado la maquetación final de la tabla suplementaria S1. Sin centrar los ejes, el término HMW corresponde a longitud y umbral **cero**, fuera de la malla, y da −0,000697 con p de 0,00156. En el centro de los dos ejes numéricos, 8 ms y etiqueta 3,5, el mismo ajuste da +0,000042 con p de 0,605. Las predicciones no cambian. Sí cambia la pregunta que contesta ese coeficiente.
* Para la interacción de HMW, longitud y umbral en segundos, el coeficiente es −0,02526. El modelo con intercepto aleatorio por animal y errores independientes condicionales da p de 0,000157. Estimar una pendiente de interacción por curva y después comparar las seis pendientes según las dos medidas de tau da el mismo coeficiente y p de 0,182, con tres grados de libertad. El signo se mantiene al quitar cualquier animal. La permutación conjunta de las dos formas de tau da p de 0,117 bajo la hipótesis global de intercambiabilidad. No es una prueba parcial de HMW condicionada a LMW. La precisión depende mucho del tratamiento de 36 puntos calculados sobre una misma serie de disparos.
* La solución de máxima verosimilitud se cotejó con el ajuste por mínimos cuadrados generalizados y con Statsmodels, también al cambiar la escala de la respuesta por un factor 1.000. El aviso de varianza pequeña en la escala natural desaparece al reescalar. La transformación de vuelta conserva los coeficientes y errores dentro de la tolerancia de la prueba.

Malla (`tau73_curvas.tsv`) · Promedios (`tau73_promedios.tsv`) · Modelo y sensibilidad (`tau73_mixto.tsv`) · Verificación independiente (`tau73_mixto_externo.tsv`).

### Qué aumentaría mi confianza

Primero, distinguir en los registros originales **el tiempo hasta el primer disparo y la transición del primero al segundo**. Luego, comprobar que el déficit de esa transición predice una función de memoria a igual actividad y que cambia tras una intervención **en la misma población ya afectada**. Una intervención que solo eleve el número de disparos puede empeorar la discriminación. Una que reponga un tipo de ráfaga también podría dejar inalterada la función. En estas tablas no hay una prueba de recuperación de memoria, de reversibilidad del alzhéimer establecido, ni una equivalencia clínica con las fluctuaciones de una persona.

[Plan de comparación](TAU73_COMPARACIONES.md) · [Contraste del modelo](TAU73_INTERACCION.md) · [Criterios por animal y célula](TAU73_RATONES.md) · [Análisis de los ceros](TAU73_VENTANAS.md) · [Otros contextos](TAU73_CONTEXTOS_NOTA.md).
