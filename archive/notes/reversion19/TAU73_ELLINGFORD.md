[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Cuando sube la proporción y hay menos células con ráfagas

**21 de diciembre de 2026 · Reanálisis de Ellingford y colaboradores.** [Artículo en Neuron](https://doi.org/10.1016/j.neuron.2026.02.027) · [Texto abierto](https://pmc.ncbi.nlm.nih.gov/articles/PMC13045655/) · [Archivos Prism](https://doi.org/10.5281/zenodo.18623500) · [Comprobación de la frecuencia](TAU73_TASAS.md) · Preguntas para los autores (`TAU73_ELL_CONSULTA.md`).

**Que aumente la proporción de neuronas con alguna ráfaga no demuestra que esas neuronas hayan vuelto a producirlas.** Tras la intervención se registraron menos unidades de ese tipo en las dos zonas. En corteza superficial, la diferencia en la media física se concentra en la fracción de registros con alguna ráfaga. En el hipocampo también se desplaza la distribución de los que ya muestran alguna. Las tasas de disparo cambian a la vez. En los datos publicados no se puede seguir la identidad de cada célula entre ambos registros.

## 1. Tres preguntas que tienen respuestas diferentes

Los autores registraron actividad espontánea de ratones despiertos con depósitos de amiloide y un transgén de tau. La intervención combinó la inhibición de BACE con la supresión mediante doxiciclina de la expresión del transgén durante seis semanas. Los datos no comparan esa combinación en pacientes. El modelo permite interrumpir una fuente experimental de tau de una forma que no se reproduce tomando doxiciclina en el alzhéimer humano.

Se tomó como positiva una unidad de disparo regular con al menos un intervalo inferior a 10 ms entre disparos. Su índice de ráfagas es la proporción de intervalos de ese tipo. La media del índice describe la forma de disparar. La fracción de positivas depende también de cuánto tiempo se observó y cuántas oportunidades hubo. El registro de una unidad no equivale a un censo de neuronas vivas.

| Medida | Corteza superficial antes → después | CA1 antes → después |
|---|---:|---:|
| Unidades registradas | 127 → 95 | 379 → 295 |
| Positivas | 99 → 91 | 314 → 268 |
| Ratones donde aumenta el número de positivas | 2 de 5 | 1 de 6 |
| Fracción de positivas, media por ratón | 78,72 → 94,46 % | 82,96 → 91,12 % |
| Ratones donde aumenta esta fracción | 5 de 5 | 6 de 6 |
| Índice físico, media por ratón | 6,64 → 7,78 % | 3,17 → 4,35 % |
| Ratones donde aumenta este índice | 3 de 5 | 4 de 6 |
| Índice de las positivas, media por ratón | 8,26 → 8,19 % | 3,81 → 4,78 % |
| Índice sin patología de referencia, por ratón | 8,70 % | 10,75 % |

Se iguala el peso de los ratones dentro de cada zona. No se suman los tamaños de las dos zonas. En corteza superficial, el cambio de la fracción aporta +1,32 puntos porcentuales al cambio medio de +1,14. El cambio entre positivas aporta −0,17. En CA1 aportan +0,37 y +0,81 de +1,18 puntos. Se usa una descomposición simétrica del producto, por ratón. Se multiplica la variación de cada componente por el promedio del otro en los dos momentos. Esta identidad contable no describe causalidad.

Si se da el mismo peso a cada **unidad**, en lugar de a cada ratón, la media de las positivas en superficie apenas cambia, de 8,11 a 8,04 %. La mediana sube de 2,94 a 4,62 %. Al limitar la contribución individual a 20 %, el incremento medio por ratón sube de 1,14 a 2,25 puntos. El número de observaciones por encima del 20 % baja de 14 a 7. Las colas de la distribución frenan el cambio superficial de la media. En CA1 la media de las positivas pasa de 3,97 a 5,00 %, muy por debajo del 11,32 % de las positivas WT de referencia. Los grupos de positivas pueden contener unidades diferentes.

Recuentos y distribución (`tau73_elli_perfil.tsv`) · Contrastes por ratón (`tau73_elli_bloque_pares.tsv`) · Descomposición (`tau73_elli_bloque_partes.tsv`) · Colas (`tau73_elli_colas_cambio.tsv`).

## 2. Qué permite vincular las tablas

Los cuatro gráficos de referencia dicen «Burst Index (sqrt)». Se elevó al cuadrado el índice de **cada unidad** para recuperar la fracción, antes de promediar. Promediar las raíces y elevar el resultado al cuadrado daría otra cantidad. En la escala de los autores, las diferencias son +0,0574 en superficie y +0,0291 en CA1. En la escala física, son parecidas. Las dos escalas y la lectura independiente se conservan.

* Se buscaron todas las soluciones enteras de denominadores por ratón que respetaban el total de unidades, los ceros y el redondeo de las proporciones. A la precisión original, en cada una de las cuatro series antes y después hay una solución. Un segundo algoritmo confirmó el recuento.
* Se releyeron las posiciones vacías de los archivos originales. Los bloques entre separadores tienen exactamente los tamaños que exigen esas soluciones. La relación entre los bloques de registros y la lista de fracciones corresponde a llevar el último bloque al primer lugar en ambas zonas y momentos. La posición dentro de un bloque no identifica una neurona.
* Antes de la intervención, la media y la desviación estándar de los promedios de las raíces por bloque reproducen a menos de 0,00000005 las dos columnas de S2K a 10 ms en las seis combinaciones de región y grupo. S2K también lista el total de células. Hay que distinguir ese total de los cinco o seis promedios que generan la dispersión. Un cotejo adicional con los tiempos de locomoción favorece el mismo orden para los ratones enfermos.

Las parejas presuponen que la tabla con puntos conectados coloca al mismo ratón en la misma fila. Con inversiones exactas del signo de los cambios de cada animal, el aumento medio de la fracción da p bilateral de 0,0625 y 0,03125, respectivamente. Con Holm en diez lecturas por escala, 0,5625 y 0,3125. Los valores correspondientes al índice físico medio antes de Holm son 0,8125 y 0,1875. El artículo usa otros modelos para evaluar sus propias hipótesis. Las pruebas secundarias anteriores tienen muy poca resolución con cinco o seis animales. Al retirar un animal, el cambio medio superficial puede cambiar de signo. El de CA1 va de +0,86 a +1,66 puntos.

Ejes (`tau73_elli_ejes.tsv`) · Lectura alternativa (`tau73_elli_otro_lector.tsv`) · Soluciones (`tau73_elli_integer.tsv`) · Separadores (`tau73_elli_separadores.tsv`) · Control de tiempos (`tau73_elli_locomocion_orden.tsv`).

## 3. Cuánta identidad común exigiría probar un cambio individual

En cada ratón, si se registran dos veces k unidades, todas las que ya eran positivas y todas las que terminan negativas pueden absorber, como máximo, esa suma de pares sin necesitar un cambio de cero a positivo. Si k supera la suma, la diferencia es el mínimo de conversiones. Se enumeraron también las asignaciones compatibles para verificarlo.

| Límite según el orden respaldado por las tablas | Superficial | CA1 |
|---|---:|---:|
| Máximo de unidades que podrían estar en las dos mediciones | 75 | 253 |
| Máximo compartido compatible con cero conversiones de negativa a positiva | 67 | 253 |
| Mínimo de conversiones si se alcanzara el máximo compartido | 8 | 0 |
| Mínimo con aumento del índice si se alcanzara ese máximo | 18 | 16 |
| Mínimo con aumento de más de un punto en tal caso | 8 | 10 |

Así, en superficie se necesitarían **al menos 68** identidades compartidas para obligar a alguna conversión a partir del total de pares, sin conocer el reparto. En CA1, incluso compartir las 253 unidades posibles sería compatible con cero conversiones. Que aumente un índice ya positivo es otra pregunta. Los cálculos de magnitud incorporan el error de redondeo y permiten emparejar valores de la forma menos favorable. Si cada registro capta unidades diferentes, la cota inferior de cambios de una misma célula es **cero en ambas zonas**.

Con todas las unidades de CA1 juntas, elegir solo las 295 iniciales con mayor índice produce una media de alrededor de 4,22 %, frente a 4,55 % en las finales. Esto excluye una mera retirada de filas conservando intactamente todos los valores restantes. Admite entrada de otras unidades, cambios de tasa y cambios de patrón. Los tamaños por ratón ya requieren al menos 20 registros nuevos en superficie y 42 en CA1 si el orden es correcto. No indican nacimiento ni muerte celular.

Emparejamiento con identidad desconocida (`tau73_elli_solapa.tsv`) · Cada cantidad de pares (`tau73_elli_limites_solapa.tsv`) · Magnitud (`tau73_elli_bloque_total.tsv`) · Recorte en escala física (`tau73_elli_escalas_recorte.tsv`).

## 4. La prueba conductual y la perturbación del receptor

En la prueba de memoria contextual, las figuras 6F, 6G y S7I contienen los mismos valores dentro de un margen de una millonésima y en el mismo orden por columna. Se volvió de la raíz cuadrada del porcentaje de inmovilidad a porcentaje **por animal**. Si las dos filas de S7I identifican los contextos del mismo ratón en la misma columna, 9 de 9 tratados con la combinación, 5 de 11 enfermos sin tratar y 8 de 9 WT muestran mayor inmovilidad en la situación aprendida que en la neutra. Cambiar libremente las correspondencias permite de 5 a 9, de 2 a 6 y de 6 a 9, respectivamente.

El contraste entre contextos promedia 24,05 puntos en los tratados y 3,51 sin tratar. Su diferencia de 20,54 puntos se conserva al cambiar la permutación de las columnas. La varianza y la consistencia individual dependen de la correspondencia. Las medianas por ratón con la correspondencia publicada son 8,43 y 0 puntos. Al intercambiar grupos en las 167.960 asignaciones de 9 frente a 11, el contraste de medias da p = 0,0416. Con Welch da 0,0792. Con la transformación original, el de intercambio da 0,0237. Si se consideran los 18 contrastes explorados en ambas escalas, Holm da 0,541 y 0,403, respectivamente. Pruebas (`tau73_elli_conducta_pruebas.tsv`) · Límites de emparejamiento (`tau73_elli_conducta_ordenes.tsv`).

En el experimento de D‑cicloserina, la diferencia entre el cambio de la métrica de ráfagas y el de disparos individuales es menor en el grupo de enfermedad que en WT en superficie (−0,228) y corteza profunda (−0,214), con tres frente a cuatro ratones. En CA1 la estimación es +0,174. Las dos primeras comparaciones dan p = 0,0857 y la última 0,429 entre las 35 asignaciones. Los encabezados genéricos `antes` y `tras` de la tabla de pares (`tau73_elli_receptor.tsv`) representan aquí las **dos modalidades de respuesta**, individual y ráfaga, ya expresadas como cambios. Comparación explícita de modalidades (`tau73_elli_receptor_diferencia.tsv`). Los identificadores compartidos entre estas intervenciones, los registros crónicos y la prueba de conducta no están disponibles en las tablas usadas. Estos promedios no prueban que recuperar ráfagas explique la diferencia conductual.

## 5. Qué mediría a continuación

La combinación informativa sería seguir una neurona identificada y medir por separado su tasa, la probabilidad de un segundo disparo a igual tasa local y lo que esa neurona permite predecir de la tarea. Buscaría si la probabilidad de respuesta mejora al aparecer una pista nueva, si la respuesta conserva especificidad y si la tarea mejora de manera concordante. La [comprobación de las tasas](TAU73_TASAS.md) muestra por qué la cantidad total de actividad no basta para decidirlo. La pregunta clínica sigue abierta.

Se conservan los análisis anteriores y los posteriores a identificar la raíz del índice. Las tablas `soporte`, `peso` y parte de `efectos` usan unidades del archivo original. Para los porcentajes físicos usar `perfil` o `bloque_pares` con `potencia=2`. El campo `p_signos` compara el valor absoluto de la media con todas las inversiones de signo por pareja, no se limita a contar signos. Los intervalos de remuestreo son exploratorios.

[Decisiones iniciales](TAU73_ELLI.md) · [Solapamiento](TAU73_SOLAPAMIENTO.md) · [Escala](TAU73_ESCALA.md) · [Colas](TAU73_COLAS.md) · [Separación de bloques](TAU73_SEPARADORES.md) · [Otros contextos](TAU73_CONTEXTOS_NOTA.md).
