[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Qué parte de una ráfaga depende de la frecuencia de disparo

**21 de diciembre de 2026 · Análisis de sensibilidad de los [datos de Ellingford y colaboradores](https://doi.org/10.5281/zenodo.18623500).** [Artículo](https://pmc.ncbi.nlm.nih.gov/articles/PMC13045655/) · [Cambio tras la intervención](TAU73_ELLINGFORD.md).

**La comparación que priorizaría en un nuevo conjunto de registros es la diferencia entre corteza profunda y CA1 dentro del mismo animal.** Los autores ya describen pérdida de frecuencia con conservación relativa del índice en profundidad y ambas pérdidas en CA1. Aquí se cuantifica la diferencia entre estas dos zonas con un denominador común por animal y se comprueba qué sucede al cambiar los supuestos sobre la tasa. El contraste se eligió tras examinar las figuras. Falta una validación independiente.

## 1. Un cambio de signo entre regiones

En los controles, el índice a 10 ms promedia 5,80 % en profundidad y 10,75 % en CA1. La diferencia es −4,95 puntos. En la línea con patología amiloide y tau es 6,00 y 3,17 %, respectivamente. La diferencia es +2,83 puntos. **El cambio entre las dos diferencias es +7,77 puntos** calculado antes de redondear. Al omitir sucesivamente cualquiera de los doce ratones, el cambio queda entre +6,65 y +8,59. Las frecuencias medias de reposo en profundidad, ponderando por igual los animales, pasan de 3,78 Hz en WT a 1,21 en el grupo con patología. En CA1 pasan de 4,77 a 3,01 Hz. Se comparan genotipos y son registros anteriores a la intervención.

Con los bloques de los libros en el mismo orden por zona, la diferencia profundidad menos CA1 es positiva en cuatro de seis ratones con patología y en cero de seis WT. Los seis valores del grupo con patología superan a los seis WT en esta comparación exploratoria, con solo 0,29 puntos de separación mínima. Esto da 2 asignaciones tan extremas de 924, p = 0,00216. Son valores calculados dentro del conjunto que motivó la pregunta. No estiman la capacidad de diagnosticar otros animales. Holm para los tres contrastes regionales de esta medida da 0,00649. Con las 48 comparaciones de regiones, escalas y supuestos de esta tabla, da **0,104**. Hay más análisis en el proyecto. El ajuste de la tabla no corrige haber elegido la pregunta al ver los datos.

Una segunda lectura de los CSV de Prism con otra rutina examinó las 720 × 720 formas de emparejar los seis bloques de una zona con los seis de la otra dentro de los dos grupos. La diferencia de medias no varía, porque conserva cada una de las cuatro medias. Su incertidumbre sí. El rango de p sin ajuste es [0,00216, 0,02814] en el índice físico y [0,00216, 0,03247] al limitarse a las positivas. La separación completa solo se obtiene con 69.840 de los 518.400 emparejamientos para la escala física. Las permutaciones son una prueba de sensibilidad. No se asigna a cada orden una probabilidad real.

Tabla por región (`tau73_elli_capas.tsv`) · Contrastes e influencia (`tau73_elli_capas_interaccion.tsv`) · Todos los órdenes (`tau73_elli_orden_exhaustivo.tsv`) · Distribución de los recuentos (`tau73_elli_orden_distribucion.tsv`).

## 2. Qué permite reconstruir el registro de diez minutos

Las figuras muestran tasas en logaritmo decimal. Al devolverlas a hercios se puede buscar un número entero de disparos en un número entero de épocas de dos segundos, considerando la precisión publicada. Los valores negativos del logaritmo están a cinco decimales como máximo y los positivos a seis. Se respetó esa diferencia. El primer cotejo provisional usando seis para todos dejó fuera muchas tasas. Con la precisión de las columnas, los bloques de células de disparo regular de CA1 y de corteza profunda coinciden en los tiempos posibles.

Los tiempos de reposo y movimiento se hicieron compatibles con un total de hasta 600 segundos. Se contrastó el tiempo de movimiento con la fracción de locomoción de S2I y S7G, convertida en segundos. Es la comprobación que permite elegir entre múltiplos enteros de una misma duración. En los enfermos, entre 720 órdenes, solo el orden 6,1,2,3,4,5 encaja en cada momento con una discrepancia máxima de dos segundos. Es el mismo desplazamiento que se encontró al comparar índices positivos y fracciones. Los errores máximos son 1,32 s al inicio y 1,18 al final. Con cuatro segundos de tolerancia caben otros dos órdenes al final. En WT dos órdenes encajan desde dos segundos y un bloque admite dos duraciones de reposo. Se usa la menor. No son marcas temporales originales.

Duraciones por bloque y tolerancia (`tau73_elli_tiempos.tsv`) · Tiempo simultáneo (`tau73_elli_reloj.tsv`) · Locomoción (`tau73_elli_locomocion.tsv`) · Permutaciones de tiempo (`tau73_elli_locomocion_orden.tsv`).

**Advertencia sobre S7B.** Once de doce comparaciones iniciales contienen los mismos valores en el mismo orden. Las interneuronas de disparo rápido en reposo de CA1 tienen 242 valores en 1G y 71 en S7B. Esos 71 coinciden valor a valor con el primer bloque completo de 1G. Los tamaños finales de S7B son 168 para los animales con patología y 70 para la referencia tratada. En logaritmo decimal, la media basal ponderada por unidad es −0,0524 con los 71 valores, +0,0005 con los 242 y +0,1839 con las 168 observaciones finales. En la comparación hipotética por animal con los seis bloques iniciales de 1G, el cambio medio es +0,1974 y los seis suben. La dirección del contraste agregado es parecida. No se puede verificar la comparación por ratón con S7B sola ni saber qué datos se usaron en el modelo publicado. Se mantienen los archivos originales. Otros bloques pequeños de interneuronas tampoco permiten reconstruir inequívocamente los relojes de todas las capas.

Para la frecuencia y el índice de las células regulares los tamaños tampoco siempre encajan. En un bloque final de CA1 hay 77 frecuencias de reposo y ningún bloque de índices tiene más de 74 valores. Incluso permutando los bloques faltaría correspondencia para al menos tres registros. Por eso se descartó identificar unidades por su número de fila o intentar reconstruir un tren de disparos a partir de dos recuentos. Se conservaron los límites si se comparte el máximo de unidades posible por bloque y las medias de grupos. Sin imponer solapamiento, la actividad de las unidades con índice no está determinada por las tablas de tasa.

Cotejo de las doce referencias (`tau73_elli_tasas_cotejo.tsv`) · Tasas por grupo (`tau73_elli_tasas.tsv`) · Tamaños incompatibles (`tau73_elli_tasas_margen.tsv`) · Límites de traspaso entre tablas (`tau73_elli_tasa_limites.tsv`).

## 3. Cuánto explicaría por sí solo un mayor número de disparos

Un intervalo breve puede surgir sin que la célula haya cambiado su modo de respuesta. Como referencia, supuse una espera mínima ρ y después una espera exponencial con media 1/f − ρ segundos, siendo f la tasa en hercios de una unidad. La probabilidad de un intervalo inferior a 10 ms es 1 − exp[−f (0,010 − ρ) / (1 − fρ)]. Si hay k oportunidades independientes, la de observar alguna es 1 − (1 − p)ᵏ. Usé k igual al número de espigas redondeado menos una, con mínimo cero. Se probó ρ de 0, 2 y 5 ms, otra referencia con recuento de Poisson y otra que reparte un número fijo de eventos uniformemente en un intervalo respetando una separación mínima. Estas familias sirven para calcular coincidencias. Una neurona real puede experimentar estímulos comunes, variación rápida de frecuencia, oscilaciones y adaptación que alteren la distribución de los intervalos.

Se calculó primero la oportunidad en cada unidad si su tasa de reposo, o la de locomoción, durase los 600 s. En CA1, por ejemplo, las tasas de locomoción de antes y después son de media 5,25 y 8,40 Hz. La referencia de 2 ms predice un índice de 3,94 y 6,21 %. En superficie son 2,28 y 2,78 Hz, con índices de referencia de 1,80 y 2,18 %. Son dos escenarios extremos de conducta.

Después asigné a cada fase su duración compatible y combiné ambos índices dando peso al número de intervalos de cada fase por unidad hipotética. No se incluyeron los intervalos entre fases. Dado que desconocemos la correspondencia, calculé la media si las tasas en los dos estados fuesen independientes, si estuvieran ordenadas igual, en orden inverso y los extremos de cualquier asociación entre esas distribuciones dentro del animal. Los extremos optimizan el promedio del índice o de la probabilidad sobre todas las tablas de pesos con los márgenes observados, incluidos pesos fraccionarios si los tamaños difieren. Estos son los resultados para ρ = 2 ms, en porcentaje del total de intervalos.

| Zona y etapa | Índice observado | Valores que permite esa referencia |
|---|---:|---:|
| Superficial WT | 8,70 | 1,43 a 2,15 |
| Superficial antes | 6,64 | 1,88 a 2,94 |
| Superficial después | 7,78 | 2,58 a 3,57 |
| CA1 WT | 10,75 | 4,01 a 6,94 |
| CA1 antes | 3,17 | 2,78 a 5,59 |
| CA1 después | 4,35 | 4,60 a 8,75 |

En superficie la referencia se queda corta en las tres etapas. En CA1 después de la intervención queda algo por encima. **Una diferencia entre niveles no equivale a una diferencia entre cambios.** El cambio observado de +1,14 puntos en superficie entra en el rango de cambios del modelo, −0,37 a +1,69. El de +1,18 puntos de CA1 también, −0,99 a +5,97. La observación de algún intervalo corto tampoco requiere una explicación única. En CA1 el aumento de 8,16 puntos en la fracción de positivas entra en el rango de −16,34 a +34,55. La tabla no estima cuánto recuperó una célula ni da intervalos de confianza. Está condicionada a tasas de unidades que podrían diferir de las que tienen índice y a una forma de distribución concreta.

El contraste basal entre **profundidad y CA1** ofrece otro resultado. Si se descuenta la predicción de ambos estados por separado en cada zona y grupo, la diferencia de diferencias residual queda entre **+5,13 y +14,31 puntos**, para todos los emparejamientos de este modelo. Al asignar todo el tiempo restante al reposo el mínimo es +5,19 y al movimiento +5,69. Este control no agota explicaciones por frecuencia. En particular, una misma tasa de diez minutos es compatible con perfiles muy distintos a escala de una décima de segundo.

Referencias individuales agregadas (`tau73_elli_esperado.tsv`) · Cambios si se mantiene un estado (`tau73_elli_esperado_pares.tsv`) · Dos estados (`tau73_elli_dos_cambio.tsv`) · Extremos (`tau73_elli_dos_limites.tsv`) · Contraste regional (`tau73_elli_capas_limites.tsv`).

## 4. En qué intervalo se aprecia la separación

La figura S2K contiene nueve cortes, de 4 a 12 ms, al inicio. Conservé la escala del gráfico, la media de la raíz del índice por unidad. Para poder compararla, calculé la esperanza de esa raíz bajo un recuento binomial de intervalos cortos con las oportunidades de cada unidad. Se evaluó el momento de orden 1/2 por integración numérica y se cotejó con la suma directa de probabilidades en 42 escenarios.

Con las tasas de reposo y 2 ms de espera mínima, el modelo anticipa que el grupo enfermo frente a WT cambiaría la media de raíces a 10 ms en −0,0689 en profundidad y −0,0642 en CA1. Las diferencias observadas son −0,0028 y −0,1419. En CA1, dividir la media de raíces a 6 ms por la media a 10 ms da 0,707 en WT y 0,606 en los animales con patología. En profundidad da 0,613 y 0,618. Estas razones no son el porcentaje de intervalos de menos de 6 ms entre los de menos de 10. Faltan las demás filas de umbrales después de la intervención y las covarianzas entre medidas. No se puede verificar con esta figura si se recuperó la estructura temporal.

Curvas (`tau73_elli_forma_isi.tsv`) · Diferencias (`tau73_elli_forma_cambio.tsv`) · Forma relativa (`tau73_elli_forma_relativa.tsv`) · Verificación numérica (`tau73_elli_raiz_binomial.tsv`).

## 5. Qué se pierde si se intentan identificar células por el orden

Probé el supuesto extremo de que todo el denominador del índice se puede obtener sumando las espigas de los dos estados y restando una. Para que tres filas pudieran corresponderse, el índice dentro de su margen de redondeo tenía que ser compatible con un numerador entero. Se permitieron saltos en las tres listas manteniendo el orden dentro de cada bloque. Se calculó la longitud máxima de cada secuencia común por programación dinámica, contrastada en 80 ejemplos pequeños con otra solución recursiva. Se sumaron los máximos dentro de los bloques de referencia, antes y después disponibles. Son registros, con posibles repeticiones de animales o unidades.

De los 1.608 índices positivos, los tamaños permiten a lo sumo 1.535 ternas en ese análisis. Para 1.251 hay al menos una pareja de tasas capaz de explicar el valor de forma aislada. Pero bajo las condiciones conjuntas solo caben **365 ternas ordenadas**. Incluso permitiendo restar cero, una o dos espigas a elección en cada terna, caben 509. Un numerador de cero es compatible con cualquier denominador positivo y no sirve para identificar células. Si el resto del registro también aporta intervalos, o las unidades se ordenaron de otra forma, no tiene por qué encajar este control. El resultado respalda mantener las comparaciones al nivel de distribución o animal.

Tampoco encontré coincidencias numéricas a 12 partes por millón entre las tasas de Harris y los resúmenes ensayados de estas tablas. Esto no establece que se trate de animales diferentes. Para confirmar o descartar solapamiento hacen falta claves o una declaración de los autores.

Compatibilidad por bloque (`tau73_elli_compatibles.tsv`) · Suma (`tau73_elli_compatibles_total.tsv`) · Comparación con Harris (`tau73_elli_enlace.tsv`) · Consulta sin enviar (`TAU73_ELL_CONSULTA.md`).

**Historial del análisis.** [Frecuencias](TAU73_FRECUENCIA.md) · [Duraciones](TAU73_DURACIONES.md) · [Oportunidad](TAU73_OPORTUNIDAD.md) · [Regiones](TAU73_CAPAS.md) · [Compatibilidad](TAU73_COMPATIBILIDAD.md).
