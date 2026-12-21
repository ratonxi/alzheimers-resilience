[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Cuando los dos grupos terminan pareciéndose

**En este estudio de CT1812, acercarse al grupo de comparación podía confundirse con recuperarse.** Hay un ejemplo que toca directamente nuestra pregunta. En tres líneas de neuronas humanas el ARN de somatostatina es menor con el fármaco cuando hay más amiloide. En las mismas tres líneas baja más cuando hay menos amiloide. Al final los dos grupos se parecen más. Ambos grupos tratados quedan por debajo de sus respectivos controles.

Reanalicé las tablas de [Colom-Cadena y colaboradores](https://doi.org/10.1007/s00401-023-02679-6) alojadas en [Edimburgo](https://doi.org/10.7488/ds/7664). Los autores ya dejaron claro que el cambio que observaron en siete genes en las células más expuestas no alcanzaba significación. He separado las aportaciones de ambos grupos, controlado un error que puede dar falsa apariencia de recuperación y comprobado una discrepancia estadística en la figura 4F. Son resultados de este reanálisis. No conozco una comprobación independiente de esta interpretación por el equipo de origen.

## Una medida en la que podemos ver el problema

El laboratorio comparó un extracto cerebral humano tratado en paralelo de dos formas. El procedimiento de inmunodepleción redujo el Aβ de unos 90 a 8 pM. Quedan otras sustancias y queda algo de amiloide. Hay también cultivos con medio sin extracto. Se añadió CT1812 o vehículo después de 24 horas. Se midió el ARN 24 horas después. Las columnas son de cultivos diferentes al mismo punto final. No hubo medición de ARN de cada neurona viva antes y después.

| ARN de SST, media de las tres líneas en FPKM | Vehículo | CT1812 | Cambio de media |
|---|---:|---:|---:|
| Extracto con más amiloide | 97,90 | 82,82 | −15,08 |
| Extracto con menos amiloide | 101,20 | 79,67 | −21,53 |
| Medio solo | 94,86 | 101,34 | +6,48 |

La diferencia absoluta entre las dos primeras filas pasa de 3,30 a 3,15 FPKM y cambia de signo. Analizando primero el logaritmo de cada línea, la diferencia media cambia de −0,178 a −0,060. La elección de escala afecta mucho a cuánto parece haberse cerrado la brecha. El dato que se mantiene es que SST cae en ambas condiciones, en cada línea. Y la caída con menos amiloide es más grande en las tres.

En los resultados estadísticos depositados por los autores, el cambio de SST con el fármaco en el extracto de menos Aβ tiene una p ajustada de 0,000121. En el de más Aβ la p ajustada es próxima a 1. La interacción entre tratamiento y extracto tampoco se distingue del ruido tras el ajuste. Los contrastes por separado no establecen que los efectos sean distintos. En medio sin extracto aumenta VGF, p ajustada 0,000050. Esa subida no se reproduce claramente en ninguno de los dos extractos. No se separaron las interneuronas Sst del resto ni se midió secreción.

También cae en las tres líneas y en los dos extractos la relación del transportador vesicular de GABA con los dos genes de su síntesis. Los cambios medios de esta razón son −0,130 y −0,125 en log₂. Una tendencia casi común a ambas condiciones no basta para atribuir un efecto específico a la exposición a Aβ. Cada grupo reúne solo tres líneas. En la tabla por línea se agrupan réplicas de cultivo.

## ¿Pasa también si usamos todo el perfil?

Primero se toma la diferencia entre los cultivos de más y menos amiloide, ambos con vehículo. Después se mira el cambio en el grupo de más amiloide al recibir el fármaco. Si el primer cultivo sale por casualidad muy alto, al restarlo ahora aparecerá una bajada por construcción. Una forma de evitarlo es definir el primer contraste con una línea y estudiar el cambio en otra.

| Medida en 14.151 genes o identificadores expresados | Misma línea | Cruzando líneas |
|---|---:|---:|
| Correlación de la diferencia inicial con el cambio del grupo de más Aβ | −0,288 | +0,026 |
| Con el cambio del grupo de menos Aβ | +0,654 | +0,242 |
| Con la diferencia entre los dos cambios | −0,748 | −0,164 |

La diferencia entre extractos se reproduce al calcularla con dos líneas y evaluarla en la tercera. La correlación media es +0,222. Bajo esta misma prueba el cambio del grupo con más amiloide da +0,035, desde −0,170 hasta +0,387 según la línea. El grupo con menos amiloide se desplaza en el sentido del grupo con más en las tres retiradas, de +0,242 a +0,488. El filtro se hizo sin la línea de prueba. Los seis cruces por pares comparten tres líneas.

**Los siete genes destacados por el artículo dan una pista de por qué.** En todos, la magnitud del cambio promedio es mayor en el grupo con menos Aβ y va hacia el grupo que tenía más. En seis de los siete, el cambio promedio en el grupo con más Aβ apunta a la vez hacia el de menos. Si se reparte simétricamente la reducción de distancia cuadrática entre líneas, en este conjunto seleccionado corresponde alrededor de un 87 % al movimiento del comparador. Es una descomposición descriptiva de esta selección. El porcentaje no cuantifica un efecto biológico. En 14.151 genes el componente del comparador sigue siendo negativo en las tres retiradas y el del grupo con más Aβ cambia de signo. Al sustituir los cambios por sus rangos, ambos contribuyen a cerrar la distancia y sigue predominando el comparador.

| Gen | Diferencia entre extractos con vehículo (más Aβ − menos Aβ) | Cambio con más Aβ | Cambio con menos Aβ |
|---|---:|---:|---:|
| S100A10 | −0,297 | +0,088 | −0,163 |
| DST | +0,437 | −0,022 | +0,372 |
| PRPH | −0,523 | +0,058 | −0,288 |
| SACS | +0,409 | −0,020 | +0,387 |
| VPS13C | +0,366 | +0,087 | +0,388 |
| RPL18A | −0,298 | +0,087 | −0,217 |
| RPS28 | −0,370 | +0,159 | −0,268 |

Valores en log₂ de FPKM + 0,5. Seleccionar los siete con las tres líneas introduce sesgo. Al seleccionar por separado con dos líneas y reservar la tercera, el cambio del comparador sigue teniendo mayor magnitud agregada que el de las más expuestas en 59 de los 63 análisis de sensibilidad, que comparten los mismos datos. Las estrategias y los resultados completos están en el paquete. No se demostró interacción para ningún gen de los 14.641 tras la corrección de los autores. Tampoco se pueden traducir los resultados en un porcentaje de recuperación del cerebro.

## Qué aporta la medición funcional

- **Supervivencia.** El CSV contiene dos canales de 27 campos, repartidos en tres experimentos de una línea. En el canal DAPI el porcentaje medio de objetos con TUNEL fue 6,88 % frente a 7,24 % entre extractos. El fichero no distingue tratamiento con fármaco. Contar ambos canales como imágenes independientes duplicaría los campos y mezclaría denominadores.
- **Calcio.** Sí hubo registro de los mismos sitios antes y después del tratamiento breve. Tras la preexposición de 24 h a extractos, los autores informan de una interacción y menor frecuencia de picos en la comparación de más amiloide y fármaco frente a menos amiloide y vehículo. Cambian dos factores a la vez. Documentan una o dos líneas por grupo en esa comparación. Los CSV analizados no incluyen los registros de calcio. No se puede enlazar la señal con los genes en las mismas células, ni leer de ella cuánto GABA liberaron.
- **Contacto molecular.** La señal FRET indica proximidad de Aβ y TMEM97, medida en este caso en sinapsis de ratón. Es interesante por sí misma. Esta medición no registra la respuesta eléctrica de la neurona de destino.

## Una discrepancia reproducible en la figura 4F

El texto publica ρ = −0,94 y p = 0,017. El pie de figura y la instrucción `cor.test` del archivo R citan Spearman. Con los cinco ratones de ocupación estimada superior al 80 % reproduzco las dos cifras publicadas con la correlación de Pearson y su p paramétrica. Con Spearman se obtiene otro resultado. Esto identifica una discrepancia entre métodos. No permite saber qué ocurrió al preparar el artículo.

| Muestra y medición | Asociación | p bilateral |
|---|---:|---:|
| Cinco seleccionados, Pearson | −0,941 | 0,017 paramétrica y 4/120 = 0,033 permutando |
| Los mismos cinco, Spearman | −0,900 | 10/120 = 0,083 |
| Los nueve tratados con medición, Spearman | −0,383 | 113.400/362.880 = 0,313 |
| Los nueve ajustando por sexo, correlación de rangos | −0,038 | 2.744/2.880 = 0,953 |

El umbral venía de trabajos anteriores. Los propios autores denominan posterior a la observación el análisis del subgrupo. Cuatro de cinco por encima del corte eran machos, frente a uno de cinco entre los demás tratados. La concentración cerebral y el sexo se relacionaban. Dentro de los cinco la asociación sigue siendo fuerte al ajustar, pero el cálculo depende de cuatro machos y una sola hembra. Usar todos los tratados evalúa una cuestión diferente de un efecto limitado a ocupación alta.

Del conjunto depositado, 9 de 10 tratados y los 8 controles tienen señal FRET utilizable. Las medias por ratón fueron 43,18 % frente a 52,79 %. Al comparar por sexo se estiman −9,59 puntos, p por permutación = 0,166. La dirección global es compatible con menor proximidad. Para la densidad de PSD95, p = 0,673. El cambio de construcción del nido entre el inicio y el final es +0,30 en diez tratados frente a +0,50 en ocho controles, p = 0,883. La diferencia regional de la señal glial GFAP merece una muestra mayor. En diez ratones con las dos zonas, la diferencia hipocampo menos corteza es menor tras tratamiento con ajuste por sexo, p = 0,12. Estos cálculos por animal no sustituyen los modelos de campos repetidos del artículo.

## Qué haría con esta pista

Conservaría dos criterios al revisar cualquier candidato. La célula más afectada tiene que avanzar hacia una referencia que se mantiene fija. Y la respuesta de la neurona conectada tiene que recuperar una función que se había perdido. Además buscaría si logra eso con actividad basal y ante estímulos sucesivos. La señal puede fallar en distintos pasos, desde volver a llenar una vesícula hasta liberar péptidos. Este experimento no permite elegir cuál.

En el [ensayo humano SHINE de zervimesina o CT1812](https://pubmed.ncbi.nlm.nih.gov/41930592/) se aleatorizaron 153 participantes. A los 182 días la diferencia media de ADAS-Cog 11 para las dosis agrupadas frente a placebo fue −1,03 puntos, intervalo de confianza del 95 % de −3,01 a +0,96, p = 0,310. La señal del subgrupo de p-tau217 bajo necesita confirmación. [START](https://clinicaltrials.gov/study/NCT05531656) estudia una fase más temprana. El [promotor informa](https://cogrx.com/clinical-trials/) que alcanzó su objetivo de reclutamiento. Estos datos no establecen una recuperación cognitiva clínica ni justifican cambiar el tratamiento de una persona.
