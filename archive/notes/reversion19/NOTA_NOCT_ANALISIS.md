[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Glutatión, reserva y actividad metabólica

**Reanálisis del 20 de diciembre de 2026.** La observación más útil es una distinción que se puede cuantificar. Al reducir Nocturnin en células CAD, queda más del doble de señal de glutatión después de un reto que impide su síntesis. Toda la ventaja porcentual puede explicarse por una señal mayor en la situación de partida. La cantidad neta que se pierde durante el reto es muy parecida. Este análisis no identifica un tratamiento. La reserva de glutatión de una neurona humana viva y su capacidad para recuperar conexiones siguen sin medirse aquí.

## 1. Por qué el punto de partida cambia la explicación

El [trabajo de 2025 y sus dos suplementos](https://doi.org/10.3389/fnins.2025.1632251) ya describía más glutatión con menos Nocturnin. En su interpretación de la figura 3F plantea que se usaría menos glutatión. La comprobación siguiente trabaja directamente con las medias de luminiscencia de la figura 3E, sin leer alturas de barras. **KD** designa el grupo con menos expresión de Nocturnin. Las dos condiciones corresponden a grupos de medición separados.

| Señal de glutatión en células CAD | Control WT | KD |
|---|---:|---:|
| Sin el inhibidor de síntesis | 107.138,7 | 150.990,5 |
| Tras seis horas con el inhibidor | 39.168,7 | 80.408,5 |
| Diferencia entre condiciones | 67.970,0 | 70.582,0 |
| Fracción perdida según las medias | 63,44 % | 46,75 % |
| Figura 3F del estudio | 63,36 % | 46,68 % |

Las cifras de 3F corresponden aproximadamente a pérdida, aunque el pie dice cantidad restante y el texto de resultados habla de reducción. La diferencia entre un cociente de medias y una media de cocientes puede explicar diferencias pequeñas de redondeo o emparejamiento.

Si el grupo KD perdiera las 67.970 unidades del grupo WT, le quedarían **83.020,5**. El valor observado es **80.408,5**. Si, en cambio, perdiese la misma proporción que WT, le quedarían **55.200,4**. Son dos contrafactuales aritméticos. Con denominadores iniciales U y V y pérdidas I y J, la diferencia de fracciones se puede separar de forma exacta y simétrica.

```text
I/U − J/V = (I+J)/2 × (1/U − 1/V) + (I−J)/2 × (1/U + 1/V)
16,695 puntos = 18,779 puntos por el denominador − 2,084 por la diferencia de pérdidas
```

El orden en que se intercambian la reserva y la pérdida cambia la atribución precisa. Con cualquiera de los dos órdenes la contribución del punto de partida supera los 16,695 puntos. Una caída proporcional menor también es compatible con cinética de primer orden más lenta. Con una sola medida final por grupo no se distingue esa explicación del consumo aproximadamente constante ni se conoce el flujo de síntesis, regeneración y exportación.

Con seis lecturas por grupo según el artículo y si son independientes, el contraste aditivo KD menos WT en pérdida de señal vale +2.612 unidades (IC aproximado del 95 % de −6.079 a +11.303, p de Welch 0,522). Un multiplicador fijo de 1,0384 en la lectura o la cantidad de células KD bastaría para igualar las pérdidas tras dividir por él. No afirmamos equivalencia. La proporción que queda en KD dividida por la que queda en WT vale 1,457 (IC por método delta de 1,356 a 1,565). El error estándar del contraste aditivo podría oscilar entre cero y 6.787 si se desconocen todas las correlaciones entre las cuatro medias. No se conoce cuántos experimentos biológicos independientes representan esas lecturas.

Hay una segunda comprobación, con otro tipo de estrés, en 2C. La señal de glutatión total con menos NOCT empieza 26,75 unidades por encima de WT y termina 14,63 por encima a las cuatro horas. Las caídas de cada grupo son 46,96 y 34,84 aproximadamente. Tampoco aquí se ve una pérdida absoluta menor en KD. Las diez cifras rotuladas SEM de 2C son superiores a la propia media. Para lecturas no negativas esto es imposible con la definición habitual del error estándar. La suma de cuadrados no puede exceder al cuadrado de la suma. Podría tratarse de extremos de barras u otra convención. No usamos esa columna para inferencia. Las medidas de formas oxidada y reducida de la figura 2 se hicieron en pocillos separados.

## 2. Qué permite decir la supervivencia

El fabricante describe [AquaBluer como un indicador de reducción](https://bocascientific.com/products/cell-biology/fluorescence-technology/6015-410-detail). En un modelo lineal, la señal de cada grupo depende del número de células vivas multiplicado por la señal media que genera cada célula. La figura 1E está normalizada al propio control de cada grupo. Si la supervivencia relativa fuese la misma, el cambio de la señal por célula respecto al propio basal tendría que ser entre **1,26 y 1,89 veces** mayor en KD que en WT, según el nivel del reto. El suplemento no permite medir ese factor. Tampoco demuestra que la interferencia exista. En [otros ensayos de reducción se ha estudiado esta limitación](https://pmc.ncbi.nlm.nih.gov/articles/PMC4588044/). No presuponemos la composición química del reactivo.

La figura 4D aporta evidencia diferente, con estereología ciega. En un modelo murino de párkinson asociado a alfa-sinucleína, los ratones con pérdida constitutiva de Nocturnin presentan 11.024 frente a 7.436 neuronas TH positivas y 16.528 frente a 10.939 NeuN positivas. Eso corresponde al 37 % y 46 % de la distancia de los controles sanos a los enfermos, respectivamente. Son grupos distintos de cinco o seis animales. La comparación entre ambos marcadores utiliza las mismas zonas. Sus aumentos relativos son parecidos (+48,3 % y +51,1 %). Se desconocen las correlaciones de sus errores y cuáles células coexpresan los dos marcadores. Falta un brazo sano con idéntica pérdida de NOCT en el recuento 4D. Pueden influir desarrollo, expresión de marcadores y supervivencia. No se probó la recuperación de una neurona enferma ni un efecto sobre alzhéimer humano.

## 3. Comprobación aritmética de NADPH y NADP⁺

El estudio describe una división de las muestras y tres observaciones por grupo. Si una serie X mide NADPH, otra Y mide NADP⁺ y una tercera R contiene los cocientes de las mismas parejas, se cumple Xᵢ = Yᵢ Rᵢ. Escribiendo EE como desviación típica muestral dividida por raíz de n, se obtiene por Cauchy y Schwarz

```text
|media(X) − media(Y) media(R)| ≤ (n − 1) EE(Y) EE(R).
```

El lado izquierdo es la covarianza de Y y R con divisor n en valor absoluto. En KD basal, X = 5,67, Y = 0,23 y R = 19,43. La discrepancia vale 1,2011, mayor que el máximo de 0,3072. Incluso admitiendo un redondeo de 0,005 en cada número, el mínimo de 1,098 supera al máximo de 0,333. Para esos errores estándar harían falta al menos ocho valores para superar esta condición necesaria. Esto no estima el tamaño real. Si la única diferencia de unidades fuese un factor constante k en X = k Y R, el grupo WT basal permite como máximo 1,008 y KD basal exige al menos 1,156. Una sola conversión global no basta.

La conclusión depende de que sean tres observaciones emparejadas del mismo modo, en la misma escala y sin otras correcciones. Pueden haberse calculado con otra agrupación, otra normalización o distintas mediciones. La verificación no permite atribuir la causa de la discrepancia. Las medias individuales de NADPH de la figura 1C siguen siendo más altas en KD, 1,83 veces en basal y 3,96 con el reto. No es preciso recurrir a la razón de 1D para describir esas observaciones.

Para n = 3, cualquier terna de valores puede escribirse como media más 2 EE cos(θ + 2πi/3). El producto de dos series de esta forma tiene un error estándar entre |Q − EE(Y) EE(R)| y Q + EE(Y) EE(R), con Q² = media(R)² EE(Y)² + media(Y)² EE(R)² + media(Y) media(R) [media(X) − media(Y) media(R)]. Se aplica como condición necesaria, con intervalos conservadores por redondeo. La prueba se ha ejercitado con 40.000 ejemplos compatibles incluyendo 8.000 ternas exactas o redondeadas.

## 4. El perfil completo ante el estrés

El [suplemento de metabolómica](https://pmc-oa-opendata.s3.amazonaws.com/PMC12672471.1/Data_Sheet_2.xlsx) contiene 170 señales con tres columnas por grupo y cuatro grupos. Se alinearon las dos hojas por el perfil numérico completo. Hay seis nombres con dos señales cada uno. Se reproducen las 340 p de Welch con un error máximo inferior a 2 × 10⁻¹⁵ y las 36 parejas de media y error de 3B y 3C al redondear las áreas normalizadas a tres cifras significativas antes de promediar. El reto en esta medición es de una hora. Falta NADPH, de modo que no se puede validar el cociente de 1D, medido en otro ensayo. No inferimos concentraciones molares a partir del cociente de dos picos distintos.

En log2 de áreas normalizadas hay 44 cambios dentro de WT y cero con KD al aplicar Benjamini y Hochberg por contraste, a nivel 0,05. **En la comparación directa de las dos respuestas ninguna interacción supera el umbral.** La q más pequeña es 0,604. Con solo tres observaciones contra tres, un contraste bilateral de permutación exacto por metabolito puede alcanzar como mínimo 0,10. La señal de GSH en KD frente a WT vale 1,22 veces sin reto y 1,01 tras el reto. Para el cociente de picos GSH/GSSG salen 1,00 y 0,87. Las diferencias tienen incertidumbre amplia. Es posible una diferencia de precursores. Entre ellos, la cistationina ofrece un factor 1,70 en basal y 1,76 con el reto. No se observa una interacción clara. Estos son análisis exploratorios, sin medir flujos químicos.

Una prueba conjunta controla que usar una misma medición al inicio de dos diferencias puede producir semejanza artificial. Para cada muestra restamos la media de sus 170 log2 áreas, lo que elimina la constante propia de normalización. Para calcular la distancia cuadrática media entre perfiles se resta la varianza estimada de cada media de grupo. Es equivalente a usar productos cruzados de columnas diferentes dentro de un grupo y todas las parejas entre grupos. La equivalencia se comprobó directamente. La corrección presupone errores independientes. El suplemento no permite confirmar independencia entre preparaciones ni excluir efectos técnicos. Una distancia estimada negativa indica ruido, carece de interpretación física y se conserva en las tablas.

| Cambio en el perfil completo | Resultado |
|---|---:|
| Longitud cuadrática media en WT | 0,840 |
| Longitud cuadrática media en KD | 0,828 |
| Diferencia KD menos WT | −0,012 |
| Componente de la respuesta KD en la dirección WT, respecto a WT | 0,979 |
| Distancia cuadrática de KD con estrés al punto de partida WT | 1,272 |

La diferencia de longitudes cuadráticas varía de −0,228 a +0,320 al quitar una sola de las 12 columnas. La p bilateral es 0,970 en las 400 reasignaciones entre grupos dentro de cada estado, bajo la hipótesis fuerte de intercambiabilidad. Ninguna de las cuatro pruebas de perfil supera Holm. Los resultados son compatibles con un gran desplazamiento compartido. No prueban equivalencia. La situación basal de KD ya está desplazada en parte en la dirección del cambio de WT. Se ensayaron otras seis formas de calcular los perfiles, incluidas las áreas crudas y la exclusión de nombres repetidos.

## 5. Qué ocurre en tejido humano del temporal inferior

[Mahajan y colaboradores](https://doi.org/10.1371/journal.pmed.1003012) estudiaron la cohorte BLSA de Baltimore. Su artículo ya describía GSH elevado en alzhéimer frente a los controles. Aquí interesa la comparación del grupo con demencia (AD) con el de patología asintomática (ASY). Se usan las concentraciones agregadas de la tabla suplementaria S2. La [corrección publicada](https://doi.org/10.1371/journal.pmed.1003439) rectifica el dibujo de la figura 11. No modifica estas tablas.

Un GSSG contiene dos unidades de glutatión. La suma GSH + 2 GSSG cuenta equivalentes de las formas libres medidas si ambas están en unidades molares de cada especie. Se excluyen otros productos y fracciones ligadas. Se trabaja sobre las cifras resumidas sin presuponer que sean medias aritméticas del mismo conjunto de personas.

| Zona | GSH AD | GSH ASY | GSSG AD | GSSG ASY | Suma AD | Suma ASY | Cambio de la suma |
|---|---:|---:|---:|---:|---:|---:|---:|
| Temporal inferior | 276,93 | 161,55 | 136,75 | 183,45 | 550,43 | 528,45 | +4,16 % |
| Frontal medio | 253,26 | 115,45 | 160,40 | 186,06 | 574,06 | 487,57 | +17,74 % |
| Cerebelo | 209,56 | 98,55 | 173,50 | 204,84 | 556,55 | 508,22 | +9,51 % |

Unidades de la fuente en pmol por mg de tejido. El temporal tiene 115,38 unidades más de la forma reducida. Al contar la forma oxidada, la diferencia se atenúa en 93,40 unidades, un 80,9 %. Esta identidad no prueba transformación de una especie en la otra. Si la única modificación fuese oxidar dos GSH a un GSSG, la suma quedaría constante y la diferencia de 21,99 unidades no podría atribuirse a esa reacción. La diferencia de GSH en cerebelo es 111,01. Quedan 4,38 unidades de diferencia aditiva específica del temporal respecto al cerebelo. En escala proporcional, al dividir el cociente de sumas AD/ASY temporal por el cerebeloso, queda un −4,88 %. Este contraste regional de grupos no es una comparación emparejada de personas.

Una salvedad de la fuente importa. En S1 se detecta GSSG en 120 de 120 muestras y GSH en 113. Con las 17 personas AD, 13 ASY y 13 controles de la tabla principal habría 129 muestras si cada persona aportara una por zona. Se han comprobado las 24.310 maneras enteras de restar nueve muestras. Bajo ese supuesto, si S2 fueran medias aritméticas sin ajustar de las mismas mediciones, incluso la mayor media global posible de GSSG sería 164,845 al permitir redondeo, inferior a 165,05, el mínimo compatible con S1. Basta restar las nueve observaciones en la casilla de menor media y promediar las otras 120 para obtener el límite. A lo sumo seis de 20 sustancias con recuento completo y medidas absolutas concuerdan simultáneamente al tolerar 0,05051 unidades. Al aumentar el margen a 0,501 se alcanzan diez.

Incluso con pesos reales no negativos de suma uno sin límites de personas, al menos una discrepancia debe alcanzar 3,414 unidades. El archivo `nc_blsa_certificado.tsv` permite verificarlo. El producto de los pesos de certificado por el vector de S1 menos el mayor producto de esos mismos pesos por cualquiera de las nueve columnas de S2 vale 3,414 y la suma de valores absolutos de los pesos es uno. Ninguna combinación convexa común salva esa distancia. Es una comprobación condicional, compatible con definiciones, filtros o resúmenes diferentes. No se asigna a una persona la cifra colectiva ni se estiman valores p de la suma.

Además, [la agonía y el intervalo post mortem influyen en las medidas de glutatión](https://pubmed.ncbi.nlm.nih.gov/21945455/) y [la oxidación durante la preparación puede sesgar la proporción](https://www.nature.com/articles/nprot.2013.095). Los datos globales de corteza mezclan varios tipos celulares. El grupo asintomático puede tener distinta carga de lesión. Para distinguir una reserva previa de una respuesta glial posterior harían falta observaciones longitudinales con resolución celular que estas tablas no contienen.

## Reproducción

Los cuatro programas leen originales públicos con huellas verificadas. Al ejecutarlos en la misma carpeta descargan solo los cinco suplementos necesarios. Las tablas de salida quedan en `res/`. Las incluidas para contraste están en `tablas/`. Los datos se han recalculado en un directorio aislado, comparando los 25 archivos byte a byte. Se usaron Python 3.12.9, NumPy 2.5.5, SciPy 1.18.1, pandas 3.1.2, requests 2.34.2 y python-calamine 0.11.0. Las últimas cifras pueden variar por versión y álgebra numérica.

```text
python noct_medidas.py
python noct_metaboloma.py
python noct_global.py
python gsh_baltimore.py
```

El origen de la comparación de NOCT se documenta por separado en el análisis de selección de proteínas humanas. Las decisiones en `decisiones/` distinguen exploraciones posteriores a ver los resúmenes de pruebas formuladas antes de calcular sus resultados. No constituyen una prerregistración independiente. No se incluyen historias clínicas.
