[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Qué añade la señal VGF–RUNX2 a lo que sabemos de la memoria

**El índice molecular no mejoró la reconstrucción de la trayectoria de memoria en Seattle.** El volumen del temporal inferior sí la mejoró dentro de la muestra completa, aunque esa ganancia desapareció al aplicar el modelo original a las personas que quedaron fuera de la primera selección. No hay base en estos datos para asignar a una persona un porcentaje de función recuperable, fijar un umbral de atrofia o elegir un fármaco.

Este informe, del 21 de diciembre de 2026, usa las [tablas de volumetría post mortem y puntuaciones cognitivas armonizadas de SEA-AD](https://brain-map.org/consortia/sea-ad/our-data), junto con mediciones de autopsia y ARN del [atlas en AWS](https://registry.opendata.aws/allen-sea-ad-atlas/). Los resultados siguientes son cálculos locales. El atlas aporta la pendiente de memoria de las visitas anteriores al fallecimiento. Una pendiente mayor equivale a una evolución relativamente mejor. La anatomía se midió después del fallecimiento en un solo hemisferio. Estas comparaciones no evalúan la respuesta a ningún tratamiento.

## Qué señal llega al seguimiento

En cada tipo de interneurona se toma el logaritmo en base dos de las cuentas por millón más 0,5 de cada gen. Se resta la media de 100 genes de referencia de longitud y abundancia parecidas. Tras estandarizar ambas medidas, el índice da el mismo peso a VGF y a RUNX2 con signo opuesto. La memoria no se usó para escoger los pesos. Se analizan por separado el temporal medio (MTG) y la corteza frontal dorsolateral (DFC).

| Tejido y tipo | Personas | Relación sin ajuste en esas mismas personas | Relación parcial | Diferencia de pendiente por intervalo intercuartílico del rango del índice, IC 95 % | Aumento del error cuadrático |
|---|---:|---:|---:|---:|---:|
| MTG, Sst | 60 | 0,193 | 0,000 | 0,000 (−0,028 a 0,028) | 3,85 % |
| MTG, Pvalb | 60 | 0,195 | 0,053 | 0,005 (−0,020 a 0,030) | 2,88 % |
| DFC, Sst | 61 | 0,241 | −0,041 | −0,004 (−0,031 a 0,023) | 3,30 % |
| DFC, Pvalb | 61 | 0,257 | 0,113 | 0,010 (−0,017 a 0,038) | 2,25 % |

En las dos regiones se repiten 58 personas. La tabla compara el rango del índice con la pendiente cuantitativa de memoria. El ajuste incluye edad, sexo, escolaridad, Braak, CERAD, lado, volumen cortical y volumen del temporal inferior. La prueba usa errores HC3 y Holm en cuatro contrastes. Al retirar una persona para medir el error se vuelve a ajustar el modelo y se calcula su posición respecto a los rangos de entrenamiento. La elección de genes de referencia y la definición de índice se realizaron con el atlas. Las cifras son una evaluación interna.

Al incorporar a quienes carecen de resonancia había 65 personas por región y tres asociaciones sin ajustar con p entre 0,038 y 0,045. Al mantener las mismas personas con resonancia, solo una queda junto a ese umbral antes de ajustar. Las relaciones ya habían disminuido al incorporar Braak y CERAD. Incluso sin ajustar por anatomía, tras las lesiones, añadir el índice empeoró tres de los cuatro errores y el mejor cambio favorable fue un 0,86 %. Esto reduce la preocupación de que el volumen oculte por sí solo un gran efecto. Sigue siendo posible que parte de la señal esté en procesos que alteran estructura y memoria conjuntamente.

La lectura de tau en temporal inferior, área de tinción AT8, y su volumen son variables distintas. Solo se dispone de AT8 allí en 31 y 32 personas de las dos comparaciones completas. En esas mismas personas añadir la tinción cambia menos de 0,001 las cuatro estimaciones de pendiente. Los intervalos son amplios.

[Plan](R84_COGNICION.md) · [Cuatro resultados](../../tables/reversion19/res/r84_sea_cognicion_principal.tsv) · [Sensibilidad](../../tables/reversion19/res/r84_sea_cognicion_ajustes.tsv) · Exclusión individual (`r84_sea_cognicion_exclusion.tsv`) · Solapamiento (`r84_sea_cognicion_solapamiento.tsv`) · Comparaciones secundarias (`r84_sea_cognicion_todas.tsv`).

## Separar anatomía, lesiones y selección

La descomposición que promedia los 24 órdenes de entrada de cuatro bloques atribuye parte del descenso de covariación tanto al volumen del temporal inferior como a Braak y CERAD. La cantidad depende de la definición del volumen de referencia. Al usar la corteza fuera del temporal inferior, ninguno de los cuatro índices se asocia de forma precisa con el volumen temporal inferior tras controlar lesiones y demografía. Es una descomposición estadística y no una prueba de mediación.

En las 58 personas comunes, el error cuadrático al añadir el temporal inferior al modelo que ya incluye demografía, lesiones, lado y volumen cortical disminuye el 11,71 %. Si se añade el temporal medio disminuye el 1,35 % y si se añade el hipocampo aumenta el 4,41 %. La comparación cambia al retirar la condición de que también haya ARN utilizable.

[Plan anatómico](R84_COGNICION_ANATOMIA.md) · [Descomposición](../../tables/reversion19/res/r84_sea_anatomia_bloques.tsv) · [Ajustes sucesivos](../../tables/reversion19/res/r84_sea_anatomia_secuencia.tsv) · [Errores](../../tables/reversion19/res/r84_sea_anatomia_error.tsv) · [Volumen y genes](../../tables/reversion19/res/r84_sea_anatomia_itg.tsv).

## Qué ocurre al abrir la comparación a todo el atlas

Hay 84 personas en la tabla de referencia, 79 con imagen y 69 del estudio ACT con trayectorias. La intersección incluye 64. La resonancia cubre un hemisferio, con 33 izquierdos y 46 derechos en las 79 imágenes disponibles. Se exploran 75 volúmenes. Como el total de corteza ya forma parte del modelo de referencia, quedan 74 candidatos. En cuatro medidas aparece un cero. El análisis logarítmico omite ese dato de cada comparación. Hay 62 personas con todas las medidas positivas. Se repitió también con valores sin transformar.

| Al añadir una medida a la referencia | Reducción de error cuadrático en las 64 personas | Personas con error menor | Correlación parcial |
|---|---:|---:|---:|
| Istmo del cíngulo | 12,70 % | 33 | +0,387 |
| Corteza frontal media rostral | 12,05 % | 36 | −0,367 |
| Temporal inferior | 11,89 % | 39 | +0,386 |
| Temporal medio | −1,58 % | 32 | +0,215 |
| Hipocampo | −3,76 % | 31 | +0,029 |

El signo negativo de un área al mantener constante el volumen cortical total requiere cautela. Las medidas regionales forman parte de ese total. No se puede deducir que perder volumen mejore la memoria. Los cambios de error se refieren a esta muestra y esta definición de modelo. A cada persona se le asigna el error de una evaluación que la deja fuera del ajuste.

Al reajustar la selección de región dentro de cada entrenamiento, el istmo del cíngulo queda primero 42 de 64 veces, el frontal 12 y el temporal inferior 10. Aplicar esa selección a cada persona apartada aumentó el error cuadrático medio un 31,24 %, con mejoría en 17 de las 64. El error absoluto medio pasa de 0,0504 a 0,0590. En las 62 con todas las mediciones positivas, la penalización cae al 4,53 % y el área más elegida es la parietal superior. Cambian los resultados si cambian dos personas.

Ninguna de las 74 asociaciones con memoria en el panel principal supera la corrección por el conjunto. En 62 personas completas, la prueba de permutación para el temporal inferior pasa de p = 0,0032 si se toma esa sola medida a p = 0,189 al compararla con el máximo entre las 74. Con multiplicadores aleatorios de signo, p = 0,326 frente al máximo. En el modelo secundario sin controlar la corteza total, el istmo del cíngulo alcanza p ajustada de 0,0497 en memoria. Al contar los cinco resultados cognitivos juntos tampoco se sostiene.

[Plan](R84_ANATOMIA_ATLAS.md) · Todas las regiones y dominios (`r84_sea_atlas_regiones.tsv`) · Selección anidada (`r84_sea_atlas_interna.tsv`) · Comparación contra máximos (`r84_sea_atlas_permutaciones.tsv`).

## ¿Depende del grado de patología?

La primera selección de 43 personas con datos de ARN requería cambios neuropatológicos de alzhéimer (ADNC) al menos intermedios. El volumen temporal inferior reduce el error de memoria un 29,05 % dentro de esas 43. Al entrenar en esas mismas personas y aplicar el modelo a las 21 adicionales, el error **aumenta un 0,44 %**. Nueve quedan fuera del rango de al menos una variable del entrenamiento. Solo dos de esas 21 tienen ADNC al menos intermedio. Esta es una comprobación de transferencia entre grupos distintos de un mismo estudio.

Reagrupar por ADNC permite comparar a 45 personas con patología intermedia o alta y 19 con patología baja o ausente. Con el mismo cambio de volumen, equivalente a un intervalo intercuartílico del logaritmo en el conjunto, la diferencia estimada en la pendiente de memoria es +0,0367 en el primer grupo y +0,0081 en el segundo. La **diferencia entre ambas asociaciones es +0,0286**, con IC del 95 % de −0,0213 a +0,0784 y p = 0,255. Una segunda prueba con cambios de signo da p = 0,247. Si se restringe al intervalo de volúmenes presente en ambos grupos, quedan 57 personas y la diferencia baja a +0,0187. No se identifica una frontera de reversibilidad.

La fila de sensibilidad «gradiente» usa el grado ADNC numérico. Sus dos coeficientes describen niveles cero y uno y la interacción es el cambio por nivel. Las otras filas usan grupos binarios. La fila «clasificación inicial» corresponde a 43 y 21 personas.

Transferencia (`r84_sea_atlas_transferencia.tsv`) · Ajustes (`r84_sea_atlas_itg.tsv`) · [Plan de la interacción](R84_ANATOMIA_LESIONES.md) · Diferencias (`r84_sea_atlas_diferencia.tsv`) · 370 interacciones (`r84_sea_atlas_interaccion.tsv`) · Otros dominios (`r84_sea_atlas_especificidad.tsv`).

## Consecuencia práctica para la investigación

Mantendría el temporal inferior como una variable anatómica que conviene medir y publicaría siempre dos estimaciones, antes y después de incluirla. Para saber si la señal molecular identifica función recuperable se necesita una medición funcional en vida y un contraste de cambio dentro de la misma persona. El material de autopsia permite acotar hipótesis. No permite conocer la evolución que habría seguido una persona al modificar VGF o RUNX2.
