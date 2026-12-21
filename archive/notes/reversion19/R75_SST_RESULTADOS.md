[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# VGF y SST en las mismas interneuronas de Seattle

**Detectar ARN de VGF coincide con más accesibilidad en un intervalo que contiene VGF.** La diferencia media ajustada es de 11,91 puntos porcentuales, con intervalo del 95 % de 8,01 a 15,70 y dirección positiva en 34 de 38 personas. La relación aparece también con patología baja o ausente. El intervalo mide 12.466 bases y contiene elementos de otros genes. Este resultado merece una comprobación con una ventana más estrecha.

En los 19.931 núcleos sin lectura de SST ni de VGF no cabe concluir que ambos mecanismos estén apagados. Al comparar estratos estrechos, 19.891 dobles ausencias ya se esperarían por las tasas marginales de detección. La diferencia es pequeña y la comparación tiene poco margen para detectar coincidencias en muchos estratos. El dato tampoco demuestra que las células estén funcionalmente recuperables.

[Plan fijado](R75_SST_TODOS.md) · [Estudio anterior de 249 parejas](R75_SEATTLE.md) · [Tabla principal](../../tables/reversion19/res/r75_sst_principal.tsv) · [Análisis de los dobles ceros](../../tables/reversion19/res/r75_sst_ceros.tsv)

## Población y controles de enlace

Se parte de núcleos etiquetados como Sst. Esta clasificación tiene su propia selección. No permite contar las células que murieron ni las que hayan cambiado de identidad y dejado de clasificarse como Sst. De 231.107 núcleos con ARN se enlazaron 45.982 con cromatina. Se mantuvieron los filtros de 4.000 a 35.000 UMI de ARN, al menos 1.500 genes y al menos 5.000 fragmentos de cromatina. Quedaron **27.746 núcleos de 51 personas**, 19 subtipos y siete regiones. Todos proceden de 10x Multiome. El conjunto de accesibilidad no incluye temporal inferior. Su estado permanece sin controlar directamente en esta comparación.

Las siete matrices regionales coinciden con la subclase en la identidad de muestra, persona, zona, recuento de fragmentos y estado de inclusión. Los 498 registros vistos antes se verificaron contra el primer análisis sin contarlos dos veces. El campo publicado con el número de picos detectados coincide 27.746 veces con el cálculo en el catálogo de la subclase y 0 veces con el del catálogo regional en estas mismas filas. Se emplea el recuento del catálogo correspondiente y se comprueba la sensibilidad al recuento regional calculado directamente.

| Región | Núcleos | Personas | Núcleos usados también en el análisis anterior |
|---|---:|---:|---:|
| Temporal medio, MTG | 3.538 | 27 | 66 |
| Frontal dorsolateral, DFC | 3.828 | 21 | 38 |
| Giro angular, AnG | 5.790 | 43 | 56 |
| Visual primaria, V1C | 1.914 | 20 | 24 |
| Frontoinsular, FI | 7.147 | 41 | 160 |
| Hipocampo, HIP | 1.245 | 39 | 42 |
| Entorrinal lateral, LEC | 4.284 | 34 | 112 |

Las personas contribuyen a varias regiones. No se suman los recuentos de personas. Dieciséis núcleos de MTG tienen un componente marcado como fallido. Retirarlos no modifica el resultado principal. Zonas y cotejo (`r75_sst_nucleos_zonas.tsv`) · Soporte por persona (`r75_sst_soporte.tsv`)

## Lo observado antes de ajustar

| ARN detectable | Núcleos | Con pico SST de 535 bases | Con señal en flancos de SST | Con pico VGF de 12.466 bases |
|---|---:|---:|---:|---:|
| Ambos | 873 | 248 | 469 | 760 |
| Solo SST | 6.618 | 1.714 | 3.237 | 3.670 |
| Solo VGF | 324 | 76 | 139 | 264 |
| Ninguno | 19.931 | 4.088 | 8.414 | 9.960 |
| Total | 27.746 | 6.126 | 12.259 | 14.654 |

En todos los núcleos el tramo central de SST de 535 bases tiene un recuento menor o igual al del intervalo de 8.434 bases. Los flancos significan que el segundo recuento supera al primero. Un mismo núcleo puede contribuir a las dos columnas. No se localiza el corte exacto de la enzima. En VGF el catálogo regional es todavía más ancho, 16.076 bases. Todas las cifras crudas (`r75_sst_nucleos.tsv`)

## Diferencias de detección de cromatina dentro de cada persona

Para cada donante, comparar núcleos de igual subtipo y zona. Incluir simultáneamente la presencia de ARN de SST y de VGF, el logaritmo de la cantidad de ARN y variedad de genes tras excluir ambos, los fragmentos de cromatina y la cantidad total de picos. La estimación lineal se expresa en puntos porcentuales. Cada persona aporta el mismo peso. Tres personas tienen menos de 30 núcleos y diez tienen menos de tres positivos o negativos para al menos un marcador. Quedan 25.717 núcleos de 38 personas. Se comprobó la equivalencia del ajuste por centrado con un modelo de interceptos explícitos en un ejemplo de control. Los intervalos son por remuestreo de personas. Prueba bilateral por inversión de signo, con ajuste de Holm para las seis asociaciones en el análisis total.

| ARN | Intervalo de cromatina | Diferencia en puntos | IC del 95 % | p ajustada |
|---|---|---:|---:|---:|
| SST | SST central | +0,65 | −0,72 a +2,05 | 0,877 |
| SST | Flancos SST | +3,21 | +0,68 a +5,93 | 0,111 |
| SST | VGF | +2,87 | +0,43 a +5,49 | 0,116 |
| VGF | SST central | +2,97 | −2,17 a +8,48 | 0,877 |
| VGF | Flancos SST | −1,15 | −6,51 a +4,05 | 0,877 |
| VGF | VGF | **+11,91** | **+8,01 a +15,70** | **0,00006** |

La asociación del ARN de VGF con el intervalo de VGF supera en 9,05 puntos a la del ARN de SST con ese intervalo. La p ajustada entre tres contrastes de especificidad es 0,00342. La diferencia entre la señal central de SST y los flancos para ARN de SST no es concluyente. En los 26 donantes de patología intermedia o alta la asociación entre ARN y cromatina de VGF es de +10,09 puntos. En los 12 de patología baja o ausente es de +15,86. No se ha demostrado una diferencia entre esas dos estimaciones. Los grupos se refieren a neuropatología, no a memoria conservada.

### Cuánto depende de los controles

* Retirar los 498 registros ya vistos da +11,11 puntos en las 38 personas que conservan soporte. Excluir una región cada vez produce medias entre +10,84 y +15,43 puntos. Cuando se analiza cada región por separado hay de 5 a 24 personas con suficiente variación. El signo medio es positivo en las siete, con incertidumbre amplia en varias. [Sensibilidades](../../tables/reversion19/res/r75_sst_sensibilidad.tsv)
* El ajuste agrupado en estratos en los que cambia al menos un marcador usa 21.643 núcleos de 50 personas, con errores agrupados por donante. Da +13,31 puntos, de +10,93 a +15,70. El modelo sin covariables técnicas da +16,68. Los resultados incluyen ponderaciones distintas del principal. [Modelo agrupado](../../tables/reversion19/res/r75_sst_agrupado.tsv)
* La asociación con el ARN de VGF es mayor para su propio intervalo que para los otros 29 examinados. Supera a la media de otros 28, excluyendo VGF y SST, en 11,24 puntos. La ventaja sobre la media de cinco intervalos con frecuencia de detección parecida es de 12,91. Los controles no son una muestra aleatoria del genoma. Panel (`r75_sst_panel.tsv`) · [Contrastes](../../tables/reversion19/res/r75_sst_especificidad.tsv)
* Al comparar la parte de 12.466 bases con el margen adicional que cubre el catálogo regional, la diferencia es de 6,79 puntos, p ajustada 0,125. Sigue sin localizarse el mecanismo dentro del intervalo. Es una comparación formulada al conocer el resultado. [Margen](../../tables/reversion19/res/r75_sst_margen_VGF.tsv)
* Al retener aleatoriamente el 25 % de las lecturas de los dos genes y dejar todo lo demás fijo, las 150 repeticiones mantienen un signo positivo. La media es +11,91 en unas 27 personas que todavía cumplen criterios, frente a +13,21 en esas mismas personas sin pérdida artificial. Disminuye el soporte y cambia su composición. No es una simulación de muerte celular ni del deterioro de toda la muestra. Submuestreo (`r75_sst_submuestreo.tsv`) · [Recuentos](../../tables/reversion19/res/r75_sst_retencion.tsv)

## Qué significa que no aparezcan las dos lecturas

Bajo independencia dentro de un estrato con n núcleos, de los que S y V presentan sus respectivos ARN, la cantidad esperada sin ninguno es `(n−S)·(n−V)/n`. La diferencia respecto a lo observado es algebraicamente idéntica al exceso de dobles positivos. No permite decidir si el mecanismo actúa sobre los dobles negativos o sobre los positivos.

| Información que se exige compartir | Ausencias esperadas | Ausencias observadas | Exceso medio por persona en puntos | Núcleos en estratos que permiten contraste |
|---|---:|---:|---:|---:|
| Persona | 19.566,0 | 19.931 | 1,004 | 27.237 |
| También región y subtipo | 19.735,7 | 19.931 | 0,555 | 7.731 |
| También profundidad de ARN | 19.858,8 | 19.931 | 0,169 | 1.857 |
| También número de genes | 19.891,0 | 19.931 | 0,084 | 1.031 |

Se separan profundidad y riqueza en intervalos de 0,10 y 0,07 log10, excluidos los dos genes. Los estratos que carecen de variación en alguno de los dos ARN reproducen por definición lo observado. En el último modelo solo 226 de 16.054 estratos permiten contraste. La reducción del exceso refleja **tanto el ajuste como la pérdida de pares informativos**. Por eso sería incorrecto decir que la técnica explica el 99,8 % de los dobles negativos. Tampoco se pueden etiquetar 40 núcleos como biológicamente especiales.

En el último modelo el exceso medio es 0,084 puntos, de 0,027 a 0,141, p ajustada entre siete agrupaciones de 0,00886. Da 0,084 en patología intermedia o alta y 0,085 en baja o ausente, sin prueba de especificidad para enfermedad. La correlación residual agrupada de SST y VGF ocupa el puesto 14 de 1.035 pares de 46 marcadores. Por exceso en puntos porcentuales ocupa el 107. Por tanto el rango depende de la escala. Comparadores (`r75_sst_ceros_fondo.tsv`) · 50 pares de frecuencia próxima (`r75_sst_ceros_vecinos.tsv`)

## Implicación para la hipótesis de recuperación

En futuros análisis distinguiría tres variables que aquí no se pueden sustituir entre sí. La primera es si cerca del gen se detecta cromatina accesible. La segunda es si se detecta su ARN. La tercera es si la terminación fabrica, procesa y libera un péptido que cambia el funcionamiento de la red. Solo se miden aquí las dos primeras, en una autopsia. No se ha observado que una misma neurona recupere su función con el tiempo.

El [contraste prefrontal independiente](R84_LOCALIZAR.md) fija una ventana de 1.093 bases publicada por [Catching y colaboradores](https://doi.org/10.1016/j.celrep.2026.117110). Su tabla S3 ya informa de una asociación con edad. Lo que se busca ahora es una relación dentro de las interneuronas Sst medidas a la vez por las dos técnicas.

[Cruce de matrices](../../code/reversion19/r75_sst_todos.py) · [Análisis principal](../../code/reversion19/r75_sst_medir.py) · [Panel](../../code/reversion19/r75_sst_panel.py) · [Dobles ausencias](../../code/reversion19/r75_sst_ceros.py)

Seattle Alzheimer's Disease Brain Cell Atlas (SEA-AD) was accessed on 21 December 2026 from [the AWS Open Data registry](https://registry.opendata.aws/allen-sea-ad-atlas/). [Datos del Allen Institute](https://brain-map.org/consortia/sea-ad/our-data) y [condiciones de uso](https://alleninstitute.org/legal/terms-use/). Análisis independiente de observaciones posmortem. Los registros individuales se conservan solo en local.
