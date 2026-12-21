[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Cuando se pasa del promedio de una persona al interior de sus neuronas

**La principal predicción celular sobre Pvalb y Vip falla con el emparejamiento previsto. La señal que merece seguimiento se concentra en Sst y depende de cómo se iguala la lectura de ARN.** Una explicación compatible con los datos es que buena parte del contraste agregado provenga de una condición compartida por varias clases de neuronas de la misma muestra. No sabemos si esa condición es biológica, técnica o ambas cosas.

Se analizaron 1.167.641 núcleos de los objetos de ARN de [SEA-AD](https://registry.opendata.aws/allen-sea-ad-atlas/). Hay 231.107 de clase Sst, 380.881 Pvalb, 379.898 Vip y 175.755 Lamp5. Las matrices abarcan diez regiones. Para cada prueba se conservaron por separado la región, la técnica y la persona, excluyendo 3.164 registros señalados por el atlas como fallos del componente. Los controles que disponían de un agregado previo sumaron 472.355 comparaciones entre cuentas por gen y muestra, sin diferencias. Estas cifras no representan participantes independientes. El atlas aporta hasta 84 donantes antes de los filtros de cada análisis.

| Lectura | Sst | Pvalb | Vip | Lamp5 |
|---|---|---|---|---|
| Censo | ARN (`r84_sea_umi_Sst.tsv`) | ARN (`r84_sea_umi_Pvalb.tsv`) | ARN (`r84_sea_umi_Vip.tsv`) | ARN (`r84_sea_umi_Lamp5.tsv`) |
| Comprobaciones | Sumas (`r84_sea_verifica_Sst.tsv`) | Sumas (`r84_sea_verifica_Pvalb.tsv`) | Sumas (`r84_sea_verifica_Vip.tsv`) | Sumas (`r84_sea_verifica_Lamp5.tsv`) |
| Emparejamiento | Datos (`r84_sea_dentro_Sst.tsv`) | Datos (`r84_sea_dentro_Pvalb.tsv`) | Datos (`r84_sea_dentro_Vip.tsv`) | Datos (`r84_sea_dentro_Lamp5.tsv`) |
| Lectura a profundidad fija | Datos (`r84_sea_igualada_Sst.tsv`) | Datos (`r84_sea_igualada_Pvalb.tsv`) | Datos (`r84_sea_igualada_Vip.tsv`) | Datos (`r84_sea_igualada_Lamp5.tsv`) |

## La relación agregada

En temporal medio, tras restar el promedio de 100 genes de referencia de longitud y abundancia parecidas a cada uno y ajustar por calidad, edad, sexo y lesiones, la correlación parcial de RUNX2 y VGF en Pvalb es −0,652 en 79 personas. Si además se ajusta por lo que hacen ambos genes en las otras tres clases, queda en −0,287 y pierde precisión. En frontal pasa de −0,575 a −0,261. Descontar una señal compartida puede eliminar una parte biológica real. El contraste sirve para preguntar cuánto es exclusivo de Pvalb.

Se calculó además, en las mismas personas y con ajuste común, la correlación en Pvalb menos la de Vip. La diferencia fue −0,854 en temporal medio, −0,880 en frontal, −1,058 en temporal inferior y −0,943 en temporal superior. Las cuatro pasaron la corrección por 40 contrastes. Cada correlación está acotada entre −1 y 1, su diferencia entre −2 y 2. Las personas se repiten entre regiones.

Esto amplía una observación anterior de [Catching y colaboradores](https://doi.org/10.1016/j.celrep.2026.117110) sobre RUNX2 y VGF en corteza prefrontal. El vínculo general ya se conocía. No hemos verificado una prioridad de descubrimiento para las comparaciones de subclases.

[Plan agregado](R84_RUNX2.md) · [Controles](R84_ESPECIFICIDAD.md) · Genes de comparación (`r84_sea_control_efectos.tsv`) · Señal compartida (`r84_sea_cruce_compartidas.tsv`) · Diferencias entre clases (`r84_sea_cruce_diferencias.tsv`).

## La prueba dentro de una neurona

Se comparó qué proporción de núcleos tiene RUNX2 detectable entre los que tienen ARN de VGF y los que no. Se exigió la misma persona, región, técnica, lote y subtipo fino, con intervalos estrechos de cantidad de ARN y variedad de genes, excluidos los dos marcadores. Las diferencias se ponderan por los positivos para VGF y los intervalos remuestrean personas. Todos los valores siguientes son puntos porcentuales.

| Contraste | Temporal medio | Frontal |
|---|---:|---:|
| Pvalb | −0,03 | −0,47 |
| Vip | −0,06 | −0,49 |
| Pvalb menos Vip en las personas comunes | −0,008 | +0,014 |
| Sst | −7,15 | −8,11 |
| Lamp5 | −2,04 | −1,79 |

El contraste principal era Pvalb en temporal medio. Entre 1.630 núcleos con VGF que pudieron emparejarse, la detección de RUNX2 fue del 96,01 % frente al 96,04 % de sus controles. Con una tasa tan alta es difícil detectar una subida adicional. La diferencia entre Pvalb y Vip en personas comunes tuvo un intervalo de −2,10 a +2,32 puntos en temporal medio y de −1,22 a +1,30 en frontal. Se usan subconjuntos distintos en los contrastes por pareja y por clase.

La única de las diez pruebas que pasa Holm es **Sst en frontal**. El 47,28 % frente al 55,39 % da una diferencia de −8,11 puntos, intervalo de −11,46 a −4,68 y p ajustada de 0,0004. En temporal medio el intervalo va de −12,19 a −2,41, pero la p ajustada es 0,0522. En esos dos territorios se emparejan solo 1.178 de 3.233 y 836 de 2.692 núcleos con VGF, respectivamente.

La selección importa. En Sst frontal la diferencia era **+1,13** al igualar solo persona, subtipo y lote dentro de región y técnica. Al conservar únicamente los positivos que admiten un emparejamiento estrecho, pero compararlos todavía con controles amplios, se obtiene **−3,14**. Al restringir también los controles se llega a **−8,11**. Por eso se hizo una segunda prueba.

[Decisiones](R84_NUCLEOS.md) · Diez pruebas (`r84_sea_dentro_contrastes.tsv`) · Selección y ajuste (`r84_sea_estratos_Sst.tsv`) · Extensión (`r84_sea_dentro_extendido.tsv`).

## Una lectura de 4.000 moléculas por núcleo

Se calculó la probabilidad que se obtendría al leer sin reemplazo 4.000 moléculas observadas de cada núcleo que aporta al menos esa cantidad. Una UMI es una etiqueta que permite contar moléculas capturadas. Al conocer los recuentos se puede calcular la probabilidad exacta de detección conjunta. Esto mantiene la profundidad analizada pero no iguala la calidad de las muestras.

Al encontrar VGF se pregunta por RUNX2 en el mismo núcleo o en otro al azar de la misma persona, subtipo fino, lote, técnica y región. El otro podría tener también VGF. Esta diferencia tiene otra escala que la comparación con negativos. En Sst da lo siguiente.

| Región | Personas con peso | Mismo núcleo | Otro núcleo | Diferencia en puntos | IC del 95 % | p ajustada en 104 |
|---|---:|---:|---:|---:|---:|---:|
| Temporal medio | 76 | 13,97 % | 15,96 % | −1,99 | −3,54 a −1,13 | 0,0010 |
| Frontal | 78 | 18,25 % | 21,24 % | −2,99 | −4,16 a −2,00 | 0,0010 |
| Temporal inferior | 40 | 13,44 % | 17,46 % | −4,02 | −5,58 a −2,42 | 0,0119 |
| Temporal superior | 41 | 15,85 % | 18,42 % | −2,57 | −4,56 a −1,38 | 0,193 |

La diferencia en temporal inferior equivale a un 23,0 % menos de detecciones en términos relativos. Al medir en cambio el número de moléculas por 10.000, la disminución relativa fue del 28,8 %. En esa región ninguno de los 100 genes que sustituyeron a RUNX2 y ninguno de los 100 que sustituyeron a VGF alcanzó una disminución relativa tan grande en esas dos medidas. Son controles de longitud y abundancia, seleccionados en el mismo atlas. La posición entre ellos no da una probabilidad de descubrimiento.

En temporal inferior aparecen también otras diferencias en Sst cuando se detecta VGF. Con el mismo cálculo de 4.000 moléculas, SST sube 13,81 puntos, SCG2 sube 4,27 y GAD2 sube 3,91. GAD1 cambia −0,24 puntos y RPH3A +0,21. Son contrastes descriptivos elegidos tras ver el panel. No se midió el contenido de vesículas, la liberación de péptidos ni la transmisión GABAérgica. Los objetos públicos de cromatina por subclase que se están cruzando con este análisis no incluyen temporal inferior ni superior.

[Plan](R84_PROFUNDIDAD.md) · Familias de ocho (`r84_sea_igualada_principal.tsv`) · Las 104 estimaciones (`r84_sea_igualada_zonas.tsv`) · Controles en Sst (`r84_sea_4k_posicion_Sst.tsv`) · Otros genes (`r84_sea_4k_actividad_Sst.tsv`).

## Qué resiste las pruebas adicionales

En un análisis elegido después de los anteriores se compararon las seis parejas de tipos neuronales en las mismas personas. Para Sst menos Vip la diferencia a 4.000 moléculas es −3,22 puntos en frontal y −4,02 en temporal inferior, con p ajustadas inferiores a 0,001 entre las 72 comparaciones. Para Pvalb menos Vip hay diferencias de −2,35 puntos en temporal medio y −2,01 en frontal. Estas dos últimas pasan la corrección por 24, pero no la de 72 en puntos. La de temporal medio sí pasa la de 72 en el logaritmo del cociente de detección. La escala y el tipo de comparación importan.

Se repitió la lectura de 4.000 moléculas exigiendo además intervalos estrechos tanto de cantidad como de diversidad de ARN. En temporal inferior se conservan 7.914 de 14.079 núcleos comparables de Sst y la diferencia baja de −4,02 a −2,41 puntos. En temporal medio y frontal cambia a −3,11 y −3,37. Ninguna de estas tres versiones estrictas supera la corrección por los 96 ajustes de sensibilidad. En Pvalb temporal medio queda en −0,69, con intervalo de −2,43 a +1,13.

Por último, con el mismo conjunto de núcleos que admiten 8.000 moléculas, al pasar de leer 2.000 a 8.000 la diferencia en Sst aumenta en magnitud. En temporal inferior pasa de −2,26 a −5,17 puntos. La tasa factorial, que usa todos los recuentos, permanece idéntica por construcción. Lo que cambia es la probabilidad de detectar la molécula. Conviene evitar comparar porcentajes entre tecnologías sin controlar este efecto.

[Decisiones de la extensión](R84_DIFERENCIA.md) · Diferencias entre clases (`r84_sea_diferencia_pares.tsv`) · Mismo soporte (`r84_sea_diferencia_profundidad.tsv`) · Cambio de profundidad (`r84_sea_diferencia_saturacion.tsv`).

## ¿Aporta información sobre el deterioro?

Con el umbral previsto de tres detecciones esperadas por persona, siete de ocho combinaciones de clase y región admiten el modelo clínico. Ninguna supera la corrección. La más cercana es Sst frontal con 41 personas y p ajustada de 0,453. La estimación deja de sugerir esa dirección con claridad al exigir más cobertura. Los índices agregados tampoco mejoraron la predicción de memoria al dejar una persona fuera.

El resultado en temporal inferior sirve para priorizar una comparación molecular con tejidos externos. No establece un umbral de recuperación. Para comprobar una acción directa se necesitaría, como mínimo, separar expresión de RUNX2 de actividad de su proteína, localizar la relación con cromatina en las mismas células y medir cambios funcionales en el tiempo. Una autopsia no permite inferir si un cambio es reversible ni cómo respondería una persona a un tratamiento.

[Análisis clínico completo](R84_MEMORIA_RESULTADOS.md) · Estimaciones por núcleo agregadas por persona (`r84_sea_cognicion_nucleos.tsv`) · [Plan de la comprobación prefrontal](R84_LOCALIZAR.md).
