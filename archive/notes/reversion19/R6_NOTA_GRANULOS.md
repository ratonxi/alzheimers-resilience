[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Qué cambia en las interneuronas y qué se relaciona con conservar la cognición

**20 de diciembre de 2026 · Respuesta a la segunda revisión de la Ronda 6 · Estudio exploratorio con datos humanos**

La pista más consistente que encuentro es una **diferencia entre dos grupos de transcritos de la misma clase de neuronas**. En diez series de tejido humano, con más enfermedad, las interneuronas de somatostatina muestran menos señal de tres precursores de péptidos respecto a cinco referencias sinápticas, al compararlas con las neuronas excitadoras de capas 2 y 3 de la misma persona. La diferencia se aprecia también en Seattle al analizar carga de tau. No predice de forma clara la evolución de la memoria después de incluir en el modelo el volumen cortical y el temporal inferior.

Al mirar proteínas aparece una separación importante. **VGF y las dos secretograninas van en sentidos distintos en las comparaciones de estado clínico.** Tiene más interés estudiar el destino de cada precursor y sus fragmentos que dar por buena una única medida de «secreción». En los datos disponibles no sabemos cuántos péptidos se liberan, si el GABA llega a la neurona de destino ni si la conexión se puede reparar. Las observaciones tampoco permiten justificar cambios de tratamiento.

## 1. Qué he medido

| Medida | Cálculo por persona | Pregunta |
|---|---|---|
| G | Media de log₂ de VGF, SCG2, SCG3 menos media de log₂ de SYP, SYN1, SYT1, SNAP25, STXBP1 | ¿Cambian igual los precursores de péptidos y las referencias sinápticas? |
| S | Media de log₂ de SCG2 y SCG3 menos las cinco referencias | ¿Qué queda sin VGF? |
| V | Log₂ de VGF menos media de log₂ de SCG2 y SCG3 | ¿Se separa VGF de las dos secretograninas? |
| Sst − L2/3 | Valor de la medida en Sst menos el de las excitadoras de la misma persona | ¿Hay una diferencia entre tipos, más allá de un cambio común al tejido? |

Se cumple exactamente **G = S + V/3**. Los dos últimos componentes ayudan a interpretar G. En ARN se suman recuentos por clase y donante con media lectura adicional por gen antes del logaritmo. El tamaño total de biblioteca se cancela al restar las medias. Se incluyen controles de profundidad de las dos clases. Un descenso del 40 % indica que la razón entre clases se multiplica por 0,60. No permite contar neuronas, gránulos ni sinapsis que se hayan perdido. SYP y los demás marcadores de referencia pueden participar en funciones compartidas entre vías de secreción.

La asociación de alteraciones en los neuropéptidos y la familia de las graninas con el alzhéimer ya se ha descrito en [ARN de la corteza entorrinal](https://doi.org/10.1002/alz.12979), [fragmentos en sinaptosomas](https://pmc.ncbi.nlm.nih.gov/articles/PMC9264367/) y [péptidos asociados a resiliencia](https://pmc.ncbi.nlm.nih.gov/articles/PMC10966065/). La aportación concreta que propongo contrastar es la comparación entre tipos dentro de la persona en las diez series, junto con la separación de S y V. No he establecido prioridad científica.

## 2. Diez series, con posibles coincidencias de procedencia

Las cifras son pendientes transformadas de G en Sst menos L2/3. Las dos primeras estiman el recorrido de Braak 0 a VI. El resto usa el contraste entre grupos de cada estudio. Los intervalos son individuales del 95 % con errores HC3. Incluyen la incertidumbre de la regresión bajo sus supuestos y no la elección de genes.

| Serie y fuente | Material y contraste | n | Ocho genes detectados en ambas clases | Cambio | Intervalo del 95 % |
|---|---|---:|---:|---:|---:|
| [GSE263468](https://doi.org/10.1038/s41467-026-68920-4) | Tres áreas, Braak | 44 | 33 | −47,8 % | −73,5 a +2,8 % |
| [GSE147528](https://pmc.ncbi.nlm.nih.gov/articles/PMC7854528/) | Entorrinal, Braak | 7 | 6 | −43,7 % | −99,8 a +15.352 % |
| [GSE129308](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE129308) | Frontal, somas de la preparación MAP2 de casos frente a controles | 16 | 16 | −29,0 % | −46,0 a −6,6 % |
| [GSE157827](https://pmc.ncbi.nlm.nih.gov/articles/PMC7568283/) | Prefrontal, alzhéimer frente a control | 19 | 12 | −52,4 % | −72,3 a −18,0 % |
| [GSE188545](https://pmc.ncbi.nlm.nih.gov/articles/PMC13631387/) | Temporal medio, alzhéimer frente a control | 11 | 9 | −61,0 % | −85,7 a +6,5 % |
| [GSE297004](https://pmc.ncbi.nlm.nih.gov/articles/PMC12137956/) | Temporal medio británico, alzhéimer frente a control | 43 | 31 | −42,1 % | −58,9 a −18,5 % |
| [Rexach](https://pmc.ncbi.nlm.nih.gov/articles/PMC12017262/) | Ínsula, alzhéimer frente a control | 16 | 14 | −51,5 % | −72,2 a −15,4 % |
| [GSE243292](https://pmc.ncbi.nlm.nih.gov/articles/PMC7520051/) | Prefrontal, amiloide y tau frente a amiloide sin tau | 13 | 7 | −44,4 % | −72,7 a +13,5 % |
| [GSE272082](https://pmc.ncbi.nlm.nih.gov/articles/PMC12710691/) | Prefrontal, alzhéimer esporádico temprano frente a control | 8 | 6 | −61,0 % | −79,9 a −24,6 % |
| [GSE222494](https://pmc.ncbi.nlm.nih.gov/articles/PMC11156559/) | Frontal, alzhéimer esporádico frente a control | 15 | 11 | −35,4 % | −72,3 a +50,6 % |

**Cinco de los diez intervalos incluyen el cero.** El enorme intervalo entorrinal refleja que hay siete personas, tres grados de libertad residuales y mucha influencia de observaciones individuales. La dirección se mantiene en los diez análisis al retirar a cualquier participante de su estudio y con las 145 observaciones con todos los genes detectados. Ninguno de estos ocho genes se utilizó directamente para asignar el tipo por los siete clasificadores del proyecto. Esto no elimina errores de identidad, efectos indirectos de genes correlacionados ni la posible pérdida selectiva de subtipos.

**Corrección sobre independencia.** La suma de 97 y 95 cuenta participaciones en series. El trabajo GSE263468 comunica ocho muestras reutilizadas de dos estudios, uno de ellos GSE129308. Las series británicas incluyen Bristol. La serie de Rexach comparte procedencias posibles con GSE147528 y GSE243292. Yale, Miami con UTHealth y Antioquia se mantienen por separado. No se ha intentado identificar donantes entre bancos. Hay doce formas de elegir una serie de cada grupo de seis procedencias según este criterio. En las doce se mantiene el resultado, incluso después de quitar otra serie. Agrupando también los distintos centros de la red NIH la dirección persiste.

- Los dos grupos de cinco se usaron para explorar. Con permutaciones de residuos dentro de cada serie, ninguna de las 399.999 reordenaciones por bloque alcanza la observación. Es una calibración aproximada por las covariables, el solapamiento y la selección.
- Probé todas las ternas que resultan de sustituir cada precursor por uno de sus 50 genes más parecidos, sin tocar las referencias. Ninguna de 125.000 alcanza la fuerza de asociación en la selección de seis que menos favorece a cada terna. Otras 2.108 sí logran los diez signos. El resultado depende del criterio. La semejanza de los genes se basa en longitud, abundancia, detección y fracción de ARN empalmado. El ajuste es imperfecto, sobre todo por la elevada dispersión de VGF.
- En la ínsula la estimación de Pick es −55 % y la de alzhéimer −52 %. En corteza motora el contraste de alzhéimer es +3 %. Los tamaños son pequeños. No se establece especificidad para alzhéimer ni diferencia concluyente entre regiones. En el temporal medio británico la asociación con tau se atenúa mucho al ajustar por diagnóstico.

## 3. Seattle permite separar lesión, anatomía y memoria

En [SEA-AD](https://brain-map.org/consortia/sea-ad/our-data) se usó como comparación principal la media por persona del temporal medio y frontal dorsolateral con la misma técnica. Los tres primeros renglones de la tabla son los únicos que superan la corrección por 24 comparaciones. Se estudiaron además los tres cocientes con ovillos en la clase excitadora, con cero de 18 pruebas que superasen la corrección.

| G y desenlace | n | r parcial | p con Holm |
|---|---:|---:|---:|
| Sst − L2/3 con tau regional | 76 | −0,418 | 0,028 |
| Sst − L2/3 con volumen cortical | 72 | +0,369 | 0,032 |
| Pvalb − L2/3 con volumen cortical | 72 | +0,357 | 0,032 |
| Sst − L2/3 con tau en temporal inferior | 40 | −0,050 | 1 |
| Sst − L2/3 con diferencia de tau entre temporal inferior y superior | 39 | +0,287 | 0,824 |
| Sst − L2/3 con trayectoria de memoria ajustada por anatomía y lesiones | 39 | −0,084 | 1 |

La asociación con tau queda en −0,411 al restar la señal esperable por mezcla de subtipos estimada con los demás donantes. También se conserva al ajustar por calidad, otras lesiones, densidad neuronal y al excluir personas muy afectadas. En cambio, entre 19.999 paneles alternativos de ocho genes de propiedades parecidas, el 5,3 % iguala o supera la asociación con tau y el 11,4 % la de volumen. La mayor especificidad frente a los genes de control aparece en las diez series, y es más modesta en Seattle.

La anatomía es una foto post mortem de un hemisferio. Ajustar por volumen puede descontar una parte de un posible mecanismo. Por eso también miré la memoria ajustada por edad, sexo y lesiones sin añadir volumen. En 42 personas sale r +0,184 y p = 0,416. No se ha identificado una asociación robusta con trayectoria de memoria. Las comparaciones entre personas y entre áreas de una misma persona responden preguntas diferentes.

## 4. En las proteínas importa separar las tres moléculas

En esta tabla la dirección se invierte respecto a la tabla de diagnósticos. Un valor positivo indica más señal en el grupo de **mejor estado clínico** entre personas con patología, según la definición de cada estudio. Se trata de tejido mezclado. La tabla de Carlyle es una fracción enriquecida en sinapsis que contiene otros componentes.

| Estudio | n | G | VGF respecto a las cinco referencias | SCG2 y SCG3 respecto a ellas | V, VGF respecto a SCG2 y SCG3 | IC del 95 % de V |
|---|---:|---:|---:|---:|---:|---:|
| [Banner frontal](https://pmc.ncbi.nlm.nih.gov/articles/PMC8825285/) | 130 | −1,1 % | +8,4 % | −5,6 % | +14,8 % | +7,4 a +22,7 % |
| [ROSMAP frontal](https://pmc.ncbi.nlm.nih.gov/articles/PMC8825285/) | 228 | −2,1 % | +7,0 % | −6,3 % | +14,2 % | +6,7 a +22,2 % |
| [Hurst, BA37](https://pmc.ncbi.nlm.nih.gov/articles/PMC10233303/) | 72 | +2,4 % | +13,5 % | −2,8 % | +16,8 % | −1,4 a +38,4 % |
| [Washington, temporal](https://doi.org/10.1038/s41467-023-38376-x) | 29 | +12,1 % | +54,4 % | −4,5 % | +61,7 % | +1,0 a +159,0 % |
| [Carlyle, P2 parietal](https://pmc.ncbi.nlm.nih.gov/articles/PMC8338777/) | 50 | −5,9 % | +14,6 % | −14,7 % | +34,4 % | −0,8 a +82,1 % |

G no supera la corrección en ninguno de los cinco. En V pasan las dos colecciones frontales. El equipo ya había estudiado VGF/SCG2 y la elección de V se hizo después de ver los componentes. Es una confirmación aritmética dentro de datos conocidos. La comparación con P2 de menor carga también da una dirección favorable. No se demuestra una interacción con la cantidad de lesiones (p = 0,894). Las publicaciones sobre Rush pueden compartir personas. No se combinan sus p ni sus tamaños.

Al comparar un caso y un control del mismo lote sin incluirlos al entrenar, V mejora la ordenación frente a VGF solo en 3 de 184 pares netos en Banner, 22 de 256 en ROSMAP, 2 de 59 en BA37, 7 de 62 en P2 y empeora en 1 de 198 en Washington, donde no se usó estratificación por lote. Los pares comparten personas. La diferencia es pequeña en algunos tejidos. En el ARN de ROSMAP, el contraste entre 197 AsymAD y 187 AD con los ocho genes es impreciso para V (p = 0,157) y para G (p = 0,276). El estudio informa de un solapamiento de 168 personas entre sus tablas completas de ARN y proteína.

En los [sinaptosomas de Podvin](https://pmc.ncbi.nlm.nih.gov/articles/PMC9264367/) el cociente de recuentos espectrales V cambia −52,8 % en alzhéimer frente a controles. Las dos mediciones técnicas indican −57,1 y −47,0 %. Hay ocho personas, cuatro en cada grupo. La p exacta bilateral es 2/70 y tras Holm es 0,771. Se observan fragmentos, sensibles a degradación y procesamiento. El dato no permite medir liberación, actividad ni rescate.

## 5. Qué queda de la cadena propuesta por el equipo

En [BA9](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE129308), con ovillos, hay 13 Sst de alta confianza repartidas entre cinco personas. El número no basta para comprobar que la combinación de baja señal de SST, VGF, GAD2 y RSRP1 sea habitual en esas mismas células. En el temporal superior, los tres cocientes de estrés también son menores en la placa que en el tejido distante. Ninguno diferencia claramente placa y ovillo tras corregir nueve contrastes. Al emparejar 319 somas excitadores por lado en la preparación frontal, DDIT3 sube un 275 % y CAP2 un 9 %. Un cociente de CAP2 bajo respecto a DDIT3 no demuestra que falte CAP2. La [segunda lectura](R6_SEGUNDA_LECTURA.md) conserva la reconstrucción desde las intensidades y la corrección de los porcentajes de cromatina.

**La pregunta que ahora pondría en primer lugar es si una interneurona que conserva transmisión rápida de GABA puede haber perdido la respuesta peptidérgica durante la actividad sostenida.** La predicción sería una diferencia entre la inhibición rápida y la señal peptídica en la misma conexión. Si caen juntas con la pérdida de terminales, la explicación por daño sináptico general gana peso. Si se conservan ambas a pesar del cambio de ARN, el índice sería un marcador de estado. Y solo la recuperación de una respuesta previamente alterada en una conexión seguida en el tiempo permitiría hablar de reversibilidad de esa función. Los [resultados con receptores humanos](https://pmc.ncbi.nlm.nih.gov/articles/PMC9925531/) muestran por qué preocupa confundir cantidad y función.

Para el control de componentes investigaría también **RPH3A**, relacionado con la maquinaria sináptica. En la tabla frontal de Banner destaca incluso frente a otras proteínas presinápticas y en el ARN de ROSMAP presenta señal. Sus resultados en otros tejidos son más imprecisos. Este dato tampoco identifica un tratamiento.

## Trazabilidad

Registro de la revisión inicial (`REGISTRO_152.md`) · Controles, hipótesis descartadas y resultados posteriores (`REGISTRO_164.md`) · [Protocolo de la comparación por persona](R6_GRANULOS.md) · [Plan de Seattle](R6_GRAN_SEATTLE.md) · [Orígenes de las series](R6_GRAN_ORIGEN.md) · [Controles por genes](R6_GRAN_ESPECIFICO.md) · [Proteínas](R6_GRAN_PROTEINAS.md) · [Separación de precursores](R6_GRAN_SEPARA.md).

Las decisiones con fecha y huella son locales. Los protocolos distinguen lo que ya se conocía antes de cada cálculo. No constituyen un prerregistro público. Las tablas de cribado contienen muchos resultados negativos, se distribuyen en su totalidad y no incluyen perfiles individuales.
