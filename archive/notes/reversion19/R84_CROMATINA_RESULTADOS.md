[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Qué vemos al medir el ARN y la cromatina en la misma interneurona

**En las cuatro clases de Seattle, la detección de ARN de VGF coincide con más accesibilidad local. La detección de RUNX2 no se acompaña de una disminución reproducible en esa región.** Por tanto, pierde prioridad la explicación sencilla en que RUNX2 reduce la expresión de VGF cerrando todo el intervalo medido. El resultado permite todavía una acción en una parte pequeña, un cambio sin pérdida de accesibilidad o un efecto que depende del momento, del estado de la célula o de la proteína.

## Hasta dónde llega la observación

Se cruzaron núcleo a núcleo los objetos de ARN y cromatina por subclase del [atlas SEA-AD](https://registry.opendata.aws/allen-sea-ad-atlas/). En los 203.874 pares coincide cada uno de los siete campos de control, incluidos región, persona y subtipo. Hay 203.684 sin fallo de componente y **134.497 cumplen además los filtros de calidad**. En cada clase hay 51 personas antes de los requisitos de soporte del modelo. Las mismas personas aportan varias regiones y clases. El [plan de análisis](R84_CROMATINA.md) y el [código](../../code/reversion19/r84_sea_cromatina.py) detallan la selección.

Cada fila siguiente compara núcleos del mismo subtipo de la misma persona, región y técnica, ajustando la profundidad de ambas mediciones. La cifra es el cambio en puntos porcentuales en la probabilidad de detectar la región de VGF por ATAC cuando se detecta el ARN indicado, manteniendo el otro ARN en el ajuste. Los intervalos del 95 % se obtienen por remuestreo de personas. Cada persona tiene el mismo peso. Una región sin señal puede haber quedado sin leer.

| Clase y tabla de enlace | Región medida en bases | Personas | Núcleos en la prueba | VGF e intervalo del 95 % | RUNX2 e intervalo del 95 % |
|---|---:|---:|---:|---:|---:|
| Sst (`r84_sea_atac_Sst.tsv`) | 12.466 | 38 | 25.717 | +12,10 [8,13 a 15,93] | +0,32 [−1,09 a 1,76] |
| Pvalb (`r84_sea_atac_Pvalb.tsv`) | 9.333 | 40 | 38.159 | +19,79 [15,36 a 23,94] | +0,89 [−1,59 a 4,11] |
| Lamp5 (`r84_sea_atac_Lamp5.tsv`) | 3.173 | 13 | 7.601 | +25,15 [13,09 a 37,88] | −0,31 [−2,61 a 1,88] |
| Vip (`r84_sea_atac_Vip.tsv`) | 11.774 | 42 | 44.696 | +13,76 [10,10 a 17,34] | +0,82 [−0,88 a 2,52] |

Los cuatro contrastes de VGF sobreviven al ajuste de Holm por cuatro clases. El mayor valor ajustado es 0,00196 redondeado hacia arriba. Para RUNX2, los cuatro dan 1 tras el ajuste. Cuando se deja fuera el ARN de VGF como covariable, los cambios de RUNX2 son +0,68, +1,83, −0,49 y +0,25 puntos, respectivamente. Resultados por persona, agregados (`r84_sea_epigen_personas.tsv`) · Segunda estimación, con grupos de núcleos y errores por persona (`r84_sea_epigen_agrupado.tsv`).

En cada clase, el cambio correspondiente a VGF supera los de los 50 intervalos externos elegidos por anchura y frecuencia. Para RUNX2, 26 de 50 los igualan o superan en Sst, 13 en Pvalb, 32 en Lamp5 y 7 en Vip. La señal de VGF es clara incluso frente a estos controles. La de RUNX2 es compatible con los valores que dan otras zonas del genoma. Este contraste se limita a estas ventanas. Sst (`r84_sea_epigen_controles_Sst.tsv`) · Pvalb (`r84_sea_epigen_controles_Pvalb.tsv`) · Lamp5 (`r84_sea_epigen_controles_Lamp5.tsv`) · Vip (`r84_sea_epigen_controles_Vip.tsv`).

Se trata de cuatro ventanas distintas. Todas incluyen el inicio de VGF empleado en el análisis. En Lamp5 quedan fuera 410 de las 1.093 bases del pico de la publicación prefrontal. Las otras tres cubren esas 1.093 bases y miles más. Las diferencias de magnitud entre filas no se pueden atribuir solo a biología de las clases. El conjunto de siete regiones incluye el temporal medio y excluye el temporal inferior. La [comprobación en la corteza prefrontal](R84_RESOLUCION.md) usa un intervalo distinto de 500 bases.

## El contraste más engañoso y una pista que conviene conservar

En Pvalb del giro angular (AnG), entre 37 personas con al menos 50 núcleos, el promedio de RUNX2 y la proporción con el pico de VGF dan una **correlación de −0,714**. Se mantiene una asociación inversa con ajustes de calidad y lesiones. El valor de p de esa versión es 0,000167 sin ajustar por comparaciones y 0,0517 tras hacerlo. Al incluir VGF en el ajuste, la correlación parcial se reduce a −0,410. Con un mínimo de 30 núcleos se observan 40 personas y una correlación simple de −0,650.

Al comparar núcleos de Pvalb en el giro angular **dentro de cada una de esas 40 personas**, el cálculo agrupado da −1,13 puntos [−5,36 a +3,10] para detección de RUNX2 y +22,56 [11,61 a 33,50] para la de VGF. Cambian la medida del ARN y la unidad de análisis. Ver una diferencia importante entre personas no permite deducir qué ocurre dentro de una neurona. Habría que comprobar qué papel juegan la mezcla de subtipos, las diferencias de proceso y la cantidad por célula. Datos entre personas (`r84_sea_epigen_entre.tsv`) · Dentro de cada estrato (`r84_sea_epigen_agrupado.tsv`).

Comparé además los grupos de patología de alzhéimer intermedia o alta frente a nula o baja. En Sst la diferencia del coeficiente con VGF es −2,81 puntos [−7,46 a 1,85]. En Vip es −4,65 [−9,22 a −0,08] y queda en 1 tras el ajuste global. Estos datos no establecen que las lesiones desconecten específicamente el proceso en una de las clases.

## Qué añade medir las tres cosas a la vez

En los mismos 25.609 núcleos Sst informativos del modelo agrupado, detectar RUNX2 se asocia a −0,878 puntos de detección de ARN de VGF. Al incluir la región accesible, cambia a −0,884. La diferencia es +0,006 puntos [−0,021 a +0,036]. Con peso uniforme para las 38 personas que cumplen todos los requisitos, el primer coeficiente se reduce a −0,529 y el segundo a −0,551. Las dos maneras de ponderar coinciden en que el cambio al añadir la cromatina es pequeño. La descomposición es una identidad algebraica. No mide la fracción de un proceso biológico que pasa por otro. [Plan y definiciones](R84_TRES_MEDIDAS.md) · Estimación agrupada (`r84_tri_sea_Sst_agrupado.tsv`) · Igual peso por persona (`r84_tri_sea_Sst_igual.tsv`).

Al ampliar la búsqueda a 38 predictores y cuatro clases, RUNX2 en Sst tiene p = 0,000434 para el ARN de VGF y 0,0573 al ajustar los 152 contrastes. **SCG2 ofrece una pista más consistente con esta forma de medir.** Sus asociaciones con la detección de VGF son +2,43 puntos en Sst, +2,89 en Pvalb y +1,58 en Vip, con p ajustadas de 0,0070, 0,0000052 y 0,0013. No se distingue en Lamp5 tras el ajuste. En Pvalb la asociación de SCG2 con el pico es +2,68 puntos y p ajustada de 0,0445 dentro de los 152 contrastes de cromatina. Al reunir las 3.000 pruebas de todas las lecturas y ajustes del panel de Seattle, la de cromatina pasa a 0,586. **Es una pista seleccionada en estos datos.**

En Pvalb, detectar SST coincide con +11,39 puntos de detección de VGF [8,77 a 13,97]. Las etiquetas se asignan con ayuda del ARN. Conviene distinguir las células con una identidad Pvalb clara de las que comparten marcadores y descartar que se hayan leído dos núcleos juntos. FOS y NPTX2 dan también asociaciones considerables en algunas clases. Ninguna de estas medidas nos dice si se libera un péptido o si se puede recuperar la función.

Resultados del panel completo (`r84_tri_sea.tsv`) · [Siguiente comprobación de especificidad e identidad celular](R84_SECRECION.md) · [Estudio de ARN previo](R84_SEATTLE_RESULTADOS.md) · [Análisis de memoria y regiones cerebrales](R84_MEMORIA_RESULTADOS.md).
