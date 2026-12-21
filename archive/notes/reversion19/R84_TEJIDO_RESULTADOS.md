[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Del marcador genético a la trayectoria cognitiva en dos bancos de tejido

21 de diciembre de 2026. **No se ha encontrado un gen o un perfil de expresión en interneuronas PVALB cuya relación con la pendiente cognitiva se repita con suficiente solidez en Seattle y Chicago.** El resultado más informativo es la distancia entre lo que se observa al medir proteínas del tejido completo y lo que se consigue reproducir con ARN nuclear de un tipo celular concreto.

[Protocolo de tejido](R84_TEJIDO.md) · [Plan de perfiles](R84_PERFIL.md) · [Resultados genéticos](R84_GENETICA_RESULTADOS.md)

## 1. Empezar por las variantes y comprobar qué ocurre en las células

De las 484 líneas del suplemento de [Dumitrescu](https://pmc.ncbi.nlm.nih.gov/articles/PMC7447518/), la comparación por posición y alelos da 27 coincidencias con las tablas de expresión principales de [SingleBrain](https://www.nature.com/articles/s41588-026-02541-x). En 21 el valor q del análisis de expresión es inferior a 0,05. Representan 13 variantes diferentes y nueve nombres de genes, con repeticiones por clase y muestra. El valor q corresponde a la relación entre variante y ARN. Se estudia aparte la relación con la cognición. Cruces completos (`r84_tejido_coincidencias.tsv`).

En [SEA-AD](https://brain-map.org/consortia/sea-ad/our-data), la comparación principal usa temporal medio de participantes de ACT con lesiones intermedias o altas y al menos 20 núcleos del tipo en cuestión. Una persona aporta una observación. Se contrastan rangos de expresión con la trayectoria cognitiva global, ajustando por edad, sexo, escolaridad, Braak, CERAD, otras lesiones, tau, amiloide regional, integridad de ARN y profundidad. Se exige cobertura suficiente antes de interpretar el gen. La estimación robusta de incertidumbre usa HC3. Como control de reconstrucción se recuperaron los 19.366 resultados clásicos de la clase excitatoria L2/3 IT calculados con anterioridad.

| Gen | Clase de Seattle | Personas | Correlación parcial | p con error robusto |
|---|---|---:|---:|---:|
| FMNL3 | Pvalb | 47 | −0,042 | 0,852 |
| CEP170 | Sncg | 43 | −0,224 | 0,240 |
| VGF | Pvalb | 47 | 0,170 | 0,382 |
| SCG2 | Pvalb | 47 | 0,139 | 0,480 |
| RUNX2 | Pvalb | 47 | 0,016 | 0,932 |
| NRN1 | Pvalb | 47 | −0,035 | 0,865 |

En Chicago se conservaron los nombres de los grupos de las [tablas de Broad](https://personal.broadinstitute.org/cboix/multiregion/DEGs/CR_DEGs/README.txt). Las familias de archivos de 427 y 48 personas provienen de muestras relacionadas. Una etiqueta de grupo que no identifica Sncg no se ha usado como sustituto. Los datos de los [trabajos de Mathys y colaboradores](https://pmc.ncbi.nlm.nih.gov/articles/PMC10601493/) pueden incluir donantes de otros análisis de ROSMAP. En PVALB, FMNL3 cumple el filtro de cobertura en solo uno de los tres grupos considerados.

En el contraste proteico previo de las áreas BA6 y BA37 de [Chicago](../neuronas17/chicago/LEEME.md), FMNL3 y CEP170 no presentan una diferencia convincente. En cambio, VGF y NRN1 se asocian en sentido positivo en ambas áreas. Los valores p para VGF son 0,0018 y 0,00056. Las proteínas proceden de tejido que reúne varias clases de células, y pueden reflejar número de contactos, transporte, procesamiento y otros fenómenos que el ARN nuclear no capta. Series de Seattle (`r84_tejido_serie.tsv`) · [Contraste resumido](../../tables/reversion19/res/r84_tejido_objetivos.tsv) · Resultados proteicos y regiones genéticas (`r84_vec_gen_2_proteinas.tsv`).

## 2. Quitar el filtro genético y buscar en todos los genes

En Pvalb había 19.111 genes medibles en Seattle, 14.725 en el resumen de Chicago y **11.665 comparables**. Se exigió el mismo sentido en Seattle y al menos dos de tres grupos de Chicago, excluyendo el grupo separado de células en candelabro. La comparación penaliza el examen de ambos sentidos, exige apoyo en cada parte de la prueba e incluye las ausencias con p igual a uno en la corrección.

Hay 5.270 concordancias de sentido bajo estos criterios. La mejor p conjunta robusta es 0,0482 para DCPS. Holm y Benjamini–Hochberg dan un mínimo de 1. Seleccionar solo el primero después de la búsqueda daría una impresión engañosa. [Censo](../../tables/reversion19/res/r84_tejido_cotejo.tsv) · Tabla de genes (`r84_tejido_pvalb.tsv`) · [Cobertura por clase](../../tables/reversion19/res/r84_tejido_resumen_seattle.tsv).

## 3. Probar si muchos cambios débiles apuntan en una misma dirección

En Chicago se fijó un peso por gen a partir de los tres grupos PVALB sin utilizar Seattle. Con las exigencias adicionales para el perfil quedan 7.461 genes. En Seattle se comparó la dirección del perfil con la asociación de esos mismos genes con el cambio cognitivo. Las 99.999 permutaciones son de residuos de personas, conservando juntos los genes. La comparación estima la compatibilidad con el azar después de los ajustes. Las 7.461 mediciones moleculares comparten sujetos.

| Seattle frente al perfil de Chicago | Personas | Genes | Similitud de perfiles | p por permutación |
|---|---:|---:|---:|---:|
| Trayectoria global, lesiones intermedias o altas | 47 | 7.461 | 0,0096 | 0,964 |
| Excluyendo núcleos con fallo | 46 | 7.462 | 0,0067 | 0,975 |
| Trayectoria de memoria | 47 | 7.461 | 0,1353 | 0,507 |
| Ajuste adicional por volumen del temporal inferior | 43 | 7.461 | −0,0560 | 0,782 |
| ACT sin restringir por lesiones | 67 | 7.461 | 0,1022 | 0,604 |

Al retirar a una persona cada vez, el perfil principal va de −0,075 a 0,095. La proyección de la expresión de cada persona sobre los pesos externos da r = 0,0084 y p = 0,968. Ninguna de las 156 comparaciones de perfiles entre clases supera la corrección. [Cruces](../../tables/reversion19/res/r84_perfil_cruce.tsv) · [Sensibilidad](../../tables/reversion19/res/r84_perfil_sensibilidad.tsv) · [Influencia de una persona](../../tables/reversion19/res/r84_perfil_influencia.tsv) · [Comparación directa con otras interneuronas](../../tables/reversion19/res/r84_perfil_diferencia.tsv).

## Interpretación

La expresión en tejido recogido al final de la vida y el cambio cognitivo de años anteriores están separados en el tiempo. Los dos bancos usan medidas clínicas y regiones distintas. Seleccionar por neuropatología, analizar núcleos recuperados y ajustar por el estado anatómico puede ocultar un proceso que opere a través de la supervivencia de las propias células. El número de personas y la precisión limitan la detección de efectos pequeños. Tampoco se pueden sumar ACT y ROSMAP de nuevo como confirmaciones independientes del descubrimiento genético.

Por ahora descartaría usar este perfil para decidir una diana o para predecir la evolución de alguien. Mantendría como pregunta si la señal más fuerte reside en la proteína liberada o el contacto sináptico. Eso requeriría comparar ARN, proteína y función en muestras emparejadas. Código de [tejido](../../code/reversion19/r84_tejido.py) y [permutaciones](../../code/reversion19/r84_perfil.py).
