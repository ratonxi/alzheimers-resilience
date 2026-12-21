[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Cuando el numerador parece el mismo pero el denominador cambia

**21 de diciembre de 2026 · Comprobación independiente en dos trabajos de Fridén y colaboradores**

Para una intervención sobre neuronas vivas importan al menos dos preguntas. ¿Llega sustancia libre desde la sangre al entorno de la neurona? Si ya está allí, ¿qué concentración libre alcanza dentro de la célula? Al reunir registros públicos encontré una serie de 56 observaciones que puede llevar a confundir las dos preguntas. La repercusión para el proyecto se puede medir.

## Qué ocurrió

La [ficha CHEMBL3537290](https://www.ebi.ac.uk/chembl/api/data/assay/CHEMBL3537290.json) describe concentración libre en cerebro de rata relativa a plasma. Usé la instantánea de ChEMBL 37 y la API. En el [trabajo de 2011](https://doi.org/10.1124/dmd.110.035998), la ecuación 4 y la [tabla 1 de la copia de autor](https://www.researchgate.net/publication/49675365_Measurement_of_Unbound_Drug_Exposure_in_Brain_Modeling_of_pH_Partitioning_Explains_Diverging_Results_between_the_Brain_Slice_and_Brain_Homogenate_Methods) definen un coeficiente de partición **celular**. Su denominador es la concentración libre del líquido intersticial cerebral. La tabla distingue valores observados y predichos.

* Los 56 coeficientes archivados coinciden exactamente con la columna celular observada. Las otras dos columnas numéricas, fracción libre del homogeneizado y volumen de distribución libre en cortes, coinciden en 56 de 56 cada una con [CHEMBL3537288](https://www.ebi.ac.uk/chembl/api/data/assay/CHEMBL3537288.json) y [CHEMBL3537289](https://www.ebi.ac.uk/chembl/api/data/assay/CHEMBL3537289.json). Son 168 coincidencias de 168 campos. Se enlazaron por identificador de registro, se contrastaron los nombres con la tabla y se conservó el orden de esta. Ninguna asignación depende de la magnitud del dato.
* El producto de la fracción y el volumen reproduce los coeficientes con error relativo mediano del 0,83 % y máximo del 3,24 % a partir de las cifras redondeadas. Se aplicó la nota d del artículo a gabapentina y moxalactam, en las que los autores usan una fracción de 1 en la operación. Guardé sin alterar las medidas originales. La concordancia exacta con la columna observada y la comprobación aproximada mediante la ecuación son pruebas distintas.
* En el [estudio de 2009](https://doi.org/10.1021/jm901036q) sí se comparó la exposición libre cerebral con plasma. Los [registros de ese ensayo](https://www.ebi.ac.uk/chembl/api/data/assay/CHEMBL1798466.json) y los anteriores tienen 39 estructuras en común por identificador completo. Las 39 superan el corte numérico de 0,25 en la medida celular. Solo 17 lo hacen en la de cerebro frente a plasma. Si se aplicara a la primera el corte de la segunda, **22 de 39 cambiarían de grupo**. La mediana de la razón entre las dos cifras es 12. Las condiciones experimentales son diferentes. Ese factor no sirve para convertir resultados.

| Ejemplo de control | Interior celular respecto a intersticio | Intersticio respecto a plasma |
|---|---:|---:|
| Paclitaxel | 9,03 | 0,007 |
| Loperamida | 2,95 | 0,007 |
| Metotrexato | 0,61 | 0,006 |

El caso de paclitaxel ilustra la dificultad. El cociente celular es más de mil veces mayor que el otro. El dato de tejido no permite calcular cuánto llega desde la sangre. Para un blanco intracelular, además de la entrada, importa dónde se acumula el compuesto. Una cifra media puede incluir secuestro en compartimentos ácidos. [Revisión sobre exposición libre en el sistema nervioso](https://pmc.ncbi.nlm.nih.gov/articles/PMC9246790/).

## Cuánto cambia lo que hemos calculado

**No encuentro indicios de que estas 56 cifras sean el objetivo de entrenamiento local.** En 509 filas originales hay 48 comparaciones por identidad completa, 49 al usar el compuesto padre y 51 por conectividad. Cero coincidencias entre cifra y sustancia con tolerancia de 10⁻⁷ en las tres comparaciones, y cero también en las 460 estructuras procesadas. Algunos registros de entrenamiento sí coinciden con el estudio de 2009. Solo se puede evaluar la extracción disponible.

**La validación principal de 162 estructuras tampoco incluía este ensayo.** Se basaba en la etiqueta específica K(p,uu,brain). El hallazgo apareció al extender la búsqueda a descripciones de ensayos etiquetados con otras magnitudes. Entre los 103 identificadores de rata inicialmente ajenos a la prueba principal y al entrenamiento, 13 correspondían a este ensayo. Los he retirado de la comparación. Permanecen 90 estructuras de 32 documentos, con AUC 0,635 al corte histórico, 12 falsos descartes de 61 que lo alcanzaban y 14 falsas aceptaciones de 29 que quedaban por debajo. Error mediano de un factor 2,10, frente a 2,00 si se usa la mediana del entrenamiento. En las 88 asociadas a un solo documento, intervalo por remuestreo de documentos para la AUC de 0,466 a 0,828. Es una ampliación exploratoria basada en las descripciones disponibles. Pueden existir más discordancias.

**Lo que conservaría en la plataforma.** Antes de importar una magnitud, registrar el numerador, el denominador, si es concentración o fracción, total o libre, la especie y la condición experimental. Guardar este ensayo como posible partición celular, pendiente de confirmación de los conservadores, y excluirlo de los valores de entrada cerebro/plasma. Mantener el número y la etiqueta original por separado. La distinción cobra especial importancia al cambiar de una diana de membrana a una enzima del citoplasma. No proporciona una dosis ni un tratamiento.

## Cómo verificar

[Programa independiente](../../code/reversion19/verificar_friden.py) · Cotejo de los dos estudios (`r72_friden_dos.tsv`) · Reconstrucción de la fórmula (`r72_friden_fichas.tsv`) · Cruce con el entrenamiento (`r72_friden_herencia.tsv`) · Validación depurada (`r72_friden_prueba.tsv`) · Intervalos (`r72_friden_intervalos.tsv`) · Consulta en inglés sin enviar (`R72_CONSULTA_FRIDEN.md`).

```text
python verificar_friden.py --descargar --salida calculo.tsv --cotejar-2009 estudios.tsv
```

Basta Python 3.10 o superior, sin bibliotecas externas. El programa obtiene siete documentos JSON públicos y comprueba su estructura. No depende del laboratorio ni ejecuta código de terceros. Verifica las dos huellas de las columnas numéricas leídas de la tabla del artículo, sin redistribuirla. Para replicar la huella, transcribir las tres columnas de medias en el orden de la tabla, sin errores estándar ni valores predichos. El procedimiento `fingerprint` da el formato. Una huella no sustituye la lectura de la definición en la fuente. En dos descargas independientes de la API obtuve las dos mismas tablas de salida y en la base SQLite coinciden los valores. Si cambia un registro hay que comprobar la nueva versión.
