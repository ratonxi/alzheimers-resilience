[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Qué parte del pico publicado de VGF se puede estudiar en abierto

**Hay datos para medir 500 de las 1.093 bases del pico de VGF.** Son el 45,75 % de la región publicada. Incluyen el inicio de la transcripción usado para el análisis de Seattle. Esto permite preguntar si la señal se localiza en el entorno del inicio de VGF. Medir otras 593 bases requeriría otra matriz o los fragmentos. Se suspende el contraste primario exacto y se conserva la aproximación fijada en el [protocolo complementario](R84_PREFRONTAL.md).

## Verificación con todos los picos del estudio

La [tabla S3 de Catching y colaboradores](https://doi.org/10.5281/zenodo.18394349) presenta 555 asociaciones de accesibilidad con edad, incluidas ocho en neuronas inhibidoras. La [matriz publicada](https://doi.org/10.5281/zenodo.20834804) contiene 521.217 intervalos. Todos miden 500 bases. El [artículo](https://pmc.ncbi.nlm.nih.gov/articles/PMC13137218/) describe la obtención de picos por clase y la formación de un catálogo común para comparar clases. Es coherente que las dos resoluciones difieran.

* De los 555 intervalos originales, ninguno coincide exactamente con una columna del catálogo común. Todos tienen algún solapamiento. Solo uno queda cubierto por completo si se permite que el pico medido se extienda fuera. La cobertura mediana es del 38,40 %.
* Entre los ocho de las neuronas inhibidoras, la cobertura mediana es del 32,84 %. Hay seis con una sola intersección y dos con varias. Los porcentajes se calcularon sobre la unión de bases compartidas para evitar duplicar tramos.
* El intervalo de VGF de la tabla S3 es `chr7:101165142-101166235`. El archivo público mide `chr7:101165341-101165841`. No incluye las primeras 199 bases ni las últimas 394. Hay otras cuatro ventanas de 500 bases dentro de las 12.466 del objeto Sst de Seattle. Entre las cinco cubren 2.500 bases, el 20,05 % del intervalo amplio. Los intervalos se tratan como semiabiertos.

Comparación de las 555 filas (`r84_pfc_resolucion_s3.tsv`) · Resumen por clase (`r84_pfc_resolucion.tsv`) · Zona de VGF (`r84_pfc_entorno.tsv`) · [Código](../../code/reversion19/r84_pfc_catalogo.py).

## El orden de las filas y la identidad de los núcleos

En la matriz de cromatina y la anotación pública de subtipos, las 1.501.089 filas tienen la misma muestra al comparar por posición. Sin embargo, solo **299 filas** tienen el mismo núcleo. Por posición coincidiría el tipo amplio en 514.871 casos. Las secuencias de código celular tampoco son únicas por sí solas. Se observan 616.541 códigos distintos en el conjunto.

Al combinar muestra y código celular se obtienen 1.501.089 claves únicas y 1.501.089 coincidencias de tipo amplio, incluidas las 197.917 neuronas inhibidoras. Es una comprobación de correspondencia entre archivos. Las etiquetas se transfirieron desde el ARN, según el artículo. Ese acuerdo no es una validación independiente de la biología y la diferencia de orden entre archivos distribuidos no significa que el equipo original los emparejara por posición.

Verificación de cromatina (`r84_pfc_ejes_atac.tsv`) · Claves y censo (`r84_claves.tsv`) · [Criterios de emparejamiento](R84_LOCALIZAR.md).

## Qué se pudo localizar

Se revisaron las fichas y los archivos del [depósito citado](https://doi.org/10.5281/zenodo.18394349), de la [versión con subtipos](https://doi.org/10.5281/zenodo.20834804) y del [código archivado con el trabajo](https://doi.org/10.5281/zenodo.18135365). El tercero contiene el software de la revisión `0ddde6e` con un script que construye la matriz específica de cada clase a partir de fragmentos y regiones. El archivo del código tiene SHA-256 `be5b7f88fc7e132b1ca5851fd56d851d531f52d907aa94ff76e1e92b70380e05`. La versión con subtipos conserva los cinco archivos del depósito citado con las mismas sumas MD5 y añade el fichero de etiquetas. No se localizó otro depósito público de la matriz específica de neuronas inhibidoras.

El archivo de marcadores de ejemplo incluye GAD2 y SST para la clase SST. El flujo de trabajo remite también a otros recursos de anotación. No se puede asumir que ese ejemplo sea la lista exacta con la que se crearon las etiquetas finales. El análisis conserva las etiquetas de los autores y no selecciona los núcleos por VGF. Para valorar el posible condicionamiento por SST se repite el cálculo sin ese ajuste.

[Plan de comparación de las cinco ventanas](R84_LOCALIZACION_500.md) · [Dimensiones de las regresiones de edad](R84_GRADOS.md).
