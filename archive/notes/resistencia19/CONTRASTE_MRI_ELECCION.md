[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# ¿Se mantiene el valor de Sst al escoger anatomía sin consultar a la persona reservada?

Tras ver el 12,40 % de reducción de RMSE en las 43 personas y el primer puesto del temporal inferior en dos listas de 34, se comprueba la dependencia del modelo de anatomía elegido. Es una sensibilidad posterior. La selección de toda la hipótesis Sst y el interés por este atlas no se pueden deshacer dentro de las mismas personas.

## Rendimiento retrospectivo

Fijar la trayectoria de memoria y las 43 personas. Mantener sin penalizar edad, sexo, lado, Braak, CERAD y log volumen de corteza hemisférica. Añadir log volúmenes positivos de 33 zonas corticales y el hipocampo en modelos de control. El único cero de las variables de interés en estas personas, en parahipocampo, se tratará como lectura ausente y se sustituirá por la media de la columna log en cada entrenamiento. Repetir como sensibilidad sin esa región para nadie. Repetir también con tau local (rango en los 82 iniciales). La puntuación de Sst está fijada con datos de 14 personas ajenas al desenlace.

Cada persona queda fuera una vez. Dentro de cada muestra de entrenamiento, quitar a cada una de las otras personas por turno para estimar la capacidad de reconstrucción por RMSE y elegir una opción. Estandarizar los predictores regionales de nuevo en cada entrenamiento. Comparar tres familias de control.

1. Elegir un solo volumen regional entre los 34 o bien no añadir ninguno.
2. Usar todos los volúmenes en una regresión de cresta con regularización entre 0,01, 0,1, 1, 10, 100, 1.000 veces n menos uno o excluirlos todos.
3. Elegir entre el conjunto de las dos familias. Esta será la referencia principal de esta ampliación. El ajuste de la selección se hace sin Sst y se conserva la misma opción al añadir la puntuación sin penalizar. Repetir con elección separada en cada modelo como sensibilidad. Informar cuántas veces aparece el temporal inferior y cuántas se escoge una alternativa. Guardar recuentos, no las predicciones por persona.

Comparar RMSE, error absoluto medio, mediana del error absoluto y número de personas que mejoran. Repetir con la elección completa tras excluir de todo el procedimiento a cada persona. Como comparación de sensibilidad aplicar el volumen temporal inferior fijado a posteriori. Una estimación puntual seleccionada así puede resultar optimista. Mostrar además ARN o ATAC por separado, así como la segunda variable cognitiva, únicamente como comparación descriptiva. No asignar una p de confirmación a esta nueva selección en la misma serie.

## Concordancia con el tejido

En las 26 personas con resonancia e imagen espacial, contrastar las dos densidades de Sst con temporal inferior y temporal medio, y la puntuación con el temporal inferior, ajustando por edad, sexo, lado y volumen del resto cortical. Mostrar cuánto difiere la asociación con el volumen entre la estimación y la observación. En una comparación de la puntuación fuera del entrenamiento eliminar a los 14 de la calibración, y advertir si el solapamiento es escaso. Esta prueba contrasta si el tejido aporta apoyo a la relación con el volumen. No atribuye dirección causal.
