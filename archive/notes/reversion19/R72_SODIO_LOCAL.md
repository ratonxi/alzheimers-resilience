[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Diferenciar sodio, déficit energético y estimulación repetida en la red artificial

Se conocen las pruebas iniciales de la señal antigua más baja en la referencia y el efecto de igualar sodio y déficit en el primer grupo, así como la conservación de la señal con poblaciones de entrada distintas. En el contexto alterado la separación es menor y se ve actividad residual. El sodio es mayor en los dos grupos de lectura que estuvieron activos, incluso cuando la última pista aún no ha llegado. Ya se han iniciado controles por variable. Este documento se escribe antes de consultar los resultados de igualar el sodio solo y el déficit solo.

Variable principal de esta intervención adicional: variación del contraste entre las dos historias en disparos por segundo de las 19 unidades de lectura de los patrones 0 y 4. Contraste de supresión = ([respuesta 4 − respuesta 0] historia 0 + [respuesta 0 − respuesta 4] historia 4) / 2. Ventana principal 200–600 ms después de finalizar la tercera pista. Secundaria: exactitud al atribuir la historia a la respuesta menor, con medio acierto en empate. Mantener el emparejamiento por arquitectura en las comparaciones de dos condiciones. Calcular intervalos por remuestreo de las 64 arquitecturas e informar del porcentaje de pares que mantienen el signo. Repetir con las 64 reservadas si hay señal.

Controles de causalidad en el programa, de mayor a menor prioridad.

* Cambiar por completo el campo de sodio entre las dos historias sin tocar ningún otro estado. Se espera inversión de la supresión si es la causa determinante. Comprobar si basta con conservar solo ese campo diferente y si da lo mismo igualar los demás estados hacia una u otra historia. Verificar que la rama no manipulada reproduce la simulación inicial.
* Igualar el sodio entre historias en las 38 células de lectura, las 32 de entrada, su unión o en el resto. Medir por separado dónde reside la información y dónde ocurre el efecto. El resultado depende de interacciones no lineales, por lo que las contribuciones pueden no sumar el total.
* Replicar en la red alterada y en la condición que restituye solo la ganancia lenta. Si mejora la exactitud de lectura puede deberse a menor variabilidad del fondo. Contrastar el cambio de la supresión y la variabilidad entre redes. Hablar de información de un estímulo previo o de adaptación en un circuito construido, sin asumir una recuperación cognitiva. Las unidades y los parámetros de sodio son internos al modelo.

Los controles de región se basan en los índices reconstruidos y cotejados con las máscaras del simulador. Se reutilizan las instantáneas al comienzo de la tercera pista. Guardar resultados en otro directorio y respetar los cálculos anteriores.
