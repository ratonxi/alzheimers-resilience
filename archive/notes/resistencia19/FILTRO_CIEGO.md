[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Contraste simulado en perfiles medidos

Ya conocemos la cota calculada para 350 núcleos del multioma con profundidad suficiente y ARN no utilizable. Para calibrar la intuición sobre el margen sin atribuirles un valor, usamos las 25 personas que cumplieron los requisitos de cobertura según la red de ATAC a 4.000 moléculas.

* Aprender el riesgo de que se retire el ARN con los indicadores técnicos de ambas técnicas, sin zona, identificadores, puntuaciones cognitivas, lesión, etiquetas del atlas ni expresión de SST. Usar gradiente de árboles pequeños y regresión logística con regularización. En cada predicción se excluye una persona completa. Mantener el número de perfiles excluidos de cada persona, incluso cuando es pequeño.
* Medir discriminación para el filtro real y el grado de solapamiento de los riesgos entre perfiles disponibles y descartados en cada persona. Si la mayoría de los descartes están fuera del rango observado, no trasladar a los descartes la experiencia del enmascaramiento simulado.
* En las 3.232 mediciones válidas ocultar los perfiles de mayor riesgo de cada persona. Repetir con igual número al azar. Recalcular el cambio de la detección en puntos porcentuales y en porcentaje relativo. Para evitar medias nulas usar la corrección fija de 0,5 y 1 en la escala logarítmica tanto en la referencia como en los enmascaramientos. Registrar la diferencia entre mediciones ocultas y conservadas por persona. No usar estos resultados para estrechar los límites de identificación.
