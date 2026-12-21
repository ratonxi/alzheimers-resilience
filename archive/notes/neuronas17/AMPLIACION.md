[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Comprobaciones posteriores exploratorias

Se escriben después de observar el barrido inicial y antes de estos cálculos. Hacer públicos los negativos y no recodificar tras conocerlos. Los controles se añaden para distinguir una señal compartida, una diferencia de muestreo y un candidato biológico.

1. Se repiten FAM172A y CCDC18 en listas de varias subclases de las mismas personas. Para comprobar si son hallazgos compartidos, promediar con el mismo peso los rangos estandarizados por gen dentro de las subclases neuronales del giro temporal medio con al menos 45 personas y una mediana de 500 núcleos o más en 10Xv3.1. Solo personas y genes medibles en todas ellas. Usar covariables principales con profundidad agregada sobre estas clases. El análisis es por participante, ajustado por BH y máximo por permutación sobre todos los genes elegibles. Tratarlo como generador de hipótesis. Comprobar si los signos se extienden a las células no neuronales.
2. Para la vía de triglicéridos, describir la influencia de cada participante y de cada gen. Repetir con la puntuación sin descontar la expresión global. Contrastar la vía en otras subclases y regiones. En esta comparación conservar los 26 miembros si tienen variación y usar como fondo los genes medibles en cada subclase. Mantener el número de miembros por tabla. No interpretar contrastes entre células de las mismas personas como una réplica.
3. Los módulos de coexpresión del trabajo de Huang no son pruebas específicas de la vía. Como contraste separado analizar los nueve módulos sin selección de ganadores. En los datos S19 de ROSMAP incluir los grupos AsymAD y ADD en estratos con ambos grupos y mismo Braak, CERAD, sexo y tramo quinquenal de edad hasta 90+. Usar todos los individuos con contraparte, con efectos fijos de estrato y rangos de la puntuación proteómica. Permutar el grupo dentro de cada estrato 9.999 veces. En Seattle usar los genes disponibles asignados unívocamente y calcular la puntuación como en las vías. Ajustar ambas familias de nueve por Holm por separado. Evaluar la evidencia de ambas series con el máximo de los dos valores p por módulo y corrección de Holm por los nueve. No asumir que el signo de un componente proteico y el de la media de ARN son intercambiables ni que ARN y proteína cuantifiquen la misma entidad.
4. Si hay una señal solo después de seleccionar la subclase o el módulo, explicitar esa selección. Los resultados secundarios no sustituyen el principal.

## Controles de interpretación

De los 50 primeros, 44 repiten el signo en corteza frontal de las mismas personas. Para evaluar el sesgo por reutilizar donantes y elegir máximos, permutar los residuos del desenlace en el modelo reducido de MTG conservando el emparejamiento entre regiones. En cada permutación volver a seleccionar los 50 primeros en MTG. Para DFC calcular los rangos de la pseudorrespuesta (valores predichos más residuos permutados) de las 46 personas disponibles y proyectarlos en su modelo regional. Contar coincidencias de signo entre los 50, contando las ausencias como no confirmadas, y repetir el recuento en proporción a los que sí tienen medición. Es un diagnóstico aproximado posterior, no una prueba de validación externa. Conservar los nueve módulos para la corrección, señalando como insuficiente la representación de los que tienen menos de 15 genes en el barrido.

## Convergencia en cada gen, análisis exploratorio posterior

El contraste de perfiles resumía el conjunto y la selección de 50 tenía muy poca cobertura. Para no perder señales intermedias, recorrer todos los genes con proteína unívoca en ambas áreas. Exigir el mismo sentido para ARN de Seattle y ambas proteínas, y calcular el máximo de los tres valores p bilaterales, usando la permutación para Seattle. Asignar 1 si los signos discrepan. Repetir incluyendo el p de variantes intragénicas COGRES, sin signo, cuando exista. Aplicar Holm sobre todos los genes elegibles para cada una de las dos preguntas. Se comprueba asociación conjunta, no igualdad de magnitudes ni identificación de la variante causal.

Como diagnóstico, contar los genes con las tres p menores de 0,05 en la misma dirección usando p nominal de Seattle, y por separado los que además tienen p de gen COGRES menor de 0,05. Comparar ambos recuentos con la permutación de personas de Seattle, manteniendo fijas las otras fuentes. La superposición de ACT con el GWAS limita la interpretación del segundo diagnóstico. Revisar la consistencia de las coincidencias en las comprobaciones ya definidas. No seleccionar un tratamiento a partir de este análisis.


## Contraste adicional en Países Bajos

Tras ver las tres coincidencias nominales y el contraste de la vía, probar en GSE261817 todos los genes principales que pasan allí los filtros de expresión, sin controles sanos. Mantener el modelo de sexo y lote, usar rangos estandarizados del CPM de cada gen, sin restar la media global, y las 31.500 asignaciones de grupo dentro de cada estrato. Publicar p exactas bilaterales y q de toda la familia. Indicar el ajuste de Holm en las tres coincidencias de Seattle y Chicago, asignando p de 1 a datos ausentes solo para el ajuste. Solo se puede comparar la dirección. El tejido frontal incluye glía y la variable clínica es dicotómica. Se conocía el análisis de la vía en esta serie. No es una validación prospectiva.


## Contexto para las tres coincidencias

Al observar signos positivos de SLC25A27 en todas las subclases neuronales elegibles de MTG, medir cuántos genes mantienen un único signo entre los que se evalúan en las 16 y en el subconjunto de magnitud principal al menos tan grande como SLC25A27. Extender la comparación de ARN a las doce tablas de excitadoras con pendiente ajustada por patología global de MIT. Describir cobertura, signos y p publicadas sin sumar p. Las subclases comparten personas.


Al comprobar que los tres genes también son positivos en las 16 subclases de MTG, repetir la selección completa a partir de las 264 proteínas con p < 0,05 en las dos áreas en igual dirección. Usar las mismas 9.999 permutaciones de Seattle con reproyección como en el control frontal, conservando el solapamiento entre subclases. Contar cuántos genes cruzan el umbral nominal principal en la dirección de Chicago y repiten esa dirección en las 16 subclases. Calcular también la frecuencia condicionada a exactamente tres coincidencias nominales. Se trata de un diagnóstico construido al observar el patrón.
