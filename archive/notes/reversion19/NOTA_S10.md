[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Cuando el número de muestras cambia la interpretación de una correlación

**20 de diciembre de 2026 · Reanálisis exploratorio con dos implementaciones independientes del cálculo**

En el suplemento de Higginbotham y colaboradores, el número que reproduce las probabilidades de la tabla S10 sigue a cada **proteína** mientras la columna numObs sigue a cada **rasgo**. Los dos recuentos se separan mucho para la edad al diagnóstico y 12 variables de microglía. Merece una aclaración antes de utilizar esas probabilidades para seleccionar dianas. La observación concierne al uso secundario de esta versión del suplemento. Quedan por comprobar el código original, los tamaños emparejados, los supuestos y la interpretación con los autores.

## Qué cambia en el temporal inferior

Las proteínas se midieron en corteza **prefrontal dorsolateral** de ROSMAP. El sufijo `_it` se refiere al rasgo de microglía del temporal inferior. La correlación entre regiones no localiza la producción de una proteína en una célula ni un tejido concretos. Hay tres rasgos relacionados. Evito asumir que cada uno representa una proporción, una densidad absoluta o una función celular específica sin el diccionario de esta versión. Los [trabajos de la cohorte](https://doi.org/10.1038/s41467-018-08279-3) distinguen el número de células en varios estadios de la proporción con morfología activada.

Para cada rasgo aplico Benjamini y Hochberg (BH) por separado a las 7.814 probabilidades bilaterales, con umbral 0,05. Es una elección de este reanálisis. Las cifras cuentan asociaciones y se repiten proteínas entre filas.

| Rasgo | numObs | Tamaño inferido de S5 | Con las p de S10 | Con tope numObs | Con supuestos adicionales de solapamiento |
|---|---:|---:|---:|---:|---:|
| mglia123_it | 172 | 161 | 2.147 | 8 | 0–5 |
| mglia23_it | 172 | 161 | 1.692 | 8 | 2–8 |
| mglia3_it | 172 | 161 | 2.365 | 62 | 20–47 |
| Tres rasgos juntos, sumando los recuentos | | | **6.204** | **78** | **22–60** |
| Edad al primer diagnóstico de AD | 213 | 197 | 1.354 | 9 | 2–2 |
| Pendiente cognitiva global | 584 | 549 | 2.825 | 2.825 | 2.714–2.754 |

Los 6.204 contrastes abarcan 4.006 proteínas distintas. Con el tope de 172 quedan 68 proteínas en 78 contrastes. Si la familia son los 23.442 contrastes del temporal inferior en conjunto, el cambio es de 6.208 a 61. La familia debe fijarse al plantear la pregunta. Los recuentos **no** son números de relaciones biológicas verdaderas ni estimaciones del número de falsos positivos. Las señales pueden deberse a carga de enfermedad o composición.

Un ejemplo que afecta a nuestra búsqueda es NRN1 en mglia3_it. Para r = −0,19728, la p publicada es 0,000001987 y se reproduce con n = 572. Si se usa 172 resulta p ≈ 0,00949. Con el ajuste BH elegido, q pasa de 0,0000468 a 0,198. La correlación es idéntica en las dos cuentas. Para VGF, q pasa de 0,00660 a 0,421 y para PAFAH1B3 de 0,00474 a 0,399. Entre quienes retienen interés figuran FLT1, VAC14, SMPD3, GRM3 y MAPK8IP3. El contraste con la pendiente cognitiva es diferente. Allí el límite de numObs no se activa para ninguna proteína. El orden de las correlaciones no cambia.

## Cómo se obtuvo la huella numérica

1. Leí las tablas S5 y S10 del [libro suplementario](https://pmc-oa-opendata.s3.amazonaws.com/PMC10750427.1/NIHMS1932299-supplement-2.xlsx) del [artículo en Neurobiology of Disease](https://doi.org/10.1016/j.nbd.2023.106286), también [en PMC](https://pmc.ncbi.nlm.nih.gov/articles/PMC10750427/). Aparecen en cada una 51 ternas bicor, pvalue y numObs. numObs es constante a lo largo de cada columna y coincide entre las dos hojas. La tabla S5 reúne 44 módulos y S10 reúne 7.814 proteínas.
2. Contrasté una hipótesis matemática concreta. Para una correlación r y un entero n mayor que dos, calculé la probabilidad bilateral de Student con t = |r| × √[(n−2)/(1−r²)] y n−2 grados de libertad. Esta es la [aproximación habitual en WGCNA](https://rdrr.io/cran/WGCNA/man/corPvalueStudent.html). La relación sirve para identificar el entero compatible con las cifras. No garantiza una inferencia exacta de la correlación robusta bicor.
3. En S10 elegí una celda por fila con p próxima a 0,30, inferí n y lo usé sin reajustar en las otras 50. Los 390.700 pares restantes se reproducen con diferencia absoluta inferior a 3 × 10⁻¹⁵. Los enteros varían de 294 a 572. Para 4.898 de 7.814 proteínas, n = 572. Hay 256 probabilidades almacenadas como cero. Las conservo solo al reproducir los números publicados.
4. En S5 el patrón va por **columna**. Un solo módulo por rasgo permite reproducir las 2.193 probabilidades restantes con un error máximo inferior a 4,1 × 10⁻⁷. Aquí los enteros van de 139 a 572. En concreto, las tres variables de microglía del temporal inferior corresponden a 161, frente a los 172 de numObs. Para la pendiente cognitiva aparecen 549 frente a 584.
5. La segunda implementación incluida usa otro lector del libro, la primera celda del intervalo 0,05–0,90, búsqueda exhaustiva de enteros de 3 a 1.000, la beta incompleta regularizada y un algoritmo explícito de BH. Da los mismos recuentos en los 51 rasgos. Esto comprueba la aritmética dos veces sobre el mismo archivo. La confirmación biológica requeriría otros datos.
6. La coincidencia con 572 es compatible con los 215 tejidos sin deterioro proyectados y los 357 asignados a clases descritos en el artículo. Se describe también un análisis de 7.723 proteínas en 357 muestras. No presupongo que sea el mismo cálculo que produjo S10. De los 610 tejidos iniciales, algunos provienen de una misma persona. No se debe leer el campo numObs como un recuento inequívoco de personas incluidas en cada par.

## Qué permiten los límites

En S10, 13 de los 51 rasgos tienen numObs inferior a **todos** los enteros implícitos. Suman 101.582 de 398.514 asociaciones. La primera sensibilidad usa n = mínimo entre el entero implícito para la proteína y numObs. Si numObs mide la disponibilidad del rasgo, ninguna asociación de casos completos puede disponer de más muestras de ese rasgo. Al aplicar BH dentro de cada uno de esos 13 rasgos, la suma baja de 25.797 a 297.

Para una segunda sensibilidad supongo que la proteína y el rasgo se observan en un universo común de 572 muestras y que los números implícitos de S10 y S5 son sus recuentos marginales a y b. El número de parejas estaría entre máximo(0, a+b−572) y mínimo(a,b). Si el límite inferior es menor que tres, asigno p = 1 a ese extremo. Conservo r para comparar únicamente el efecto del tamaño y recalculo BH en los extremos. Cuando a = 572, ambos límites para esa correlación coinciden en b. Su q todavía puede cambiar si varían los contrastes restantes. El intervalo es condicional a los supuestos y no es un intervalo de confianza.

Las mismas tablas no permiten reconstruir los pares reales ni descartar otra definición de numObs, imputación, modelos de datos faltantes, observaciones repetidas u otro procedimiento. Los resultados justifican pedir una matriz de números emparejados y el código, recalcular con muestras coincidentes e idealmente validar por remuestreo de personas. El análisis no permite deducir que estén equivocadas las correlaciones, la clasificación original ni las conclusiones clínicas. No he encontrado una aclaración específica de esta discrepancia en la búsqueda por título y DOI. Esto no establece prioridad ni excluye una versión posterior.

## Reproducción

Se necesita Python 3 con numpy, scipy y openpyxl. En una carpeta nueva, se ejecuta lo siguiente.

```text
python auditar_S10.py fuentes --download --salida recuento_nuevo.tsv
```

El primer argumento es una carpeta local. La opción de descarga recupera el libro público de 19.255.757 bytes si falta. Si ya está guardado se puede omitir esa opción. El programa comprueba que la huella SHA-256 sea `5298a6a070cfba86d7f72349d4a056c5aea4dbe7c87fcc689b0ebe4341d3a10e` y lee exclusivamente las dos tablas agregadas. Los datos fuente no se redistribuyen. La salida incluye los recuentos por rasgo para los cuatro escenarios y puede cotejarse con `recuento_s10.tsv`. La identidad de las probabilidades o de los recuentos a partir de este libro no es una validación de una terapia.
