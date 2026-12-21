[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Qué se puede deducir del ajuste de edad del estudio prefrontal

La tabla S3 del [trabajo de Catching y colaboradores](https://pmc.ncbi.nlm.nih.gov/articles/PMC13137218/) contiene 270 asociaciones de genes con edad y 555 de picos de accesibilidad con edad. En las **825 filas** los números publicados se corresponden con un modelo de rango 15 contando la constante. El [script histórico de ARN](https://github.com/NIH-CARD/scMAVERICS/blob/0ddde6e6b27e6116ce48a6a31066a16170801bea/scripts/linear_regression_genes.py) que se ha podido inspeccionar especifica cuatro términos además de la constante. Con ese diseño no se pueden reproducir exactamente todos los estadísticos de la tabla.

Esta diferencia ayuda a delimitar una réplica. Es posible que se usara una versión analítica distinta o covariables adicionales. Los grados de libertad por sí solos no dicen qué variables se incluyeron, si una etiqueta se expandió en varias columnas ni el efecto que tendría omitirlas. Tampoco indican que los resultados publicados sean fraudulentos o que los signos de VGF y RUNX2 sean incorrectos.

## Comprobaciones independientes

* Usé la [tabla S3 y las etiquetas publicadas](https://doi.org/10.5281/zenodo.20834804). Para cada fila dividí el valor absoluto de la pendiente por su error estándar. Busqué el número entero de grados de libertad residuales que reproduce su p bilateral por la distribución t de Student. El mayor error absoluto en logaritmo natural de p fue 8,03 × 10⁻¹³. El segundo mejor entero en la fila menos diferenciada se aparta al menos 1,61 × 10⁻⁴.
* Para una regresión con constante, la relación entre las dos R² da el tamaño muestral. Si ν son los grados de libertad residuales, el cálculo es n = 1 + ν × (1 − R² ajustada) / (1 − R²). Las 825 filas dieron un entero dentro de 10⁻⁸. El número de muestras contadas en el archivo de etiquetas para cada clase coincide en todos los casos.
* El rango de la matriz de diseño es n − ν. En las neuronas inhibidoras hay 357 muestras y 342 grados de libertad. En excitadoras hay 356 y 341. En las células vasculares se obtienen 348 y 333. En todos los casos la diferencia es 15. El resultado depende del uso de una constante, errores convencionales y la convención habitual de R² ajustada. Las coincidencias numéricas respaldan esos supuestos.

Para VGF en inhibidoras, R² = 0,39749247 y R² ajustada = 0,37282842, con |t| = 6,25436. Tanto el valor de p como la pareja de R² encajan con 357 y 342. A igualdad de t, el cambio de grados de libertad por sí solo tiene poco efecto en esta prueba. Al cambiar las covariables también pueden cambiar la pendiente y su error.

## Qué deja abierto el repositorio

El artículo menciona edad, intervalo post mortem, sexo genético, cohorte y banco. Si el banco se modela con tres indicadores sobre cuatro bancos, la cohorte queda determinada por esos indicadores en los metadatos publicados. El [código de picos](https://github.com/NIH-CARD/scMAVERICS/blob/0ddde6e6b27e6116ce48a6a31066a16170801bea/scripts/linear_regression_peaks.py) admite una tabla separada de covariables. El [cambio de octubre en la rama PFC](https://github.com/NIH-CARD/scMAVERICS/blob/c2a1801444219bec655688fc697d132317138ef1/scripts/linear_regression_genes.py) trata otra pregunta. Entre los seis archivos publicados en el depósito de datos procesados no figura la matriz del modelo con sus 15 dimensiones.

Para reproducir la tabla se necesitaría confirmar los nombres y codificación de las columnas independientes, la transformación del recuento y el catálogo de picos por clase. No se necesita solicitar identificadores de sujetos para aclarar el diseño de referencia. Los análisis con el material ya publicado se presentan como evaluaciones propias y se separan de los resultados del artículo.

Comprobación de las 13 combinaciones de tipo y modalidad (`r84_origen_gl.tsv`) · Cuatro ejemplos (`r84_origen_gl_ejemplos.tsv`) · [Código de comprobación](../../code/reversion19/r84_grados.py) · [Plan anterior a la revisión de estos estadísticos](R84_RUNX2.md).
