[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Qué vemos y qué nos falta

19 de diciembre de 2026 · Abrir la propuesta interactiva (`Plataforma_resiliencia_20261219.html`) · [Banco de datos](../datos16/LEEME.md) · [Registro antes del piloto](ANTES.md) · [Decisiones y ampliaciones](METODO.md)

El objetivo es diseñar una plataforma de investigación sobre resiliencia cognitiva. Se han probado cuatro decisiones de diseño con datos humanos de investigación. No se ha construido un cerebro completo ni una herramienta clínica. No hay datos de la familia en los análisis. Las observaciones de Seattle, las selecciones anteriores de genes y el circuito exploratorio (`LEEME.md`) ya eran conocidos. Los ejercicios son retrospectivos y los resultados complementarios se señalan como tales.

## 1. Qué debería guardar la plataforma

La unidad clínica es una persona. Sus visitas no son donantes nuevos. Los ensayos, muestras, regiones, bibliotecas y núcleos cuelgan de esa persona. Cada medición requiere un denominador, una versión, una fecha respecto al desenlace y un motivo de ausencia. Separar recogida no prevista, fallo de muestra, identidad desconocida, señal bajo el límite, dato de acceso restringido y cero medido. Para las personas que nunca llegaron a donar ni siquiera conocemos siempre el denominador.

Antes de la prueba, escribir una explicación biológica, una explicación de selección o de medida, una predicción que las distinga y qué haría abandonar cada una. Separar descubrimiento, reproducción técnica, contraste en otras personas y prueba de una intervención. Se conserva el historial de fuentes que influyeron en la elección. Los cálculos de un modelo retienen sus filtros y el orden exacto de ajuste. Ningún algoritmo identifica por sí mismo el efecto de modificar una célula en una persona viva.

## 2. Cobertura, selección y supervivencia

El [atlas SEA-AD](https://brain-map.org/consortia/sea-ad/our-data) tiene una versión [multirregional](https://sea-ad-single-cell-profiling.s3.amazonaws.com/Multiregion_2026/README.md) en la que se seleccionó un subgrupo con menos comorbilidad grave para siete regiones. El plan de muestreo y la disponibilidad final no son la misma variable. Trabajamos con los registros de ARN nuclear efectivamente disponibles. Entre 84 donantes hay 69 con pendiente cognitiva global de ACT y 49 con esa pendiente y cambio neuropatológico de alzhéimer (ADNC) intermedio o alto.

| Condición sobre las mismas 49 personas | Disponibles | Lewy límbico o neocortical | LATE 2–3 | Microinfartos |
|---|---:|---:|---:|---:|
| Temporal medio | 49 | 14 | 26 | 22 |
| Temporal medio con al menos mil núcleos neuronales | 47 | 13 | 24 | 21 |
| Frontal dorsolateral | 46 | 12 | 24 | 22 |
| Hipocampo | 20 | 0 | 12 | 8 |
| Diez regiones | 14 | 0 | 6 | 6 |
| MERFISH temporal | 12 | 5 | 5 | 4 |
| MERFISH con superficie reconstruida | 10 | 5 | 4 | 3 |

El indicador de Lewy comprende los 3 casos límbicos y 11 neocorticales, no todos los depósitos de cualquier localización. Hay 4 casos con predominio amigdalino entre los 20 con hipocampo. Los microinfartos son los no observados macroscópicamente. Las tres variables están medidas en las 49 personas. La ausencia completa de un grupo impide estimar dentro de él mediante ponderación en estas observaciones. También existe selección previa en la entrada a la cohorte, la supervivencia hasta las visitas y la aceptación o posibilidad de autopsia. [Estudio multicéntrico sobre selección](https://pubmed.ncbi.nlm.nih.gov/37592813/).

Por fuente (`cobertura.tsv`) · Claves binarias (`claves.tsv`) · Intersecciones (`combinaciones.tsv`). Se computaron 4.096 subconjuntos de requisitos y se repitieron con el mínimo de 1.000 núcleos neuronales por región de ARN marcada. No se aplica ese mínimo a la modalidad espacial. Presencia regional significa al menos una subclase neuronal disponible. El archivo interactivo oculta el desglose de grupos menores de cinco.

### Qué se puede recuperar del descarte

La anotación pública de los núcleos (`LEEME.md`) tiene 8.641.342 filas. De ellas, 6.013.346 se utilizaron y 2.627.996 quedaron fuera. En 2.475.088 de las excluidas falta la clase. Se leyó el código de biblioteca del identificador de cada núcleo y se comprobó su correspondencia única con donante y región para 907 bibliotecas. El recuento final de cada una coincide con el original. Hay 292 filas excluidas en una biblioteca sin equivalencia en la selección final. No se asignaron por suposición.

En el temporal medio se enlazaron 1.861.334 registros, con 1.178.694 finales. Se descartaron 670.514 sin clase, 1.658 sin identidad neuronal por estar clasificadas como no neuronales, 10.173 otras neuronas y 295 Sst. Carecer de etiqueta no significa morir ni pertenecer a un tipo concreto. Desglose general (`seleccion_atlas.tsv`) y por región (`seleccion_regiones.tsv`).

Se reprodujo la correlación parcial del análisis previo (`interneuronas.py`) en las 47 personas con al menos 1.000 núcleos neuronales. La exposición es el logaritmo de (Sst + 0,5) / (otras neuronas + 0,5), con ambos protocolos disponibles. Sst Chodl cuenta entre las otras neuronas. Se ajustó por edad al fallecer, sexo, Braak y CERAD. La pendiente cognitiva publicada es mayor cuando el deterioro es más lento. No debe convertirse a puntos brutos por año. Auditoría del seguimiento (`LEEME.md`).

| Comprobación en temporal medio | r parcial, 47 | r parcial, 49 |
|---|---:|---:|
| Fracción Sst final | +0,455 | +0,403 |
| Reincorporando descartados con clase neuronal | +0,460 | +0,408 |
| Solo tecnología 10Xv3.1 | +0,437 | +0,387 |
| Ajuste adicional por fracción sin clasificar | +0,412 | +0,342 |
| Ajuste adicional por intervalo post mortem, pH y RIN | +0,367 | +0,334 |

Resultados de descarte (`descarte.tsv`). Estos ajustes pueden retirar tanto información técnica como parte de una alteración biológica real. Incluir descartados con clase no trata el gran bloque sin identidad. La comparación anterior de Sst dentro de las inhibidoras en el estudio del 17 usaba un denominador y ajustes diferentes. No se cuenta como réplica.

## 3. Comparación de dos técnicas

Se extrajeron solo los rangos de bytes necesarios del [objeto MERFISH de temporal medio](https://sea-ad-spatial-transcriptomics.s3.us-west-2.amazonaws.com/middle-temporal-gyrus/combined_anndata_object/SEAAD_MTG_MERFISH.2024-12-11.h5ad) en el [registro de AWS](https://registry.opendata.aws/allen-sea-ad-atlas/). Se verificó la versión mediante ETag y se guardó una huella de cada rango (`fuente_espacial.tsv`). La matriz indica 1.887.729 perfiles, 684.807 neuronales, 27.974 de subclase Sst, 69 secciones y 27 donantes. El panel (`panel_espacial.txt`) tiene 140 genes y 40 blancos. Se comprobó expresamente la ausencia de SST y la presencia de PVALB y VIP. Las etiquetas celulares provienen de la clasificación del atlas. No equivalen a detección directa de proteína ni al seguimiento de células individuales.

Se sumaron los perfiles por donante y se comparó por rangos la proporción suavizada de cada tipo entre las neuronas. Las 27 personas se cruzaron por identificador con Seattle. Doce cumplen los criterios clínicos y neuropatológicos del piloto. Se definió antes del cruce que con menos de 20 no se ajustaría otra regresión multivariable. Las correlaciones expuestas son entre métodos. La referencia de [Gabitto y colaboradores](https://www.nature.com/articles/s41593-024-01774-5) compara también subtipos vulnerables concretos, con otra definición.

| Tipo entre neuronas | ρ en 27 | Intervalo 95 % | ρ en 12 elegibles | ρ con perfiles por área en 24 |
|---|---:|---:|---:|---:|
| Sst | +0,81 | +0,60 a +0,92 | +0,61 | +0,74 |
| Pvalb | +0,15 | −0,26 a +0,50 | +0,08 | −0,16 |
| Vip | +0,36 | −0,02 a +0,63 | +0,48 | −0,08 |

Se usaron 5.999 remuestreos con reemplazo de pares de cada donante, semilla 19122026 y percentiles 2,5 y 97,5. Las tres filas son descriptivas. Una baja concordancia puede deberse al muestreo espacial, la clasificación o las tecnologías. Por sí sola no invalida un mecanismo. Una alta concordancia de rangos tampoco garantiza acuerdo absoluto. Todas las comparaciones de proporciones (`pares.tsv`), incluidas las tecnologías nucleares y otras regiones. Entre las 84 personas hay 28 con algún núcleo neuronal del segundo método y 17 de las 49 elegibles. El número de 16 del análisis previo se refería solo a L2/3 IT.

### Control geométrico adicional

Se reconstruyeron las etiquetas de capa usando los polígonos de selección y de las cinco capas del archivo. Se comprobó la transformación de coordenadas (−y, x) frente a las etiquetas celulares entregadas. Se asignó la última capa coincidente dentro de la máscara. Solo se conservaron las correspondencias únicas de corte y máscara del mismo donante con coincidencia exacta de todas las etiquetas L1, L2/3, L4, L5 y L6 y de las celdas que no tienen esas etiquetas. Las zonas sin capa asignada quedaron fuera de la estimación por superficie.

De 69 secciones, 48 cumplieron ese requisito en 24 donantes, con 227.042 perfiles de todas las clases dentro del área. Se estimó el área de unión de los polígonos recortados por la máscara general con dos secuencias Sobol de 131.072 puntos por sección. La mayor discrepancia relativa entre estimaciones fue inferior al 0,06 %. Eso controla la integración numérica, no la representatividad del corte. Se sumaron recuentos y áreas por persona antes de dividir. Se usan rangos en unidades de coordenadas del objeto, sin inferir volumen absoluto ni corregir contracción, grosor de tejido o división artificial de una misma célula.

La fracción Sst nuclear y los perfiles Sst por superficie dieron ρ = +0,736, intervalo del 95 % de +0,451 a +0,900. Al retirar una persona cada vez, ρ osciló entre +0,700 y +0,798. Para las demás neuronas por área fue +0,309. En los diez elegibles la primera correlación fue +0,430, con intervalo de −0,242 a +0,950. Resultados por denominador (`denominador.tsv`). Este control reduce una duda de medición, pero no identifica supervivencia o causalidad.

### Ocultación de una modalidad y doble ocultación

Se ocultaron por turno todos los cortes de una persona. A cada vuelta se estimó la fracción de cada subclase en el tejido espacial de esa persona utilizando como entrenamiento las 26 restantes. Se agregaron los recuentos por donante y se usó el logit de la proporción con seudocuentas de 0,5 en numerador y complemento. Se comparó con la media en esa escala de los otros 26 donantes. La recta calibra con intercepto la fracción del mismo tipo en núcleos. La regresión de cresta recibe los 18 log-cocientes centrados de los recuentos nucleares con seudocuenta de 0,5. En la doble ocultación se quita la columna de la subclase objetivo antes de la transformación y se usan solo los 17 recuentos restantes, sin el tamaño total. El objetivo sigue siendo la fracción de ese tipo entre todas las neuronas espaciales.

La penalización se elige dentro de cada entrenamiento dejando fuera a otra persona. El error principal es la raíz del error cuadrático medio en escala de logit, comparada con la de la media. Para facilitar la interpretación se calcula también el error absoluto medio en puntos porcentuales respecto a las fracciones crudas, después de invertir el logit, y frente a la media de las fracciones crudas. Los resultados pueden ordenarse de forma distinta según la métrica.

| Tipo | MAE de la media | MAE de la recta | MAE con 18 | MAE con 17 |
|---|---:|---:|---:|---:|
| Sst | 1,195 | 0,760 | 0,789 | 1,037 |
| Pvalb | 0,892 | 0,914 | 0,629 | 0,756 |
| Vip | 0,848 | 0,900 | 0,890 | 0,880 |

Se permutó 9.999 veces la correspondencia entre donantes de un ensayo y otro y se repitió el ajuste preservando la dependencia entre tipos. Se comparó cada mejora relativa de RMSE con la mejor de las 54 en cada permutación. Para Sst la recta redujo el error en logit un 36,6 % y el modelo con 18 tipos un 32,4 % (p de máximo 0,0077 y 0,0144). Para Pvalb el modelo con 18 tipos lo redujo un 29,3 % (0,0224), aunque la recta no mejoró. Al ocultar el tipo objetivo también en los núcleos, ninguna de las 18 estimaciones superó este control (mínimo 0,1278). La incertidumbre de la clasificación, las diferencias de capas y las selecciones previas permanecen. La comprobación no valida una imputación en personas diferentes ni mide la probabilidad de recuperar neuronas sin identidad.

Ejercicio inicial y subgrupo (`ocultacion.tsv`) · Control de 36 comparaciones (`ocultacion_control.tsv`) · Control conjunto de 54 (`doble.tsv`). El subgrupo de 12 se usó para describir sus errores con el mismo procedimiento de ajuste en las otras 26 personas, sin reentrenar solo en ese subgrupo.

## 4. Modelo de observación

La tabla de tercios (`tercios.tsv`) usa los cortes de la fracción suavizada en 47 personas y calcula la mediana de la fracción observada sin suavizar. Las medianas de los extremos son 2,303 % y 5,625 %. El valor de 6,3 % de otro informe era la media de la proporción suavizada del grupo alto.

Si la detección de cada tipo es proporcional a su abundancia, las razones observadas Sst / resto son el producto de las razones reales por un factor relativo de detección. El cociente observado entre el tercio alto y el bajo es 2,528. Mantener la misma composición en ambos implicaría un factor de detección del bajo respecto al alto de 0,396. Es una identidad algebraica con parámetros hipotéticos, no una estimación del sesgo ni del porcentaje de neuronas perdidas. Las personas se agruparon por la propia medida y los dos tercios no son grupos terapéuticos.

## 5. Qué predice el modelo

La [regla de predicción](METODO.md) se escribió antes del cálculo de cada bloque indicado. Se trabajó con las 47 personas del análisis de Sst. El desenlace es la pendiente global de ACT. No está disponible cuando se evalúa a una persona nueva. El caso real es aún más restrictivo porque las entradas moleculares se tomaron después de la trayectoria que se reconstruye.

- Comparadores de media, regresión con intercepto y cuatro variables de referencia, y regresión con once. El bloque ampliado añade LATE, Lewy, microinfartos transformados por logaritmo de uno más el recuento, logaritmo decimal de tau local más 0,001, intervalo post mortem, pH e integridad del ARN. Sst, si figura, se añade sin penalizar.
- Los bloques penalizados son los logaritmos centrados de las 18 proporciones celulares con seudocuenta de 0,5 o el logaritmo en base 2 de uno más las cuentas por millón de los 36.601 rasgos en L2/3 IT, 10Xv3.1. No se filtraron por asociación. La regularización de cresta se eligió dentro de cada entrenamiento de 46 personas mediante validación dejando fuera otra persona. El valor cero de un rasgo no se interpreta como ausencia de la célula.
- Los cálculos por proyección se comprobaron contra el reajuste directo de particiones. La raíz del error cuadrático medio (RMSE) y el error absoluto medio (MAE) se expresan en las unidades de pendiente publicadas. El R² usa como denominador la variabilidad respecto a la media global y puede ser negativo.

| Referencia | Añadido | MAE | RMSE | R² |
|---|---|---:|---:|---:|
| Media | — | 0,04198 | 0,05168 | −0,044 |
| Básica | — | 0,04017 | 0,04818 | 0,093 |
| Básica | Proporción Sst | 0,03576 | 0,04415 | 0,238 |
| Básica | Fracción sin clase | 0,03909 | 0,04734 | 0,124 |
| Básica | Composición de 18 subclases | 0,03532 | 0,04349 | 0,261 |
| Básica | ARN de L2/3 IT | 0,04328 | 0,05199 | −0,056 |
| Básica | Proporción Sst y ARN de L2/3 IT | 0,03455 | 0,04189 | 0,314 |
| Ampliada | — | 0,03496 | 0,04302 | 0,277 |
| Ampliada | Proporción Sst | 0,03298 | 0,04111 | 0,339 |
| Ampliada | Fracción sin clase | 0,03520 | 0,04417 | 0,238 |
| Ampliada | Composición de 18 subclases | 0,03554 | 0,04384 | 0,249 |
| Ampliada | ARN de L2/3 IT | 0,03674 | 0,04452 | 0,225 |
| Ampliada | Proporción Sst y ARN de L2/3 IT | 0,03149 | 0,03765 | 0,446 |

Resultados (`modelos.tsv`). El ajuste con Sst y ARN es aditivo. Que la mejora dependa de qué variables entran juntas no demuestra interacción causal. Las mismas 47 personas inspiraron decisiones previas, por lo que este ejercicio solo compara diseños.

### Controles posteriores del ejercicio de predicción

Al repetir 60 divisiones en cinco grupos se comparó el cambio en cada partición frente a la misma referencia. En el modelo ampliado y con Sst explícita, el ARN de L2/3 redujo el RMSE en 53 de 60 repartos, L4 en 50, L5 en 45 y astrocitos en 5. Sin Sst explícita, el ARN de L2/3 mejoró en 6 de 60. Al quitar a los seis donantes marcados por el atlas como gravemente afectados que entraron en los 47, el ARN de L2/3 con Sst mejoró en 54 de 60. Seis de ocho marcas de los 49 elegibles estaban presentes tras aplicar el mínimo de núcleos. Cada partición reutiliza donantes. Estabilidad y ajustes técnicos (`estabilidad.tsv`).

Se repitió la selección de penalización bajo permutaciones de residuos de cada modelo sin ARN. La prueba es de una cola para el descenso en el error cuadrático medio. Las personas se mantuvieron enteras y se aplicó Holm a las cuatro comparaciones. Las primeras 9.999 permutaciones (`nulo_arn.tsv`) dieron p ajustada = 0,0500 para la referencia ampliada con Sst. La extensión única a 99.999 (`nulo_arn_extendido.tsv`) dio 0,04736. Antes de ajustar, 0,01184, con error de simulación aproximado de 0,00034. La corrección no cubre toda la búsqueda del proyecto ni garantiza la intercambiabilidad de los residuos. El umbral no es una frontera científica.

Se utilizó un [estudio de tiempo y temperatura del tejido](https://pmc.ncbi.nlm.nih.gov/articles/PMC13021938/) y se diferenciaron dos fuentes. La figura 3E trae 200 identificadores, de los que 194 se mapearon. En la tabla suplementaria 5, cruzar los genes con log₂ FC superior a 1 y p ajustada inferior a 0,05 en los cinco contrastes por ENSG sin versión da 271, de los que 160 aparecen en la matriz. No reproduce los 237 mencionados en el artículo. Se denomina intersección propia. Solo 30 de los rasgos mapeados están en ambas listas. No se calculó la puntuación TTRUTH.

Con la referencia ampliada y Sst, esos 160 dieron RMSE de 0,03460, frente a 0,03765 con todo el ARN. Al quitar esos 160 del ARN completo quedó en 0,03694. La lista de la figura 3E dio 0,04020. Se probaron 999 paneles sin reemplazo dentro de cada lista, del mismo tamaño y distribución aproximada en quintiles de media y desviación de log₂(1 + CPM) de los 47 donantes. Los propios miembros se excluyeron del conjunto de candidatos. Los rasgos no se emparejaron por correlación entre genes o relación con la enfermedad. Diez paneles igualaron o mejoraron la intersección propia y 472 la figura 3E. Esto exige investigar sesgo técnico o respuesta al estrés sin asumir que todos esos genes son artefactos. No se puede atribuir a los 160 una capacidad protectora.

Origen de los genes (`origen_genes_tiempo.tsv`) · Controles de tiempo (`control_tiempo.tsv`) · Paneles emparejados (`comparacion_paneles.tsv`) · Tabla suplementaria (`origen.tsv`) · Datos de la figura (`origen_figura.tsv`)

## 6. Reproducción y límites

Los archivos locales están en work/plataforma19. Se usó el entorno Python 3.12 de source/.venv con numpy, pandas, scipy, pyarrow y requests. h5py y openpyxl se leen del directorio vendor del banco. Se necesita el [banco local del 16](../datos16/LEEME.md), los agregados de [neuronas17](../neuronas17/LEEME.md), el CSV de anotaciones en D y acceso a los originales de los [datos espaciales de Allen](https://registry.opendata.aws/allen-sea-ad-atlas/). Los originales obtenidos de fuentes externas permanecen en local para investigación. No se distribuyen registros de participantes en la propuesta interactiva.

1. Ejecutar calidad.py, cortes.py, geometria.py, quien.py, combinar.py y doble.py desde esta carpeta. El último ejecuta también ocultar.py y control_ocultar.py. espacio.py lee los bloques de datos espaciales en caché o los solicita con el ETag del inventario. Los mapas generales de la cohorte se contrastan con los informes anteriores.
2. Ejecutar prediccion.py, estabilidad.py, control_arn.py, y después control_arn.py con la opción --ampliar. El último programa comprueba que las primeras 9.999 permutaciones coinciden.
3. Ejecutar fuente_tiempo.py, control_tiempo.py y control_paneles.py. La primera descarga consulta el suplemento original y extrae solo la hoja necesaria de la fuente comprimida para la figura 3E. El ejercicio de tiempo y temperatura no replica el programa de los autores.
4. Generar el informe con construir.py. Convertir este documento a la página de métodos con el Python del sistema y metodo.py. Ejecutar verificar.py y node validar.cjs para auditar números, enlaces y comportamiento de los controles. El manifiesto (`manifiesto.tsv`) incluye las huellas SHA-256, que identifican los ficheros concretos de la ejecución.
5. Se corrigió una frase en el informe del 17 y su plantilla. AC005519.1 es cuarto y CCDC18 quinto en la tabla de L2/3 IT. No se alteró ningún cálculo del día 17. El archivo previo de huellas se preservó. errata.py documenta esa corrección y no forma parte del análisis.

Fuentes de Seattle según el [catálogo de Allen](https://brain-map.org/consortia/sea-ad/our-data), el [artículo original](https://www.nature.com/articles/s41593-024-01774-5) y la [prepublicación multirregional](https://www.biorxiv.org/content/10.64898/2026.07.01.734821). Los datos y las fuentes de terceros conservan sus condiciones de uso. La pregunta sobre mecanismos requiere pruebas externas y funcionales. No hay un resultado de eficacia terapéutica en este trabajo.
