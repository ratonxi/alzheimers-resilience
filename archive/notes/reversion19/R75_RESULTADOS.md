[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Revisión 7.5 del laboratorio · De la molécula al circuito

**Hay tres cambios de código que conviene conservar.** La inhibición de una bomba deja de excluir moléculas por un supuesto transporte. El análisis de proteína usa las fracciones de terminales nerviosas verificadas. El circuito distingue los empates exactos de las diferencias en el número de disparos. También encontré una segunda transformación logarítmica en el análisis de ARN y un problema de resolución en los intervalos de cromatina.

Para quien busca una vía de recuperación en el alzhéimer, priorizaría averiguar **por qué queda menos VGF en relación con otras dos graninas** y si una neurona sin ARN detectable de SST y VGF conserva alguna señal cerca del inicio de esos genes. Hasta ahora sabemos medir una diferencia en el material que queda en las terminales, con incertidumbre. No hemos medido la velocidad de secreción ni demostrado una recuperación. El mismo patrón de ARN aparece también con poca o ninguna neuropatología de alzhéimer.

La entrega está en una rama separada de archivos. Se ejecutaron las funciones nuevas sobre datos históricos de solo lectura. Este cálculo no reescribe los programas del equipo ni redirige sus procesos. Mientras se verificaba el paquete, el equipo añadió una R8, que se examina aparte. Instrucciones (`R75_INSTRUCCIONES.md`) · [Estudio en Seattle](R75_SEATTLE.md) · [Fuentes y permisos](R75_FUENTES.md)

## 1. Qué cambia al retirar el veto de P‑gp

En la definición del problema (`prepare_datasets.py`) y al emitir la predicción (`score_local.py`), la tarea Broccatelli recibe el nombre `pred_p_pgp_inhibition`. La predicción sirve para llamar la atención sobre una posible interacción. El contrato (`contrato.py`) mantiene cuatro campos de observación separados, sustrato e inhibidor de ABCB1 y de ABCG2. Los datos se enlazan por la clave completa de la estructura de entrada. Una clasificación ausente queda en `UNKNOWN`. No se ha entrenado un estimador de transporte con etiquetas de inhibición.

La aplicación de las reglas históricas (`reglas.py`) está separada de la valoración de los estudios. El índice de exposición prescinde del término de P‑gp. Se comprueba que al cambiar esa predicción a 0, 1 o dato ausente se conserva el índice. Tampoco se utiliza como veto. Se guardan los indicadores comunes de catálogo, identidad química, cobertura de los modelos y antecedentes de advertencias. El hecho de pasar las reglas no acredita actividad, exposición libre cerebral, beneficio ni seguridad.

| Panel disponible | Filas | Pasaban antes | Quitando solo el veto | Sin las excepciones no justificadas | Cambios debidos al veto |
|---|---:|---:|---:|---:|---:|
| R1, comparación histórica | 3.758 | 1.087 | 1.105 | 1.105 | 18 |
| R2 | 3.754 | 885 | 1.079 | 1.077 | 194 |
| R3 | 5.035 | 212 | 452 | 452 | 240 |
| R4 | 1.214 | 32 | 55 | 55 | 23 |
| R5, panel conservado | 190 | 183 | 184 | 184 | 1 |
| R7, panel conservado | 21 | 8 | 11 | 11 | 3 |

La diferencia en R2 son dos excepciones históricas a la regla de exposición. Se recupera el criterio antiguo solo para aislar el veto. Los dos ejercicios adicionales que retiran la predicción de exposición libre o el conjunto de predicciones son análisis de sensibilidad. R6 hereda filas de R5. La correspondencia (`r75_R6_identidad.tsv`) conserva las coincidencias múltiples y el origen elegido. Para ocho combinaciones (`r75_R6_alertas.tsv`) la supuesta competencia por transporte queda sin determinar. No se suma otro panel a los totales.

Volví a ejecutar los modelos con pesos locales en CPU. Primero probé un control de 31 referencias, dos sin estructura utilizable. En los seis paneles, las 13.972 filas reproducen las cuatro decisiones recalculadas en la revisión anterior. La mayor discrepancia numérica entre predicciones cotejadas, incluido el control, fue 2,385 × 10⁻⁷ o menor. No hubo discrepancias por encima de 10⁻⁴. Esto verifica el cálculo. La capacidad del modelo para predecir exposición en personas sigue siendo una pregunta distinta. Diferencias (`r75_modelos.tsv`) · Reglas por panel (`r75_reglas.tsv`) · Totales (`r75_revision.tsv`)

### Cuántas estructuras se habían descartado

Las 461 filas que cambian de R2 a R7 corresponden a **452 claves completas**. Una ya había pasado en otra ronda de ese conjunto. Quedan 451 adicionales con esa definición. Al incluir también R1 se obtienen 469 claves con algún cambio, pero solo 296 adicionales respecto a todo el histórico incluido. No hay un denominador para los registros que el laboratorio no conservó. Los recuentos se refieren a los archivos disponibles.

* En 172 claves reabiertas hay algún aviso previo del conjunto consultado. En cuatro, el aviso estaba en otra fila. En 59 conviene revisar la identidad de catálogo. Los motivos pueden coincidir. Cruce entre rondas (`r75_cruce.tsv`) · Advertencias (`r75_avisos_R2_R7.tsv`)
* En 430 claves falta la clasificación de sustrato para ambas bombas en las hojas S1 y S2 del [estudio de Daood](https://pmc.ncbi.nlm.nih.gov/articles/PMC12587445/). Solo 13 tienen una clase positiva para al menos una. El cruce independiente con ChEMBL encontró mediciones o etiquetas de transporte propio para 16, incluidas siete de las 430. Las discrepancias entre ensayos quedan visibles. [Revisión de los documentos](R75_BOMBAS.md) · 452 fichas (`r75_fichas_documentadas.tsv`) · 52 notas con sus fuentes (`r75_evidencia_contextual.tsv`)
* Al procesar sales y formas químicas distintas, entradas diferentes pueden converger en una misma clave transformada. La tabla de convergencias (`r75_convergencias.tsv`) conserva la distinción con la entrada y señala si cambian las predicciones. Se comparó también la clave antes y después de preparar las estructuras. La identidad de la entrada gobierna el cruce de evidencias.
### Qué cambia en R7 y qué no se puede recomendar

Las tres reaperturas del panel son trazodona, lemborexant y [CHEMBL4863622](https://www.ebi.ac.uk/chembl/explore/compound/CHEMBL4863622). Las dos primeras ya habían sido discutidas con reservas. Solo la tercera figura descartada explícitamente por ese motivo de transporte. La [ficha de actividad de SSTR2](https://www.ebi.ac.uk/chembl/api/data/assay/CHEMBL4841582.json) procede de un sistema celular. La respuesta funcional registrada de 42 nM no mide la concentración en el cerebro ni implica que activar ese receptor sea beneficioso. Las vías de acción de los otros dos fármacos son distintas. Ninguna de las tres reaperturas justifica probar el fármaco como tratamiento del alzhéimer.

Hay que conservar la revisión de interacciones antes de cualquier indicación. Por ejemplo, la [ficha de citalopram](https://cima.aemps.es/cima/dochtml/ft/60884/FT_60884.html) contraindica la asociación con medicamentos que prolongan el QT. La [ficha de trazodona](https://cima.aemps.es/cima/dochtml/ft/78585/FT_78585.html) describe ese riesgo, somnolencia e hipotensión ortostática. Los resultados del programa no son una propuesta de medicación ni permiten cambiar un tratamiento.

Tres anotaciones sustituyen a las inferencias del antiguo informe de R7.

* [GSE233679](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE233679) corresponde a NMN en endotelio pulmonar y coronario. No sirve para atribuir un resultado a nicotinamida en una neurona.
* En [NEAT](https://pubmed.ncbi.nlm.nih.gov/39671543/) el objetivo primario de la nicotinamida fue p‑tau231 en líquido cefalorraquídeo y no mostró beneficio significativo. La diferencia en CDR‑SB fue secundaria, con p = 0,03 sin ajuste múltiple. Las otras escalas clínicas no mostraron diferencias significativas.
* Los datos de [entrectinib y 19q12](https://pmc.ncbi.nlm.nih.gov/articles/PMC12647632/) y de [LN229](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE214965) no establecen que se pueda restituir la función de una interneurona Sst humana con alzhéimer mediante una diana concreta.

## 2. Qué queda en las terminales nerviosas

En el [suplemento de Elmkvist y colaboradores](https://doi.org/10.1021/acs.jproteome.5c01160.s002), S2 y S3 corresponden a material insoluble. S5 y S6 corresponden a sinaptosomas de F4 y F3. El lector comprueba huella, hoja y accesión, incluidas O15240 para VGF y Q9Y2J0 para RPH3A. En cada muestra se resta al logaritmo en base dos de la proteína la media de los logaritmos de la referencia. La comparación responde a una razón respecto a una media geométrica. SCG23 representa SCG2 y SCG3. La referencia de cinco proteínas es SYP, SYN1, SYT1, SNAP25 y STXBP1.

| Razón en alzhéimer frente a controles | S5, 6 frente a 5 | S6, 10 frente a 9 | p exacta S5 y S6 | Holm en 16 contrastes |
|---|---:|---:|---:|---:|
| VGF / SCG23 | −34,8 % | −34,8 % | 0,0022 y 0,0084 | 0,0346 y 0,1170 |
| RPH3A / cinco proteínas | −26,2 % | −29,5 % | 0,0368 y 0,0333 | 0,3327 y 0,3327 |
| SCG23 / cinco proteínas | +1,5 % | −2,5 % | 0,9156 y 0,8153 | 1 y 1 |

La caída relativa de VGF es la señal de mayor interés. El intervalo de confianza del 95 % del cambio va de −47,8 a −18,6 % en S5 y de −51,8 a −11,7 % en S6. Las pruebas exactas enumeran las asignaciones de grupos. Los intervalos son de Welch en escala logarítmica y no se ajustan por multiplicidad. Al incluir las 29 comparaciones de las cuatro fracciones, el mínimo p ajustado por Holm es 0,0628. Las referencias, proteínas y fracciones del mismo trabajo pueden estar relacionadas. No se contabilizan como cohortes independientes.

La cantidad de VGF sin dividir por otra proteína cae un 17,0 % y un 36,9 %, con mayor incertidumbre. No saber cuánto había al principio ni cuánto se liberó impide distinguir entre menos producción, menos transporte, más degradación y más secreción. Los sinaptosomas son una mezcla de terminales, sin identificación de neuronas Sst individuales. Resultados completos (`r75_elmkvist.tsv`) · Lector (`round7_granin_dcv_vs_ssv_dissection.py`)

## 3. Qué diferencia una red que cambia de idea de una que conserva la primera pista

En la simulación original se realizaron por separado una prueba con una pista y otra con un distractor. Una fracción de 1 debe empatar con otra fracción de 1, con independencia del número de disparos. Al añadir una constante al denominador se rompían **16.043 empates** entre comparaciones de fracciones de las 24 áreas ROC. El cálculo con enteros asigna medio punto a empates y fracción cero a silencios, y conserva también la lectura condicionada a que haya actividad. En la ventana tardía de referencia, el área corregida es 0,711. El 37 de 64 de la tabla anterior se refería a un único grupo activo. En los 64 distractores hubo un máximo único. [Explicación y seis áreas](R75_GANADOR.md)

La prueba secuencial comienza con el patrón 0. La segunda pista, en dos continuaciones del mismo ensayo, es válida para el 1 o ambigua entre el 2 y el 3. Se puntúa cambiar al 1 en la primera rama y conservar el 0 en la ambigua. Las dos ramas se leen de 200 a 600 ms tras acabar la segunda pista. Un silencio o un empate no es un acierto estricto.

| Condición | Cambia a 1 de 64, tandas A y B | Mantiene 0 de 64 | Resuelve ambas ramas de 64 |
|---|---:|---:|---:|
| Referencia | 64 y 63 | 0 y 0 | 0 y 0 |
| Cambio de ganancia lenta, activación y energía | 61 y 58 | 22 y 25 | 19 y 19 |
| Aumento fuerte de vía rápida | 64 y 64 | 0 y 0 | 0 y 0 |
| Restitución de ganancia lenta | 64 y 64 | 0 y 0 | 0 y 0 |
| Cambio combinado | 64 y 64 | 2 y 0 | 2 y 0 |
| Ganancia 1,1 y decaimiento de 28 ms | 64 y 64 | 0 y 1 | 0 y 1 |

Estas cifras proceden de la relectura del archivo secuencial (`r75_control_secuencia.tsv`). El resultado desaconseja usar el parecido con la referencia como sustituto de memoria útil. Conservar el primer patrón frente a una pista ambigua es una regla elegida para esa tarea. También puede representar persistencia excesiva o una ventaja previa de la primera población. Se publica la condición sin primera pista para investigarlo. Las etiquetas del modelo no describen pacientes, puntuaciones cognitivas ni la fisiología real de una proteína.

El [diseño del cruce siguiente](R75_CIRCUITO.md) separa dos posibles lugares de acción de la vía lenta y varía el techo y el tiempo de recarga del contenido vesicular rápido. Este documento no atribuye un resultado a ese cruce en curso. El modelo carece de una medición directa de la V‑ATPasa o del flujo de VGF. El código del simulador (`simular.py`) y el cálculo de contrastes (`cruce.py`) están incluidos para que las hipótesis queden comprobables.
