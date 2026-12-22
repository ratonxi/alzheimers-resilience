# Research archive · Archivo de investigación

[English overview](../README.md) · [Guía en español](../README.es.md) · [Índice con huellas](INDEX.tsv) · [Cómo participar](../CONTRIBUTING.md)

This collection contains original project materials in Spanish, grouped by the question or series that produced them. **For a reproducible starting point, use the [main analyses](../README.md) first.** Browse [the tests of the stimulation score](topics/R90.md), [the work on human tissue and genetics](topics/R84.md) or [a simulated memory experiment](topics/R8.md). The collection includes plans with no result, failed predictions and corrections. A later analysis can change an earlier conclusion. An entry here does not imply peer review, independent validation or any clinical effect.

## Cómo usar los resultados

- **Para revisar qué se planeó**, empieza por las notas. Comprueba qué resultados ya se conocían al redactar cada plan. La fecha que figura en una nota es la del proyecto. La publicación conjunta en GitHub no acredita un registro prospectivo externo.
- **Para comprobar una cifra**, busca el nombre del archivo en el [índice TSV](INDEX.tsv). Sus columnas identifican la serie, el contenido, el tamaño en bytes, la huella SHA-256 y la ruta. El mismo conjunto de datos aparece en varias carpetas. Dos análisis de las mismas personas cuentan como evidencia relacionada.
- **Para reconstruir un análisis**, revisa el programa y sus entradas antes de ejecutarlo. Estos programas conservan la organización interna del proyecto y a menudo requieren archivos intermedios, dependencias, rutas o módulos que no se distribuyen. Algunos descargan ficheros grandes o escriben resultados. Trabaja sobre copias en un entorno aislado. Los nombres de archivos sin enlace son pistas de procedencia.
- **Para proponer una réplica**, especifica la población, la medida, el sentido esperado, la unidad de análisis, los controles negativos y qué resultado cambiaría la conclusión. [Abre una tarea](https://github.com/ratonxi/alzheimers-resilience/issues) en español o en inglés. No publiques registros médicos ni filas de participantes.

## Recorridos recomendados

| Pregunta | Dónde empezar | Qué revisar con especial cuidado |
| --- | --- | --- |
| ¿Qué tipos celulares pueden faltar en una autopsia? | [Plataforma de observación](notes/plataforma19/LEEME.md) y [resistencia celular](notes/resistencia19/LEEME.md) | Cambios de identidad, de recuperación del tejido y de abundancia absoluta pueden producir recuentos parecidos. |
| ¿Se puede distinguir activación de composición celular? | [Plan en cultivo](notes/reversion19/R90_COMPARAR.md), [respuesta observada](notes/reversion19/R90_COMPARAR_RESULTADOS.md) y [prefrontal](notes/reversion19/R90_PREFRONTAL_RESULTADOS.md) | El mismo cociente de ARN puede variar porque cambia el numerador, el denominador o ambos. |
| ¿Qué señales aparecen en el mismo núcleo? | [Contrastes de Chicago](notes/reversion19/R84_LIU_PAREJAS_RESULTADOS.md) | Una asociación de detección de ARN no implica una asociación en la accesibilidad de la cromatina. |
| ¿Los indicios genéticos convergen en un gen? | [Análisis por región](notes/reversion19/R84_GENETICA_LOCAL_RESULTADOS.md) y [anotación de la variante](notes/reversion19/R84_LIU_RESULTADOS.md) | Coexistencia física, correlación entre marcadores y expresión compartida no bastan para identificar el gen causal. |
| ¿Añade información sobre memoria? | [Memoria en Seattle](notes/reversion19/R84_MEMORIA_RESULTADOS.md), [otras medidas](notes/reversion19/R84_SCG2_MEMORIA_RESULTADOS.md) y [dos bancos de tejido](notes/reversion19/R84_TEJIDO_RESULTADOS.md) | La selección de las personas y de las regiones modifica la predicción. Comprueba también los resultados desfavorables. |
| ¿Puede haber información sin actividad visible? | [Red de cinco factores](notes/reversion19/R8_CINCO_RESULTADOS.md) y [ejemplo reproducible](../studies/synthetic-memory/README.md) | Las redes artificiales dependen de sus ecuaciones, del apoyo a las respuestas y de cómo se cuentan los silencios. |

## Catálogo

| Serie | Notas | Programas | Tablas |
| --- | ---: | ---: | ---: |
| [Fuentes y controles de adquisición](topics/datos16.md) | 1 | 25 | 0 |
| [Primer barrido de resiliencia](topics/hito.md) | 2 | 14 | 0 |
| [Tejido neuronal y evolución de la cognición](topics/hito2.md) | 2 | 13 | 0 |
| [Sinapsis, actividad cerebral y cognición](topics/hito3.md) | 3 | 15 | 0 |
| [Actividad al codificar escenas y evolución de la memoria](topics/hito4.md) | 5 | 18 | 0 |
| [Neuronas supervivientes, proteínas y genética](topics/neuronas17.md) | 9 | 25 | 0 |
| [Sesgos de observación y simulación](topics/plataforma19.md) | 4 | 22 | 0 |
| [Tipos celulares, regiones y pruebas de robustez](topics/resistencia19.md) | 52 | 178 | 0 |
| [Transcriptoma, anatomía y controles iniciales](topics/earlier.md) | 139 | 275 | 0 |
| [Sinapsis, péptidos y estado celular](topics/synapse.md) | 31 | 40 | 0 |
| [Patología y lesiones coexistentes](topics/pathology.md) | 20 | 33 | 0 |
| [Actividad, fisiología y memoria](topics/activity.md) | 4 | 24 | 0 |
| [Proteínas, especificidad y espectros](topics/proteins.md) | 39 | 41 | 0 |
| [CA1, tiempos de respuesta y decodificación](topics/ca1.md) | 13 | 27 | 0 |
| [Recuerdo de pares de palabras y registros eléctricos](topics/pal74.md) | 21 | 28 | 0 |
| [Contexto, conducta y actividad eléctrica](topics/c74.md) | 23 | 38 | 0 |
| [Tau, controles y modelos experimentales](topics/tau73.md) | 23 | 24 | 0 |
| [R6 · Comprobaciones de hipótesis y controles externos](topics/R6.md) | 75 | 117 | 0 |
| [R7 · Terminales, circuitos y transporte](topics/R7.md) | 21 | 27 | 0 |
| [R7.1 · Validación fuera de muestra](topics/R71.md) | 15 | 28 | 0 |
| [R7.2 · Sensibilidad a las definiciones y a los filtros](topics/R72.md) | 6 | 0 | 0 |
| [R7.3 · Eventos y registros de memoria](topics/R73.md) | 18 | 12 | 0 |
| [R7.4 · Dinámica de la recuperación](topics/R74.md) | 11 | 18 | 0 |
| [R7.5 · Comparaciones en tejido y circuitos simulados](topics/R75.md) | 17 | 16 | 14 |
| [R8 · Recuerdo, silencio y plasticidad en redes artificiales](topics/R8.md) | 16 | 33 | 38 |
| [R8.4 · Tejidos humanos, cromatina, genética y memoria](topics/R84.md) | 57 | 84 | 52 |
| [R8.9 · Separación de mecanismos en la red simulada](topics/R89.md) | 1 | 2 | 0 |
| [R9.0 · Respuesta en cultivo y relación con el tejido adulto](topics/R90.md) | 10 | 19 | 18 |

## Límites de esta edición

Las notas y el código son una selección de trabajo asistido por IA. Se han retirado referencias personales, directorios locales y materiales de terceros, se han adaptado enlaces y rutas, y se han normalizado las terminaciones de línea. Las tablas incluidas contienen resultados de los análisis y de las simulaciones. Las matrices originales, los identificadores, las claves de enlace, los expedientes individuales y los recursos con acceso restringido quedan fuera. Las huellas de esta edición se refieren a los archivos publicados. Las notas históricas también pueden mencionar huellas de la ejecución original.

Desde la raíz del proyecto, `python verify_archive.py` comprueba el inventario, las huellas y los enlaces internos del archivo sin ejecutar ninguno de los programas históricos. El control de integridad no valida métodos ni resultados. Las instrucciones y las condiciones vigentes del conjunto original tienen prioridad sobre cualquier nota antigua. Consulta [las fuentes](../docs/SOURCES.md), la referencia específica de cada análisis y la [licencia del código original](../LICENSE). Las simulaciones y observaciones de tejido no justifican usar moléculas ni modificar tratamientos.
