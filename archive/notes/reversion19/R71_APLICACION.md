[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Qué conviene cambiar en la plataforma de investigación

**20 de diciembre de 2026 · Respuesta al último mensaje de la Ronda 7**

**Sí, aplicaría las tres correcciones en una copia comprobable y conservaría la R7 original.** Especificaría además cómo detectar los fallos que se repetirían si se corrigieran solo las etiquetas. He preparado una versión separada, con funciones que se pueden importar y una ejecución sobre las tablas de origen. Se puede comparar decisión a decisión sin reemplazar los resultados históricos ni iniciar un servicio externo.

## Encargo que enviaría al equipo

> Incorporad en una versión separada la distinción entre inhibición y transporte, las fracciones de Elmkvist identificadas por accesión y la lectura exacta de los disparos. Conservad la R7 de referencia. Para comparar, quiero la decisión original, la que cambia solo el veto y la que retira también las excepciones sin medición verificable. Registrad especie, compartimento, ensayo y fuente. Las predicciones sirven para plantear preguntas. Si falta un dato experimental debe quedar desconocido.
>
> En la simulación comprobad los valores de cada ventana, incluida la señal anterior a la pista. Evaluad por separado actualizar, ignorar una distracción y recuperar el patrón previo, manteniendo el mismo ruido. Comparad los dos sentidos del efecto de RPH3A y distinguid disponibilidad de vesículas, su llenado y respuesta del receptor. Conservad a la vista los casos en que se contradicen las medidas.
>
> Para las neuronas de Seattle comprobad la escala de X y de la capa de recuentos antes de transformar, y cuánto cambian las conclusiones dentro de cada persona. Quiero separar una diferencia molecular, una función observada y una reversión. Un resultado favorable en una red simulada no demuestra estas tres cosas.

Este texto es un borrador local. No he enviado mensajes ni he lanzado `/swarm`. El adjunto es un informe de un equipo local que coteja resultados anteriores. Repetir un cálculo con los mismos datos acredita reproducibilidad aritmética. Una replicación biológica requiere otra observación.

## Qué ocurrió con los descartes

La [comprobación anterior](R7_PGP.md) mostró que el algoritmo Broccatelli predice inhibición de P‑gp (ABCB1). En la tabla S2 de [Daood y colaboradores, datos de transportadores ABC](https://pmc.ncbi.nlm.nih.gov/articles/PMC12587445/) hay 51 discrepancias entre inhibir y ser transportado entre 130 estructuras con ambas clasificaciones. La AUC de 0,592 es para la clasificación de sustrato fuera de las conectividades de entrenamiento de P‑gp. Las 506 estructuras incluyen sustancias de otras fuentes que también se usaron en otras tareas del equipo.

| Panel guardado | Filas que cambian al retirar solo el veto | Estructuras completas distintas | Alguna clasificación de sustrato en S2 | Solo anotación en S1 | Ninguna en S1 ni S2 |
|---|---:|---:|---:|---:|---:|
| R2 | 194 | 194 | 13 | 8 | 173 |
| R2, con filtro geriátrico anterior | 30 | 30 | 4 | 1 | 25 |
| R3 | 240 | 236 | 1 | 1 | 234 |
| R4 | 23 | 23 | 0 | 0 | 23 |
| R3 y R4 | 263 | 259 | 1 | 1 | 257 |
| R2, R3, R4, R5 y R7 juntas | 461 | 452 | 14 | 8 | 430 |

La clave es InChIKey completa. Agrupar solo por conectividad reduce las 259 a 249, a costa de poder juntar estereoisómeros. Las filas de R5 y R7 solo abarcan los paneles retenidos. R6 no conserva una tabla equivalente. Hay 451 estructuras nuevas entre las 452 de la última fila al quitar las que pasaban en alguna de esas mismas rondas. En las 30 filas de R2 que superan la criba geriátrica, 8 aún tienen una advertencia destacada en la tabla del equipo. No es un juicio médico de seguridad. Recuento por criterio (`r71_revision.tsv`) · Huella de cada entrada (`r71_proveniencia.tsv`).

**Las 259 estructuras de R3 y R4 se concentran en siete dianas.** Hay 203 en EGFR, 23 en MAPK6, 22 en DGAT1, seis en KDM5B, tres en EP300, una en STK24 y una en FABP5. De las 263 filas, 260 llevan fase máxima 0 en el registro local. La anotación de actividad puede ser una concentración inhibitoria o una constante de unión. La afinidad es insuficiente para deducir una restauración de la neurotransmisión.

### Tres controles del propio panel

| Entrada histórica | Inhibición predicha | Qué se pudo comprobar fuera de la tabla |
|---|---:|---|
| AZD3759 · CHEMBL3623290 | 0,958 | La [publicación de descubrimiento](https://pubmed.ncbi.nlm.nih.gov/26313252/) incluye datos preclínicos de exposición. La [investigación posterior](https://pubmed.ncbi.nlm.nih.gov/27928026/) documentó penetración en el sistema nervioso central y exposición en pacientes oncológicos. |
| Gefitinib · CHEMBL939 | 0,947 | En [modelos experimentales](https://pubmed.ncbi.nlm.nih.gov/20421331/) las dos bombas limitan la entrada al cerebro. |
| Crenolanib · CHEMBL2105728 | 0,781 | [Mathias y colaboradores](https://pubmed.ncbi.nlm.nih.gov/25597754/) observaron transporte por ABCB1 en los sistemas que estudiaron, sin inhibición a concentraciones farmacológicamente relevantes. El registro de R3 para STK24 mide unión. El fármaco tiene otras dianas importantes. |

La dirección de los datos de AZD3759 y gefitinib es muy distinta a pesar de las puntuaciones similares. Las moléculas son controles oncológicos para el programa. No hay aquí una indicación de utilizarlas en personas con alzhéimer.

La única entrada del censo reconstruido de SSTR2 que pasaría las otras seis reglas coincide con [CHEMBL4863622](https://www.ebi.ac.uk/chembl/explore/compound/CHEMBL4863622). Hay [un ensayo](https://www.ebi.ac.uk/chembl/api/data/assay/CHEMBL4841582.json) de activación funcional de SSTR2 humano en células CHO‑K1, con EC₅₀ de 42 nM. El [artículo original](https://pubmed.ncbi.nlm.nih.gov/34626901/) investiga riesgos de hERG y fosfolipidosis de una serie. No atribuyo a esta entrada los resultados de otras estructuras. No veo en ese registro una medida de exposición cerebral, selectividad completa, eficacia sobre las interneuronas o seguridad en personas. La ausencia de información en un registro no implica que no exista en otras fuentes.

## Otros tres fallos que evitaría antes de ordenar los candidatos

**1. Heredar el antiguo orden.** El índice original restaba en la práctica diez centésimas por unidad de supuesta probabilidad de transporte. La versión 7.1 elimina ese término y divide los tres pesos restantes por 0,90. Lo calcula para entradas en el dominio declarado con los datos necesarios y conserva el indicador de inhibición como alerta para estudiar interacciones. No importa las prioridades ni los veredictos anteriores como válidos. En R5 el dominio se aproxima por la regla disponible. La escala de este índice es una decisión del equipo y su utilidad para alzhéimer no se ha demostrado.

**2. Confundir LCR con exposición cerebral libre.** Las dos excepciones de R2 (`score_r2.py`) tienen los valores 1,03 y 0,40, iguales a las predicciones redondeadas. El [estudio de efavirenz en cinco participantes con alzhéimer](https://pmc.ncbi.nlm.nih.gov/articles/PMC9797897/) estudió el metabolito 24‑hidroxicolesterol y otros biomarcadores. En otra población, [Avery y colaboradores](https://pubmed.ncbi.nlm.nih.gov/23295919/) midieron la razón mediana de efavirenz libre **plasma/LCR** de 1,20 en 13 personas. El inverso aproximado es 0,83 para LCR/plasma. En [Mullin y colaboradores](https://pmc.ncbi.nlm.nih.gov/articles/PMC6990847/) la concentración media de ambroxol en LCR correspondió al 11 % de la sanguínea. La distinción entre concentración total y libre importa. Estos datos no respaldan las dos cantidades invocadas como Kp,uu cerebral humano verificado. Mantener el resto de criterios y aparcar ambas excepciones cambia los totales R2 de 1.079 a 1.077 y, con el filtro geriátrico, de 243 a 241. Comparación (`r71_kp_excepciones.tsv`).

**3. Sustituir un filtro por otra estimación imprecisa.** Con los 460 valores fuera de su pliegue, el error absoluto mediano de Kp,uu es de un factor 2,07 y el percentil 90 de 7,05. La AUC en el límite de 0,25 es 0,829. Hay 51 falsos positivos y 53 falsos negativos sobre las etiquetas de referencia. En 33 estructuras con valores repetidos, cuatro caen a ambos lados de ese límite según el registro. Siete de las 259 ya figuran en el entrenamiento de exposición. La predicción de AZD3759 no es validación externa. De las 85 sustancias con datos de rata en la tabla S5 del artículo de transportadores, 45 ya están en ese entrenamiento por estructura. Predicciones fuera de pliegue (`r71_kp_oof.tsv`) · Repeticiones (`r71_kp_versiones.tsv`) · Solapamientos (`r71_kp_solapamiento.tsv`).

## ¿Puede aprenderse el transporte por separado?

Entrené clasificadores para las etiquetas de sustrato de ABCB1 y ABCG2 (BCRP), con cinco particiones, cinco semillas, armazones separados y otro análisis donde las moléculas próximas por huella se mantienen juntas. Son diagnósticos internos. Las etiquetas de S2 proceden de literatura y de distintas reglas de clasificación. La [metodología publicada](https://doi.org/10.1021/acs.molpharmaceut.5c01065) incluye voto por mayoría y representación bidimensional. Conservar una clave completa al cruzar tablas no recupera la estereoquímica perdida en el origen.

| AUC media de los 25 pliegues | P‑gp | BCRP |
|---|---:|---:|
| Usar solo la base de procedencia, armazones separados | 0,753 | 0,753 |
| Árboles con propiedades químicas, armazones separados | 0,793 | 0,780 |
| Árboles, familias próximas juntas | 0,727 | 0,771 |
| Misma fuente mixta y familias próximas juntas | 0,676 | 0,713 |

En la última fila el modelo se ajusta con todas las fuentes disponibles del pliegue de entrenamiento y se evalúa solo dentro de la fuente mixta mayor, ChEMBL para P‑gp o Metrabase para BCRP. La regla de origen sola baja a 0,50 ahí. Las 157 etiquetas de Metrabase para P‑gp son negativas. Las 106 de Shaikh para BCRP también. Son controles de facilidad artificial de la tarea, sin implicar que los algoritmos químicos usen explícitamente el origen. En la hoja S1 solo hay positivos anotados, por lo que no se puede medir especificidad. Los árboles detectan 89 de 197 y 67 de 94 con el umbral 0,5. Esto impide tratar una predicción baja como ausencia de transporte.

Origen (`r71_sustratos_origen.tsv`) · Resultados de todos los modelos (`r71_sustratos_resumen.tsv`) · Grupos (`r71_sustratos_grupos.tsv`) · Positivos de S1 (`r71_sustratos_s1.tsv`). Las 25 pruebas comparten datos entre semillas. No son estudios independientes.

## Dos correcciones físicas

* [Fracciones](R7_TERMINALES.md). Se identifican S2 y S3 como insolubles y S5 y S6 como sinaptosomas F4 y F3. Se comprueba cada muestra por su posición, porque hay una cabecera repetida, y se recuperan accesiones incluso si falta el gen. La reducción de VGF frente a SCG2 y SCG3 es del 34,8 % en ambas fracciones de sinaptosomas. Que quede menos material tras la muerte no fija el flujo previo de secreción.
* Lectura de red (`R7_EMPATES.md`). Dejar la fracción en cero cuando hay silencio, exigir ganador único positivo y comparar fracciones por productos cruzados de enteros. En 768 de 1.536 filas la conductancia GIRK registrada procede de una ventana posterior. Al inicio del tren se obtienen 0,371 nS en la referencia en vez de 1,991 nS. El código reutilizaba también la medida de energía de otra tarea. Cotejo (`r71_red_cotejo.tsv`). Al retirar el sesgo numérico, restaurar la ganancia lenta reduce el distractor en dos series de 64 redes. La variación de AUC normalizada exacta es −0,039 en la primera y +0,016 en la segunda, con ambos intervalos compatibles con cero.

**Decisión científica.** La observación útil es la separación entre cantidad de material, capacidad de liberarlo y ajuste de la respuesta al contexto. El siguiente indicador de interés es si cambia la respuesta ante un presente idéntico cuando se cambia solo la historia previa. Este criterio protege frente a calificar de recuperación un silenciamiento general de la red. Ni los ensayos celulares ni las puntuaciones sintéticas permiten cambiar una pauta clínica.
