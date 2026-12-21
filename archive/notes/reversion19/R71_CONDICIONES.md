[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Cuando una medida correcta se atribuye al animal equivocado

**20 de diciembre de 2026, UTC · Revisión de ChEMBL 37 y del entrenamiento de la plataforma.** El equipo había encontrado un error al interpretar una predicción de P‑gp. Al buscar medidas experimentales para contrastarla apareció un segundo problema, esta vez en una fuente pública. La condición experimental cambia mucho la lectura. Hay que guardarla junto al número.

## Un resultado comprobable sin el laboratorio

La [ficha de CHEMBL4823491](https://www.ebi.ac.uk/chembl/api/data/assay/CHEMBL4823491.json) describe ratas sin la bomba P‑gp. He comparado sus [28 actividades](https://www.ebi.ac.uk/chembl/api/data/activity.json?assay_chembl_id=CHEMBL4823491&limit=1000) con la [hoja de datos original de Watanabe y colaboradores](https://doi.org/10.1021/acs.jmedchem.0c02011.s002), dentro del trabajo sobre [predicción de exposición cerebral](https://pubmed.ncbi.nlm.nih.gov/33619967/). La columna Q da la exposición libre de cerebro respecto a plasma en animales de tipo silvestre (WT), con el transportador presente. La columna U expresa la condición sin la bomba (KO).

**Los 26 identificadores de compuesto que enlazan directamente coinciden con Q. Ninguno coincide con U.** Usé una tolerancia absoluta de 0,0005 para cifras dadas con tres decimales. Los otros dos registros dan el mismo resultado. El segundo grupo debe mantenerse separado.

| Comprobación | Coincidencias WT | Coincidencias KO | Cambian de lado en 0,25 | Mediana de KO/WT |
|---|---:|---:|---:|---:|
| Mismo identificador de compuesto | 26/26 | 0/26 | 13/26 | 7,25 |
| Incluyendo los dos enlaces documentales | 28/28 | 0/28 | 13/28 | 6,75 |

La relación con [dasatinib](https://www.ebi.ac.uk/chembl/api/data/compound_record/3610753.json) se apoya en el identificador de compuesto padre. [Bepotastina](https://www.ebi.ac.uk/chembl/api/data/compound_record/3610750.json) enlaza por nombre. El registro de la base y la estructura de la hoja tienen distinta especificación estereoquímica. No usé el parecido de las cifras para elegir qué fila comparar. 0,25 es una regla histórica del equipo. No es un umbral de eficacia. Contar estos cambios ilustra el riesgo de confundir columnas.

| Sustancia | Valor archivado | WT, columna Q | KO, columna U |
|---|---:|---:|---:|
| Verapamilo | 1,860 | 1,860 | 27,405 |
| Quinidina | 0,065 | 0,065 | 4,750 |
| Risperidona | 1,378 | 1,378 | 5,746 |

También comprobé los cuatro [ensayos contiguos](https://www.ebi.ac.uk/chembl/api/data/assay.json?document_chembl_id=CHEMBL4823245&limit=100) en las 28 mismas sustancias. El reparto total de CHEMBL4823490 coincide aproximadamente con la columna S de animales sin la bomba. La diferencia máxima es 0,00538, en astemizol. Las dos fracciones libres de CHEMBL4823488 y CHEMBL4823489 encajan con H e I, presentadas en la hoja como mediciones in vitro. En la base, la descripción alude a concentraciones en animales y el campo de actividad utiliza Fu. El cociente de transporte de CHEMBL4823487 se ajusta a L, P‑gp de rata, con diferencia máxima de 0,00445. Por ello conviene revisar cada ensayo por separado.

La propia hoja permite otra comprobación. Al multiplicar el reparto total por la fracción libre cerebral y dividir por la fracción libre plasmática se obtiene Q a partir de O, y U a partir de S. Se cumple en los 46 y 47 casos numéricos disponibles, respectivamente, con error relativo máximo de 2,3 × 10⁻¹⁶. Este control valida el cálculo de las columnas. La asignación biológica última se debe confirmar con los autores o los conservadores de la base. No se puede descartar otra equivocación en la documentación de origen.

[Verificador sin dependencias externas](../../code/reversion19/verificar_watanabe.py) · Diferencias de las 140 actividades (`r71_watanabe_comparacion.tsv`) · Borrador de consulta en inglés, sin enviar (`R71_CONSULTA_CHEMBL.md`). El verificador lee el XML de la hoja dentro del XLSX. También se usó un lector Calamine independiente. Descargué dos veces las fuentes pequeñas y obtuve la misma huella de la tabla de resultados. La instantánea SQLite de 30.480.314.368 bytes y la API concuerdan para el ensayo central.

## Consecuencia en las 460 estructuras de entrenamiento

La plataforma emplea una extracción del conjunto [CMD‑FGKpuu](https://github.com/zyrlia1018/CMD-FGKpuu), descrito en [Zou y colaboradores](https://pubmed.ncbi.nlm.nih.gov/40340403/). El programa de preparación (`prepare_datasets.py`) convierte las 509 filas en 460 estructuras y reúne observaciones repetidas mediante media geométrica.

**En este ensayo concreto, conservaría los números y marcaría la discordancia de la etiqueta.** En las filas locales identificadas como ChEMBL2023 se reproducen las 28 cantidades del ensayo. Coinciden 27 por clave completa frente a ChEMBL 37 y una al considerar el compuesto padre. Las cifras de las 28 corresponden a WT. Ocho tienen además otras observaciones en la entrada local. Identidad de estructura y valor no prueba toda la cadena de procedencia. Dos aparecen entre las entradas que se vuelven a revisar de R2 a R7, risperidona y paliperidona. Ninguna se encuentra entre las 259 de R3 y R4.

**Un problema distinto sí llega a las medias.** En tres casos hay dos valores en la extracción, ambos asociados exactamente a la misma estructura, que encajan con condiciones experimentales diferentes del [estudio de Bundgaard y colaboradores](https://pubmed.ncbi.nlm.nih.gov/22112383/). La media reproduce exactamente el objetivo de entrenamiento de la plataforma.

| Control farmacológico | Rata de referencia | Rata con deficiencia de mdr1a | Objetivo entrenado |
|---|---:|---:|---:|
| Aripiprazol | 0,19 | 0,64 | 0,349 |
| Desvenlafaxina | 0,38 | 1,20 | 0,675 |
| N‑desmetilvenlafaxina | 0,34 | 2,00 | 0,825 |

Para aripiprazol el 0,64 también coincide con el ratón deficiente. El archivo local no guarda el identificador de ensayo necesario para resolver esta ambigüedad. La media de 0,19 y 0,64 cruza el corte del equipo. Aripiprazol aparece en R2 y no supera el filtro geriátrico anterior. No se deduce que cambie una decisión clínica. La predicción de un modelo tampoco se corrige sustituyendo la cifra de una fila al final.

Coincidencias por ensayo (`r71_wat_solapamiento.tsv`) · Control y deficiencia, con identificadores de actividad (`r71_wat_mezclas.tsv`) · Cobertura por fuente (`r71_wat_origen.tsv`) · [Código de cotejo local](../../code/reversion19/r71_herencia.py).

## Regla que aplicaría desde ahora

Guardar por separado el identificador de estructura, la especie, el genotipo, si hay otro fármaco presente, el tipo de muestra y el momento. Agrupar únicamente dentro de condiciones comparables. Reservar las mediciones de animales con una bomba ausente para estimar la contribución de ese transportador. Cuando no puede recuperarse la condición, comprobar la conclusión excluyendo el dato. Las discrepancias se mantienen señaladas. Los datos originales y el registro de ChEMBL permanecen intactos.

La prioridad para alzhéimer sigue siendo exigir un cambio funcional coherente además de exposición. Un buen cociente de penetración puede acompañar a una molécula sin utilidad clínica o con toxicidad importante. Este control no ofrece una pauta terapéutica.
