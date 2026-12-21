[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# De 452 estructuras a las pruebas que sí se pueden interpretar

**21 de diciembre de 2026 · Versión 7.5 · Evaluación de transporte en la barrera hematoencefálica**

La corrección retira un motivo de descarte. Por sí sola no acredita que una sustancia atraviese la barrera, mejore la memoria o sea segura. Para decidir qué investigar, hace falta distinguir tres preguntas.

1. ¿La propia molécula cruzó una capa de células más fácilmente en un sentido que en el contrario?
2. ¿Lo causó el transportador que se está estudiando? También pueden influir el pH, la permeabilidad pasiva, otra bomba, el modelo celular y los controles disponibles.
3. ¿Qué concentración libre se alcanzó en tejido y plasma de una persona, y con qué consecuencia funcional?

Una ficha puede responder a una y dejar las demás abiertas. El resultado más útil de esta revisión es que se puede comprobar dónde se perdió esa distinción.

**Fichas actualizadas (`r75_fichas_documentadas.tsv`) · 52 observaciones en 23 estructuras (`r75_evidencia_contextual.tsv`) · 134 actividades con enlaces y marcas (`r75_registros_abc.tsv`) · [Plan previo](R75_TRANSPORTE.md).** Las notas por nombre distinguen sustancia, presentación y metabolito. No sustituyen la trazabilidad del material utilizado. Las 34 direcciones de consulta incluyen artículos, datos, fichas regulatorias y registros de origen. Varias corresponden al mismo estudio.

## Una ficha positiva y un artículo que explica por qué

Para midazolam, tanto la descarga SQLite de ChEMBL 37 como la [actividad 10997107](https://www.ebi.ac.uk/chembl/api/data/activity/10997107.json) identifican un resultado positivo de sustrato. El [ensayo](https://www.ebi.ac.uk/chembl/api/data/assay/CHEMBL2077339.json) estudia el paso en células Caco‑2. La diana asignada es ABCB1 humana. El [registro del documento](https://www.ebi.ac.uk/chembl/api/data/document/CHEMBL2073920.json) enlaza el mismo DOI y PMID que el [artículo original](https://pubmed.ncbi.nlm.nih.gov/9822896/).

| Molécula | Registro de sustrato | Predominio de una dirección | Interpretación de P‑gp en ese artículo |
|---|---|---|---|
| Eritromicina | Positivo | Sí | Apoyo parcial |
| Midazolam | Positivo | Sí | Los autores no atribuyeron el paso a P‑gp |
| Ketoconazol | Negativo | Sin predominio marcado | Los autores no atribuyeron el paso a P‑gp |

Los tres registros coinciden entre la copia local de ChEMBL 37 y la descarga de la API. Solo midazolam pertenece a las 452 estructuras. La tabla de las tres lecturas (`r75_control_tres.tsv`) separa las dos comprobaciones. En la primera tabla auxiliar solo se había cotejado la primera fila. Las otras dos estaban marcadas como falsas aunque no se habían comprobado aún. Esta versión la sustituye.

En ese estudio el verapamilo afectó al transporte de eritromicina. No ocurrió lo mismo con midazolam. El patrón de las tres etiquetas coincide con el predominio de dirección. La conclusión sobre el mecanismo difiere para midazolam. Es una razón para pedir que se aclare qué codifica la anotación. No he contactado con los autores ni con la base. Cotejo de las tres actividades (`r75_control_tres.tsv`).

Hay otra causa de discrepancia entre estudios. [Una publicación](https://pubmed.ncbi.nlm.nih.gov/10213372/) clasificó el midazolam fuera de los sustratos. [Otra](https://pubmed.ncbi.nlm.nih.gov/12751631/) lo describió como un posible sustrato de permeabilidad muy alta pese a la escasa asimetría de flujo. Cambiar todas las anotaciones a negativas perdería esa información. Midazolam carecía de clase de sustrato en el suplemento que usamos de partida. No atribuyo a esta ficha un efecto sobre el ajuste previo de la plataforma.

## Alcance del cruce directo

Partí de las 452 claves completas de entrada reabiertas en las rondas 2 a 7. Las hojas S1 y S2 del [suplemento de transporte](https://doi.org/10.1021/acs.molpharmaceut.5c01065.s002) recogen clasificaciones procedentes de bases y literatura. Solo en 22 claves aparece una clase de sustrato en alguna de las dos bombas. En 13 es positiva para al menos una, lo que da 14 pares de estructura y bomba. No transferí a una forma química el ensayo de otra tras retirar una sal.

En la [versión 37 de ChEMBL](https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/releases/chembl_37/) recuperé las actividades atribuidas a las dianas de proteína única humana [ABCB1, P08183](https://www.ebi.ac.uk/chembl/explore/target/CHEMBL4302) y [ABCG2, Q9UNQ0](https://www.ebi.ac.uk/chembl/explore/target/CHEMBL5393). De las 20.967 actividades de ambas dianas, 133 coinciden por estructura completa con 36 de las fichas. Para una estructura más, asenapina, aparece una forma distinta del catálogo. La guardé separada.

| Clasificación de sustrato al principio | Con medida o etiqueta de transporte propio | Solo otro tipo de ensayo | Sin actividad en esta consulta | Sin clave completa en catálogo | Total |
|---|---:|---:|---:|---:|---:|
| Disponible | 9 | 5 | 8 | 0 | 22 |
| Desconocida | 7 | 15 | 398 | 10 | 430 |
| Total | **16** | 20 | 406 | 10 | 452 |

Los **32 registros de 16 moléculas** que sí tratan del transporte propio se reparten entre 14 ensayos y 10 documentos. Todos están asignados a ABCB1. Las 101 actividades restantes incluyen pruebas de otra sonda, consumo de ATP, unión, expresión y resistencia. Las cifras cuentan actividades, con posibles mediciones relacionadas y múltiples extremos de un mismo trabajo. Cada fila conserva el identificador de actividad, el límite si procede, el tipo de relación entre ensayo y diana y las marcas de validez. Cobertura (`r75_cobertura_abc.tsv`) · Tipos de medida (`r75_objetivos_abc.tsv`).

Que una sustancia carezca de ficha en esta extracción no establece que falten datos de transporte en la literatura. El [estudio de fentanilo y sufentanilo](https://pubmed.ncbi.nlm.nih.gov/11964599/) mide el movimiento de ambos. La clasificación de transporte en este cruce por diana aparece solo para sufentanilo. El procedimiento también omite ensayos asignados a otra especie, a un conjunto de proteínas, a la capa celular en conjunto o a una forma química diferente.

### Dos formas de atribuir demasiada certeza a una cifra

* **El cociente depende del control.** En cuatro registros de [Polli y colaboradores](https://pubmed.ncbi.nlm.nih.gov/11602674/) se pueden cotejar las dos permeabilidades con el cociente archivado (`r75_permeabilidad_abc.tsv`). En tres coincide el redondeo directo. Para midazolam, 564 dividido entre 701 da 0,804565 y en la ficha aparece 0,81. Si cada tasa se redondeó al entero, los valores compatibles van aproximadamente de 0,80328 a 0,80585. Hay solapamiento con lo que redondearía a 0,81. No lo clasifiqué como error. Sin la línea parental falta el cociente neto.
* **La especie debe seguir al valor.** De los 32 registros de transporte propio, 28 llevan relación H, asignación por homología. Cuatro llevan D, directa. Dos de estos cuatro pertenecen al [ensayo de Watanabe](https://www.ebi.ac.uk/chembl/api/data/assay/CHEMBL4823487.json), cuya descripción deja abierto el origen de la proteína. Los valores 2,133 y 7,435 de risperidona y paliperidona coinciden, con diferencia menor de 0,0005, con la columna L de rata en la [hoja original](https://doi.org/10.1021/acs.jmedchem.0c02011.s002). Las otras dos actividades D son de una misma molécula, balovaptán, una con límite inferior a 2. Ni las cuatro filas D ni las 28 H cuentan como mediciones de transporte en pacientes. Filas comprobadas (`r75_origen_ratios.tsv`).

## Los trece positivos del suplemento, agrupados por lo que queda por aclarar

| Qué hay que distinguir | Sustancias | Qué aportó la comprobación |
|---|---|---|
| Transporte e inhibición | Haloperidol | S1 dice sustrato. Un [ensayo directo](https://pubmed.ncbi.nlm.nih.gov/17331325/) no encontró diferencia de paso y sí inhibición del transporte de otras dos moléculas. El [estudio en ratones](https://pubmed.ncbi.nlm.nih.gov/18164477/) tampoco observó diferencia de concentración cerebral. |
| Ensayos y compartimentos diferentes | Donepezilo y doxepina | Para donepezilo, [un estudio](https://pubmed.ncbi.nlm.nih.gov/26467765/) describe transporte por ambas bombas. La [ficha de Aricept](https://www.dailymed.nlm.nih.gov/dailymed/drugInfo.cfm?setid=98e451e1-e4d7-4439-a675-c5457ba20975) recoge una prueba negativa de P‑gp. En doxepina también hay diferencias entre el [modelo celular](https://www.accessdata.fda.gov/drugsatfda_docs/nda/2010/022036Orig1s000ClinPharmR.pdf#page=31) y [el ratón](https://pubmed.ncbi.nlm.nih.gov/14550684/). |
| Material sin confirmar | Cipionato y enantato de testosterona | Solo verifiqué la clase secundaria para los ésteres intactos. [La prueba de testosterona libre](https://pubmed.ncbi.nlm.nih.gov/22581381/) evaluó la inhibición del transporte de sulfato de estrona. |
| Célula intestinal y cerebro | Loratadina | Transporte aproximadamente simétrico en [Caco‑2](https://pubmed.ncbi.nlm.nih.gov/22188412/). En [ratón](https://pubmed.ncbi.nlm.nih.gov/12584158/) cambia el cociente entre exposición cerebral y plasmática. |
| Efecto atribuido a más de una bomba | Vandetanib y gefitinib | [Vandetanib](https://pubmed.ncbi.nlm.nih.gov/22633931/) mostró transporte por Bcrp1 en cultivo y contribución conjunta inferida en ratón. En [gefitinib](https://pubmed.ncbi.nlm.nih.gov/20421331/) se vio transporte en ambos sistemas celulares. |
| Sustancia y metabolito | Risperidona y paliperidona | Hay comparación de modelos en [células y ratón](https://pubmed.ncbi.nlm.nih.gov/22691713/). Una parte de los datos procede de medir el [metabolito tras administrar el precursor](https://pubmed.ncbi.nlm.nih.gov/15683552/). |
| Experimentos de transporte y sus límites | Diltiazem, apafant y mefloquina | Los estudios de [diltiazem](https://pubmed.ncbi.nlm.nih.gov/8099333/) y [apafant](https://pubmed.ncbi.nlm.nih.gov/25053619/) respaldan transporte en sus modelos. Para [mefloquina](https://pubmed.ncbi.nlm.nih.gov/11113570/) hay señales indirectas y [diferencias entre enantiómeros](https://pubmed.ncbi.nlm.nih.gov/15023856/). |

No se entrenó un clasificador nuevo con estos ejemplos. Son verificaciones independientes del programa de filtrado. La revisión manual priorizó los 13 positivos y algunos conflictos. No constituye una revisión sistemática de las 452 estructuras. En la tabla ampliada, «sin nota» significa que no existe nota manual para esa pareja en esta entrega. Las fuentes secundarias conservan su propio rótulo. El lector separa incertidumbre de identidad, advertencias, pruebas de otra sonda y medición de exposición libre cerebral en humanos. Ninguna nota activa un filtro de uso o de seguridad.

Extracción reproducible (`actividades.py`) · Clasificación de los 91 ensayos (`contexto.py`) · Lectura por contexto (`documentos.py`). Datos derivados de ChEMBL 37, EMBL‑EBI, [CC BY‑SA 3.0](https://creativecommons.org/licenses/by-sa/3.0/). Se han seleccionado y reagrupado registros y añadido interpretaciones propias.
