[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Por qué hay que revisar los descartes por P‑gp

**20 de diciembre de 2026 · Segunda lectura de la farmacología de la Ronda 7**

**El algoritmo aprendió a reconocer inhibidores de la bomba P‑gp. Se usó su salida para descartar moléculas que supuestamente la bomba expulsaba.** Las dos propiedades pueden coexistir. También pueden darse por separado. El hallazgo cambia cómo revisar las decisiones del programa. Ninguna de las moléculas adquiere por ello eficacia, seguridad o exposición cerebral demostrada.

## El error se puede localizar en cuatro pasos

1. El preparador de datos (`prepare_datasets.py`) copia el campo Y, y en las líneas 236 (`prepare_datasets.py`) y 301–304 (`prepare_datasets.py`) identifica el conjunto de Broccatelli. Tanto la [definición de Therapeutics Data Commons](https://tdcommons.ai/single_pred_tasks/adme/) como el [artículo original](https://pubmed.ncbi.nlm.nih.gov/21341745/) explican que la tarea es la inhibición de ABCB1.
2. El entrenamiento (`train_local_gbdt_mpnn.py`) asigna esa etiqueta a la tarea pgp_broccatelli. Verifiqué que las 1.212 moléculas procesadas coinciden con la tabla de evaluación en compuesto, pliegue e indicador. La capacidad interna de distinguir inhibidores es alta, con área bajo la curva ROC de 0,942 al evaluar cada molécula fuera de su pliegue de entrenamiento.
3. En el lector, líneas 189 y 202 (`score_local.py`), la salida se guarda con el nombre `pred_p_pgp_efflux`. La puntuación global (`score_local.py`) recompensa que el número sea bajo. Las líneas 963 a 971 (`round7_dcv_rph3a_sstr_pharmacology.py`) exigen además que sea como máximo 0,50. La predicción de la relación libre cerebro/plasma (Kp,uu) procede de otro modelo.
4. La línea 985 (`round7_dcv_rph3a_sstr_pharmacology.py`) incluye las cifras 131 y 241 en el texto. El bloque que se ejecuta (`round7_dcv_rph3a_sstr_pharmacology.py`) descarga SSTR2 para completar una estructura, puntúa un panel de 21 que incluye tres ejemplos de SSTR4 y uno de SSTR2, y no guarda el barrido completo. Lo reconstruí con las fuentes y los modelos del equipo.

## Prueba externa de la diferencia entre las dos propiedades

En la tabla S2 de [Machine Learning Modeling for ABC Transporter Efflux and Inhibition](https://pmc.ncbi.nlm.nih.gov/articles/PMC12587445/) hay 607 sustancias con clasificación de transporte por P‑gp y 5.282 con clasificación de inhibición. La intersección por identificador químico completo permite distinguir cuatro resultados. Son clasificaciones de datos recopilados de distintos ensayos. Excluí las predicciones de sustrato de la hoja S5.

| 130 compuestos con ambos datos | Transportado | Sin transporte detectado |
|---|---:|---:|
| Inhibe | 52 | 18 |
| Sin inhibición detectada | 33 | 27 |

Las dos etiquetas discrepan en **51 de 130**. Con otra regla que también reúne algunas sales, discrepan en 52 de 131. La [FDA distingue estas funciones](https://www.fda.gov/drugs/drug-interactions-labeling/drug-development-and-drug-interactions-table-substrates-inhibitors-and-inducers). Estos resultados tampoco permiten trasladar automáticamente la etiqueta de transporte de un ensayo a la barrera hematoencefálica de una persona.

Recalculé las predicciones con los modelos guardados. Las **84 comprobaciones** de los 21 ejemplos del equipo por cuatro medidas dieron error máximo cero. Los resultados frente a la clasificación de transporte son los siguientes.

| Panel de transporte | n | AUC e intervalo de muestreo 95 % | Sustratos entre los que puntúan ≥ 0,80 |
|---|---:|---:|---:|
| Tabla S2 completa, con solapamiento | 607 | 0,606 [0,564, 0,650] | 90 / 152 |
| Excluidas estructuras del entrenamiento P‑gp | 506 | **0,592 [0,544, 0,642]** | **77 / 130** |
| Núcleos químicos diferentes y no vacíos | 431 | 0,605 [0,551, 0,657] | 74 / 124 |
| Excluidas estructuras de los cuatro entrenamientos | 409 | 0,603 [0,547, 0,658] | 67 / 116 |

La exclusión por estructura usa el primer bloque de InChIKey tras la limpieza química del modelo. Es deliberadamente conservadora ante diferencias de estereoquímica. Los últimos dos controles son alternativos. Se remuestrearon 3.000 veces positivos y negativos por separado. Moléculas emparentadas pueden reducir la independencia. Es probable que el algoritmo recoja rasgos compartidos entre las dos propiedades. En las 506 estructuras sin identidad de conectividad en el entrenamiento P‑gp, había 254 sustratos. El umbral 0,80 pasa por alto 177 de ellos y marcaría como sustratos a 53 de los otros 252. Un valor 0,80 no significa una probabilidad calibrada de transporte del 80 %. El porcentaje observado en este panel no estima el de los ligandos SSTR2.

## De dónde salen 131 y 241

Repetí en ChEMBL 37 la consulta a [SSTR2 humano](https://www.ebi.ac.uk/chembl/api/data/target/CHEMBL1804.json) y [SSTR4 humano](https://www.ebi.ac.uk/chembl/api/data/target/CHEMBL1853.json), pChEMBL ≥ 7 y peso molecular ≤ 600, agrupando identificadores de molécula. [ChEMBL explica](https://chembl.gitbook.io/chembl-interface-documentation/frequently-asked-questions/chembl-data-questions) que pChEMBL reúne medidas de potencia y afinidad. El peso por sí solo tampoco clasifica las moléculas como no peptídicas.

| Conjunto | Registros de actividad | Moléculas tras el filtro inicial | Con EC₅₀ | Cumplen las 7 reglas de R7 | Cumplen las otras 6 sin P‑gp |
|---|---:|---:|---:|---:|---:|
| SSTR2, consulta completa | 856 | 241 | 181 | 0 | 1 |
| SSTR4, dos páginas del programa | 1.000 | 371 | 351 | **131** | 151 |
| SSTR4, todas las páginas | 1.309 | 536 | 508 | **228** | 251 |

* En SSTR2, **214 de 241** puntúan ≥ 0,80. El mínimo es 0,526. Ninguna alcanza el corte ≤ 0,50. La frase «todas ≥ 0,80» y la inferencia sobre la expulsión fallan por motivos diferentes. Solo una cumpliría las otras seis reglas. Esto tampoco convierte a esa molécula en una propuesta de tratamiento.
* En SSTR4, los 131 se recuperan al detenerse después de dos páginas, como limita la función de consulta (`round7_dcv_rph3a_sstr_pharmacology.py`). Los 228 de la consulta completa reflejan el mismo criterio informático. Una prueba anotada como EC₅₀, igual que la categoría de ensayo funcional, por sí sola no acredita agonismo selectivo, penetración cerebral medida ni el origen humano del ensayo de barrera.
* Algún sustrato está documentado directamente. La [evaluación regulatoria de paltusotina, pp. 184–185](https://www.accessdata.fda.gov/drugsatfda_docs/nda/2025/219070Orig1s000IntegratedR.pdf#page=184), describe transporte por P‑gp y BCRP. Ese resultado es específico de la molécula. El [ensayo humano de un agonista de SSTR4](https://clinicaltrials.gov/study/NCT04627038) se planteó en dolor. No responde a la pregunta de función en corteza temporal con alzhéimer.

## Qué habría cambiado en el proyecto

Volví a aplicar las reglas de selección de cada ronda a cada fila conservada. Los indicadores originales se reproducen sin discrepancias. La última columna mantiene las demás reglas constantes y omite únicamente el veto por esta puntuación. El ejercicio identifica las decisiones frágiles. No propone aceptar esas filas ni da por superados los controles de seguridad.

| Archivo de cribado | Filas | Pasan | Sin ese veto |
|---|---:|---:|---:|
| R1 (`score_local.py`) | 3.758 | 1.087 | 1.105 |
| R1 con filtro geriátrico del equipo | 3.758 | 846 | 859 |
| R2 (`score_r2.py`) | 3.754 | 885 | 1.079 |
| R2 con filtro geriátrico del equipo | 3.754 | 213 | 243 |
| R3 (`screen_resilience_chembl.py`) | 5.035 | 212 | 452 |
| R4 (`round4_dual_cns_pk.py`) | 1.214 | 32 | 55 |
| R5 (`round5_medchem_media_pk.py`), panel ya seleccionado | 190 | 183 | 184 |
| R7, panel ya seleccionado | 21 | 8 | 11 |

Hay solapamiento. Las filas no se suman. En R5 y R7 las exclusiones anteriores a guardar el panel quedan fuera de alcance. En R6 se usó la cifra en la argumentación sobre combinaciones. No se puede reconstruir un recuento equivalente de descartes. También habría que revisar las clasificaciones que utilizan la puntuación compuesta. En las fuentes originales no he cambiado programas, tablas ni decisiones.

## Qué más corregiría antes de discutir una molécula

* La [serie GSE233679](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE233679) corresponde a mononucleótido de nicotinamida (NMN) en endotelio pulmonar y coronario. La ficha de la Ronda 7 (`round7_dcv_rph3a_sstr_pharmacology.py`) lo traslada a nicotinamida. Son moléculas y contextos diferentes.
* En el [ensayo NEAT](https://pubmed.ncbi.nlm.nih.gov/39671543/) de nicotinamida el resultado primario fue p‑tau231 en líquido cefalorraquídeo y no mostró beneficio significativo. CDR‑SB fue secundario, con diferencia nominal de −1,42 puntos y p = 0,03 sin ajuste por comparaciones múltiples. Las otras escalas cognitivas y funcionales no dieron diferencias significativas. Conviene conservar ambas precisiones.
* La serie de [entrectinib](https://pmc.ncbi.nlm.nih.gov/articles/PMC12647632/) procede de una investigación sobre alteraciones de 19q12 y el [cribado LN229](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE214965) utilizó células de glioblastoma. Un cambio de expresión en esas preparaciones no atribuye causalidad a un receptor concreto en una interneurona humana con alzhéimer.

**Qué haría con la plataforma.** Mantendría la inhibición predicha como una columna para investigar interacciones. Daría campos distintos al transporte por ABCB1, al transporte por BCRP, a la exposición libre cerebral, a la función del receptor y a la toxicidad, con su fuente, especie e incertidumbre. Donde falta medición, marcaría desconocido. La corrección no justifica bloquear transportadores, combinar fármacos ni modificar la pauta de una persona.

[Plan de comprobación](R7_PLAN_BOMBA.md) · [Plan externo](R7_PLAN_BOMBA_EXTERNO.md) · Resultados externos (`r7_bomba_transporte.tsv`) · Origen de los recuentos (`r7_bomba_chembl.tsv`) · Decisiones (`r7_bomba_filtros.tsv`) · Cotejo de modelos (`r7_bomba_control.tsv`) · Cruce de etiquetas (`r7_bomba_pares.tsv`) · Actividades de ChEMBL (`r7_chembl_recuento.tsv`).
