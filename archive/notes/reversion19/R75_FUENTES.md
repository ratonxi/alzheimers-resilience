[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Procedencia, licencias y alcance de la revisión 7.5

21 de diciembre de 2026. Esta copia local de investigación y los materiales adjuntos se destinan al uso no comercial. Cada conjunto conserva sus condiciones. Los artículos describen los datos de partida. Las reclasificaciones, comparaciones y conclusiones de la revisión son nuestras.

## Clasificación de transportadores

Nada J. Daood, Sean R. Carey, Elena Chung, Tong Wang, Anna Kreutz, Mounika Girireddy, Suman Chakravarti, Nicole C. Kleinstreuer, Jacqueline B. Tiley, Lauren M. Aleksunes y Hao Zhu. [Machine Learning Modeling for ABC Transporter Efflux and Inhibition](https://pmc.ncbi.nlm.nih.gov/articles/PMC12587445/), incluidas las secciones sobre curación, desarrollo y nuevas predicciones. Se incluyen sin cambios las tablas del [suplemento s002](https://doi.org/10.1021/acs.molpharmaceut.5c01065.s002), con la licencia del depósito [CC BY‑NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). El trabajo principal tiene licencia CC BY 4.0. El archivo de entrada (`PMC12587445__mp5c01065_si_002.xlsx`) se usa para la clasificación por estructura completa. Se seleccionaron filas y se cambiaron los rótulos al construir las tablas de análisis.

Para el cotejo de valores de especie se incluye un extracto transformado de la [tabla de Watanabe y colaboradores](https://doi.org/10.1021/acs.jmedchem.0c02011.s002) con la comparación cuantitativa de la revisión 7.1. El enlace al registro de la actividad de cada ensayo y su fuente se conserva en las tablas.

[ChEMBL 37](https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/releases/chembl_37/), EMBL‑EBI. Se mantienen los términos [CC BY‑SA 3.0](https://creativecommons.org/licenses/by-sa/3.0/) para los extractos y la base adaptada de ChEMBL. Se filtran ensayos, se relacionan estructuras y actividades y se añaden campos de contexto. Se incluyen las respuestas públicas de la API usadas como verificación del [ensayo CHEMBL2077339](https://www.ebi.ac.uk/chembl/api/data/assay/CHEMBL2077339.json). Las notas de fuentes (`r75_evidencia_contextual.tsv`) y el cotejo en R6 (`r75_R6_fuentes.tsv`) detallan las interpretaciones de la revisión. El artículo o ficha clínica enlazados son la referencia para el alcance original de cada resultado.

Los modelos de inhibición del laboratorio derivan de la tarea de [Broccatelli y colaboradores](https://tdcommons.ai/single_pred_tasks/adme/), distribuida en Therapeutics Data Commons. No se incluyen sus pesos ni se vuelven a entrenar. Las clasificaciones y resultados por estructura no autorizan un uso clínico.

## Fracciones de proteína

Sofie B. Elmkvist, Camilla K. Thygesen, Pia Jensen, Maria Pihl, Kristine K. Freude, Bente Finsen y Martin R. Larsen. [Proteomic and Phosphoproteomic Characterization of Disease-Associated Alterations in Nerve Terminals and Protein Inclusions of Alzheimer’s Disease Patients](https://doi.org/10.1021/acs.jproteome.5c01160). El archivo adjunto (`pr5c01160_si_002.zip`) corresponde al [suplemento s002](https://doi.org/10.1021/acs.jproteome.5c01160.s002), sin modificar, [CC BY‑NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). Se han calculado razones y contrastes nuevos. Los autores del estudio no evaluaron este análisis. Las huellas de las hojas están en el lector del paquete.

## Atlas celular de Seattle

Seattle Alzheimer's Disease Brain Cell Atlas (SEA‑AD) was accessed on 21 December 2026 from [the Registry of Open Data on AWS](https://registry.opendata.aws/allen-sea-ad-atlas/). Allen Institute, University of Washington y colaboradores. Kyle J. Travaglini, Mariano I. Gabitto, Yi Ding y colaboradores. [Multiregional single-cell profiling reveals shared and specialized cellular vulnerability in Alzheimer's disease](https://github.com/AllenInstitute/SEA-AD_Multiregion_2026). Véanse las [condiciones de Allen Institute](https://alleninstitute.org/legal/terms-use/).

Se han utilizado las matrices públicas de subclase Sst de ARN del 22 de junio de 2026 y de ATAC del 8 de diciembre de 2026, versiones `final-nuclei` de `Multiregion_2026/subclass_objects/`. Las matrices regionales de ARN de STG y DFC se verifican aparte. Las huellas de los archivos se especifican en el módulo de emparejamiento (`multioma.py`) y el listado de archivos regionales (`r75_archivos_regionales.tsv`). La anotación local hg38 del proyecto representa una elección de transcritos. Una ventana definida a partir de esa elección puede abarcar más de un gen. Los resultados nuevos de Seattle se facilitan en forma agregada.

## Material del laboratorio

Los cálculos parten de los paneles archivados, los programas y los modelos del laboratorio local del proyecto, con autorización de su responsable para esta revisión. Se ha creado una versión separada. Se documentan archivos de entrada (`series.tsv`), pesos esperados (`pesos.tsv`), programas consultados (`r75_programas.tsv`), dependencias (`r75_dependencias.tsv`) y campos históricos (`r75_salidas.tsv`). La copia portátil utiliza datos de ensayos informáticos y recuentos simulados. Las claves de siete diseños internos se han retirado. No se distribuye material individual de la cohorte de Seattle.
