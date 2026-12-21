[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Banco de datos humanos sobre resiliencia cognitiva

16 de diciembre de 2026 · Abrir catálogo y buscador (`Banco_resiliencia_20261216.html`) · Inventario de fuentes (`fuentes.tsv`) · Acceso y borradores (`SOLICITUDES.md`)

El objetivo es averiguar qué se conserva en las personas que mantienen mejor la cognición de lo que cabría esperar por sus lesiones de alzhéimer. Esta entrega prepara los datos y comprueba su comparabilidad. No prueba eficacia de medicamentos. El banco se mantiene en local y no incorpora archivos clínicos de particulares.

## Qué haría primero

1. **Seguir la evolución de las mismas personas.** En Seattle usaría como desenlace principal la pendiente cognitiva global de ACT. Hay 69 personas, 49 con cambio neuropatológico de alzhéimer intermedio o alto. En el giro temporal medio se conservan las 49 en el conjunto publicado y 48 en el análisis que retira los componentes marcados. Examinaría también los dominios por separado. Los 12 participantes de UWADRC con visitas carecen de las pendientes proporcionadas para ACT. Se podrían analizar en un modelo longitudinal aparte.
2. **Comprobar el resultado en proteína.** La hoja S19 de Huang contiene 329 muestras de Chicago con nueve módulos. En ella hasta 69 parejas de las categorías AsymAD y ADD pueden compartir códigos Braak y CERAD. En ROSMAP la definición de ADD empleada por estos autores puede incluir deterioro leve. Las hojas de Banner y Baltimore son una comprobación externa con menor comparabilidad. Reservaría una réplica independiente antes de mirar asociaciones moleculares.
3. **Separar causas alternativas.** Medir cuánto cambia la señal al incluir LATE, distribución de cuerpos de Lewy, microinfartos y enfermedad vascular. Mantener los datos originales con sus ausencias. Una prueba no realizada no equivale a una lesión ausente.
4. **Pasar de la asociación a una hipótesis concreta.** Priorizar señales con dirección compatible entre tejido, subclases y proteínas, y después comprobar genética y función en cohortes independientes. Una mayor expresión al fallecer puede ser una consecuencia de la preservación.

### El límite que cambia el diseño

Comparabilidad por cohorte (`solapamiento.tsv`) y recuentos por estrato (`estratos.tsv`). Para cada combinación idéntica de códigos dentro de una serie, el máximo de parejas uno a uno sin reposición es el menor tamaño de los dos grupos. Se suman esos mínimos entre estratos. El cálculo no selecciona parejas concretas, no equilibra edad o sexo y no comprueba que las lesiones sean idénticas. Los códigos de CERAD cambian entre series. No mezclar sus valores numéricos.

| Serie | Grupos originales o filtro | Máximo con los mismos códigos |
|---|---|---|
| Huang S19, ROSMAP | 89 AsymAD y 162 ADD | 69 con Braak y CERAD |
| Huang S18, Banner | 45 AsymAD y 92 ADD | 7 con Braak y CERAD |
| Huang S20, UPenn | 20 AsymAD y 49 ADD | 0 con Braak y CERAD, grupos sin solapamiento en estos códigos |
| Huang S21, Baltimore prefrontal | 9 AsymAD y 17 ADD tras Braak ≥IV y CERAD ≥2 | 2 con Braak y CERAD |
| Seattle ACT intermedia o alta | 21 sin demencia y 28 con demencia | 12 con Braak y CERAD, 8 al igualar también LATE y la categoría binaria de Lewy |
| Allen ACT, Braak ≥IV y CERAD ≥2 | 8 sin demencia y 28 con demencia | 7 con Braak y CERAD |

En la prueba de sensibilidad con edad y sexo (`soporte_edad_sexo.tsv`) se usaron los grupos AsymAD y ADD completos de cada hoja publicada. Se añadieron el sexo registrado y los tramos de edad de cinco años, con un último tramo de 90 años o más por la censura de los datos. En Chicago el máximo pasó de 69 a 68 al exigir mismo sexo y a 57 al añadir edad. En Banner pasó de 7 a 5 y en Baltimore prefrontal de 2 a 0. Es una comprobación exploratoria posterior. No se utilizaron resultados moleculares para formar los estratos.

Este diagnóstico comprueba dónde hay personas comparables. Los modelos continuos pueden aprovechar otras observaciones si se explicitan sus supuestos y se evita extrapolar entre grupos separados. No cabe afirmar que haya 300 participantes independientes con fenotipo común, ni que se alcance potencia para un efecto del 9 %. Hay que definir el efecto, la variable, el nivel de error, los ajustes, la dependencia y los datos ausentes antes de estimar potencia.

### Cómo tratar la composición neuronal

- **Análisis principal en tejido.** Estimar la asociación de la señal sináptica con la trayectoria cognitiva a carga de lesiones comparable. No descontar de entrada NeuN, proporción neuronal o genes neuronales generales. Esas variables pueden contener parte del fenómeno que interesa.
- **Análisis complementario.** Examinar por separado la abundancia relativa de núcleos recuperados, la expresión dentro de cada subclase y una versión ajustada por composición. Ajustar por composición cambia la pregunta. Una reducción del efecto no prueba mediación. La selección de núcleos, el protocolo y la fragilidad del tejido pueden cambiar las proporciones.
- **Análisis técnico.** Distinguir bibliotecas, región, lote, calidad del ARN e intervalo post mortem. Las regiones se repiten en una misma persona. Especificar de antemano una región y un desenlace principales. Agrupar por donante las particiones de validación. Evitar ajustar simultáneamente decenas de variables con 49 participantes. Corregir la multiplicidad por familia de hipótesis y presentar incertidumbre y controles negativos. No elegir el modelo por su valor p.
- **Replicación.** Las series de ROSMAP reaparecen en varias publicaciones y ACT en dos recursos de Seattle. Ni los módulos proteicos, ni las células, ni las visitas, ni las regiones cuentan como nuevas personas. Las visitas se conservan separadas de los ensayos moleculares para evitar multiplicar filas por accidente.

## Seattle, del tejido al núcleo

Procedencia y licencias (`LEEME.md`) · Control núcleo por núcleo (`LEEME.md`) · Objetos S3 por prefijo (`resumen_s3.tsv`) · Ficheros externos en D

| Tabla o carpeta | Unidad y uso |
|---|---|
| Personas (`personas.tsv`) | 84 filas. La clave local id coincide con el trabajo anterior. Donor ID es la clave pública. Se verificaron APOE, estadio Braak, estado cognitivo, ADNC, sexo, LATE y Lewy contra las 117.743 filas de origen. |
| Visitas (`visitas.tsv`) | 639 filas de 81 personas, 551 visitas ACT y 88 UWADRC. Una combinación id y visit por fila. Una pendiente repetida en varias visitas cuenta una vez. |
| Cobertura por región (`cobertura_regional.tsv`) y por subclase (`cobertura_subclase.tsv`) | Personas con datos, pendiente, pendiente con ADNC intermedia/alta y disponibilidad de las tres copatologías. La columna de copatologías indica que se midieron. No indica que las tres estén presentes. Selección de 43 donantes para siete regiones con menos lesiones concomitantes. |
| Índice de bibliotecas (`indice_bibliotecas.tsv.gz`) | 117.743 filas. archivo y fila_0 remiten al H5AD de la subclase. Se conservan método, preparación, supertipo y número de núcleos. Los índices empiezan en cero. |
| Expresión y panel (`expresion_panel.tsv.gz`) | 12.479 combinaciones de id, región y subclase. Sumas de UMI sin normalizar de 87 símbolos. suma_X es el total de UMI de los 36.601 rasgos. nucleos mide núcleos recuperados. No mide la cantidad de neuronas vivas en el cerebro. |
| Matrices completas por subclase y genes (`genes.tsv`) | Cada NPZ contiene X, con columnas en el orden de genes.tsv y filas indicadas por matriz y fila_npz_0 en el panel. Las sumas se conservan como enteros. Las 29 matrices H5AD de origen siguen disponibles con resolución de biblioteca y supertipo. |
| Panel definido (`panel.tsv`) | Las siete firmas y el control del estudio anterior se conservan. Se añadieron candidatos exploratorios de sinapsis, respuesta energética, genética y axón. ATP5A1 es un nombre anterior de ATP5F1A. WWC1 codifica KIBRA. El ARN de WWC1 no mide por separado CT-KIBRA. |
| Sensibilidad (`expresion_sensibilidad.tsv.gz`) y cobertura (`cobertura_sensibilidad.tsv`) | La versión alternativa excluye 20 preparaciones con experiment_component_failed. Afecta a 1.475 filas y 22.855 núcleos. Quedan 12.402 grupos y 83 personas. La marca técnica no basta para decidir qué parte de un ensayo combinado falló. Se ofrecen ambas versiones. |
| Hipocampo (`HIP_nucleos_con_senal.tsv.gz`) y temporal medio (`MTG_nucleos_con_senal.tsv.gz`) | Número de núcleos con al menos un UMI de cada gen, por donante y subclase. El archivo regional de D con sufijo _panel.npz guarda UMIs y genes. La fila se identifica en _indice.tsv.gz. Se cotejan sumas de UMI, núcleos y los 87 genes contra los agregados de origen. |

Las matrices de [Allen](https://brain-map.org/consortia/sea-ad/our-data) se interpretan con su [cuaderno oficial de agregación](https://github.com/AllenInstitute/SEA-AD_Multiregion_2026/blob/a7dd08bf2157246bf453c988f7e7090a95b72197/00_data_curation/00_single_nucleus_multiome/06_finalize_data_assets/05_build_pseudobulk_objects.ipynb). X de los agregados contiene sumas. En las matrices por núcleo se usa la capa UMIs. Los recuentos dependen de la profundidad de secuenciación. No comparar sus magnitudes crudas entre muestras. La fracción de núcleos con señal tampoco equivale a densidad sináptica.

En personas.tsv, casi es la pendiente global publicada y memoria, ejecutiva, lenguaje y espacial son las otras pendientes. adnc usa 0, 1, 2 y 3 para ausente, baja, intermedia y alta. late usa 0 a 3 y un ausente si no clasificable. lewy marca las categorías límbica y neocortical, y se incluye la clasificación completa. microinfartos es el logaritmo natural de uno más el recuento no macroscópico, conservado asimismo en su escala original. Las medidas regionales y los indicadores de MTG proceden del [procesamiento previo](../../code/hito/preparar.py). APOE está disponible como genotipo en las 84 personas. No equivale al genoma completo.

## Consultar cualquier gen

En un control descriptivo de profundidad (`profundidad_panel.tsv`) hay al menos 10 UMI de cada uno de los seis genes NAMPT, NMNAT2, SARM1, WWC1, NRN1 y SYP en la suma de núcleos L2/3 IT de cada una de las 49 personas ACT con patología intermedia o alta del giro temporal medio. En hipocampo, la subclase Sub-CA1 alcanza esa cifra en 18 a 20 de las 20 personas según el gen. Las 20 están incluidas en las 49. Los umbrales de 1, 10 y 50 UMI son una descripción exploratoria de la cantidad de señal. No establecen niveles biológicos normales, potencia estadística ni un mecanismo protector. Esta comparación usa la versión publicada completa.

En esta carpeta, con Python 3.12 y las dependencias de análisis, se puede ejecutar el siguiente ejemplo. El intérprete disponible en el equipo es source/.venv/Scripts/python.exe. En PowerShell se puede sustituir python por & $vp tras definir $vp con esa ruta.

    python consultar.py NRN1 SYP NPTX2 NMNAT2 SARM1 NAMPT WWC1 --region MTG --subclase "L2/3 IT" --nombre ejemplo_MTG
    python consultar.py NRN1 SYP NPTX2 NMNAT2 SARM1 NAMPT WWC1 --region MTG --subclase "L2/3 IT" --sensibilidad --nombre ejemplo_MTG_sensibilidad

Resultado del ejemplo (`ejemplo_MTG.tsv`) y sensibilidad (`ejemplo_MTG_sensibilidad.tsv`). Se puede omitir el filtro de región o de subclase. Se aceptan símbolos y códigos Ensembl únicos. Los CPM son descriptivos. Usar modelos apropiados para el análisis inferencial.

## Resto de fuentes y límites

- Proteómica individual por módulos de Huang (`LEEME.md`) y tablas de Chicago (`LEEME.md`). Los ocho resultados de Yu se extrajeron del resumen de PubMed, el suplemento de JAMA no se recuperó. Los paneles de 52 y 40 contienen señales peptídicas y pueden repetir proteínas. Los estudios se solapan. Las 61 fichas de Synapse no contienen microdatos.
- Neuritina, BA6 y BA37 (`proteinas_BA6_BA37.tsv`). Hay 7.788 filas por área y 7.787 identificadores de proteína distintos, con BAX repetida. La cuantificación TMT original (`proteinas_TMT_sin_corregir.tsv.gz`) ofrece 10.426 filas y 286 canales previos a corrección de lote. Faltan las claves completas para atribuir esos canales a donantes. No son 286 personas. [Publicación](https://pmc.ncbi.nlm.nih.gov/articles/PMC10233303/).
- MIT (`MIT_indice.tsv`). Los [427 participantes](https://compbio.mit.edu/ad_aging_brain/) incluyen a los 48 del [estudio de seis regiones](https://compbio.mit.edu/ad_multiregion/). En los 1.552 archivos de resultados descargados, 192 son copias byte por byte de tablas de otro directorio. Se mantienen los originales y un extracto sin duplicados (`MIT_panel.tsv.gz`) con los genes del panel y los ocho de Yu. Son resultados por gen y subgrupo celular. No se asignan efectos publicados a personas concretas.
- TACA (`LEEME.md`). Los 110 registros etiquetados como resilientes proceden de ROSMAP. El depósito GSE326002 contiene cultivos y queda fuera de las réplicas clínicas.
- Microdisección (`LEEME.md`) y Allen, Londres, Países Bajos, Kentucky, GSE48350 y Lieja (`LEEME.md`). GSE9770 y GSE5281 muestrean grupos de neuronas mediante captura, con estadios y series diferentes. GSE28146 comparte 30 participantes con GSE1297. El estudio de Lieja es una muestra de adultos sanos. No permite inferir una respuesta individual.
- Mount Sinai (`mount_personas.tsv`). Las tres plataformas suman 2.004 perfiles, 1.053 combinaciones donante-región y 118 personas. Las 84 elegibles por Braak ≥III y placas >0 incluyen siete adicionales de GPL570 frente al análisis previo de GPL96. Las 84 no constituyen una sola serie homogénea. GPL97 vuelve a medir los mismos tejidos de GPL96. Tabla de muestras (`mount_muestras.tsv`).
- Microglía espacial (`VIB_donantes.tsv`). 24 octogenarios y 20 centenarios del [estudio VIB](https://www.nature.com/articles/s41591-026-04393-8). Para los centenarios, la etiqueta auxiliar se extrajo del título del autor porque phenotype está vacío. CDR y MMSE no son intercambiables. Cobertura (`VIB_cobertura.tsv`).
- GSE263468 (`GSE263468_muestras.tsv`). 244 perfiles y 46 códigos de sujeto. Falta un campo de APOE en una muestra. Se leyeron los campos por nombre para evitar desplazamientos. Un perfil discrepa entre el código del título y el del campo subject. Se marca sin corregir la identidad. El [H5AD externo](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE263nnn/GSE263468/suppl/) queda catalogado por ausencia de cognición individual en los metadatos de GEO.
- Genética NG00156 (`genetica_control.tsv`). Cuatro archivos de 4.840.740 filas válidas cada uno, sin beta ni error estándar. No sumar variantes repetidas ni interpretar el alelo protector a partir de p. La muestra incluye ROSMAP, ACT, A4 y ADNI. El GWAS de riesgo general que se incluye como suplemento aparte no es una medida de resiliencia.
- Coeficientes públicos para 443 variantes (`genetica_coeficientes_publicados.tsv`). Las tablas S12 a S15 del [suplemento de Dumitrescu](https://pmc-oa-opendata.s3.amazonaws.com/PMC7447518.1/awaa209_supplementary_data.zip) aportan 484 asociaciones seleccionadas por p < 0,00001. Incluyen coeficientes y errores estándar por autopsia, PET y metaanálisis. No identifican aquí de forma inequívoca el alelo al que se refiere cada coeficiente. Evitar inferir causalidad, asignar un alelo protector o estimar un efecto representativo de todo el genoma con esta selección.
- Auditoría de etiquetas (`genetica_cotejo.tsv`). En el archivo explicativo de NIAGADS las descripciones de COGRES y COGRES_NC parecen invertidas. Comparando cromosoma, posición y p con tolerancia relativa del 0,5 %, las 30 filas de S12 corresponden al archivo COGRES para todos los participantes y las 80 de S14 a COGRES_NC para el subgrupo sin deterioro. Las 165 de S13 y 209 de S15 coinciden con GLOBALRES y GLOBALRES_NC respectivamente. Ninguna de las otras doce combinaciones coincide. Mantener los nombres de origen y confirmar la discrepancia con el repositorio para uso confirmatorio.
- Suplementos adicionales (`hojas_complementos.tsv`). Incluyen lípidos, glicoproteómica, microproteínas y proteómica en sangre y LCR. La lista de PRIDE PXD072371 (`indice.tsv`) describe archivos remotos de espectrometría. Se guardó la anotación pública de muestras. Los archivos brutos de unos 492 GB no están descargados.
- Edimburgo (`lothian.csv`) permite estudiar marcadores de sinapsis en 22 personas. Las comparaciones moleculares agregadas son distintas de las medidas personales. EEG (`eeg.csv`) y [seguimiento en Dallas](../hito4/LEEME.md) aportan contexto funcional en otras personas.

## Integridad y reproducción

Inventario (`fuentes.tsv`) contiene una línea por fichero de origen, con ruta, tamaño, SHA-256, URL y referencia a eventuales copias exactas. El estado distingue recuperación en esta revisión de entradas reutilizadas. Una fuente descargada puede ser una copia de algo que ya estaba en el equipo. El número de ficheros incluye documentación y metadatos. El total de bytes excluye las matrices derivadas, índices remotos y dependencias. Los archivos de D se identifican con ruta absoluta. Resumen por bloque (`resumen_fuentes.tsv`).

Para verificar en este equipo se usan dos entornos. Python 3.13 dispone de requests y lxml para descargas e inventario. El intérprete 3.12 indicado arriba usa pandas 3.1.2, NumPy 2.5.5 y las bibliotecas locales h5py 3.16.0 y openpyxl 3.1.5. El directorio vendor se agrega al importar integrar_sea.py. No se modificó el entorno del laboratorio. El procesamiento se ejecuta desde esta carpeta. No hace falta red para consultar o recalcular las tablas ya descargadas.

    python inventario_general.py --integral
    python integrar_sea.py
    python sensibilidad.py
    python detalle.py HIP
    python detalle.py MTG
    python comparables.py
    python alternas_tablas.py
    python chequeo.py
    python mit_panel.py
    python comparar_gwas.py
    python soporte.py
    python disponibilidad.py
    python cobertura_panel.py

Para reconstruir el catálogo HTML, ejecutar informe.py después de lo anterior con Python 3.13, markdown y lxml. Usa catalogo.tsv, diseno.css, panel.html, panel.js y las tablas verificadas. Para probar los filtros y enlaces, ejecutar node validar.cjs con Puppeteer y el navegador sin interfaz ya instalado en este equipo. Ejecutar python verificar_banco.py para comprobar cruces y tamaños sin red. La opción --hashes recalcula además cada huella y requiere leer unos 53 GB.

Para obtener de nuevo las entradas, los scripts adquirir.py, mit.py, mit_ampliar.py, regiones.py y las carpetas especializadas documentan las descargas. Los scripts de comprobación de expresiones agregadas y por núcleo leen varios gigabytes. Los datos se almacenan para investigación local. Rigen las licencias y las políticas de cita de cada fuente, incluidas las [condiciones de Allen](https://alleninstitute.org/legal/terms-of-use). No se redistribuyen aquí los datos controlados.
