[Archivo de investigación](../../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Contraste genético de resiliencia NG00156

17 de diciembre de 2026. El [plan de cálculo](plan.md) se fijó antes de examinar las asociaciones. **Ningún gen supera la corrección por genoma para la resiliencia cognitiva en todos los participantes.** Entre los 50 primeros genes de Seattle, ninguno supera tampoco la corrección específica por la lista de 50 en ninguno de los cuatro análisis.

## Identidad de las muestras y fuente

Se usaron los [cuatro archivos públicos de NIAGADS](https://dss.niagads.org/datasets/ng00156/) de valores p, conjunto fsa000101, versión 2024.03.06. El inventario local (`origen_gwas.tsv`) incluye sus URL, MD5 del distribuidor y SHA-256. Se comprobaron ambas huellas. Son estadísticas agregadas. Los datos no proporcionan tamaños de efecto ni errores estándar para el conjunto de variantes.

El README invierte las descripciones de población de COGRES y COGRES_NC. Se comprobó la identidad con las tablas [S12–S15 del estudio](https://doi.org/10.1093/brain/awaa209) extraídas en el cotejo previo (`genetica_coeficientes_publicados.tsv`). Las 484 asociaciones publicadas de 443 variantes permiten asignar las poblaciones sin ambigüedad. Los valores p coinciden con la tabla correspondiente y con ninguna otra bajo tolerancia relativa de 0,5 %. Auditoría del cruce (`control_poblaciones.tsv`).

| Archivo de resultados por gen | Población y rasgo | Filas coincidentes | Genes con p genómica <0,05 |
|---|---|---:|---:|
| COGRES (`COGRES.tsv`) | Todos, cognición respecto a la esperada por amiloide, edad y sexo | 30 de 30, S12 | 0 |
| COGRES_NC (`COGRES_NC.tsv`) | Sin deterioro, mismo rasgo | 80 de 80, S14 | 0 |
| GLOBALRES (`GLOBALRES.tsv`) | Todos, medida que incorpora educación | 165 de 165, S13 | 0 |
| GLOBALRES_NC (`GLOBALRES_NC.tsv`) | Sin deterioro, medida que incorpora educación | 209 de 209, S15 | 1 |

La publicación de [Dumitrescu y colaboradores](https://pubmed.ncbi.nlm.nih.gov/32844198/) incluye hasta 5 108 personas, con 3 818 sin deterioro. El tamaño por variante puede variar. Las series ACT, ROSMAP, A4 y ADNI contribuyen al metaanálisis. Desconocemos la intersección exacta con las series celulares de Seattle y Chicago.

## Análisis intragénico

- Se descargó [GENCODE v19 GRCh37.p13](https://www.gencodegenes.org/human/release_19.html) y se comprobó el MD5 publicado. Inventario (`origen.tsv`) y coordenadas (`genes_grch37.tsv`). Hay 57 773 ENSG numéricos únicos sin versión, incluidos los no codificantes. Quedan fuera 47 registros de prefijo ENSGR. No hay duplicados de ENSG.
- Cada archivo incluye las mismas 4 840 740 posiciones autosómicas únicas, sin valores p inválidos ni duplicados. Se contaron las variantes de cada intervalo cerrado, incluidos los intrones y sin márgenes. De ellas 2 562 711 caen en al menos un gen y 230 733 en varios. El recuento de cobertura (`cobertura.tsv`) totaliza 2 822 998 pares variante–gen. Los 22 336 ENSG sin prueba quedan con valores p vacíos.
- p_bonf_gen es el mínimo entre 1 y p_min por el número de variantes del gen. p_bonf_genoma aplica además el factor 35 437 de genes con alguna variante. p_bonf_cuatro aplica 141 748 al valor p de gen para cubrir las cuatro tablas. Es conservador cuando los marcadores están correlacionados. Resumen (`resumen.tsv`) y 50 genes por archivo (`primeros50_genetica.tsv`).
- La variante publicada rs2571244 (`variantes_referencia.tsv`) es intergénica con esta referencia, próxima a ATP8B1. En COGRES su p es 0,000416 y en GLOBALRES_NC es 2,26 × 10⁻⁸. Los seis marcadores menores de 5 × 10⁻⁸ de ese último análisis son intergénicos. En esa región, una variante distinta, rs4084699, cae en el pseudogén RSL24D1P11. Es su única variante probada. En GLOBALRES_NC da p de genoma 0,0309 y p de cuatro análisis 0,1236. Por tanto ningún gen supera el ajuste conjunto. La localización no identifica el gen causal.

## Cruce con Seattle

Cruce completo (`Seattle_todos.tsv`), primeros 50 (`Seattle50.tsv`), formato largo (`Seattle50_largo.tsv`), resumen (`Seattle50_resumen.tsv`) y fuentes (`Seattle50_fuente.tsv`). Se mantuvo el orden por p de Seattle y se usó únicamente igualdad exacta del identificador ENSG. El símbolo vigente puede diferir del de 2013.

- De los 19 366 genes elegibles en Seattle, 18 012 figuran en la anotación y 15 740 tienen alguna variante.
- De los primeros 50, 42 tienen anotación y 35 tienen variantes. En COGRES el mejor valor tras ajustar por las variantes del gen es el de TMEM51, puesto 19 de Seattle. Hay 304 variantes y p mínima 0,000056. Resultan p de gen 0,017024 y p para los 50 genes 0,8512. Las columnas genéticas sin prefijo de Seattle50 corresponden a COGRES.
- Los factores 50 y 200 se aplican al valor p de gen como referencia descriptiva para la consulta de Seattle. La selección por otra medición de participantes potencialmente compartidos limita su interpretación. Las correlaciones r son de expresión en Seattle. No indican la dirección del efecto genético.
- Los seis genes históricos (`Seattle_seis.tsv`) se incluyen aparte a petición del investigador. En COGRES, NRN1 tiene una variante con p 0,656351. NAMPT, NMNAT2, SARM1 y WWC1 dan p de gen 1 tras la corrección. SYP está en X y carece de cobertura. Ninguno de los cinco evaluables alcanza p de gen <0,05 en los otros tres análisis.

## Reproducción

Con Python 3.10 o posterior, numpy y requests, y los originales públicos de datos16 ya disponibles, ejecutar dentro de esta carpeta.

~~~powershell
python referencia.py
python gwas.py
python seattle.py
python verificar.py
~~~

El último programa verifica la huella del plan y recalcula las correcciones de todos los genes. Recuenta directamente las posiciones en la tabla principal para los 48 ENSG cartografiados de la selección de 50 y los seis históricos. Comprobación independiente (`verificacion.tsv`) de 5 946 pares variante–gen, con coincidencia de tamaños, mínimos y marcadores. Las cuatro tablas coinciden fila a fila en marcador, posición y alelos.
