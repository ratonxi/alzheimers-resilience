[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# ¿Qué aporta la genética a la investigación de las neuronas supervivientes?

21 de diciembre de 2026. **La genética de resiliencia que hemos podido cruzar deja sin medir a la mayoría de los marcadores principales de VGF, SCG2 y RUNX2.** Entre las variantes que sí se pueden comprobar, ninguna de las tres moléculas muestra una relación estadística convincente con la cognición esperada para la carga de amiloide. La cobertura impide descartar que haya una relación. Al ampliar la búsqueda a miles de genes, hay dos regiones que merecen una comprobación más fina. Las variantes de ambas regiones ya figuraban en la publicación genética.

[Plan de cruce](R84_GENETICA.md) · [Plan de ampliación por variantes correlacionadas](R84_GENETICA_LD.md) · [Plan para dos zonas del genoma](R84_VECINDAD.md)

## Qué podemos medir

Un eQTL es una variante relacionada con la cantidad de ARN de un gen. En [SingleBrain](https://www.nature.com/articles/s41588-026-02541-x), las [tablas generales](https://zenodo.org/records/14908182) contienen las asociaciones principales por gen y población celular. La combinación suma 983 entradas y 757 personas distintas de ascendencia europea. Incluye series con solapamiento potencial con Seattle y Chicago. La [extensión por sexo y diagnóstico](https://zenodo.org/records/16051904) reutiliza datos de esas cohortes. El estrato de enfermedad incluye deterioro cognitivo leve. La presencia de un resultado en un subgrupo y su ausencia en otro no es una prueba de interacción.

El otro lado del cruce son los cuatro archivos del [estudio de Dumitrescu y colaboradores](https://pmc.ncbi.nlm.nih.gov/articles/PMC7447518/), disponibles en [NIAGADS, NG00156](https://dss.niagads.org/datasets/ng00156/). En total participaron 5.108 personas. La medida primaria es el rendimiento cognitivo sobre lo esperado por amiloide en el conjunto de participantes. La combinada incorpora educación. Existen versiones restringidas a personas sin deterioro. Son desenlaces distintos y no miden el rescate de una memoria en una persona con demencia.

* Se verificaron los 4.840.740 sitios autosómicos de cada archivo, sus posiciones y pares de alelos. Se identificó cada fenotipo por el acuerdo de sus valores p con las **484** líneas de los suplementos publicados, ante la ambigüedad de las etiquetas. S12, S14, S13 y S15 corresponden respectivamente a cognitiva general, cognitiva sin deterioro, combinada general y combinada sin deterioro. Control numérico (`r84_gen_control_poblaciones.tsv`).
* Las posiciones se convirtieron entre hg38 y hg19 y se exigió que el camino inverso devolviera la misma base, además de comprobar los dos alelos. De las 462.653 asociaciones principales, hay 163.853 cruces válidos y 125.495 variantes distintas. Las 286.503 filas adicionales de los estratos se trataron por separado. Alineamiento (`r84_gen_alelos_cis.tsv`) · Procedencia de las 36 tablas (`r84_gen_fuentes_cis.tsv`) · Otras 24 (`r84_gen_fuentes_estratos.tsv`).
* La asignación de los subtipos se cotejó con la tabla 6 del [suplemento de SingleBrain](https://pmc.ncbi.nlm.nih.gov/articles/PMC11908325/), incluida la cantidad de genes comprobados y de resultados con q < 0,05. IN4 corresponde a Pvalb, IN5 a Sncg, IN6 a Sst e IN7 a Vip. En Ext5 coinciden las cifras de capa 6b. Se evita interpretar la identidad de Ast2 y de la tabla adicional MiGA3 por esta vía. Censo por grupo (`r84_gen_subtipos.tsv`).

## Tres genes y 39 genes

| Prueba en las ocho poblaciones inhibitorias | Posiciones con medida | Observación |
|---|---:|---|
| Tres genes, coincidencia directa | 7 de 24 | El valor p más bajo es 0,238 para SCG2 en Pvalb |
| Al admitir una variante correlacionada con r² ≥ 0,8 | 8 de 24 | Solo se añade VGF en Sncg |
| Al reducir el umbral hasta 0,5 | 11 de 24 | Solo para describir la falta de cobertura |
| Panel de 39 genes, directa | 66 de 312 | La menor p, 0,00857, corresponde a NRN1 en Sst, cuyo propio eQTL no alcanza q < 0,05 |
| Panel de 39 genes, directa o r² ≥ 0,8 | 74 de 312 | Son 68 marcadores distintos. El mínimo ajustado por Holm es 1 |

La serie de Pvalb es especialmente instructiva. Para VGF, rs62466344 se asocia a la cantidad de ARN con q = 0,00208. El GWAS no lo recoge. Su sustituto disponible con mayor r² tiene solo 0,511 y no permite inferir el efecto del original. Para RUNX2, rs76415069 tiene q = 0,0635 y tampoco está. Para SCG2, rs17182821 tiene q = 0,0375 y sí está. Su valor p cognitivo es 0,238. El GWAS carece de marcadores dentro de la ventana prefrontal de VGF de 500 bases. El intervalo de 1.093 bases del artículo contiene uno, con p = 0,253.

La búsqueda de sustitutos usó el panel europeo de [1000 Genomes fase 3](https://www.internationalgenome.org/category/phase-3/) mediante [Ensembl](https://rest.ensembl.org/documentation/info/ld_id_get), con un radio de 500 kb. Se eligieron por r², distancia y número de marcador, sin consultar primero su asociación clínica. Se reservaron también los huecos al ajustar la multiplicidad. El valor r² no aporta dirección ni asegura la misma correlación en los participantes. Las tres moléculas (`r84_gen_trio.tsv`) · Sustituciones (`r84_gen_ld_pruebas_trio.tsv`) · [Panel](../../tables/reversion19/res/r84_gen_ld_resumen_panel.tsv) · Ventanas (`r84_gen_ventanas.tsv`).

## Qué apareció fuera del panel

En las ocho poblaciones inhibitorias se revisaron 98.870 asociaciones principales de 13.771 genes. Al exigir q < 0,05 en la expresión y cruce válido quedan 25.575 variantes de 10.321 genes. En el desenlace prioritario, la menor p de resiliencia es 9,63 × 10⁻⁶, que se convierte en 0,246 al corregir por las variantes distintas. Al incluir todos los tipos celulares hay 101.348 variantes con ese criterio. Tampoco hay resultado corregido en la familia completa.

En los dos desenlaces de personas sin deterioro, FMNL3 en Pvalb y CEP170 en Sncg dan p de 1,18 × 10⁻⁶ y 1,55 × 10⁻⁶. Si se eligiera solo uno de esos desenlaces y solo las ocho poblaciones, quedarían 0,030 y 0,040. **Ninguno supera la corrección por los cuatro desenlaces.** Las comprobaciones posteriores aprovechan estas observaciones para generar hipótesis. Barrido general (`r84_gen_barrido_cis.tsv`) · [Análisis por estratos](../../tables/reversion19/res/r84_gen_barrido_estratos.tsv).

### Cromosoma 18

El resultado más interesante para continuar es una anotación posible de una señal conocida. En 2020 se comunicó que rs2571244, próximo a ATP8B1, se asociaba con la medida combinada en participantes sin deterioro, con p de aproximadamente 2,3 × 10⁻⁸. Se observó asociación con metilación prefrontal y en los recursos de entonces no se identificó un eQTL para esa variante. [Artículo y tabla 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC7447518/).

En nuestro cruce, rs2571221, a 9.569 bases, se asocia con expresión de NEDD4L en la clase excitatoria Ext5 de capa 6b, con q = 0,00855. La correlación genética con la variante de 2020 tiene r² = 0,852. El valor p de rs2571221 en el desenlace combinado sin deterioro es 6,01 × 10⁻⁷ y en el cognitivo sin deterioro es 0,000170. En la tabla de excitadoras con enfermedad destaca rs12607645, con r² = 0,712 frente al líder. Su p combinada sin deterioro de 2,31 × 10⁻⁷ equivale a 0,0183 contando solo los 79.309 marcadores distintos de ese cruce, a 0,0733 tras los cuatro desenlaces y a 0,265 en la búsqueda completa por filas y desenlaces de los estratos.

**Hay una razón para comparar NEDD4L con ATP8B1 en este lugar.** Es posible que dos influencias diferentes se hereden juntas o que intervenga otro gen. Por cada gen se ha usado únicamente la primera asociación de expresión. Falta comparar la distribución local completa. La proteína NEDD4L tampoco muestra una relación convincente con la medida longitudinal de Chicago en BA6 o BA37. Se desconoce si modificarla sería beneficioso, neutro o perjudicial.

### Cromosoma 12

Dos variantes vecinas comparten la menor p en este tramo. Frente a rs56737983, los marcadores de FMNL3 en Pvalb y Lamp5 alcanzan r² de 0,984 y 0,938. La lista se amplía a FAIM2, TMBIM6 y KMT2D al incluir estratos. Varias asociaciones de expresión en una región así no cuentan como descubrimientos separados. En el cromosoma 1, las coincidencias de CEP170 y RP11-278H7.1 también muestran r² = 0,965 entre sí. Las tablas de autopsias y PET se examinaron tras seleccionar por el conjunto. No son una réplica independiente.

Marcadores y dos contribuciones al GWAS (`r84_vec_gen_2_lideres.tsv`) · Correlaciones comprobadas (`r84_vec_gen_2_pares.tsv`) · Genes de cada zona (`r84_vec_gen_2_entorno.tsv`) · Proteínas (`r84_vec_gen_2_proteinas.tsv`) · Fuentes y huellas (`r84_vec_gen_2_fuentes.tsv`).

Los cálculos usan estadísticas genéticas públicas de grupos. No se ha estimado la genética de la familia ni se derivan tratamientos. Código principal en [cruce](../../code/reversion19/r84_gen_cruce.py), [correspondencias de coordenadas](../../code/reversion19/r84_gen_mapa.py), [búsqueda de marcadores](../../code/reversion19/r84_gen_ld.py) y [análisis regional](../../code/reversion19/r84_vecindad.py). Se conserva la segunda versión de las tablas regionales porque incorpora el empate en la menor p del cromosoma 12.
