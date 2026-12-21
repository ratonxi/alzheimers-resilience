[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Chicago. Un mismo sitio regulador de VGF y varias respuestas distintas

21 de diciembre de 2026. **Dos atlas identifican prácticamente el mismo elemento regulador junto a VGF. La relación entre el ARN de VGF y la conservación global de la cromatina cambia de sentido entre poblaciones.** Incluso dentro de las células inhibitorias, la aparente oposición de VGF y RUNX2 depende del nivel al que se suman las células.

[Plan de análisis](R84_LIU.md) · [Plan de comprobación en núcleos emparejados](R84_LIU_PAREJAS.md) · [Datos del MIT](https://compbio.mit.edu/AD_Multiomic_MultiRegion/) · [Liu y colaboradores, Cell](https://pmc.ncbi.nlm.nih.gov/articles/PMC12573303/)

## Qué significa el signo

El artículo calcula cuánta señal de cromatina de cada núcleo cae en elementos reguladores definidos en controles sin enfermedad. En metodología y en la explicación de la figura 6 identifica los coeficientes positivos con más expresión cuando esa fracción es mayor. Es una medida global de organización del material genético que también puede depender de la calidad de la muestra. El valor de un gen mide la relación con **esa fracción**. No indica la variación por año, por estadio de Alzheimer ni por punto en un test de memoria. El equipo usó 288.480 núcleos con ambas mediciones de buena calidad. Analizamos ahora sus archivos estadísticos públicos. El enlace independiente de las dos matrices se trata por separado.

En 103 tablas de ARN ya filtradas por los autores a FDR < 0,05, con 113.806 filas, hay 566 entradas del panel ampliado de 51 genes (`r84_liu_lista.tsv`). Los coeficientes se conservan según la columna log2FC. La escala de la variable cambia su magnitud. Las líneas vacías en la tabla siguiente indican que el gen no apareció en ese archivo filtrado.

| Grupo | VGF | SCG2 | RUNX2 | NEDD4L | ATP8B1 |
|---|---:|---:|---:|---:|---:|
| Inhibidoras, regiones juntas | +2,29 | +2,14 | −0,92 | +1,50 | — |
| Inhibidoras, prefrontal | +3,16 | +2,54 | −1,34 | +1,88 | — |
| Inhibidoras, entorrinal | — | +4,72 | −4,44 | +1,33 | — |
| Inhibidoras, giro angular | — | +3,28 | — | +1,47 | — |
| PVALB SULF1, regiones juntas | +7,94 | — | +1,29 | — | — |
| PVALB HTR4, regiones juntas | — | — | — | — | −4,78 |

En PVALB SULF1 la FDR de VGF es 0,0421 y la de RUNX2 es 0,00133. Sus dos asociaciones positivas con una tercera variable tampoco demuestran que los dos genes se activen en el mismo núcleo. En las excitatorias de entorrinal y en el subtipo excitatorio GRIK1 CTXND1 del subículo el coeficiente de VGF es negativo, −3,96 y −10,00 respectivamente. Las comparaciones utilizan muestras compartidas.

Datos de expresión (`r84_liu_arn.tsv`) · [Cobertura por archivo](../../tables/reversion19/res/r84_liu_censo_arn.tsv)

## De una zona de 100.000 bases a una ventana de 500

* La tesela de 100 kb que contiene el inicio elegido de VGF tiene coeficiente positivo en las 110 tablas de accesibilidad donde está medida, con FDR < 0,05 en 103. Falta en cinco de 115. Es habitual que las regiones activas también contribuyan a la definición de la puntuación que las predice. No son 110 réplicas ni 110 pruebas específicas de regulación de VGF.
* En las listas de compartimentos activos por estadio, esa tesela aparece en los tres estadios en PVALB HTR4, SULF1 y Chandelier, y en excitatorias L6b. En SST MAFB figura en los dos primeros y falta en enfermedad avanzada. El cromosoma está representado. El dato es de grupos distintos, sin seguimiento de una misma célula ni resolución para saber si se cerró el inicio de VGF.
* El elemento de la matriz conjunta de Chicago se extiende de 101.165.356 a 101.165.856 en chr7, con coordenadas BED de final excluido. Comparte 485 bases con la [ventana de prefrontal](R84_PREFRONTAL_RESULTADOS.md). Se solapa con la ventana de referencia en 57 de 67 conjuntos de pico por subtipo y abarca el inicio 101.165.568, contado desde uno, en 54. En PVALB HTR4 el primer elemento coincidente comparte 475 bases y en SULF1 comparte 425. En SST MAFB coincide en 245 bases y queda fuera el inicio elegido. La unión cubre además 49 de las 50 ventanas externas de control. La coincidencia espacial permite comparar el mismo lugar, pero por sí sola tiene escasa especificidad.

Ventanas y controles (`r84_liu_ventanas.tsv`) · Distancias (`r84_liu_cercania.tsv`) · Intervalos de 100 kb (`r84_liu_dar.tsv`) · Cobertura (`r84_liu_censo_dar.tsv`) · Compartimentos (`r84_liu_compartimentos.tsv`)

## El cromosoma 18 ilustra el peligro de escoger el gen más próximo

La variante de la medida combinada de resiliencia en personas sin deterioro, rs2571244, cae en un elemento de un solo subtipo de la lista, Exc L3–5 RORB PLCH1. rs2571221 cae en cuatro, tres RORB y uno THEMIS NFIA. Ninguno de los dos figura directamente en Exc L6b. En cambio, rs2437035 sí cae en un elemento de L6b y de otros 34 subtipos. Está a 3.158 bases de rs2571244 y a 54 bases del extremo 5′ de la [anotación de ATP8B1 del NCBI](https://www.ncbi.nlm.nih.gov/gene/5205). La [regulación por inicios alternativos](https://pmc.ncbi.nlm.nih.gov/articles/PMC3518472/) hace que esa distancia no identifique por sí misma el inicio activo en cerebro.

La referencia de Ensembl para europeos de 1000 Genomes da r² = 1 entre rs2437035 y rs2571244. Se observa el mismo z fijo en Ext5 para los dos sitios, 4,265 para ATP8B1 y 2,490 para NEDD4L. El p del análisis genético humano combinado cambia de 2,26 × 10⁻⁸ a 1,38 × 10⁻⁷ y el del resultado cognitivo primario de 0,000416 a 0,000855. El r² de una referencia no se traslada exactamente a cada cohorte y la segunda señal no cuenta como corroboración independiente. El estudio genético [ya había identificado esta región](https://pmc.ncbi.nlm.nih.gov/articles/PMC7447518/).

En la primera comprobación solo aceptamos sitios bialélicos de una base con identificación y localización únicas, 72 de 132 marcadores. Al admitir también los sitios de una base con más alelos para **localización física**, se pueden situar 121. Hay acuerdo de coordenadas y compatibilidad de bases en 366 cruces con las asociaciones de expresión de nuestras ventanas. El par G/C de rs2437035 es palindrómico y Ensembl recoge cuatro alelos posibles, rs2571244 y rs2571221 tienen tres. No asignamos una dirección al efecto sobre memoria. En el cromosoma 12, rs12306481 queda a 1.633 bases del elemento más próximo de la unión, pero 22 de 72 posiciones vecinas situadas con r² ≥ 0,8 sí aparecen en elementos de esa unión.

Referencias de LD (`r84_ld_amplio_fuentes.tsv`) · Pares (`r84_ld_amplio_pares.tsv`) · Primera selección (`r84_ld_amplio_equivalencia.tsv`) · Revisión por posición (`r84_ld_snv_posiciones.tsv`) · Elementos por subtipo (`r84_ld_snv_chicago.tsv`) · Cobertura (`r84_ld_snv_cobertura.tsv`) · Compatibilidad de alelos (`r84_ld_snv_equivalencia.tsv`)

## Qué se puede comprobar ahora

Se ha fijado [una prueba específica para el cromosoma 18](R84_CROMATINA_18.md). La pregunta para VGF es si SCG2 y RUNX2 predicen su ARN y la detección de su elemento cercano **entre núcleos del mismo subtipo de la misma muestra**. La pregunta para el cromosoma 18 es con qué ARN se relacionan los tres elementos, sin asumir la respuesta. Este segundo análisis usa las mismas matrices que alimentaron el estudio publicado. Puede refutar una lectura sencilla de sus resultados. No constituye por sí solo una réplica clínica externa.

Inventario de 505 archivos (`r84_liu_fuentes.tsv`) · 126 adicionales (`r84_liu_fuentes_region.tsv`) · [Código de extracción](../../code/reversion19/r84_liu.py) · [Marcadores](../../code/reversion19/r84_gen_amplio.py) · [Posiciones multialélicas](../../code/reversion19/r84_gen_multialelo.py)

## Comprobación de anotaciones y escala de los recuentos

He contrastado los inicios con las anotaciones de [Ensembl](https://www.ensembl.org/Homo_sapiens/Transcript/Summary?t=ENST00000648908), [RefSeq](https://www.ncbi.nlm.nih.gov/nuccore/NM_001374385.1) y las consecuencias informadas por el [servicio VEP](https://rest.ensembl.org/documentation/info/vep_id_post). En la isoforma de referencia ENST00000648908 de ATP8B1, rs2437035 corresponde a la posición **55 de su ARN, en la región 5′ no traducida del primer exón**. El intervalo de la matriz conjunta de Chicago [57.802.826, 57.803.326) abarca la variante y el inicio de esa isoforma. Otros diez transcritos codificantes de la anotación empiezan en 57.803.560, fuera de la ventana. rs2571244 queda antes del inicio, rs2571221 y rs2571218 son intrónicas para la isoforma de referencia. Estar en una región no traducida abre una pregunta sobre la regulación del ARN. Deja por demostrar qué isoforma utilizan las células medidas, qué diferencia introduce el alelo y si hay algún cambio de proteína.

La coordenada que fijamos para VGF difiere en una base de la del transcrito canónico ENST00000249330 en la consulta actual, 101.165.569. Repetí el solapamiento con ambas. Ningún cambio entre los 67 subtipos ni en la unión. Las dos cifras se mantienen en el archivo para evitar mezclar índices de BED y de transcrito.

La matriz de accesibilidad contiene 1.217.165 núcleos, 1.010.153 elementos y 7.561.428.845 entradas distintas de cero, enteras y no negativas. La ventana de VGF se detecta en 48.631 núcleos, la de rs2437035 en 17.303, la de rs2571244 en 5.645 y la de rs2571221 en 5.984. Este recuento incluye células de todo tipo, también las que carecen de pareja. No mide la frecuencia con que cada persona porta la variante. El análisis mide si entra un fragmento en la región, sin leer el genotipo.

Transcritos (`r84_ld_18_transcritos.tsv`) · Anotaciones (`r84_ld_18_anotacion.tsv`) · Comparación de inicios (`r84_ld_18_inicio.tsv`) · Fuentes y huellas (`r84_ld_18_fuentes.tsv`) · Mediciones (`r84_liu_atac_medidas.tsv`) · 553 ventanas (`r84_liu_ventanas_matriz.tsv`) · [Código de anotación](../../code/reversion19/r84_gen_transcritos.py) · [Código de comprobación](../../code/reversion19/r84_gen_inicios.py)
