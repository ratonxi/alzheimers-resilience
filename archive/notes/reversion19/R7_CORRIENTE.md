[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Qué significa que se conserve o recupere una corriente lenta

**20 de diciembre de 2026 · Revisión de los receptores y de la propuesta de la Ronda 7**

**La mejor evidencia que encontramos para una explicación alternativa procede de corteza humana viva.** Un grupo independiente registró corrientes lentas en las capas II y III tras bloquear los receptores rápidos. Eran sensibles a un antagonista de GABA‑B. En Seattle, la mayoría de los núcleos de ese tipo con señal de SSTR2 y del canal GIRK2 también muestran los dos componentes del receptor GABA‑B. Una corriente lenta podría recuperarse por más de una vía.

## 1. Qué midieron directamente en seres humanos

En [Phylogenetic divergence of GABAᵦ receptor signaling in neocortical networks over adult life](https://pmc.ncbi.nlm.nih.gov/articles/PMC12056048/) el grupo estudió tejido neocortical de cirugía y en paralelo tejido de rata. En su figura 3 comprobaron la sensibilidad de la corriente a antagonismo de GABA‑B tras estimulación local en presencia de bloqueantes de receptores ionotrópicos. Recalculé los datos humanos de las figuras 2, 3 y 5 desde el [archivo de datos fuente](https://pmc-oa-opendata.s3.amazonaws.com/PMC12056048.1/41467_2025_59262_MOESM4_ESM.xlsx). Promedié primero las células de cada persona. Hay medidas ausentes en algunas células. Los ceros se conservan.

| Medida en capas II–III | Células / personas | Media por persona, IC 95 % | Mediana entre personas |
|---|---:|---:|---:|
| Amplitud de corriente inhibitoria lenta evocada | 22 / 13 | **28,2 pA [13,1, 43,3]** | 28,8 pA |
| Tiempo de subida | 14 / 9 | 33,2 ms [28,6, 37,9] | 32,9 ms |
| Constante de caída | 17 / 10 | 152,4 ms [94,3, 210,5] | 128,4 ms |
| Corriente máxima con agonista GABA‑B | 34 / 19 | 63,1 pA [41,0, 85,2] | 51,8 pA |

Once de trece medias de corriente evocada son positivas y dos son cero. Al omitir una persona cada vez, la media queda entre 24,9 y 30,5 pA. Solo cuatro personas tienen esta amplitud registrada en las dos capas comparadas, de modo que no usaría la diferencia con la capa V para priorizar una intervención. Los intervalos son de Student entre personas. Los distintos ensayos, ventanas de registro y poblaciones no permiten usar 28,2 pA como valor esperado de la propuesta del equipo. Las unidades también importan. El simulador informa de la **conductancia** GIRK en nS, mientras que los investigadores registraron corriente en pA.

Otros grupos mostraron en roedores que las células de somatostatina [pueden modular la transmisión excitadora mediante GABA‑B](https://pubmed.ncbi.nlm.nih.gov/25728691/) y [reclutan estos receptores antes y después de la sinapsis en el giro dentado](https://pmc.ncbi.nlm.nih.gov/articles/PMC11334949/). El trabajo humano estimula una zona y no identifica una única interneurona de origen. Ninguna de estas muestras documenta recuperación de una conexión Sst de una persona con alzhéimer.

## 2. Qué vías pueden coexistir en Seattle

Volví a las moléculas originales de ARN del giro temporal medio en [SEA‑AD](https://brain-map.org/consortia/sea-ad/our-data). El análisis primario usa núcleos de L2/3 IT sin fallo del experimento, con ≥ 4.000 moléculas distintas por etiqueta molecular y al menos tres núcleos de la clase por persona. Considero detección una o más moléculas. KCNJ6 codifica GIRK2. GABBR1 y GABBR2 son los dos componentes del receptor GABA‑B.

| Condición de entrada | Con señal adicional de GABBR1 y GABBR2 | Media dando a cada persona el mismo peso |
|---|---:|---:|
| SSTR2 y KCNJ6 | 92.084 de 102.067 | **87,44 % en 83 personas** |
| SSTR2, KCNJ3 y KCNJ6 | 91.921 de 101.802 | 87,55 % |
| SSTR2 y KCNJ6, tecnología 10Xv3.1 | 81.354 de 89.646 | 87,96 % en 81 personas |
| SSTR2 y KCNJ6, multioma | 10.730 de 12.421 | 85,92 % en 26 personas |
| SSTR2 y KCNJ6, patología intermedia o alta | 61.904 de 69.259 | 86,00 % en 62 personas |
| SSTR2 y KCNJ6, patología nula o baja | 30.180 de 32.808 | 91,69 % en 21 personas |

El recuento conjunto es 90,22 % si se agrupan todos los núcleos sin ponderar por persona. El intervalo intercuartílico entre personas es 84,32–91,89 %. Sin límite de moléculas y con límite de 10.000, las medias son 87,43 y 88,55 %. Al invertir la pregunta, solo el 36,36 % de los núcleos con GABBR1, GABBR2 y KCNJ6 presentan también señal de SSTR2, por término medio entre personas. La coexistencia es descriptiva. Genes con expresión frecuente serán detectables en muchas de las mismas células incluso si actúan por separado. Estas cifras no cuantifican acoplamiento, proteína de membrana, conexión entre dos células o cambio funcional con patología.

## 3. SSTR4 es escaso y su localización está abierta

Para la comparación con el informe utilicé los 1.178.694 núcleos del temporal medio antes de los filtros. En total, 877 aportan alguna señal de SSTR4 y solo 8 tienen dos o más moléculas. En la tabla siguiente apliqué el corte de 4.000, conservando todos los tipos del archivo, media de porcentajes por persona y mínimo de tres núcleos por clase. El conjunto celular seleccionado por el equipo difiere ligeramente.

| Clase celular | SSTR2 detectado | SSTR4 detectado |
|---|---:|---:|
| L2/3 IT | 33,43 % | 0,053 % |
| L5 ET | 93,99 % | 0,114 % |
| L5 IT | 69,20 % | 0,001 % |
| Sst | 6,83 % | 0,006 % |
| Pvalb | 8,59 % | 0,032 % |
| Lamp5 Lhx6 | 51,03 % | 0,695 % |
| Lamp5 | 44,18 % | 0,467 % |
| Vip | 18,07 % | 0,327 % |
| Sncg | 9,68 % | 0,209 % |

El programa del equipo llama ausente a la diana por debajo de un umbral local del 5 % (`round7_dcv_rph3a_sstr_pharmacology.py`). Aunque en estas clases no se alcanza el umbral, se ha descrito por [RNAscope señal de SSTR4 en neuronas glutamatérgicas de capa V del temporal medio humano, figura 8](https://pmc.ncbi.nlm.nih.gov/articles/PMC7589422/). Son dos muestras neuroquirúrgicas. Los autores advierten de la interferencia de lipofuscina. Los experimentos funcionales de ese artículo corresponden a ratón.

### Control por zona, atlas y ARN vecino

Las tres clases Lamp5 Lhx6, Lamp5 y Vip se escogieron después de ver el giro temporal medio. En las sumas por clase y donante con todas las tecnologías y sin componentes fallidos, contienen 620 de 875 moléculas neuronales de SSTR4 en esa región, pese a aportar el 8,9 % del ARN neuronal. En el temporal inferior reúnen 113 de 179 con el 7,6 % del ARN neuronal. Entre las 43 personas del temporal inferior la razón por millón de moléculas es mayor en esas clases en 34, menor en cinco y empata en cuatro. Las regiones comparten sujetos. En el [atlas de Siletti distribuido por Human Protein Atlas](https://www.proteinatlas.org/humanproteome/brain/cell+type/data), las dos categorías de interneuronas reúnen 202 de las 230 lecturas en 49 grupos neuronales corticales, 499.752 núcleos. Estas sumas no son mediciones independientes de proteína.

Hay una dificultad de anotación. En [GENCODE v33](https://www.gencodegenes.org/human/release_33.html) el exón de SSTR4 está dentro de un intrón del ARN largo [AL049651.2](https://www.ensembl.org/Homo_sapiens/Gene/Summary?g=ENSG00000234646) en la misma hebra. La versión consultada de [SSTR4](https://www.ensembl.org/Homo_sapiens/Gene/Summary?g=ENSG00000132671) cambia los extremos. Entre 29 clases, sus perfiles de expresión presentan una correlación de rangos de 0,959. En el temporal inferior el enriquecimiento de 20,9 veces se reduce a 1,21 (p = 0,108 por signos) al comparar la fracción de SSTR4 entre las lecturas asignadas al conjunto de ambos genes. Pueden compartir regulación, o puede haber ambigüedad de lectura del precursor. Ninguna de estas alternativas se ha demostrado.

* La región de cromatina de SEA‑AD que contiene el inicio anotado de SSTR4 contiene también un inicio alternativo de AL049651.2. En las tres clases anteriores hay más señal de ese pico por total de fragmentos contados en las 26 personas con datos de calidad. En las [pistas de CATlas](https://www.catlas.org/data/catlas/humanbrain/bigwig/), los cuatro mayores valores medios a ±500 bases de SSTR4 entre los 24 perfiles explorados son LAMP5 LHX6, LAMP5, SNCG y VIP. Sus máximos locales quedan a 15–35 bases del inicio. Al dividir por la señal de GAPDH mantienen los cuatro primeros lugares. Esto hace plausible una zona de regulación local.
* En 112.736 núcleos neuronales con ambas modalidades y controles de calidad, 132 detectan SSTR4 y 43 de ellos también el pico. Comparando dentro de donante y subtipo y ajustando la profundidad, la diferencia estimada en detección de ARN asociada a detectar el pico es −0,013 puntos porcentuales [−0,090, +0,065]. Para SSTR2 es +2,39 [1,91, 2,87]. El primero tiene mucha menos señal y peor separación del vecino. No se pueden comparar como si la sensibilidad fuese la misma.
* El conjunto de [inicios robustos de FANTOM5 de UCSC](https://genome.ucsc.edu/cgi-bin/hgTrackUi?db=hg38&g=robustPeaks) contiene tres inicios en la misma hebra a ±1.500 bases de SSTR2 y ninguno de SSTR4. Una señal muy escasa puede quedar por debajo de su nivel de detección. El resultado no resuelve la traducción del receptor.

## 4. Qué puede concluir el protocolo longitudinal

La tabla de decisión del equipo (`r7_paired_fast_gaba_vs_peptidergic_protocol.md`) combina información de cinco niveles. Mantendría los resultados separados.

| Observación | Interpretación que admite | Duda que permanece |
|---|---|---|
| Se conserva una respuesta rápida | Sigue funcionando esa respuesta con ese estímulo | Puede cambiar la inhibición durante el tren o la plasticidad de la conexión |
| Señal de fusión en gránulos marcados | Cambia la exocitosis observada | No identifica cuánto péptido maduro sale ni de qué otras células procede |
| Sensor extracelular de somatostatina | Cambia la señal del ligando cerca del sensor | La difusión no identifica por sí sola el par sináptico |
| Corriente residual lenta | Hay una respuesta inhibitoria tardía | Puede incluir GABA‑B y otras entradas. Hacen falta componentes atribuibles por separado |
| Abundancia peptídica en el medio | Cambia el balance entre salida y desaparición en el conjunto | No identifica la terminal, su supervivencia o la fuente del cambio |

El trabajo sobre [TLQP‑62](https://pmc.ncbi.nlm.nih.gov/articles/PMC4502270/) apoya dependencia de la vía BDNF–TrkB. Eso no demuestra que TrkB una directamente el péptido. [TLQP‑21 en macrófagos humanos](https://pubmed.ncbi.nlm.nih.gov/36776827/) ilustra diferencias de potencia y eficacia entre especies y contextos. Tampoco hay razón para convertir una señal de expresión de NTRK2 en porcentaje de neuronas que responderán.

**Hay un problema concreto con el umbral de rescate.** Si una medida pasa de 100 a 60 y después a 90, aumenta un 50 % desde el mínimo. Si pasa de 100 a 20 y después a 30, también aumenta un 50 %. El primer caso recupera tres cuartas partes de lo perdido y el segundo una octava parte. Usaría como medidas distintas la proporción respecto al nivel inicial, la fracción de pérdida recuperada y la diferencia frente a la evolución espontánea. La incertidumbre debe reflejar personas y preparaciones independientes, el error de la medida inicial y la pérdida de pares durante el seguimiento. Un par sin señal en la última visita debe distinguirse de un par ya imposible de seguir.

La falta de recuperación en el plazo observado con las condiciones elegidas no identifica irreversibilidad. Una respuesta rápida ≥ 80 % observada tampoco demuestra equivalencia sin su intervalo. La combinación de resultados parciales puede quedar sin clasificar. Para llamar a un resultado recuperación funcional selectiva exigiría que la misma conexión estuviese identificada de principio a fin, que persistiese la anatomía, que la función alterada mejorase respecto a su control temporal y que el componente peptídico se distinguiese de la señal lenta mediada por GABA. Aun así quedaría por demostrar beneficio cognitivo.

[Plan de receptores](R7_PLAN_SSTR.md) · [Extensión regional](R7_PLAN_SSTR_2.md) · [Solapamiento](R7_PLAN_SOLAPAMIENTO.md) · [Respuesta lenta](R7_PLAN_LENTA.md) · Corrientes por persona, resumen (`r7_corriente_resumen.tsv`) · Coincidencias Seattle (`r7_sstr_girk_condicional.tsv`) · Detección MTG (`r7_sstr_mtg.tsv`) · Regiones (`r7_sstr_pares_regiones.tsv`) · Cromatina y ARN (`r7_sstr_acceso_dentro.tsv`) · CATlas (`r7_sstr_catlas.tsv`) · FANTOM5 (`r7_sstr_fantom.tsv`) · [Consecuencia para el filtro farmacológico](R7_PGP.md).
