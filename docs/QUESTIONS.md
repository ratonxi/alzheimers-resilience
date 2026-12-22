# How would we know a surviving neuron recovered?

[En español](#en-español) · [Results](../README.md) · [Run the checks](CHECKS.md) · [Source index](SOURCES.md)

A neuron can survive and lose the ability to respond. It can also be harder to detect. The most useful dataset for this project would track function **in the same surviving cells** before a disturbance, at its end and after its removal, alongside matched untreated cells. A response to a second stimulus would help separate persistent impairment from a transient change.

## Why these four questions?

| Question | Existing evidence | A useful independent test |
| --- | --- | --- |
| Does P7C3-A20 directly activate NAMPT? | The biochemical evidence conflicts. Our [mouse analysis](../studies/shared-reference/README.md) measures protein abundance. [Across sexes](../studies/mouse-agreement/README.md), the genotype contrast repeated and the treatment contrast was inconclusive. | Look for independent measurements of binding, enzyme activity and NAD⁺ synthesis under comparable conditions. Report disagreements separately. |
| Can axons remain functional when NMNAT2 falls? | [Low NMNAT2 can activate SARM1 below the threshold for axon loss](https://pubmed.ncbi.nlm.nih.gov/39352636/). [Mitochondrial impairment can feed into this pathway](https://pubmed.ncbi.nlm.nih.gov/31740269/) in experimental models. | Compare axonal transport and electrical responses with structural survival. Nuclear RNA alone cannot establish what happens in an axon. |
| Does the capacity to regenerate NAD⁺ recover? | [Resolving mitochondrial gene names](../archive/notes/reversion19/NOTA_MITO.md) changed what we could measure. These tables contain no direct information on NAD⁺/NADH balance or metabolic flux. | Look for time courses of redox state, energy demand and function in the same preparations. Separate cell loss from changes within surviving cells. |
| Can synapses regain plasticity despite tau pathology? | [CT-KIBRA improved plasticity and memory in a mouse model](https://pubmed.ncbi.nlm.nih.gov/38299587/) while tau pathology and synapse loss persisted. Measuring total WWC1 RNA cannot identify the effect of this protein fragment. | Ask whether a change persists without an extra cue. In [our simulation](../studies/branch-effects/README.md), a higher score with support hid losses without it. The simulation tests scoring rules only. |

### Why direct activation is an open question

[Wang and colleagues](https://pmc.ncbi.nlm.nih.gov/articles/PMC4163014/) reported increased activity in a coupled assay. A [competition assay](https://pmc.ncbi.nlm.nih.gov/articles/PMC10935581/) found no detectable binding of P7C3-A20 at the site it probed. A [review of the biochemical evidence](https://pmc.ncbi.nlm.nih.gov/articles/PMC11056997/) describes failed attempts in three laboratories to detect binding or activation of recombinant human NAMPT. A [later review](https://pmc.ncbi.nlm.nih.gov/articles/PMC13789065/) discusses the cellular changes in NAD⁺ and uncertainty about their mechanism across models. A negative result at one site leaves other sites and indirect effects open. Choosing a substitute solely on the basis of NAMPT activation would assume the very link we need to establish.

## Why we widened the search

Our [first six genes](../archive/notes/datos16/LEEME.md) were NAMPT, NMNAT2, SARM1, WWC1, NRN1 and SYP. Each reached ten or more RNA molecule counts per person when we combined superficial excitatory nuclei (L2/3 IT) from the middle temporal gyrus of 49 people with intermediate or high Alzheimer’s pathology. That establishes coverage in pooled nuclei. It tells us little about each cell's function.

- **Protein coverage.** Only six of the first 50 candidates from the broader Seattle screen had unambiguous measurements in both [Chicago regions](../archive/notes/neuronas17/chicago/LEEME.md). [Neuritin](https://pubmed.ncbi.nlm.nih.gov/37024090/) remains interesting in human proteomics. For NRN1, the Seattle RNA association with cognitive slope was weak (r = 0.112, p = 0.499). See our [follow-up](../archive/notes/reversion19/NRN1_DESPUES.md).
- **Genetics.** No top-50 candidate cleared the correction for that list in our [NIAGADS summary analysis](../archive/notes/neuronas17/genetica/LEEME.md). SYP had no coverage. Keep missing measurements separate from null results.
- **Analysis choices.** [RSRP1 in neurons with tangles](../archive/notes/reversion19/R6_SEGUNDA_LECTURA.md) was sensitive to preprocessing. [RPH3A](../archive/notes/reversion19/R75_RPH3A_RESULTADOS.md) depended on the comparison. For [NPTX2 and memory](../archive/notes/resistencia19/MEMORIA_NPTX2.md), q was 0.766 among memory tests and 0.025 after pooling in molecular outcomes. The memory question calls for the first family.

## En español

**¿Cómo detectaríamos una recuperación real?** Buscaríamos un estudio que siguiera la función de las mismas neuronas antes de una perturbación, al terminar y tras retirarla. Harían falta controles comparables a cada hora, una medida de supervivencia y, si existe, la respuesta a un segundo estímulo. En [dos preparaciones de una misma línea humana](../studies/stress-recovery/README.md#en-español), el cociente de ARN VGF/SCG2 subió a las 24 horas y el índice de estimulación tomó direcciones opuestas. Faltaba la medición eléctrica que podría aclarar el resultado.

1. **NAMPT y P7C3-A20.** El [estudio inicial](https://pmc.ncbi.nlm.nih.gov/articles/PMC4163014/) detectó activación en un ensayo acoplado. [Tres laboratorios](https://pmc.ncbi.nlm.nih.gov/articles/PMC11056997/) no lograron detectar unión ni activación de la enzima humana recombinante. Una acción indirecta sigue siendo posible. La [abundancia de una proteína](../studies/shared-reference/README.md#en-español) no resuelve esta discrepancia.
2. **NMNAT2 y SARM1.** En [modelos experimentales](https://pubmed.ncbi.nlm.nih.gov/39352636/) puede haber actividad de SARM1 sin que el axón se pierda. Nos interesa averiguar si sigue transportando material y transmitiendo señales.
3. **Energía.** El [análisis mitocondrial](../archive/notes/reversion19/NOTA_MITO.md) recuperó mediciones al corregir nombres de genes. Queda por medir cómo cambia el equilibrio NAD⁺/NADH al aumentar la demanda.
4. **Plasticidad.** [CT-KIBRA](https://pubmed.ncbi.nlm.nih.gov/38299587/) mejoró la plasticidad y la memoria en ratones pese a la persistencia de tau y la pérdida de sinapsis. En nuestras [redes simuladas](../studies/branch-effects/README.md#en-español), las mejoras con ayuda coexistieron con pérdidas al retirarla. Son preguntas y sistemas experimentales distintos.

Los [seis genes originales](../archive/notes/datos16/LEEME.md) se podían medir en la suma de núcleos de cada persona. Al ampliar el análisis, solo seis de los 50 primeros candidatos tenían datos de proteína inequívocos en las dos [regiones de Chicago](../archive/notes/neuronas17/chicago/LEEME.md). Ninguno superó la corrección por esa lista en el [contraste genético](../archive/notes/neuronas17/genetica/LEEME.md). Seguimos abiertos a otros mecanismos. Ninguno de estos análisis demuestra eficacia en personas.

## Help with one question · Elige una tarea

- [Find a recovery dataset · Localizar datos de recuperación](https://github.com/ratonxi/alzheimers-resilience/issues/3). A public accession and a description of the time points are enough to start. Basta con una referencia pública y los momentos de medición.
- [Audit tissue availability · Revisar qué muestras faltan](https://github.com/ratonxi/alzheimers-resilience/issues/2).
- [Test the frozen 200-gene score independently · Contrastar el índice de 200 genes en otra cohorte](https://github.com/ratonxi/alzheimers-resilience/issues/1).

[Contribution guide · Guía de colaboración](../CONTRIBUTING.md) · Please share public references and aggregate results only. Comparte únicamente fuentes públicas y resultados agregados.
