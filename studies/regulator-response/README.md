# A marker filter can reverse a cell count trend

[Plan posted before reading the expression data](https://github.com/ratonxi/alzheimers-resilience/blob/7a9fd7392e8834e03a49ab90122ac5d6c115e38e/studies/regulator-response/PLAN.md) · [Prediction results](aggregates/r90_ko_wild.tsv) · [Marker overlap](aggregates/r90_ko_overlap.tsv) · [Spanish summary](#en-español)

We used 89,695 cells in 12 processed libraries from [GSE312445](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE312445), a separate RNA experiment from [Liang et al., Science](https://doi.org/10.1126/science.adw3949). The same two cell lines share a library at each condition and time. **Our six pre-specified directional predictions held in both lines.** One striking complication came from how we selected cells.

## A denominator you can check by hand

Wild-type inhibitory cells in different samples collected at baseline and after stimulation. The two definitions are the authors' GABA label and the simple RNA rule from our [20-pool analysis](../culture-response/README.md).

| Time | Labelled GABA | Selected by rule | Both | Fraction of labelled cells retained | Fraction of selected cells labelled GABA |
| --- | ---: | ---: | ---: | ---: | ---: |
| Baseline | 2,497 | 1,191 | 1,186 | 47.50% | 99.58% |
| One hour | 2,013 | 1,401 | 1,389 | 69.00% | 99.14% |
| Six hours | 2,210 | 1,617 | 1,605 | 72.62% | 99.26% |

The marker count rose by 426 while the annotated count fell by 287. Among the selected cells, agreement with the authors stayed above 99%. The filter captured a much larger fraction of labelled cells later. This is a property of the **observed samples**. No cell was followed through time. Counts can change with sampling, transcription, sequencing depth and annotation. Neither definition is a lineage reference. The same issue could affect adult tissue analyses. [Here is the test we set for adult tissue](../marker-selection/PLAN.md).

## Predictions in the wild-type preparations

The score is the difference of two mean log2 abundances from a [fixed gene list](../../evidence/signature.tsv). The ratio is the summed VGF count divided by the summed SCG2 count. Each line receives equal weight on the log scale. Multipliers below are geometric means. The ratio and score use different units.

| Population | Score change, 0 to 1 h | Ratio factor, 0 to 6 h | Ratio factor, 1 to 6 h |
| --- | ---: | ---: | ---: |
| GABA | +1.747 | 1.528× | 1.250× |
| Glut | +1.851 | 1.239× | 1.151× |

Both lines were positive for every entry, including under the marker definition. The size of the change depended on selection. For example, the six-hour GABA log2 ratio change fell from +0.612 to +0.394 using marker calls. The six checks share cells, genes, time points and libraries. They cannot be treated as six independent trials. No p value or claim about clinical response is warranted.

## The regulatory comparison was less stable

The [complete grid](aggregates/r90_ko_changes.tsv) compares each time change with the corresponding wild-type change in the same line. At the pre-specified 0.25 threshold, both lines must deviate in the same direction by at least 0.25 for one readout while staying strictly within 0.25 for the other. The thresholds are descriptive. A smaller difference does not prove equivalence.

* With author labels, the MEF2C condition in GABA met the ratio-only criterion from baseline to both one and six hours. At six hours the ratio change differed by −0.516 log2 units. The individual changes differed by −0.020 for VGF and +0.491 for SCG2 on log-transformed CPM. A ratio alone could give the wrong impression about which gene moved.
* In Glut, TCF4 met the score-only criterion between hours one and six. Its score difference was +0.574. Its ratio difference was +0.122. A positive late change need not reflect an unusually high starting level.
* Under the marker definition the only selective hit was RORB in GABA at six hours. **No selective hit survived both definitions.** The simpler RNA quality cut retained all 89,695 cells and gives the same answer as the original labels. It provides no independent evidence.

The [ordinary-pool comparison](aggregates/r90_ko_controls.tsv) uses all ordered choices of two disjoint within-batch pairs from the previous multiome experiment. In GABA, 516 of 3,552 choices also met the ratio-only rule at six hours. In Glut, 20 of 3,552 met the score-only rule between one and six hours. These choices reuse pools from another assay. They supply context for the rule, not reference probabilities for a genetic effect.

## Follow-up after seeing the results

[Differences at each time](aggregates/r90_ko_initial.tsv) explain part of the MEF2C contrast. In GABA the log2 ratio was already +0.236 above wild type at baseline and ended −0.280 below it. The score was −0.039 at baseline and +0.017 at six hours. The change in the ratio starts from a different baseline. For TCF4 in Glut the score gap moved from −0.167 at one hour to +0.407 at six. Those are different questions from absolute expression or rescue.

We also [repeated the shifts](aggregates/r90_ko_selection.tsv) at the intersection of the definitions, in all cells pooled and with weights that align RNA depth, marker status and optionally NEFM detection within each line and class across all 12 libraries. Depth excludes the two targets. The weight in each stratum uses the smallest cell count across libraries. With NEFM balancing the TCF4 Glut score contrast was +0.584 and still met the separation rule. With only cells passing both definitions it was +0.556 and missed the joint rule. The continuous results deserve attention alongside the cutoffs. The [wild-type signs](aggregates/r90_ko_sensitivity.tsv) stayed positive under all the additional class definitions. These are exploratory checks. Weighting could remove a real response if those matching variables change with stimulation.

## Reproduce

From the repository root, the first command uses only the standard library. It checks the digests, the comparison grid and whether time-specific differences reproduce 117 changes. Rebuilding the per-line sign flags requires the original data.

```sh
python studies/regulator-response/audit.py
```

For source reproduction, use Python 3.13 with NumPy 2.5.5, pandas 3.1.2 and SciPy 1.18.1 in a dedicated environment. The first script checks the hashes of three original files, verifies cell and library membership and rebuilds all four initial tables. Use an input directory outside the checkout. The download is approximately 620 MB. The second script reads the matrix coordinates in blocks with a different parser, checks the counts and features of every cell, compares all 108 wild-type and 54 central-threshold regulatory rows with the first run, then writes four new summary tables. No cell or line identifiers enter these outputs.

```sh
python studies/regulator-response/response.py --cache ../geo312445 --download
python studies/regulator-response/baseline.py --cache ../geo312445 --ref results/regulator
```

Omit `--download` to use verified cached files. The [initial coverage table](aggregates/r90_ko_coverage.tsv) gives the eligible lines per condition. In both readers 99 increasing and 98 decreasing score genes could be mapped unambiguously. Nothing in this study measures memory or tests a therapy for Alzheimer's disease.

## En español

Las seis predicciones se cumplieron en las dos líneas. El índice aumentó a una hora y la razón VGF/SCG2 aumentó al comparar seis horas tanto con el inicio como con una hora. En las células inhibitorias de referencia el filtro coincide con las etiquetas del estudio en más del 99 % de lo que selecciona. Aun así, al principio solo recoge el 47,5 % de las células etiquetadas y al final el 72,6 %. El recuento seleccionado sube mientras el recuento anotado baja.

La identificación de un regulador depende del criterio de selección. MEF2C y TCF4 destacan con las etiquetas del artículo. Con los marcadores destaca RORB. En MEF2C había ya una diferencia de partida y el cambio relativo se explica sobre todo por SCG2. Las células se recogen una sola vez y las dos líneas comparten biblioteca en cada condición. Estos resultados no permiten atribuir el cambio a supervivencia, demostrar un mecanismo en pacientes ni elegir un tratamiento.
