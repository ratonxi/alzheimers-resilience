# Does the same protein response appear in both sexes of mice?

22 December 2026 UTC. This is a follow-up to the [shared-reference analysis](../shared-reference/README.md) of [Chaubey et al.](https://pubmed.ncbi.nlm.nih.gov/41435831/). We know the earlier results, the Nampt comparison and the publication. We wrote this plan before computing the following four measures of agreement. A single workbook cannot supply an independent replication of the publication.

## Question

A compound could produce a reproducible protein response without moving the whole profile towards the wild-type average. If a direction estimated using one sex distinguishes treated and vehicle samples in the other, can we recover it in both directions? Can the same test detect the genotype contrast in these data?

Use the [same two mouse hippocampus tables](https://zenodo.org/records/17455622), same four groups, complete positive rows and same 2,692 matched unique gene symbols as the earlier comparison across sexes. Use log₂ intensities. Call wild-type vehicle W, 5xFAD vehicle D, wild-type P7C3-A20 T and 5xFAD P7C3-A20 A. Compute four vectors of mean differences for females and males separately.

| Code | Difference | Question |
| --- | --- | --- |
| treatment_5xFAD | A − D | Treatment association in 5xFAD |
| treatment_WT | T − W | Treatment association in wild types |
| genotype_vehicle | D − W | Genotype association under vehicle |
| genotype_treated | A − T | Genotype association under P7C3-A20 |

## Rules for interpretation

* The score is the mean across symbols of the female difference times the male difference. Positive means concordant changes carry greater weight. Keep the four scores on their original scale. Do not select proteins by direction, threshold or results in the paper. All comparisons use the same matched set. Use one column as one experimental unit.
* Fix the opposite sex's contrast vector. In the tested sex, assign five of the ten whole sample columns to the reference and the other five to the comparison. Recompute the score for each of the 252 assignments. Repeat with the roles reversed. Each p is the fraction with an absolute score at least as large as observed, counting ties. Include a numerical tolerance of 10⁻¹² on the original scale.
* To require evidence in **both** directions use the larger of the two conditional p values. Apply Holm over these four maxima. Call a positive pattern supported within this workbook only when the score is positive and this adjusted p is at most 0.05. A negative score passing the same criterion would be discordance. Never combine the two projections as independent evidence.
* The conditional tests require exchangeability for the tested labels conditional on the opposite sex. Shared processing or hidden sample structure can invalidate this. For genotype these are label comparisons with stronger assumptions than for randomized treatment. This design does not estimate an interaction. Do not infer a treatment effect from one genotype comparison passing and another failing.

## Sensitivity checks

Repeat the four tests after subtracting each column's median across the matched symbols, using a separate Holm family. Also report the percentage of products strictly positive, the cosine of the two contrasts and the score after dropping the 1, 10 and 50 largest **absolute** products. Break ties by symbol. Report all twenty single-column omissions per comparison on the original symbol set. These are descriptive checks. No alternative replaces the four primary tests.

Release original contrast estimates, aggregate sample cross-products, label counts and code. Check the calculation by reconstructing all projections from centered products via a second reader. Use no participant data or clinical outcomes.

## En español

Una respuesta a un compuesto podría repetirse aunque no corrigiera el perfil de la enfermedad. Preguntamos si los cambios estimados en hembras distinguen las muestras de machos, y viceversa. Aplicaremos la misma prueba a las dos comparaciones por tratamiento y a las dos por genotipo. Exigiremos que se mantenga en los dos sentidos tras corregir por las cuatro comparaciones. No se puede deducir una mejoría de memoria de ninguno de estos resultados.
