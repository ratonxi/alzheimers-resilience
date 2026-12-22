# Does the culture selection problem carry over to adult tissue?

[Ten tests fixed before this comparison](https://github.com/ratonxi/alzheimers-resilience/blob/ca1ab75cd75805c3edfb65feedcfe007a38d74d8/studies/marker-selection/PLAN.md) · [Primary results](aggregates/r90_marker_primary.tsv) · [All estimates](aggregates/r90_marker_checks.tsv) · [All denominators](aggregates/r90_marker_support.tsv) · [Resumen en español](#en-español)

We started with **1,101,079 neuronal nuclei already classified by two studies**. We applied the [same five-marker rule as in culture](../regulator-response/README.md). Over 99% of selected nuclei agreed with the original broad class, but the rule missed between 21% and 46% of each labelled group. This affects what we measure even in tissue that has already been sampled.

Only one of ten primary tests passed Holm correction. In Chicago the selected excitatory nuclei had a higher RNA score in 97 of 109 people. The estimate was close to zero in the UK. None of the six comparisons between disease groups survived correction. We cannot conclude from this study that the selection rule differentially removes neurons in Alzheimer's disease. Nor does it rule out an important difference.

## Which denominator?

The rule requires at least 1,000 RNA molecules and 500 detected genes. It selects inhibitory nuclei (I) with at least two molecules in the GAD1, GAD2 and SLC32A1 set and none in SLC17A6 or SLC17A7. The excitatory rule (E) exchanges the two sets. The table pools nuclei for description only. **Retained** divides the overlap by the study count. **Agreement** divides the same number by our count. Original labels are an imperfect comparator.

| Source and original group | Class | Study count | Rule count | Both | Retained | Agreement |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| UK control | I | 7,138 | 5,653 | 5,614 | 78.65% | 99.31% |
| UK AD | I | 9,080 | 6,550 | 6,498 | 71.56% | 99.21% |
| UK control | E | 21,615 | 13,429 | 13,423 | 62.10% | 99.96% |
| UK AD | E | 29,776 | 18,217 | 18,207 | 61.15% | 99.95% |
| Chicago non-AD | I | 158,554 | 104,153 | 103,477 | 65.26% | 99.35% |
| Chicago early | I | 92,895 | 59,565 | 59,248 | 63.78% | 99.47% |
| Chicago late | I | 44,268 | 25,444 | 25,319 | 57.19% | 99.51% |
| Chicago non-AD | E | 399,556 | 216,897 | 216,846 | 54.27% | 99.98% |
| Chicago early | E | 224,478 | 125,761 | 125,728 | 56.01% | 99.97% |
| Chicago late | E | 113,719 | 61,597 | 61,573 | 54.14% | 99.96% |

## Ten pre-specified comparisons

Values are estimate and unadjusted 95% interval, followed by Holm p across all ten. The first three rows compare AD with controls in the UK and late AD with non-AD in Chicago, modelling early AD separately. The last two rows compare selected with omitted nuclei of the same original class **within** a person, across disease groups. A higher score in selected cells was predicted in each class. Three of the four point estimates went in the other direction.

| Outcome | UK | Chicago |
| --- | --- | --- |
| I retained, percentage points | −0.48 (−7.53, +6.57), 1 | −0.01 (−2.93, +2.91), 1 |
| E retained, percentage points | +0.25 (−7.31, +7.81), 1 | +2.71 (−1.09, +6.52), 1 |
| Change in log2 I/E due to selection | +0.014 (−0.230, +0.257), 1 | −0.135 (−0.290, +0.021), 0.709 |
| RNA score in I | −0.031 (−0.088, +0.026), 1 | −0.017 (−0.031, −0.004), 0.112 |
| RNA score in E | −0.002 (−0.033, +0.029), 1 | +0.044 (+0.037, +0.052), 4.66 × 10⁻²⁰ |

**Why do the count comparisons look smaller than the raw fractions?** A few people with many recovered nuclei can dominate a pooled fraction. Here, each person has the same total weight, split across their qualifying regions. We also adjust for the source or region, age, sex, postmortem delay, log counts and log mean depth of the two populations, and in Chicago the fraction measured by multiome. With only region and disease stage, the Chicago difference in I retention was −9.20 points (−16.47 to −1.92). In the full model it was −0.01. Differences in yield could reflect either biology or sampling. This is a sensitivity to adjustment, not a way to choose the right causal explanation.

The count models require 50 nuclei in each class per person and region. That leaves 39 of 53 UK participants (24 AD, 15 control) with complete covariates and 108 of 110 Chicago participants (19 late, 33 early, 56 non-AD) in 362 strata. Intervals use whole-person jackknife standard errors. Each I/E log uses a half-count offset. The estimand is the **change** in log ratio from applying the rule. Adjusting for both original log counts almost completely determines the unfiltered log ratio. The near-zero fitted coefficient for the unfiltered ratio in this model cannot tell us whether the original balance was the same in disease and control.

## The RNA difference needs a control

The [fixed RNA score](../../evidence/signature.tsv) is the mean log2(0.5 + CPM) for the increasing arm minus that for the decreasing arm. Counts are summed within an individual, region and class per selection status. The marker genes are excluded from the list. We could use 99 increasing and 98 decreasing genes in Chicago and 99 increasing and 93 decreasing genes in the UK. We require 20 nuclei in each selection group. Average differences over regions per person before a one-sample t test. The UK contributed 37 people for I and 46 for E. Chicago contributed 108 and 109.

In Chicago E, **both arms were higher** in the selected nuclei (+0.0696 and +0.0253). Subtracting them gives +0.0443. This differs from a coordinated increase of one arm and decrease of the other. The difference in log2 mean RNA depth between the selected and omitted groups was +0.787. Weighting to match counts in depth quartiles reduced that to +0.092. The score difference remained +0.045. The UK estimate after the same adjustment was −0.008. Depth quartiles still leave residual depth differences, and broad classes mix cell subtypes. This is a difference in the measured score, with no established interpretation as activity, resilience or neuronal survival.

Other analyses in the [full table](aggregates/r90_marker_checks.tsv) vary the required marker count, include or exclude low-depth nuclei, allow smaller strata, and use an alternative label in the UK. For example, with three marker molecules the Chicago log-ratio shift was −0.225 (unadjusted p = 0.040), versus −0.052 with one. Those are sensitivity checks outside the primary ten.

## Reproduce

From the repository root, the first command verifies the hashes, both denominators, the arm and log-ratio differences, t probabilities from an independent numerical integration, intervals and Holm adjustment using only the standard library. The source run is needed to reproduce the person-level fits.

```sh
python studies/marker-selection/audit.py
python studies/uk-temporal/uk_inputs.py --cache ../geo297004 --download
python studies/marker-selection/measures.py --uk ../geo297004 --liu ../liu/02.h5ad
```

Use Python 3.13, NumPy 2.5.5, pandas 3.1.2, SciPy 1.18.1, h5py 3.16.0 and rdata 1.1.0 in a separate environment. For the last command place the [processed Chicago RNA file from MIT](https://compbio.mit.edu/AD_Multiomic_MultiRegion/02_snRNA_h5ad/snRNA_Matrix.2263395_Cells_July7_2025.h5ad) (17.8 GB) outside this repository under the name shown. The [input reader](read_inputs.py) checks its SHA-256, assay totals, class sizes and score support. The [UK dataset](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE297004) requires about 747 MB of transfers. Only aggregate outputs are written under `results/selection`. The same experiments have been used in [earlier analyses](../atlas-replication/README.md). They are not new independent cohorts.

## En español

Hay dos preguntas distintas. De las células que selecciono, ¿cuántas tienen la etiqueta esperada? De todas las que tienen esa etiqueta, ¿cuántas recupero? El filtro supera el 99 % en la primera pregunta. En la segunda solo alcanza entre el 54 % y el 79 % según el grupo.

En Chicago el índice de ARN de las excitatorias es mayor entre las seleccionadas en 97 de 109 personas. Los dos grupos de genes del índice aumentan en vez de moverse en sentidos opuestos. En Reino Unido el cambio del índice se acerca a cero. Ninguna de las seis comparaciones entre grupos de enfermedad supera la corrección. Todo esto ocurre después del aislamiento de los núcleos. Estas tablas no permiten contar neuronas que ya se habían perdido antes de recoger el tejido.
