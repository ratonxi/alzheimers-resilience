# The two-atlas RNA screen

**In both US atlases, VGF RNA was lower in the advanced pathology group in VIP interneurons. Only the Chicago estimate clearly separated from zero.** A second transcript, CCNT2-AS1, increased in both. Neither passed a screen-wide test for an association reproduced across atlases. The [UK follow-up](../uk-temporal/README.md) preserved both directions but neither comparison cleared its six-test correction.

The full screen is here so that you can check a different gene, including a failed prediction. These are our computed statistics. They contain no donor rows, barcodes or raw matrices. See the [provider and citation guide](../../docs/SOURCES.md).

## Look up a gene

Run from the root with Python 3.10 or later. No installation or network connection is needed. The first command prints four rows. The last one recalculates the Benjamini-Hochberg adjustments in all 20 tables, the combined screen and the two cross-atlas checks.

```sh
python studies/atlas-replication/lookup.py --cell vip --stage late VGF CCNT2-AS1
python studies/atlas-replication/lookup.py VGF SCG2
python studies/atlas-replication/lookup.py --audit
```

Use the exact case of the gene label. A few provider labels contain a space and an Ensembl identifier. Absence of a row means the label was unavailable, ambiguous or below the study filter. A result near zero has a different interpretation.

## How strong is the evidence?

| Transcript in VIP | Atlas | People | Advanced vs reference, log scale | 95% interval | Within-class q | Full screen q |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| VGF | Chicago | 107 | −1.525 | −2.185 to −0.866 | 0.00519 | 0.0161 |
| VGF | Seattle | 83 | −0.824 | −1.738 to +0.090 | 0.486 | 0.655 |
| CCNT2-AS1 | Chicago | 107 | +0.369 | +0.210 to +0.528 | 0.00519 | 0.0155 |
| CCNT2-AS1 | Seattle | 83 | +0.279 | +0.170 to +0.388 | 0.0278 | 0.00637 |

For Chicago VIP we had 56 reference, 32 early and 19 late participants. Seattle had 21 reference, 21 intermediate and 41 high pathology participants. We used the original Chicago pathology labels. For the Seattle comparison, we combined Not AD and Low in the reference category. The endpoints and regions differ across studies. These are cross-sectional group differences. They do not measure changes within a person's lifetime.

* **How unusual is VGF?** In Chicago VIP it ranked 25th of 18,745 measured transcripts by signed t statistic from most negative to most positive. Against 500 reference genes matched on expression, dispersion and detection, its rank was 3rd out of 501. Seattle gave rank 119 out of 501 on the same matched metric. These ranks describe the observed data. The VIP follow-up was motivated by a previous Chicago signal.
* **Is this specific to VIP?** Among the same people and regions in Chicago, the late-stage difference for VGF was 1.319 log units more negative in VIP than in the combined excitatory group (Holm p = 0.00044 across 20 comparisons). Contrasts against PVALB, SST and LAMP5 were inconclusive. The RNA effect in VIP persisted in RNA-only preparations (−1.661, 95 people). It was −1.565 after further quality and subtype adjustment there. Chromatin accessibility was more sensitive to these adjustments.
* **How often did signals repeat?** Of 68,583 shared late-stage gene and class combinations, 46,704 had the same sign. Only VIP CCNT2-AS1 passed both local q thresholds of 0.05. Selecting this pair after looking at thousands of tests changes how we should evaluate it. Across the 68,583 conjunctions the smallest adjusted p was 0.802. For early disease it was 1. No pair passed this larger test. Correlated genes and shared donors across cell classes preclude a simple coin-flip analysis of sign concordance.

VGF changes in Alzheimer's brain tissue have [prior evidence](https://pmc.ncbi.nlm.nih.gov/articles/PMC9264367/). The [antisense RNA CCNT2-AS1](https://www.ncbi.nlm.nih.gov/gene/100129961) is a lead for checking cell annotation and RNA quality. We have no evidence here of a causal link between the two transcripts. The data cannot establish therapeutic efficacy.

## Methods and files

The [earlier VIP plan](../../archive/notes/reversion19/R90_VIP.md) followed the first regional models. This [screen plan](PLAN.md) widened the search. The [UK predictions](../uk-temporal/PLAN.md) were posted separately before the new UK fits. The first two plans document the local research sequence and were added to GitHub after at least some outcomes were known.

* The 20 screen tables in the [file manifest](SHA256SUMS) include every eligible symbol for each endpoint, across 421,036 tests. Chicago has PVALB, SST, VIP, LAMP5, pooled inhibitory and pooled excitatory groups. Seattle has the four named inhibitory groups. Pooled and separate groups overlap. Each person and region contributes a sum of counts from at least 50 nuclei in a class. A unique symbol needs at least two counts in at least half the eligible rows. See [coverage and support](aggregates/r90_vip_cobertura.tsv).
* For each transcript we fitted log2(0.5 + counts per million) on pathology indicators, region, age, sex, post-mortem interval, depth, log number of nuclei and assay fraction. Chicago includes source study fractions. Seattle adds local RNA integrity and the fraction assayed with 10xV3.1_HT. The companion stage indicator is kept in the model. Standard errors come from deleting all regions of one participant at a time, with a Student t reference using the number of people minus one. Intervals are pointwise. `loo_low` and `loo_high` are extremes of deletion estimates.
* `q_local` adjusts the two-sided p values for one atlas, class and stage. `q_screen` pools 421,036 tests. These answer questions about single-atlas effects. The exploratory conjunction takes the larger of the two p values when the signs agree, or 1 otherwise. We apply the same adjustment over all 68,583 shared tests per stage, with a second check pooling the two stages. See [family sizes](aggregates/r90_vip_familias.tsv), [top and target pairs](aggregates/r90_vip_conjuncion.tsv) and [gene set concordance](aggregates/r90_vip_coincidencias.tsv). These screens have dependent tests. The reported adjustments use the usual BH procedure without a claim of control under arbitrary dependence.
* [Study composition](aggregates/r90_vip_procedencia.tsv), [matched ranks](aggregates/r90_vip_rangos.tsv), [within-person class comparisons](aggregates/r90_vip_clases.tsv) and [sensitivity fits](aggregates/r90_vip_robustez.tsv) retain the original Spanish field names. In these tables `sea` denotes Seattle, `rna` and `atac` denote the Chicago assays. `separadas` excludes multiome, `estudio` adjusts for study, `mixto` adds quality and available subtype variables, `retira` leaves out one region. `b`, `li` and `ls` denote estimate and interval limits. `coef` denotes the log VGF/SCG2 ratio. `pico` is the fraction with an accessible window near VGF. Missing cells are encoded as NA.
* [Analysis source](methods/r90_vip_genes.py) and [matched contrasts](methods/r90_vip.py) extend the [earlier scripts](../../archive/code/reversion19/r90_actividad_atlas.py). The scripts document the original workflow and require study inputs and intermediate files. They are separate from the self-contained [offline audit](lookup.py). [Seattle source reproduction](../../docs/SEATTLE.md) and [UK reproduction](../uk-temporal/README.md) are starting points for an independent implementation.

**An important challenge for collaborators** is to test the prespecified signs in a further cohort, with an explicit negative control for the total number and quality of retained nuclei. Please report null results along with the positive ones.
