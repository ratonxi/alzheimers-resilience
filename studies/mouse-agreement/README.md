# A genotype pattern repeats in both sexes. A treatment pattern is harder to detect.

[En español](#en-español) · [Plan committed before these tests](https://github.com/ratonxi/alzheimers-resilience/blob/bb563c8b17e2dc77e2c241c16f4da3f46d38b576/studies/mouse-agreement/PLAN.md) · [Full table](aggregates/agreement_tests.tsv) · [Source data](https://zenodo.org/records/17455622)

Can we use protein changes measured in female mice to distinguish two groups of male mice and then repeat the test in the other direction?

**The genotype contrast passed our two-way check in both vehicle and P7C3-A20 groups. Neither treatment contrast passed.** The same procedure can detect some structure in these data. It could easily miss a smaller, cell-specific or sex-specific response. The results do not rank the magnitudes of genotype and treatment effects or test a genotype-by-treatment interaction.

## Why ask a second question?

Our [previous analysis](../shared-reference/README.md) asked whether changes after treatment were opposite to differences between 5xFAD and wild-type mice. A compound could produce a repeatable protein response even if that response points elsewhere. Here we compare the **same contrast** across sexes, with no protein selected for a large disease difference.

We reused hippocampal measurements from [Chaubey et al.](https://pubmed.ncbi.nlm.nih.gov/41435831/). The paper studied several outcomes. This new analysis concerns average protein profiles. It does not evaluate memory, safety or efficacy in people.

## Four comparisons

Each measurement is a log₂ intensity. Each difference uses five columns per group per sex. We required complete positive measurements in each 20-column sheet and matched 2,692 uniquely represented symbols by exact label. A positive product means both sexes changed in the same direction. The score is the **mean of the products**, in squared log₂ units. Genes with large changes matter more. We also show the unweighted percentage with a strictly positive product.

| Difference | Same sign | Score | p testing female columns | p testing male columns | Larger p after Holm |
| --- | ---: | ---: | ---: | ---: | ---: |
| P7C3-A20 − vehicle in 5xFAD | 49.74% | +0.00201 | 0.85714 | 0.57937 | 1.00000 |
| P7C3-A20 − vehicle in wild type | 48.59% | −0.00063 | 0.94444 | 0.89683 | 1.00000 |
| 5xFAD − wild type under vehicle | 58.92% | +0.05778 | 0.00794 | 0.00794 | 0.03175 |
| 5xFAD − wild type under P7C3-A20 | 63.08% | +0.06704 | 0.00794 | 0.00794 | 0.03175 |

We held the other sex's [vector of differences](aggregates/agreement_changes.tsv) fixed. We reassigned ten whole columns in the tested sex into two sets of five in [all 252 ways](aggregates/agreement_permutations.tsv). We counted absolute scores at least as large as observed. The two opposite assignments give a minimum two-sided p of 2/252. We required evidence in each direction by keeping the larger p and then applied Holm across the four comparisons. Reversing the direction of prediction uses the same data. The two tests do not count as independent replication.

The interpretation depends on the columns being exchangeable under each null, conditional on the opposite sex. Shared batch effects, related animals, column pairing or nonrandom assignment could invalidate this assumption. In particular, genotype is a group comparison and may recover differences specific to the mouse model. Scores in the same direction do not establish that the groups have identical responses. A change in one profile cannot establish that the other group has improved or deteriorated.

## Does one large effect drive this?

* After subtracting the median across the matched proteins in each column, the two genotype scores remained positive and passed the separate four-test correction. Both treatment results again had adjusted p = 1.
* Dropping the 50 largest absolute products in each comparison left genotype scores of +0.02342 and +0.03473. The treatment scores were +0.00010 and −0.00184. These are descriptive exclusions chosen by size.
* In all [20 single-column omissions](aggregates/agreement_omissions.tsv) per comparison, the genotype scores stayed positive. Both treatment scores crossed zero. The 5xFAD treatment score ranged from −0.00402 to +0.00552. Column position is zero-based, first the five reference columns, then the five comparison columns.

A practical next step is to repeat the two treatment projections in an independent cohort, using the published sex-specific contrasts as fixed weights. Prespecify how symbols, missing values, batches and protein coverage will be handled. The individual rows are descriptive effects. They are unsuitable for selecting clinical targets by rank alone.

## Reproduce

Run from the root of the repository. The standard library check uses [cross-products from a second reader](aggregates/agreement_products.tsv) to independently reconstruct the two-way label tests. It checks all 4,032 assignments, 160 omissions, the four contrasts' algebraic identity for every symbol, and both Holm corrections. Cross-products are centered across sample columns within each sex for each symbol before multiplying. The contrast weights sum to zero, so this step leaves the results unchanged.

```sh
python studies/mouse-agreement/audit.py
python -m unittest discover -s tests -p test_mouse_agreement.py
```

For a fresh refit, use the following commands in an isolated environment. We used Python 3.13. [refit.py](refit.py) reuses the [XML reader](../shared-reference/inputs.py) and the [Calamine reader](../shared-reference/products.py). They read the same [provider workbook](https://zenodo.org/records/17455622). The default path is `../mouse-source/Data File.xlsx` outside the checkout. The script verifies its checksum and fetches it only if missing and requested. Use a fresh output directory for each run.

```sh
python -m pip install numpy==2.5.5 python-calamine==0.11.0
python studies/mouse-agreement/refit.py --download
python studies/mouse-agreement/audit.py --refit results/mouse-agreement
```

## En español

Las diferencias entre ratones 5xFAD y silvestres se repiten en hembras y machos bajo vehículo y bajo P7C3-A20. Las dos comparaciones por genotipo pasan la corrección por cuatro pruebas, con p ajustada de 0,03175. Al comparar el compuesto con el vehículo dentro de cada genotipo, el patrón global no se reproduce con el criterio fijado.

Entre los 2.692 símbolos únicos, en 5xFAD un 49,74 % de los cambios va en la misma dirección en ambos sexos. Al omitir una columna cada vez, el indicador del tratamiento cambia de signo. El del genotipo se mantiene positivo en todos los casos. Solo hay cinco columnas por grupo y sexo. Una respuesta limitada a un tipo celular o más pequeña podría pasar inadvertida. La comparación no permite juzgar una diferencia de eficacia, el efecto sobre la memoria ni la utilidad clínica de la molécula.
