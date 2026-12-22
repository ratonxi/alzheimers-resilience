# P7C3-A20 and the shared reference

[En español](#en-español) · [Plan written before the global calculation](PLAN.md) · [All test statistics](aggregates/reference_tests.tsv) · [Source workbook](https://zenodo.org/records/17455622)

**A noisy reference can make two changes appear to undo one another.** We tested this in hippocampal protein measurements from 5xFAD mice. With separate reference samples, our measure of opposing changes fell by **72.30% in females and 59.50% in males**. In each sex the remaining score was compatible with reassigning the treatment labels. Even the uncorrected score was unexceptional under that test.

These percentages describe a change in **our statistic**. They say nothing quantitative about how many proteins normalized, how much memory mice regained or whether a person could benefit. [Chaubey et al.](https://pubmed.ncbi.nlm.nih.gov/41435831/) studied multiple outcomes and reported selected proteins. This is a separate, unselected analysis of two sheets. We did not refit the paper's behavioural experiments, test its selected list or evaluate a human intervention.

## Why this matters

For each protein row we used the mean log₂ normalized intensity in each of four groups. Each group has five columns per sex.

| Symbol | Group |
| --- | --- |
| W | Wild type, vehicle |
| D | 5xFAD, vehicle |
| T | Wild type, P7C3-A20 |
| A | 5xFAD, P7C3-A20 |

We computed the average of **−(D − W)(A − D)** over rows. A positive contribution means the changes point in opposite directions. A large change carries more weight than a small one. Opposing directions can include overshooting the reference.

Suppose the 5xFAD vehicle average happens to be high. This makes D − W larger and A − D smaller, even when the true treatment effect is zero. We used two of the five vehicle columns in the first contrast and the other three in the second, then averaged all ten splits. Algebraically, this subtracts the mean within-D sample variance divided by five. That identity is exact. Interpreting it as removing independent reference noise needs assumptions about the samples. Splitting cannot remove a batch effect shared by different columns.

**Try it with one imaginary row.** Set W and A to zero on the log scale. Give D the values 1, 2, 3, 4 and 5. The shared statistic is 3² = 9. The ten disjoint splits average 8.5. The difference is 2.5/5 = 0.5. [Run the small example](../../tests/test_shared_reference.py).

## Results

| Stratum | Complete rows / total | Shared | Disjoint | Disjoint null median | Two-sided p | Holm p, two tests |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Female | 3,348 / 4,483 | 0.06805 | 0.01885 | −0.00100 | 0.3175 | 0.6032 |
| Male | 3,285 / 4,324 | 0.05980 | 0.02422 | −0.00355 | 0.3016 | 0.6032 |

The scores are in squared log₂ intensity units. The [252 assignments per sex](aggregates/reference_permutations.tsv) move each entire 5xFAD column with all its proteins. The shared null medians were already positive at 0.04895 and 0.03550. Each two-sided p is twice the smaller inclusive tail, capped at one. Exact enumeration covers every assignment. Its interpretation depends on exchangeability within sex and genotype. Shared processing, pairing or nonrandom assignment could violate that assumption. Thousands of proteins do not give thousands of independent treatment replicates.

* **Remove one sample column.** The corrected statistic spans −0.00627 to 0.04453 in females and 0.00885 to 0.04252 in males. The [40 omissions](aggregates/reference_omissions.tsv) keep the same complete rows. Dropping a T column leaves the main statistic unchanged.
* **Change the reference sex.** Among 2,692 matched unique symbols we estimated D − W using the opposite sex. The female response score was −0.01236 and the male response score was −0.00008. The separate two-test Holm p values were 0.4921 and 0.9921. This reuses the workbook and assumes correspondence across sexes.
* **Change the row filter.** Complete cases have finite positive measurements in all 20 columns. A [15-column filter](aggregates/reference_support.tsv) requiring only W, D and A retained 3,412 and 3,382 rows. The corrected scores were 0.01947 and 0.02532. Excluding zeros can select for proteins that are easier to detect.
* **Allow for the wild-type response.** With A − D replaced by (A − D) − (T − W), both W and D need separate references. Averaging all 100 splits gives 0.02344 and 0.04305. This [descriptive comparison](aggregates/reference_metrics.tsv) has no separate significance claim. The table also includes median centering by sample and corrected squared baseline gaps.

## One protein we had already examined

For **Nampt**, we compared geometric mean intensities of A and D directly. We knew the direction of these estimates before writing the plan. [Pointwise Welch intervals](aggregates/reference_nampt.tsv) use log₂ values. The permutation tests and their own two-test adjustment are exploratory.

| Stratum | Change | 95% interval | Exact p | Holm p |
| --- | ---: | ---: | ---: | ---: |
| Female | +36.6% | +8.4% to +72.1% | 0.00794 | 0.01587 |
| Male | +10.2% | −14.1% to +41.4% | 0.36508 | 0.36508 |

The two p values do not establish a difference between sexes. Adjustment within this pair does not correct for prior selection. Protein abundance alone cannot establish enzyme activity, direct binding, NAD⁺ flux or a mechanism of cognitive recovery.

**A useful independent check** would be a second public experiment with specified biological replicates and batch assignments, ideally measuring both protein abundance and enzyme activity. Define the analysis before looking at treatment labels. Report every eligible sample and the result even if the sign changes.

## Reproduce

From the repository root, Python 3.10+ and the standard library are enough to check the published calculations.

```bash
python studies/shared-reference/audit.py
python -m unittest discover -s tests -p test_shared_reference.py
```

The audit reconstructs the scores from [sample cross-products and target summaries](aggregates/reference_products.tsv). It checks 504 assignments, 40 omissions, split identities, two Welch intervals and three two-test Holm families. These summaries let readers audit arithmetic. Reading the original workbook is necessary to verify the input values and filters.

For a fresh refit use a separate environment. We tested Python 3.13 with the versions below. Review the [provider record](https://zenodo.org/records/17455622) first. The download is 3,169,735 bytes and goes to `../mouse-source/Data File.xlsx` outside the checkout. The [reader](inputs.py) pins the size, SHA-256, sheet order and group labels. You can pass `--workbook` with a different external path to both readers.

```bash
python -m pip install numpy==2.5.5 scipy==1.18.1 python-calamine==0.11.0
python studies/shared-reference/refit.py --download
python studies/shared-reference/products.py
python studies/shared-reference/audit.py --refit results/shared-reference
```

[refit.py](refit.py) reads worksheet XML and enumerates the splits. [products.py](products.py) reads the same file with Calamine and calculates centered cross-products. The last command checks all 1,672 rows of the two readers against the published summaries. For a six-table refit without Calamine, omit the third command. Use a fresh output directory if repeating with a different numerical environment.

## En español

Al comparar la diferencia entre ratones 5xFAD y sanos con el cambio tras P7C3-A20, el mismo grupo de referencia aparece dos veces con signos opuestos. Un error en ese grupo puede dar la impresión de que el segundo cambio deshace el primero.

Separamos las cinco columnas de referencia en dos y tres y promediamos los diez repartos. **Nuestro indicador de cambios opuestos bajó un 72,3 % en hembras y un 59,5 % en machos.** Con cinco columnas por grupo y sexo, el resultado que queda es compatible con los repartos aleatorios de las etiquetas. Tampoco el valor inicial destacaba frente a esos repartos. Los porcentajes miden cuánto cambia este cálculo. El estudio de memoria de los ratones queda fuera de esta prueba.

La abundancia de Nampt aumentó un 36,6 % en hembras y un 10,2 % en machos. Ya conocíamos esta comparación. Hay que repetirla en muestras independientes y medir la actividad de la enzima. Estos datos no establecen una diferencia entre sexos ni permiten inferir eficacia en personas. Se puede [comprobar el cálculo sin descargar el libro](audit.py) o reconstruirlo con las órdenes anteriores.
