# Search 301,928 RNA responses in human neuronal cultures

Search 29,156 RNA symbols in the [20 pooled cultures](../culture-response/README.md), including weak changes, negative results and changes that disagree across studies. We also compared 70,355 gene, class and time combinations represented in three experiments. The data are our aggregate statistics. No patient, donor or cell rows are included.

## Find a gene

Run from the root of the project. Python 3.10 or later is sufficient. No network connection or scientific packages are needed for lookup.

```sh
python studies/activity-screen/screen.py VGF SCG2 NRN1
python studies/activity-screen/screen.py --population gaba --hours 0_6 --three VGF SCG2
python studies/activity-screen/screen.py --audit
```

Names are exact, ignoring case. Output is tab-separated. An absent row means that the symbol was missing, ambiguous or below the support rule for that comparison. An absent row does not establish zero expression.

## Which questions do the columns answer?

* `population` is `gaba` or `glut` from the [marker rules](../culture-response/README.md). Two overlapping sensitivity analyses split Glut according to whether NEFM RNA was detected, `nefm_detected` and `nefm_undetected`. The split can reflect depth. Do not equate it with a distinct cell fate.
* `early` and `late` are hours relative to stimulation. The 12 screen tables compare 0 with 1 hour, 0 with 6 hours and 1 with 6 hours in each group. Use `--hours 0_1`, `0_6` or `1_6` to choose.
* `pools` counts pairs with at least 50 nuclei in each time sample. Among 36,601 human RNA features we excluded 20 entries with ambiguous symbols. Require at least two summed molecules in at least half the pairs at either time. Each qualifying pool has equal weight.
* `baseline` is the mean of log2(0.5 + counts per million) at the earlier time. `quartile` ranks this mean within the comparison. `change` is the mean paired difference in those units and `se` its standard error. `up` and `down` count strictly positive and negative changes. A gene-specific fold change using this offset is different from the unregularized VGF/SCG2 ratio.
* `p` uses a two-sided paired t test over pools, assigning 1 when the standard error is at most 1e-12. `q_local` adjusts by Benjamini–Hochberg in the given table and `q_screen` across all 301,928 tests. The exact sign reversals in the [targeted ratio tests](../culture-response/aggregates/contrasts.tsv) answer another question. Shared batches and correlated RNA responses limit inference here too.

## Three-experiment screen

With `--three`, each row also includes a comparison against earlier human neuronal preparations. The early comparison combines 1 hour in [Boulting et al.](https://doi.org/10.1038/s41593-020-00786-1), 45 minutes in [GSE196855](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE196855), and 1 hour in [Liang et al.](https://doi.org/10.1126/science.adw3949). The later comparison uses four hours, four hours and six hours respectively. The 4G preparation is shared across both broad class comparisons. It does not independently validate an excitatory subtype. These assays and time points are not interchangeable.

* `change_B` is the signed log2 fold change from the 4G GRCh38 table in [GSE136656](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE136656). `change_F` is a mean over five paired differences on log2(1 + FPKM) using the corresponding GABA or Glu cultures. Those pairs come from only two lines. Their t test cannot estimate biological variation among five independent people.
* `p_BF` takes the larger of the reported 4G p value and our paired FPKM p value if both are available and the signs agree. Otherwise it is 1. `q_BF` is adjusted in the original two-study comparison. `lines_agree` also requires the two FPKM line means to agree in direction. `baseline_supported` flags two available tests with earlier-expression means of at least one in both original scales. The last two flags describe support and are not filters on the displayed set.
* `same_sign` requires all three changes to be positive or all three negative. `p_three` takes the larger of `p_BF` and `p` if that holds, otherwise 1. `signed_minimum` is the smallest absolute effect with the sign of the pool estimate, including rows with disagreement. Read it alongside `same_sign`.
* `q_three` adjusts within the three-study table. `q_three_screen` adjusts across all 70,355 comparisons. These are exploratory conjunction screens. The two BH families have different rank distributions, so a larger family can sometimes yield a smaller adjusted value.

| Comparison | Shared symbols | Local q < 0.05 | Across four tables q < 0.05 |
| --- | ---: | ---: | ---: |
| [GABA early](aggregates/three_gaba_0_1.tsv) | 17,199 | 24 | 39 |
| [GABA later](aggregates/three_gaba_0_6.tsv) | 17,264 | 778 | 411 |
| [Glut early](aggregates/three_glut_0_1.tsv) | 17,981 | 0 | 8 |
| [Glut later](aggregates/three_glut_0_6.tsv) | 17,911 | 151 | 152 |

These are comparisons of RNA abundance after stimulation in cell culture. High ranks do not imply selective survival in Alzheimer's disease. Check the [adult atlas results](../atlas-replication/README.md) separately.

## Four examples where the distinction matters

For the later comparisons, the table gives the estimated change in the new pooled cultures and the **joint q across all 70,355 tests** using the other two experiments. Changes are on the log2 scale with a 0.5 CPM offset. The pooled-culture estimates are for six hours versus baseline. The other two studies use four hours.

| Gene | GABA change | GABA joint q | Glut change | Glut joint q |
| --- | ---: | ---: | ---: | ---: |
| VGF | +2.258 | 0.00751 | +1.501 | 0.01920 |
| SCG2 | +1.620 | 0.02950 | +1.003 | 0.03537 |
| NRN1 | +0.974 | 1 | −0.250 | 1 |
| ATP8B1 | −0.678 | 1 | −1.040 | 1 |

VGF and SCG2 rose in every eligible pool in both classes. Their changes also pass the joint screen. The rise of SCG2 matters when interpreting a [ratio that uses it as the denominator](../culture-response/README.md). ATP8B1 fell in all 19 Glut pools at six hours. Both earlier Glut-comparison estimates were positive, so it fails the sign check despite the consistency of those 19 samples. NRN1 rose in 19 of 20 GABA pools but the earlier evidence is weak. These examples were chosen after looking at the results. They show why agreement within a single experiment cannot replace testing in another.

## Check the sources

The offline audit checks hashes, coverage, matching rows, all three-study signs and conjunctions, and both sets of local and combined BH calculations. The optional [source recheck](recheck.py) uses the [two older GEO datasets](../../evidence/geo.tsv) and the [60 new matrices](../culture-response/aggregates/sources.tsv). It does not download anything.

```sh
python cultures.py --cache ../geo-original --download
python studies/activity-screen/recheck.py --geo ../geo-original
python studies/activity-screen/recheck.py --pools ../geo-cultures
```

The first command can transfer about 12 MB. The last command requires all 60 HDF5 files prepared with [refit.py](../culture-response/refit.py). Full source preparation requires about 273 GB in network transfers unless you already have the inputs. Use Python 3.13 with NumPy 2.5.5, pandas 3.1.2, SciPy 1.18.1 and h5py 3.16.0 for that check. See [sources and terms](../../docs/SOURCES.md).

## En español

VGF y SCG2 aumentaron en todas las mezclas elegibles a las seis horas y los resultados superan el ajuste al compararlos con otros dos experimentos. ATP8B1 bajó en las 19 mezclas excitatorias elegibles, pero la dirección de los otros dos estudios fue distinta.

Puedes buscar cualquier símbolo en las 301.928 comparaciones de ARN. El primer comando muestra los cambios de cada gen y el segundo exige que aparezca también en dos estudios anteriores. Las cuatro tablas enlazadas reúnen 70.355 comparaciones comunes. Que los tres resultados tengan el mismo signo y superen el ajuste estadístico apunta a una respuesta reproducida en cultivos. Sigue abierta la pregunta de si esa respuesta favorece la supervivencia neuronal o la memoria.
