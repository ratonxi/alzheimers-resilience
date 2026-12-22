# A six-test check in UK temporal cortex

**Zero of six tests passed Holm correction.** VGF in VIP neurons showed the largest evidence for an AD versus control difference. Its sign agreed with two earlier analyses, and its confidence interval before correction excluded zero. The adjusted p value was 0.0835. These data leave the magnitude and reproducibility open.

[Plan on GitHub before these fits](https://github.com/ratonxi/alzheimers-resilience/blob/b10ffd720ef39683b4c035b487f29a44a3827686/studies/uk-temporal/PLAN.md) · [Full results](aggregates/r90_uk_results.tsv) · [Follow-up design](FOLLOWUP.md) · [Coverage](aggregates/r90_uk_coverage.tsv) · [Selection checks](aggregates/r90_uk_selection.tsv)

We reanalysed the processed middle temporal gyrus data in [GSE297004](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE297004) from UK brain banks. Please credit the [original research team](https://pubmed.ncbi.nlm.nih.gov/40467545/) and the donors. The original paper investigated other questions. This series had already been explored here for other transcripts and cell groups. Its diagnosis labels differ from the stage definitions in the US atlases.

## Six predictions

The models used sums within people and cell classes. 67,609 neuronal nuclei, 26,488 symbols and 305,256,456 nonzero counts were available from 53 people. Of the 200 frozen signature genes, 99 increasing and 93 decreasing genes could be used. The four score tests reuse people. Treating the six directions as independent coin flips would exaggerate the evidence.

| Comparison | People | Estimate | 95% interval before correction | Two-sided p | Holm p |
| --- | ---: | ---: | ---: | ---: | ---: |
| VIP, AD minus control, CCNT2-AS1 | 44 | +0.348 | −0.028 to +0.723 | 0.0683 | 0.2733 |
| VIP, AD minus control, VGF | 44 | −1.955 | −3.489 to −0.421 | 0.0139 | 0.0835 |
| PVALB, score and VGF/SCG2 | 39 | +0.684 | +0.036 to +1.331 | 0.0392 | 0.1959 |
| SST, score and VGF/SCG2 | 44 | +0.690 | −0.171 to +1.551 | 0.1127 | 0.3381 |
| VIP, score and VGF/SCG2 | 44 | +0.246 | −0.139 to +0.630 | 0.2030 | 0.4059 |
| LAMP5, score and VGF/SCG2 | 44 | +0.282 | −0.161 to +0.725 | 0.2048 | 1.0000* |

The first two effects are differences in log2(0.5 + counts per million). In the remaining four rows the effect is the change in log2((VGF + 0.5)/(SCG2 + 0.5)) per standard deviation of the score. The fixed addition makes it inappropriate to treat these values as exact fold changes. *Both transcripts were detected in only 20 of 44 LAMP5 observations. Under the [plan](PLAN.md) this comparison is descriptive and its correction slot is filled with p = 1.*

Removing any one person preserved all six directions. The alternative annotation changed CCNT2-AS1 to +0.456 (unadjusted p = 0.0026). This was a sensitivity check on substantially overlapping cells. It cannot replace the original comparison.

## How much did selection matter?

The primary threshold of 10 VIP nuclei retained 28/37 AD donors and 16/16 controls. The median total neuronal yield was 889 versus 1,767. A simple binomial calculation using those individual total yields and a common pooled VIP fraction predicted 27.75 versus 16.00 people retained. This is a descriptive benchmark with a pooled fraction estimated from this series. It gives no direct information about absolute cell loss.

The exploratory estimates below use unadjusted intervals. They arose **after** the six fits.

* For all 53 people, the adjusted difference in the share of captured neuronal nuclei classified as VIP was −0.26 percentage points (−2.32 to +1.79). The direction and size of any selective loss remain unresolved.
* For VIP-assigned VGF counts per million **all neuronal** counts, the estimate was −1.094 (−1.903 to −0.285) on the log scale with the same offset. A donor without captured VIP nuclei contributes zero counts to this observed yield. The corresponding all-neuron VGF estimate was −0.597 (−1.789 to +0.594). Comparing separate p values cannot establish a class difference.
* Considering concentration **within VIP**, including anyone with one or more VIP nuclei gave −2.280 (48 people). Requiring 20 gave −2.123 (40 people). Among 42 people with at least 100,000 VIP molecules, the estimated probability of detecting VGF after random subsampling to that depth was 27.4 percentage points lower in AD (−51.7 to −3.1). Equating depth in captured material cannot recover cells lost before sequencing.
* In the same 43 people with pTau data, the VGF difference moved from −1.606 to −0.918 when adjusting for tissue pTau. The latter interval spans zero. Pathology contributes to the definition of the groups and this comparison cannot establish mediation.

## Reproduce from the provider

Use a clean Python environment. We tested on Python 3.13 with NumPy 2.5.5, SciPy 1.18.1, pandas 3.1.2 and rdata 1.1.0. Allow space for approximately 747 MB in transit and 3.71 GB of decompressed public inputs. A machine with 16 GB of RAM is advisable. Run from the repository root. Read the [source conditions](../../docs/SOURCES.md) and keep the cache private.

```sh
python -m pip install numpy scipy pandas rdata
python studies/uk-temporal/uk_inputs.py --download
python studies/uk-temporal/uk_analysis.py
python studies/uk-temporal/uk_verify.py
python studies/uk-temporal/uk_selection.py
```

The downloader accepts the provider's plain or gzip transfer and verifies both decompressed SHA-256 digests. Analysis verifies all cell identifiers, total counts and detected features against the source in memory. It writes only aggregate tables under `results/uk`. The verifier shares the validated input reader but independently sums each group, fits the six main contrasts and literally refits after deleting each person. It compares with the committed table. Use `--reference results/uk/r90_uk_results.tsv` to compare against your own run.

In the tables, `loo_low` and `loo_high` bound leave-one-out slopes, with score scaling held fixed. `exclude_1` through `exclude_3` drop each source dataset in sorted order. `pTau` denotes additional adjustment in the selection table. All detection outcomes and the two share outcomes are in percentage points. The sensitivity thresholds on all neuronal nuclei were 0, 500 and 1,000. These analyses cannot measure memory or predict a treatment response.
