# A fast activity score and a later RNA response

[Offline audit](audit.py) · [Paired contrasts](aggregates/contrasts.tsv) · [Composition check](aggregates/balance.tsv) · [Source checksums](aggregates/sources.tsv) · [Other experiment](../regulator-response/README.md) · [En español](#en-español)

Does a score built from two other experiments also respond in new cultures? In 20 pooled preparations of inhibitory neurons, **the score rose in every pool at one hour. VGF/SCG2 rose in every pool at six hours.** Twenty pools belong to five experimental batches in one publication. Changing the unit of analysis matters.

## Results

The [fixed score](../../evidence/signature.tsv) is the mean log2 RNA abundance of the increasing genes minus the mean of the decreasing genes. It omits VGF and SCG2. The ratio divides the pooled RNA counts of the two genes. Ratios below are geometric mean changes across paired pools. The intervals are t intervals on the log scale before adjustment. Times refer to different nuclei from the same culture group.

| Population | Hours | Score change | Higher score | VGF/SCG2 factor (95% interval) | Higher ratio | Ratio Holm p |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| GABA | 0 to 1 | +2.030 | 20/20 | 1.197 (1.079–1.328) | 16/20 | 0.00270 |
| GABA | 0 to 6 | +2.117 | 20/20 | 1.555 (1.415–1.710) | 20/20 | 0.0000114 |
| GABA | 1 to 6 | +0.087 | 13/20 | 1.299 (1.177–1.433) | 17/20 | 0.000496 |
| Glut | 0 to 1 | +1.569 | 19/19 | 1.097 (1.00003–1.20332) | 12/19 | 0.0485 |
| Glut | 0 to 6 | +1.793 | 19/19 | 1.411 (1.288–1.547) | 18/19 | 0.0000381 |
| Glut | 1 to 6 | +0.224 | 16/20 | 1.253 (1.135–1.383) | 18/20 | 0.00149 |

The GABA score changed little after the first hour (Holm p = 0.213). The ratio continued to rise. Both genes increased in normalized abundance at six hours. SCG2 was a changing denominator. The time series has no matching untreated library at each later hour. We cannot separate all influences of elapsed time, stimulation and sample preparation. This is a molecular readout in culture. It cannot date an event in an adult brain, establish secretion of a peptide or tell us how a person responds to treatment.

## Where the result weakens

**Dependence.** We reverse the signs of the paired differences under a symmetric null and take the exact two-sided probability, with Holm correction across two classes and three intervals for each measure separately. This treats pools as independent. In a sensitivity check, averaging changes within each GEO series gives positive six-hour ratio changes in all five batches for both classes. With only five independent signs, even complete agreement gives p = 0.0625 before any correction. This is a more cautious interpretation of the precision.

**Selection.** We compared similar nuclei in each pool, using the same weights across all three times at the stratum level. First we matched on quartiles of human RNA depth excluding VGF and SCG2 and thirds of the number of detected ATAC peaks. We then added thirds of the combined marker count and detection of NEFM. A stratum contributes the size of its smallest time sample to each time point. Ties are kept together. We require common weight of 50 per pool and time. The estimates below describe different subsets. Matching variables may themselves respond to stimulation.

| Six-hour factor | Original | Depth and peaks | Also markers and NEFM | Positive with all adjustments |
| --- | ---: | ---: | ---: | ---: |
| GABA | 1.555 | 1.530 | 1.351 | 18/20 |
| Glut | 1.411 | 1.410 | 1.419 | 18/19 |
| All QC nuclei including unclassified | 1.420 | 1.415 | 1.356 | 20/20 |

**Where the RNA ratio comes from.** For each gene its average count equals its detection fraction times its average count among positive nuclei. In the fully weighted GABA analysis the VGF to SCG2 detection ratio changed by a factor of 0.852. The relative amounts among positive nuclei changed by 1.587. Their product gives the 1.351 total. Detection of both genes in the same nucleus rose from 17.2% to 55.0% on average. A relative detection fraction can fall while both absolute fractions rise. Positive nuclei at the two times are different cells, and the detection threshold affects this decomposition.

**Chromatin.** We also counted nuclei with an ATAC fragment overlapping a VGF window (GRCh38, chr7, zero-based half-open interval `[101165356, 101165856)`) and subtracted the mean detection of 50 adult reference windows. GABA showed no convincing increase at either time. In Glut the adjusted proportion decreased at one hour by 2.32 percentage points (Holm p = 0.0153) and by 1.45 points at six hours (Holm p = 0.555). Depth and baseline detection differ between reference windows and the target. Failure to observe a fragment does not mean the underlying site is closed. The RNA and accessibility measures answer different questions.

## Source and unit

[Liang et al., Science](https://doi.org/10.1126/science.adw3949) studied multiple neuronal contexts. We use 60 processed multiome archives in five GEO series, [GSE286488](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE286488), [GSE289515](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE289515), [GSE289518](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE289518), [GSE289522](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE289522) and [GSE289956](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE289956). We paired public library groups across 0, 1 and 6 hours. RNA and ATAC entries pointing to the same group and time contribute one archive. The five series contain 2, 5, 4, 4 and 5 pools. We cannot reproduce the original donor-level analysis from these group assignments. We do not infer identity or count 100 independent donors.

We used the human ENSG features of the filtered 10x matrices and required at least 1,000 RNA molecules and 500 detected human genes per nucleus. Among 637,428 QC nuclei, 164,562 passed the GABA rule and 157,159 passed the Glut rule. GABA requires at least two molecules summed over GAD1, GAD2 and SLC32A1, with none for SLC17A6 or SLC17A7. Glut reverses the two sets. The remaining nuclei belong to neither selected class. These are our filters and totals. [A second experiment shows how the rule can affect interpretation](../regulator-response/README.md).

Within each class and pool, require at least 50 nuclei in each compared library. One baseline Glut sample had only 21. For the ratio require both target counts positive and do not add a constant. For the score use log2(0.5 + counts per million human RNA molecules) over 99 supported increasing and 98 supported decreasing genes. Exclude ambiguous symbols. The marker and depth checks are exploratory follow-ups. We had seen both the original two experiments and the adult VGF associations before analysing this collection.

## Reproduce without hundreds of gigabytes

With Python 3.10 or later, from the project root, run

```sh
python studies/culture-response/audit.py
```

This uses the standard library and the small [counts](aggregates/counts.tsv) and [weighted estimates](aggregates/balance.tsv). It checks the paired contrasts, intervals, exact probabilities, three Holm families, batch sensitivity, decomposition and common weights. The unweighted contrasts compare all qualifying pairs. The matching checks use only pools meeting the three-time support rule.

For a source-level RNA check, the optional [reader](refit.py) uses Python 3.13, NumPy 2.5.5, SciPy 1.18.1 and h5py 3.16.0. Keep inputs outside the checkout. The smallest pool, P17, requires about 7.52 GB in transfers for its three archives. It is enough to test the pipeline. Requesting `--pool all` can transfer **273,145,521,153 bytes**. The script processes one archive at a time and keeps only the checksummed HDF5 input in its cache when downloading.

```sh
python studies/culture-response/refit.py --cache ../geo-cultures --pool P17 --download
```

Omit `--download` to run with cached matrices named by their SHA-256 followed by `.h5` or previously downloaded GEO archives with original filenames. The script checks RNA counts, signature means, weights, joint RNA detection and all weighted ratio components against the published tables. It uses peak counts as a depth control. Recomputing the VGF window from ATAC fragments is separate from checking the published window summaries.

The [source manifest](aggregates/sources.tsv) points to the specific NCBI archives and pins the archive, filtered matrix and ATAC fragment digests. Only derived group summaries accompany the software. See [attribution and access](../../docs/SOURCES.md).

## En español

En las 20 mezclas inhibitorias subió el índice de actividad a una hora. A las seis horas aumentó la razón VGF/SCG2 en las 20. En las excitatorias aumentó en 18 de 19. Al igualar profundidad y marcadores, la subida media geométrica de las inhibitorias pasa del 55,5 % al 35,1 %. El cambio de ARN sigue presente al reunir todos los núcleos con calidad suficiente. La observación de una ventana de ADN accesible no sigue el mismo patrón.

En los cinco lotes sube la razón a las seis horas. Si tomamos cada lote como una sola unidad, el valor bilateral más bajo posible es 0,0625. Es una limitación importante. Este ensayo mide ARN en cultivos y no la supervivencia de neuronas o la recuperación de memoria. El primer comando comprueba las tablas sin descargar datos.
