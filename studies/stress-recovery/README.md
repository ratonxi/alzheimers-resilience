# A larger VGF/SCG2 ratio can accompany a stress response

[En español](#en-español) · [Plan](https://github.com/ratonxi/alzheimers-resilience/blob/c80f21236a715ce5e4797aec0c07fd57b129cba9/studies/stress-recovery/PLAN.md) · [Input exceptions](INPUT_NOTE.md) · [All estimates](aggregates/recovery_changes.tsv) · [Public source](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE276986)

**At 24 hours after acute stress, the geometric mean of the VGF/SCG2 RNA ratio was 2.27 times its baseline in one human neuronal preparation and 6.60 times its baseline in the other. The stimulation score moved in opposite directions.** We would not interpret a higher ratio alone as evidence of functional recovery.

We used one public cell line and two preparation methods. The 18 libraries come from the same genetic background. The study has no matched electrical readout in this count matrix. A later RNA measurement need not represent a return to function or even the same set of surviving cells.

## What changed?

The reference is the mean of three unstressed libraries within each preparation. The middle time point is the end of the stress period. Fold changes for the ratio are geometric means over the three libraries of each group relative to baseline. Score changes are differences on a log₂ scale. A positive score change means the genes that rose during earlier stimulation experiments increased relative to the genes that fell.

| Preparation | Readout | At the end vs baseline | 24 h vs baseline | 24 h vs baseline after omitting libraries |
| --- | --- | ---: | ---: | ---: |
| iPSC-derived | VGF/SCG2 | 1.21× | 2.27× | 1.67× to 2.80× |
| Directly converted | VGF/SCG2 | 1.35× | 6.60× | 6.29× to 7.09× |
| iPSC-derived | Frozen score | +0.052 | +0.317 | +0.195 to +0.430 |
| Directly converted | Frozen score | −0.070 | −0.192 | −0.227 to −0.169 |

The last column comes from keeping two of three libraries at each of the three times, in every combination. The 27 comparisons overlap. Their range describes sensitivity and has no confidence level. In **zero of 27** omissions for either readout in either preparation was the 24 h group closer to baseline than the immediate group.

The two preparations also differed in **how** the ratio rose. With a 0.5 counts-per-million offset, in iPSC-derived neurons VGF was 4.88× baseline and SCG2 was 2.15×. In directly converted neurons VGF was 5.64× baseline and SCG2 was 0.86×. Both genes had positive counts in every library. The main ratio uses raw counts without the offset. [Group averages](aggregates/recovery_means.tsv) and [coverage by time](aggregates/recovery_depth.tsv) expose the two components and the large variation in depth.

## Scope of the test

We chose this resource while looking for [measurements after withdrawal](https://github.com/ratonxi/alzheimers-resilience/issues/3). [Rhine et al.](https://pubmed.ncbi.nlm.nih.gov/40456907/) studied stress and RNA regulation. Their [GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE276986) has 22 libraries. We used the **18** in the recovery count file, leaving out the separate deep baseline. The [lab's public metadata](https://kb.yeolab.com/dataset/1355/) map the two preparations to the same line. We used equal library weights at each time. We made no pairing assumptions about the replicate suffixes. The three observations in time are groups of samples, without a time-matched unstressed series in this file. We have no basis to separate the passage of time, stress, changes in composition and survival from these group comparisons alone.

The [200-gene score](../../evidence/signature.tsv) comes from separate depolarization experiments. VGF and SCG2 were excluded when we selected the list. We kept both arms fixed and used the [original formula](../../reproduce.py), log₂(0.5 + counts per million) per gene, averaged within each arm and subtracted. We did not fit a predictor on these libraries. The result is a check on interpretation across contexts. It does not show that stress caused the changes seen in other cultures, that these cells were inactive or that either readout tracks Alzheimer's disease.

### Two annotation scopes

* The UCSC release of GENCODE v44 gave [94 of 100 positive and 89 of 100 negative names](aggregates/recovery_coverage.tsv) with unique mappings. One row, ANK2, had no counts at all. All other 61,543 rows contributed to each depth. The strict mapping excluded two additional heat-shock genes with multiple IDs. We documented both exceptions [before obtaining the scores](https://github.com/ratonxi/alzheimers-resilience/blob/a30e5e7177d9534c9ba36268ffd320a3b98b7291/studies/stress-recovery/INPUT_NOTE.md).
* Using the [chromosome GTF from the same release](https://www.gencodegenes.org/human/release_44.html) recovered the original 185 measured symbols, recomputed all 20 profiles and checked 540 subsets. Expanding to the one-to-one names on this scope gave 97 and 95 genes per arm. The 24 h score changes remained opposite, +0.333 and −0.200. This mapping also recovered HSPA1A and HSPA1B. Their changes are in the [additional table](aggregates/recovery_annotation.tsv). We kept these checks separate. Changing the score offset to 0.1 or 1 counts per million also preserved the two late directions.

## How to verify

From the repository root with Python 3.10+ and the standard library, run the summary checks and synthetic examples.

```sh
python studies/stress-recovery/audit.py
python -m unittest discover -s tests -p test_stress_recovery.py
```

To reconstruct the estimates, review [GEO's data notice](https://www.ncbi.nlm.nih.gov/geo/info/disclaimer.html), [GENCODE v44](https://www.gencodegenes.org/human/release_44.html) and the [UCSC table directory](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/). The first reader uses 14.4 MB of compressed source files. The optional GTF reader downloads 49.7 MB more. Files are pinned by size and SHA-256 and kept in `../recovery_source` outside the checkout. Specify another external folder with `--inputs`. Use a fresh output directory for each run.

```sh
python studies/stress-recovery/refit.py --download
python studies/stress-recovery/gtf.py --download
python studies/stress-recovery/audit.py --refit results/stress-recovery
```

The [primary reader](source.py) and [GTF check](gtf.py) parse gene identifiers and recompute the readouts separately. The offline audit alone verifies coverage, arithmetic, direction and the consistency of ranges. It takes the library-level measurements as given. The source checks reconstruct the omission ranges and counts. We share original summaries and code, leaving all source matrices at their repositories.

**Help us test this further.** A useful follow-up would pair RNA with electrical activity in the same experimental conditions and record the surviving cell mix, including unstressed controls at the same later time. Include independent lines and plan how to handle shared batches. A public accession and its limits are valuable even when the data cannot separate all explanations.

## En español

A las 24 horas de retirar un estrés, el cociente de ARN VGF/SCG2 era 2,27 veces el inicial en neuronas derivadas de células pluripotentes y 6,60 veces en neuronas convertidas directamente. En la primera preparación subieron los dos genes y en la segunda subió VGF mientras bajaba SCG2. El índice de estimulación subió en la primera y bajó en la segunda. El sentido de esos cambios se mantuvo al variar la anotación y al omitir bibliotecas.

Estas 18 bibliotecas proceden de una sola línea celular. El archivo no sigue las mismas células ni mide actividad eléctrica. Tampoco ofrece un grupo sin estrés observado a las mismas 24 horas. El aumento del cociente, por sí solo, no permite concluir que se haya recuperado la función neuronal. Para comprobarlo necesitamos medidas funcionales independientes y más líneas.
