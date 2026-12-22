# Two signals near ATP8B1 in paired chromatin and RNA measurements

**In two human cortex datasets, RNA from ATP8B1 was more often detectable in excitatory nuclei when either of two nearby DNA regions was accessible.** Each association remained after accounting for the other region. Both were small, and the difference between regions was less consistent than the associations themselves.

[Study plan](PLAN.md) · [Six estimates](aggregates/r84_joint18_main.tsv) · [All models](aggregates/r84_joint18_sensitivities.tsv) · [Subtype contrasts](aggregates/r84_joint18_subtypes.tsv) · [Sources](../../docs/SOURCES.md)

## Why this location?

The [genetic study by Dumitrescu et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC7447518/) associated rs2571244 with a combined measure of resilience among cognitively unimpaired people. It reported p = 0.72 for that variant in the subgroup with Alzheimer's disease. **The index variant had no covering peak in the prefrontal dataset.** Peak A contains another position, rs2437035. We have no allele-specific measurement here. Peak B was the strongest local comparator in the prefrontal data and does not contain rs2571218. [Coverage and nearby positions](aggregates/coverage.tsv)

We first observed A in [Chicago](../../archive/notes/reversion19/R84_LIU_PAREJAS_RESULTADOS.md), then [chose the prefrontal test](../../archive/notes/reversion19/R84_CROMATINA_18_PFC.md). We published the [joint comparison plan](PLAN.md) after seeing both single-peak results and the prefrontal ranking, before fitting A and B together. Both datasets were inspected. The corrections below cannot undo that selection. Peak coordinates and overlap differ between studies.

## What changes after including both regions?

Numbers are adjusted **percentage point differences in the probability of detecting ATP8B1 RNA** in the same nucleus. Intervals are pointwise 95% intervals. The six tests form one Holm family. A and B are two indicators in the same model.

| Study | Term | Difference [95% interval] | Holm p |
| --- | --- | ---: | ---: |
| Chicago, 38 people, 86,613 nuclei | A | +2.14 [+0.61, +3.66] | 0.0147 |
| | B | +3.20 [+1.46, +4.95] | 0.00260 |
| | A minus B | −1.07 [−3.09, +0.95] | 0.292 |
| Prefrontal cortex, 356 people, 373,139 nuclei | A | +2.73 [+2.22, +3.23] | 4.45 × 10⁻²² |
| | B | +3.99 [+3.29, +4.69] | 2.32 × 10⁻²⁴ |
| | A minus B | −1.26 [−2.10, −0.42] | 0.00970 |

Only 141 Chicago and 1,805 prefrontal nuclei had both peaks detected. The additive coefficients describe the fitted model. The sparse overlap limits interpretation of a possible interaction. A zero can mean that the assay missed a signal.

**Is B a better marker?** The two peaks have different detection frequencies. Comparing their single-peak partial correlations gives little support for a difference in either series (A minus B = −0.00140, p = 0.72 in Chicago and −0.00173, p = 0.42 in prefrontal cortex). The unstandardized slopes and the correlations answer different questions.

## Checks that changed our interpretation

* **Depth matters.** For A alone in prefrontal cortex the estimate goes from +7.21 points without depth adjustment to +2.78 with it. Its partial correlation is just 0.0166. Comparing predicted detection at fixed molecule counts also changes the size of the contrast. [Sensitivity checks](aggregates/checks.tsv)
* **The comparison set matters.** A ranks first in absolute partial correlation against each of two panels of 50 nonlocal peaks. Among 45 local peaks including A, it ranks second. Those ranks do not give a p value. [Rankings](aggregates/ranks.tsv) · [All 438 pairs](aggregates/screen.tsv)
* **Regional activity alone may be insufficient.** Adding the mean detection rate across other peaks within 25 kb of the mean of the two midpoints gives A and B estimates of +2.03 and +3.11 in Chicago, +2.64 and +3.87 in prefrontal cortex. Unmeasured shared cell states and assay quality could still explain them.
* **Subtypes differ.** In prefrontal cortex the estimate for A after accounting for B was +3.82 points in L2/3 IT, −0.21 in L3/5 IT, +3.65 in L5 ET, +7.40 in the combined L6 CT / L6B class and +1.37 in L6 IT. The three planned paired differences passed their own Holm correction. We selected those contrasts after seeing the initial estimates. The labels cannot isolate L6B. [Three comparisons](aggregates/r84_joint18_subtypes.tsv)
* **Another outcome disagrees.** In [stimulated neuronal cultures](../activity-screen/README.md), ATP8B1 RNA fell in 19 of 19 eligible excitatory pools in one experiment and moved in the opposite direction in two others. Those are different experiments and outcomes. We cannot infer a general response to stimulation from the tissue association.

## How to verify

From the repository root, an offline check takes only Python 3.10+.

```sh
python studies/atp8b1/audit.py
```

It checks the manifest, count identities, paired differences, intervals, two-sided probabilities, both joint-analysis Holm families, peak ranks and coverage. It uses a separate integration of the Student t distribution. It cannot verify the underlying pairing without the provider files.

### Optional refit from the processed inputs

Keep the six provider files (70.46 GB total) **outside the repository**. Follow the [providers' conditions](../../docs/SOURCES.md). Filenames, byte counts and SHA-256 digests are in [read_peaks.py](read_peaks.py).

| Folder | Required inputs |
| --- | --- |
| `../liu` | [Chicago ATAC](https://compbio.mit.edu/AD_Multiomic_MultiRegion/01_snATAC_h5ad/snATAC_cCRE_Matrix.1217165_Cells%c3%971010153_cCREs_July7_2025.h5ad) saved as `01.h5ad` and [Chicago RNA](https://compbio.mit.edu/AD_Multiomic_MultiRegion/02_snRNA_h5ad/snRNA_Matrix.2263395_Cells_July7_2025.h5ad) saved as `02.h5ad`. [MIT directory](https://compbio.mit.edu/AD_Multiomic_MultiRegion/) |
| `../catching` | From [Zenodo 20834804](https://zenodo.org/records/20834804) obtain `final_atac_data.h5ad`, `final_rna_data.h5ad`, `neuron_subtype.csv` and `TableS1_CohortDemographics.xlsx`. |

Tested under Python 3.13 on Linux with NumPy 2.5.5, SciPy 1.18.1, pandas 3.1.2, h5py 3.16.0 and python-calamine 0.11.0. Use an isolated environment. No accelerator is needed.

```sh
python studies/atp8b1/joint.py --chicago ../liu --pfc ../catching
python studies/atp8b1/audit.py --refit results/atp8b1
python studies/atp8b1/reference.py --pfc ../catching
```

[Joint fit](joint.py) writes only the three aggregate tables. The middle command compares the refit with the shared reference within numerical tolerances. The optional [last command](reference.py) verifies the initial single-peak analysis, 51 checks, 14 nearby-gene estimates, six paired comparisons and 438 peak–gene pairs using fixed lists. It reuses the reported panel rather than selecting a new one. The [screen](aggregates/screen.tsv) models peak detection given RNA detection. The [initial estimates](aggregates/initial.tsv) model RNA detection given peak detection. The partial correlation is symmetric. The coefficients are not interchangeable.

### Pairing and inference

We paired nuclear RNA and ATAC by exact within-library identifiers, discarded ambiguous matches in Chicago and required agreement on broad excitatory classification. In the prefrontal study 357 samples had annotations and 356 contributed excitatory nuclei. We fitted within strata defined by paired library and RNA subtype in Chicago, or by person and RNA subtype in prefrontal cortex. Depth covariates are the base-10 logarithms of RNA counts and detected genes excluding the target, fragment counts and detected peak counts.

The linear probability model gives each nucleus equal weight. For uncertainty we refit after deleting one person at a time, keeping that person's samples together. The reference distribution uses the number of people minus one degrees of freedom. In the joint tables `p` uses the full coefficient and jackknife standard error. In the earlier single-peak tables `p` uses the mean jackknife pseudovalue and `p_b` uses the full coefficient. In the joint sensitivity table, `continuous` coefficients refer to log2(1 + 10,000 × RNA count / depth), and `r_` terms are partial correlations. Neither uses percentage points.

A useful independent test would fix both coordinates and the subtype contrasts before looking at a third paired dataset. Distinguish shared detection, effects of an allele, changes in cognition and causal regulation. Only shared detection is tested here.

## En español

En dos estudios, detectar cada una de dos regiones cercanas de ADN accesible se asoció con una probabilidad algo mayor de detectar ARN de ATP8B1 en el mismo núcleo. La segunda región destacó al explorar los datos y la diferencia entre regiones solo superó la corrección en una de las muestras. La señal cambia mucho al ajustar por la cantidad de material leído. No sabemos si alguna variante genética causa el cambio, si influye en la memoria ni si modificar ATP8B1 tendría un beneficio.
