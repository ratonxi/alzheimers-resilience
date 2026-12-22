# Can we distinguish two neighbouring peaks near ATP8B1?

22 December 2026 UTC. This is a follow-up to results already seen. We selected one site in Chicago and the second site after seeing the prefrontal rankings. This plan records the subsequent conditional comparisons before fitting them. No hold-out set remains for claims of discovery.

## What prompted this question

In the [Chicago atlas](https://pmc.ncbi.nlm.nih.gov/articles/PMC12573303/) a region containing rs2437035 was associated with a 2.17 percentage point higher probability of detecting ATP8B1 RNA in the same excitatory nucleus. Adjustment over six tests gave p = 0.0395 and over 108 tests across cell groups p = 0.711. In a separate [prefrontal aging study](https://pmc.ncbi.nlm.nih.gov/articles/PMC13137218/) we observed +2.78 points (95% interval +2.27 to +3.29) in 373,139 excitatory nuclei from 356 people. The tested element ranked first in absolute partial correlation against each of two panels of 50 nonlocal controls. But among 45 neighbouring peaks one was stronger (0.01837 versus 0.01664). The larger correlation involves a less frequently detected peak. It could reflect a shared state of the entire region.

Coordinates below are on GRCh38 and use zero-based start, end excluded.

| Peak | Chicago chr18 | Prefrontal chr18 | Shared bases |
| --- | --- | --- | ---: |
| A, contains rs2437035 | 57802826–57803326 | 57803128–57803628 | 198 |
| B, strongest local prefrontal comparison | 57801765–57802265 | 57801792–57802292 | 473 |

The two intervals in each row overlap but are different measurements. B does not cover rs2571218. **Neither study here estimates an allele effect.** The genetic motivation is a [study of resilience](https://pmc.ncbi.nlm.nih.gov/articles/PMC7447518/) whose index marker rs2571244 was associated in cognitively unimpaired participants. That paper reports p = 0.72 in the subgroup with Alzheimer's disease. Neither RNA nor ATAC detection measures a person's cognition.

## Before the joint fits

* Use the same retained excitatory nuclei in each study. Treat the two assays as paired within a nucleus. Fit a linear probability model for detecting ATP8B1 RNA. Include indicators for detecting A and B together. Demean within paired library and annotated RNA subtype in Chicago and person and annotated subtype in the prefrontal series. Adjust for log depth and feature counts in the RNA and ATAC assays as in the original single-peak comparison, removing ATP8B1 from the RNA depth variables.
* Report both slopes and A minus B in percentage points per study. These are the six main two-sided tests with one Holm correction. Use the full coefficient and jackknife standard error dropping one person at a time, t reference with number of people minus one degrees of freedom. Require 30 people with within-stratum variation and 50 positive nuclei for the relevant indicators and outcome, preserve failed positions at p = 1. Show all counts including neither, A alone, B alone and both. Also show the paired difference between single-peak partial correlations. Equal slopes and equal correlations are different hypotheses.
* As sensitivity analyses, allow quadratic terms in log depth, adjust for other local peaks within 25 kb of the midpoint of A and B using the mean detection fraction, remove A and B from the detected-peak count, and use continuous log2(1 + 10000 × RNA count / depth) as outcome. Use the same design for NEDD4L and SEC11C as comparisons. Show prefrontal results by age group (younger than 65 or at least 65) and cohort. Fit an A × B interaction descriptively and flag sparse combinations. A zero in either assay can reflect incomplete detection.
* The prefrontal single-peak slopes for A varied between IT L2/3 (+3.88), IT L3/5 (−0.20) and combined L6 CT / L6B (+7.71). Test the three paired differences between these slopes after including B, with one Holm family for these three secondary tests. Keep all other subtypes in the reporting. No L6B-only claim is possible with these labels. Results from subtype comparisons and local peak rankings are exploratory, including when a p value is small.

## En español

Queremos averiguar si dos regiones cercanas señalan lo mismo o si cada una conserva una asociación con la detección de ARN de ATP8B1 al tener en cuenta la otra. Elegimos la segunda porque destacaba en una comparación que ya habíamos visto. La pregunta se refiere a moléculas medidas en núcleos aislados. No estamos estimando efectos del genotipo, de la memoria ni de un tratamiento.
