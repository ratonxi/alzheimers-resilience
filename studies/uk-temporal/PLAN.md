# A prospective test in a previously explored temporal cortex series

22 December 2026 UTC. This is a project time stamp, not a registry entry. The plan applies to the analyses below. This series was used earlier to look at granule transcripts in other neuronal groups. We have inspected the public annotations, counts of nuclei by label and source file integrity. The choices below precede the new VIP and fixed signature fits here. No claim of blinding to the entire series is warranted.

## Predictions

Use only the two processed neuronal R objects in [GSE297004](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE297004), middle temporal gyrus ([source publication](https://pubmed.ncbi.nlm.nih.gov/40467545/)). Use the author's diagnosis, AD versus CNTRL, which differs from the late stage comparisons that suggested these genes. No joining of individuals between sources.

1. In VIP, **CCNT2-AS1** expression is higher in AD. This was selected after scanning both Seattle and Chicago. Local false discovery rates looked promising, but the joint screen did not survive correction for all gene by class comparisons.
2. In VIP, **VGF** expression is lower in AD. The evidence from Chicago was stronger than in Seattle.
3. In each of PVALB, SST, VIP and LAMP5, higher scores on the [fixed culture signature](../../evidence/signature.tsv) go with a higher log ratio of VGF to SCG2, after adjustment for diagnosis. This makes four more tests. Neither ratio gene contributes to the score.

## Estimation

* One row per person per class. Sum raw counts of nuclei with the author's `cluster_celltype` labels IN-VIP, IN-PVALB, both IN-SST groups combined and IN-LAMP5 separately. Verify unique gene symbols, nucleus alignment, total counts and detected features against metadata. Use at least 10 nuclei per row. Require 20 people, 10 residual degrees of freedom and at least five people in each diagnostic group for the main comparisons. Require target detection in at least half the rows for interpretation, jointly for ratios. Preserve all six slots if a comparison is unavailable.
* Use log2(0.5 + counts per million) for each gene and log2((VGF + 0.5) / (SCG2 + 0.5)) on summed counts for the ratio. The score is mean log expression for the first 100 up genes minus the mean for the 100 down genes, retaining at least 80 unique symbols per arm. No replacements. Report score effects per standard deviation of the score within each fit. The signature file has SHA-256 `b0eff87ea59e5cf7c236e25a6d0bfc80d8be55fb35f9b4f132adf06486d35c7a`.
* Fit ordinary least squares adjusted for age, sex, source dataset indicators, natural log number of nuclei and natural log mean total counts per nucleus. Add diagnosis as a covariate for the four score tests. Use estimable designs, HC3 standard errors, residual Student t reference, two-sided 95% intervals and Holm over all six two-sided tests at 0.05. Report the range of slopes omitting one person at a time. An effect in the opposite direction cannot count as confirmation. Failing a test cannot rule out small effects.
* Check robustness at five and 20 nuclei, with the alternate `anno_lvl_1` annotations containing the class name between hyphens, with post-mortem delay, with tissue pTau and after omitting each source dataset. Use complete cases for added covariates. These checks do not replace the primary fits. Compare the individual components of the ratio and the diagnosis effect on SCG2 and CCNT2 descriptively.

Diagnosis, pathology and expression were measured in autopsy tissue. These checks cannot identify lost cells, establish neuronal firing, reverse disease or demonstrate benefit. Survivorship, cell-state assignment and sampling remain alternative explanations. Only summary results will be published.
