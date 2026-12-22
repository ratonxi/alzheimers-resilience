# A stress test for a neuronal stimulation score

22 December 2026 UTC · [GSE276986](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE276986) · [Rhine et al.](https://pubmed.ncbi.nlm.nih.gov/40456907/) · [Recovery data search](https://github.com/ratonxi/alzheimers-resilience/issues/3)

We have read the study's description of stress and RNA metabolism, the sample annotations, column order and identifier format. We know the results from the earlier stimulation studies. We wrote this plan before computing scores or target changes in this dataset. The question is whether markers selected for depolarization can also move during and after a different stress. A return of RNA towards baseline is distinct from recovery of electrical function.

## Source and unit

Use the single processed recovery RNA-seq matrix. Exclude the separate deep baseline file. Use the three libraries in each of six groups, from two preparations of human neurons (iPSC-derived and directly converted), at unstressed baseline, immediately after stress and 24 hours later. The [source lab records](https://kb.yeolab.com/dataset/1355/) report one cell line across these samples. Do not treat 18 libraries as independent donors, interpret A/B/C suffixes as confirmed pairs or assume that RNA collection follows individual cells. Keep preparations separate. Do not compute a population p value.

Map stable gene IDs to gene symbols using [GENCODE v44](https://www.gencodegenes.org/human/release_44.html) on GRCh38. Strip numerical versions, omit ambiguous IDs and symbols, and keep measured zeros. Report missing signature genes by direction. All gene rows count towards library size even without mapped names.

## Readouts

1. Use [the frozen score](../../reproduce.py) and the [unchanged 200-gene list](../../evidence/signature.tsv). For each library take log₂(0.5 + counts per million), then subtract the mean in the negative arm from the mean in the positive arm. Require 80 or more matched genes per arm. Report each arm separately.
2. Use log₂(VGF/SCG2) from the two positive counts within each library. Report a missing primary ratio for a preparation if either count is zero or missing in any of its nine libraries. Also compare log₂ counts per million after adding 0.5 to each normalized value for VGF, SCG2 and their difference.
3. For context show two stress-related transcripts, HSPA1A and HSPA1B, on the same log scale. The paper already discusses heat shock proteins. These checks are descriptive.
4. Calculate the unweighted average of each readout within preparation and time. Report the immediate and later differences from baseline and the late minus immediate change. Call a measurement **closer** only if the late absolute difference from baseline is smaller than the immediate one. Report crossing the baseline separately. A very small initial change makes the comparison uninformative. Avoid recovery percentages.
5. Omit one of the three libraries per time point in all 27 ways within each preparation. Record the ranges of the differences and how often the later value is closer. These overlapping omissions are sensitivity checks. Test the frozen score with offsets 0.1 and 1 CPM, and the log ratio with a half-count added to each raw count. Keep the primary definitions unchanged.

A rise like the one seen during neuronal stimulation would weaken the specificity of that marker for activity. A different direction in this single line cannot establish specificity. We need paired functional measurements, information about which cells survive and replication across independent lines to interpret any trajectory as a change in neuronal competence.

## En español

Usamos un conjunto de neuronas humanas distinto de los estudios que dieron lugar al índice. Hay una sola línea celular, dos preparaciones y tres momentos. Mediremos si el ARN se aleja del valor inicial y si 24 horas después está más cerca de él. Separaremos el cambio de cada gen del cambio de su cociente. Este archivo no permite saber si una neurona concreta vuelve a responder.
