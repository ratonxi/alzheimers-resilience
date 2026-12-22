# How many labelled neurons fail a marker filter in adult tissue?

22 December 2026 UTC. This dated plan precedes the analysis of marker selection in adult neurons below. The same [Chicago](../atlas-replication/README.md) and [UK](../uk-temporal/README.md) sources have already been studied for many other outcomes. We know the general differences in expression and coverage and cannot claim to be blind to those datasets. The UK work already found lower total recovery among cases. The new question concerns a second selection step *after* annotation.

## Motivation

In [GSE312445](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE312445) we checked a marker rule against the study's classification. At baseline 1,186 of 1,191 selected wild-type cells were labelled GABA. At six hours 1,605 of 1,617 were. This sounds reliable until we reverse the denominator. The rule kept 1,186 of 2,497 labelled GABA cells initially and 1,605 of 2,210 later. Counts according to the two rules moved in opposite directions. We do not know whether this transfers to adult brain studies. These are counts of different recovered cells, never longitudinal survival.

## Fixed tests

Use processed [GSE297004](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE297004) neuronal nuclei with the authors' inhibitory and excitatory groupings in middle temporal gyrus. Separately use broad inhibitory and excitatory author labels in the public [Liu et al. atlas](https://compbio.mit.edu/AD_Multiomic_MultiRegion/) across six regions. Use all labelled neurons as denominators. Compare people with AD and control in the UK. Compare late AD with non-AD in Chicago while modelling early AD separately. The groups are defined differently. Do not equate pathology and clinical diagnosis.

Use the same RNA rule as in the cultures. Require 1,000 molecules, 500 genes, at least two GAD1 + GAD2 + SLC32A1 molecules for inhibitory or two SLC17A6 + SLC17A7 for excitatory, with zero molecules from the other set. Check the five genes exist. Analyse each population within its author label. Keep off-label and ambiguous calls as diagnostics. A pass refers to the same class. The authors' labels are a comparison point, not cell lineage truth.

1. Estimate the percentage of each labelled class that passes. Compare disease groups in the fraction of labelled inhibitory and of labelled excitatory nuclei retained. Measure the shift in the inhibitory to excitatory log2 count ratio attributable to the extra filter. Subtract the log2 ratio of all labelled cells from the log2 ratio of concordant passes. Add half a nucleus to every count used in a logarithm. Three two-sided tests per dataset.
2. Within each qualifying person, region and class, calculate the [frozen RNA score](../../evidence/signature.tsv) for retained and omitted cells. Sum raw counts separately in each set, take log2(0.5 + counts per million), and subtract the mean of the decreasing markers from that of the increasing markers. No class marker enters the score. Require at least 80 supported genes per arm. Predict a higher mean score among passes. Two two-sided tests per dataset, one per class. This comparison may reflect measurement depth.
3. Use a single Holm family for all ten tests. Keep unavailable tests at p = 1. For the first three endpoints require at least 50 labelled nuclei of each class per person and region. For the score require at least 20 passes and 20 omissions of the class in the same stratum. Do not drop a stratum based on expression of either target. Require 20 people per fit and at least five per comparison group for diagnosis contrasts.

## Units, adjustment and checks

Use equal weight per person in a given analysis, dividing by the number of qualifying regions. For disease contrasts control for age, sex, postmortem delay, source dataset in the UK, region and fraction of multiome nuclei in Chicago, and log mean depth and log cell counts for both classes. Remove redundant nuisance columns only. For the score use the mean within each person, then a one-sample t interval across people. For disease contrasts obtain uncertainty by deleting a whole person at a time and using jackknife standard errors for the full-sample estimate with a t reference on people minus one degrees of freedom. Report uncertainty before adjustment, signs, numbers and exclusions.

Show sensitivity to using a marker threshold of one or three, dropping the depth requirement, including only nuclei passing the depth requirement in the denominator, lowering the minimum class size to 20 and adjusting only for region or dataset. For comparisons of score, standardise the pass and omission groups within each person, region and class to the smaller number per pooled RNA depth quartile. Report the change in VGF/SCG2 as a descriptive comparison. In the UK recheck the full class definition against annotated subtype labels. Record mapping failures. Do not infer death, new cell formation or therapeutic benefit from differences in recovery.

## En español

Mediremos en dos colecciones de tejido adulto cuánto cambia la composición aparente al aplicar el mismo filtro a células que ya estaban clasificadas. La hipótesis es que este filtro también selecciona por estado molecular o profundidad de lectura. Publicaremos las diez pruebas y los resultados nulos. Cada persona contará una vez en cada análisis.
