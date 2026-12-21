# What the numbers mean

[Back to overview](../README.md) · [Data and citations](SOURCES.md) · [Tests](../tests/test_reproduce.py)

## Scope of the audit

Run `python reproduce.py` from the repository root. The audit checks the integrity of the [evidence files](../evidence/SHA256SUMS), recalculates Holm adjustments for complete families, converts log ratios to fold changes, checks special cases of exact sign tests, reconstructs the permutation probabilities and evaluates reported changes in squared prediction error. It prints selected estimates from larger models. It **does not** refit the regressions or reconstruct the expression matrices.

The archived plans were written at successive stages of exploration. Prior analyses informed later choices, including the choice of VGF and SCG2. A fixed list for a new comparison does not amount to prospective registration or independent validation of the whole project. Reported p-values apply to the stated families, not to all ideas tried.

## 1. Culture response

[Culture contrasts](../evidence/culture.tsv) use the change in log₂(VGF/SCG2) between matched conditions. Average within each line first, then weight lines equally. Raw counts and FPKM were used **within their respective studies**. Four inhibitory lines in one study and two in the other all increased at four hours. When every nonzero change has the same sign, the exact two-sided sign-flip p-value of the mean is 2/2ⁿ. With four lines it is 0.125 and with two it is 0.5. Technical replicates cannot fix that limitation. Excitatory and inhibitory assays from the same two lines are related.

The late inhibitory signature was ranked using evidence for a concordant response in both studies. Rank by the larger of the two p-values, require agreement of the signs, a Benjamini–Hochberg adjusted value below 0.05 on the tested intersection and agreement across the two induced lines. Exclude the earlier 51-gene candidate panel, selected stress and sex-linked genes and symbols starting with RPL, RPS or MT-. Retain the top 100 genes on each side.

## 2. Transfer to adult brain

The [signature](../evidence/signature.tsv) uses `gen` (symbol), `sentido` (+1 or −1) and `puesto` (rank within direction). Aggregate counts by sample, cell class and brain region first. Use uniquely mapped genes and at least 80 per direction. A gene absent from the feature annotation contributes nothing to either numerator or denominator of its mean. A measured zero contributes log₂(0.5). The library size includes the whole expression profile.

```python
from reproduce import score, signature

up, down = signature()
# Synthetic example only. Remaining reads belong to other genes.
counts = {g: 2 for g in up} | {g: 1 for g in down}
print(score(counts, 1_000_000))  # about 0.737
```

For each gene use log₂(0.5 + counts per million). Subtract the mean of the decreasing list from the mean of the increasing list. The separate adult target `coef` is log₂[(VGF counts + 0.5)/(SCG2 counts + 0.5)]. Both depend on sampling. A higher ratio can reflect a lower denominator. Inspect the genes separately before giving a biological interpretation.

[Prefrontal](../evidence/prefrontal.tsv) models use samples with at least 50 nuclei in the class, age when appropriate, sex, brain bank, batch, postmortem interval, log nucleus count and log average depth. There were 97 increasing and 96 decreasing genes available. Inference uses HC3. The displayed family contains 18 tests across six overlapping neuronal classes. The `holm_todo` column comes from a wider 792-test analysis. Only the 18-test adjustment is recalculated by the starter audit.

[Specificity](../evidence/specificity.tsv) compares absolute partial correlations with 4,999 draws for each null. The empirical p is (1 + number as extreme)/(1 + draws). For PVALB, 0 draws of matched genes reached the observed magnitude. With the same genes but shuffled directions, 89 did. The adjusted values over 36 comparisons per control are 0.0072 and 0.5456. Gene membership may explain more than the proposed directional response.

[Seattle](../evidence/seattle.tsv) uses a person and region as a row. Of ten assayed regions, seven contribute rows with the necessary local pathology and quality measures. Models control region, age, sex, postmortem interval, depth, nucleus count, local RNA quality, assay mix, AT8, plaques and NeuN. `conjunto` combines regions. `dentro` also removes person means and requires repeated regions. Uncertainty drops all regions from a person together. The two sets of four comparisons are corrected separately.

## 3. What fails to transfer

- [Memory](../evidence/memory.tsv) tests two predictors, two regions and two classes. Outcome is the longitudinal memory slope before death. Predictors use ranks. Adjustments include age, sex, education, Braak, CERAD, hemisphere, cortical volume and inferior temporal volume. `MTG` is middle temporal gyrus and `DFC` dorsolateral frontal cortex. The two nominal MTG score associations give p = 0.032 and 0.038. Holm gives 0.257 and 0.265. Prediction gain is 1 − MSE with predictor / MSE without it, leaving one person out and learning ranks inside training. This estimates retrospective fit, with no prospective clinical validation.
- [Sensitivity](../evidence/sensitivity.tsv) shows how the memory analysis changes with technical, pathology and inclusion choices. Using the original score instead of ranks weakens both MTG estimates. Restricting to cases with local inferior temporal tau changes both precision and the people studied. See `modelo`. These specifications are correlated.
- [Paired nuclei](../evidence/paired.tsv) compares VGF RNA (`ARN`) or a nearby accessible window (`pico`) conditional on SCG2 RNA within library and subtype. Account for depth in both assays and numbers of detected features. The coefficient is a difference in percentage points, with uncertainty clustered by person. The four displayed rows come from 20 tests. The Holm column is imported with that full denominator.
- [Peptides](../evidence/peptides.tsv) compare the mean log₂ signals of VGF forms minus SCG2 forms. Compare preserved cognition against dementia within each of two pathology strata, then weight the two contrasts equally. `todos_autores` and `todos_p70_l2` use author-processed and raw-derived signals in the same 102 people. The percentage describes relative mass spectrometry signal. [Continuous cognition](../evidence/cognition.tsv) compares pooled (`juntas`) and within-group (`dentro`) associations. Grouping by cognition restricts its range and changes the question.
- [Reconstruction](../evidence/reconstruction.tsv) evaluates the 270 published age-related RNA slopes for several numerical implementations. `float_separa` uses single-precision division by the total scaled to millions and reproduces all 270 within the analysis tolerance. Batch and age definitions were investigated using these data. The separate published ATAC intervals did not match the consensus boundaries exactly.

## Failure modes

A postmortem association can arise through selective survival, changing cell identity, unequal depth, RNA degradation, tissue composition or study effects. Dying cells may have been lost before measurement. Time of death and arousal state are not controlled experiments. A cell class appearing in two atlases need not represent the same subtype mix. A shared assay does not guarantee independent errors. A positive response in young cultures cannot tell us whether a surviving neuron in an older person can recover.

For replication, define the outcome and unit first, report missing tissue and donor overlap, keep the 200 genes fixed, repeat after matching detection and abundance, compare both targets separately and include negative controls. Publish the exclusions and null results as prominently as positive ones.

Columns use the original analysis names. `tipo` denotes cell class, `zona` region, `personas` donors, `nucleos` nuclei, `n` observations, `parcial` or `r` a correlation, `b` or `beta` a coefficient, `li` and `ls` individual 95% limits, `p` a nominal p-value and `holm` a family-wise adjusted value. `ganancia` is the relative reduction in squared error. Empty entries are unavailable.
