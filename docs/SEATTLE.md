# Refit the Seattle results from public inputs

This is a full refit of the eight regional associations and the eight planned memory tests shown in the starter tables. It uses a separate implementation from the exploratory work. No institutional credentials are supplied or requested by the scripts.

## Data handling

Review the [sources, terms and citation requirements](SOURCES.md) before downloading. The [four RNA objects](../evidence/sea_sources.tsv) and [four workbooks](../evidence/sea_tables.tsv) are public SEA-AD resources. They include individual-level research data. **Choose a private cache outside a public or synced folder.** The programs verify each original SHA-256, keep individual-level calculations in memory and print only aggregate results. Do not upload the cache, adapted participant tables or logs containing identifiers.

## Run

Use an isolated Python environment. The reference run used a CPU. Allow approximately 1.31 GB for the inputs plus room for dependencies. The paths below use a relative cache location outside the checkout. Adjust the location for your environment.

```sh
python -m pip install -r requirements-seattle.txt
python sea_inputs.py --download --cache ../sea-private
python seattle.py --cache ../sea-private
```

For an initial check, add `--only Pvalb` to the final command. The source verifier still checks all eight objects. An interrupted download can be retried with the same command. If the provider replaces a file or changes terms, review the new release and update the analysis deliberately. Keep old and new results separate.

## What is reconstructed

1. **One library is not one person.** Read the H5AD count matrices in blocks, discard failed experimental components and keep RNA sums plus library depth. Within a donor, class and region, first use nucleus counts as weights for RNA integrity within assay, then pool assays. Require at least 50 nuclei in a donor–class–region.
2. **The index stays fixed.** Score the [200 genes](../evidence/signature.tsv) and calculate the VGF/SCG2 target using the [specified transformations](METHODS.md). No component is chosen using SEA-AD cognition.
3. **Regional analysis.** Fit all available regions jointly and repeat after within-person demeaning. Include region effects, log total counts per nucleus, log number of nuclei, fraction Multiome, fraction high-throughput, RNA integrity, age, sex, postmortem interval, AT8, plaques and NeuN. Seven regions have usable matched observations. The within-person model cannot estimate time-invariant participant effects separately. Refit once per excluded donor, removing all of their regions. The reported two-sided t test is for the full slope with a jackknife standard error.
4. **Memory analysis.** The outcome is `slope_zmem0` from the harmonized workbook. Use the specified rank transformation, age, sex, education, Braak, CERAD, hemisphere, log hemisphere cortex volume and log inferior temporal cortex volume. Estimate HC3 errors. Train without one person at a time and derive each held-out rank using only the training set. Verify coefficient, partial correlation, interval, nominal p-value, model errors and gain against [the reference](../evidence/memory.tsv).
5. **Selection check.** Repeat without any MRI terms, first on the same people and then on all eligible people. This sensitivity was added after the initial finding. A change in the estimate can reflect a change in adjustment, a change in participants, or both. These data cannot establish that controlling for tissue volume removes only confounding.

Use `python reproduce.py` for the separate multiple-testing audit. The predicted quantity is a previously estimated trajectory. Reconstructing it retrospectively from tissue collected at death is not a prospective prognosis or an intervention test.

[Source code](../seattle.py) · [Input verification](../sea_inputs.py) · [Study credits](SOURCES.md) · [Review question](https://github.com/ratonxi/alzheimers-resilience/issues/2)

## What changed when five more people were included?

This [follow-up analysis](../evidence/selection.tsv) was motivated by the apparent memory signal in middle temporal gyrus. It keeps the model fixed between the second and third columns. Numbers are **partial correlations with the rank of the activity score**, with the donor count in parentheses.

| Cell class | All covariates | Drop MRI terms, same donors | Drop MRI terms, include everyone eligible |
| --- | ---: | ---: | ---: |
| Pvalb | 0.284 (62) | 0.282 (62) | 0.174 (67) |
| Sst | 0.319 (61) | 0.357 (61) | 0.206 (66) |

In the same participants the estimates persist after removing the MRI variables. Adding the five people who were excluded by the MRI requirement weakens both estimates. Relative reductions in squared prediction error fall from 5.43% to 0.13% for Pvalb and from 9.66% to 0.61% for Sst when those people enter the reduced model. The two classes largely represent the same cohort. Rank predictors are recomputed for the expanded sample. With the original unranked score, neither of the full-model MTG associations is convincing.

This comparison is sensitive to which brains are represented. It cannot explain why tissue is missing or establish a true memory effect. The primary eight-test result remains negative.
