# Hacking Alzheimer's

**Can surviving neurons still respond when memory declines?** We study how much of a molecular signal reflects the state of surviving cells and how much could arise from which cells were sampled.

[Español](README.es.md) · [Methods and limitations](docs/METHODS.md) · [Data sources](docs/SOURCES.md) · [Contribute](CONTRIBUTING.md) · [Open questions](https://github.com/ratonxi/hacking-alzheimers/issues)

This is an independent, AI-assisted research project. We share exploratory reanalyses, reproducible checks and failed predictions. No finding here establishes that a treatment restores memory or reverses Alzheimer's disease.

**[Download the offline explorer](https://github.com/ratonxi/hacking-alzheimers/releases/download/v0.2.0/hacking-alzheimers.html)** · Open one HTML file in a browser to look up 27,896 gene labels, compare both stages and export a selection. [How to read it](explorer/README.md)

## Start with a result you can challenge

Two human neuronal culture studies showed a larger response of **VGF** RNA than **SCG2** RNA after stimulation. We selected 100 increasing and 100 decreasing genes from those studies, excluding both targets. We then asked three separate questions.

| Question | What we observed | Where the interpretation stops |
| --- | --- | --- |
| Does the [frozen score](evidence/signature.tsv) track VGF/SCG2 in adult tissue? | In [prefrontal PVALB neurons](evidence/prefrontal.tsv), partial r = 0.344 across 307 samples. In [Seattle](evidence/seattle.tsv), partial r = 0.414 across 83 people, or 0.428 comparing regions within 82 people. | RNA abundance at death does not measure a cell's capacity to respond in life. Shuffling score directions weakens the specificity claim. |
| Is the association the same for RNA and chromatin? | In [6,536 Chicago PVALB nuclei](evidence/paired.tsv), detection of SCG2 accompanied a 4.96 percentage point increase in VGF RNA detection. For a nearby accessible DNA window the estimate was +0.12 points. | These are different readouts. Even within paired nuclei, evidence for the chromatin association is weak. |
| Is there evidence for better memory? | **[0 of 8 planned memory tests](evidence/memory.tsv)** passed Holm correction. A [peptide contrast](evidence/cognition.tsv) correlated with cognition across groups (r = 0.336), but weakly within groups (r = 0.013). | A molecular association alone does not establish cognitive resilience. |

These numbers are our analyses of the [original studies](docs/SOURCES.md). The cultures, brain regions and assays differ. Never count multiple tissues or assays from one person as independent replications.

**[The marker filter can reverse a count trend](studies/regulator-response/README.md)** · At baseline our RNA rule selected 1,191 inhibitory cells. Six hours later it selected 1,617. Over the same interval, cells labelled inhibitory by the study fell from 2,497 to 2,210. More than 99% of our selections agreed with the labels at both times. [Check both denominators](studies/regulator-response/aggregates/r90_ko_overlap.tsv).

[We tested the same filter in adult brain tissue](studies/marker-selection/README.md). Of 1,101,079 previously classified neuronal nuclei, the fraction retained varied from 54% to 79% across groups. Only the RNA score difference for Chicago excitatory cells passed the ten-test correction. It did not repeat in the UK.

[Change the measurement, keep the same neurons](studies/molecule-retention/README.md). If every already observed molecule has a 50% chance of being read, the apparent inhibitory to excitatory ratio after filtering increases by 23.9% in the UK and 22.4% in Chicago. This is a measurement control, with the same nuclei throughout.

In [20 additional culture pools](studies/culture-response/README.md) the inhibitory score rose at one hour and VGF/SCG2 rose at six hours in every pool. [All six predictions](studies/regulator-response/PLAN.md) held in both lines of a separate experiment in the same publication. The apparent regulatory effects were sensitive to cell selection. The two lines shared a library at each condition and time.

[Look up a gene in 301,928 RNA comparisons](studies/activity-screen/README.md). We compared 70,355 results across three experiments. VGF and SCG2 rose consistently at later times. ATP8B1 decreased in all 19 eligible excitatory pools in one experiment, but the other two studies disagreed.

**[Explore the full RNA screen](studies/atlas-replication/README.md)** · Search 421,036 associations by gene, class and pathology stage. VGF in VIP neurons fell more clearly in Chicago than in Seattle. No gene and class pair passed correction for a shared effect across both atlases.

**[UK temporal cortex follow-up](studies/uk-temporal/README.md)** · Six tests were posted before the fits. All six estimates pointed in the predicted direction and none passed Holm correction. A coverage analysis explains why using a minimum number of VIP nuclei can exclude more people with AD.

[![VGF RNA estimates in four inhibitory cell groups in Seattle and Chicago](explorer/paper_en.png)](explorer/README.md)

## Recheck the numbers in under a minute

Use Python 3.10 or later. No account, package installation, GPU or download of participant data is required after cloning.

```sh
git clone https://github.com/ratonxi/hacking-alzheimers.git
cd hacking-alzheimers
python reproduce.py
python -m unittest discover -s tests -v
```

The [offline audit](reproduce.py) verifies file checksums and recomputes multiple-testing adjustments, fold changes, permutation probabilities and changes in prediction error from aggregate results. It also exposes a function for scoring a new pseudobulk sample. A passing audit says nothing about the correctness of upstream cell labels, confounder control or raw-data processing.

## Rebuild the signature from the source studies

```sh
python cultures.py --download
```

[This script](cultures.py) retrieves [six pinned GEO files](evidence/geo.tsv) totaling about 12 MB. It recomputes all ten paired culture contrasts, tests 21,039 shared genes and reconstructs the exact rank and direction of the 200 genes. Only the Python standard library is required. Run `python cultures.py` again to use the verified local cache. See [the methods](docs/METHODS.md#1-culture-response) for how lines and replicates differ.

## Refit the brain tissue models

[Run the independent SEA-AD refit](docs/SEATTLE.md) from the eight provider files (about 1.31 GB, optional dependencies). It repeats the regional RNA analysis and the eight memory models, including held-out predictions. A follow-up check gives a reason for caution. In the middle temporal gyrus, removing the MRI covariates changes the two associations little in the same participants. Including five more people without complete MRI data weakens both. See the [complete comparison](evidence/selection.tsv).

## Test an alternative explanation in a simulated network

In a [separate set of synthetic memory experiments](studies/synthetic-memory/README.md), activity fell silent even though learned connections still carried information. Repeating the cue retrieved more associations than a nonspecific input. A stable answer could also be wrong twice. All eight synthetic matrices and 23 reference tables are included for independent checks.

[Test what happens when two cues conflict](studies/memory-tradeoff/README.md). In 5,120 simulated decisions a change that helped the network switch answers also reduced its ability to keep an answer under ambiguity. On two systems the total number of joint successes differed by just one, but 125 individual decisions changed.

## Explore the history behind these tests

The [research archive](archive/README.md) contains **638 research notes, 1,196 scripts and 122 selected tables** in 28 groups. Most notes are in Spanish. Follow the [surviving-cell analyses](archive/topics/resistencia19.md), [brain tissue and genetic evidence](archive/topics/R84.md) or [trials of the score](archive/topics/R90.md). These include unfinished plans, alternative models, negative findings and corrections. Some require intermediate data or modules that are absent from this release. Use `python verify_archive.py` to verify the collection without executing the archived code.

## Where a collaborator can make a difference

- **[Single-cell analysts](https://github.com/ratonxi/hacking-alzheimers/issues/1)** can try the fixed score in an untouched cohort and compare against genes matched for expression, detection and cell subtype.
- **[Statisticians](https://github.com/ratonxi/hacking-alzheimers/issues/2)** can test whether missing tissue measurements or shared changes in RNA quality explain the memory results. Keep the donor as the unit of inference.
- **[Neuroscientists](https://github.com/ratonxi/hacking-alzheimers/issues/3)** can identify public datasets with measurements before stimulation, during it and after recovery, ideally including an independent functional readout.
- **Reviewers** can examine [the most fragile assumptions](docs/METHODS.md#failure-modes) or submit a failed replication. Negative results are welcome.

Please read [how to contribute](CONTRIBUTING.md) before sharing anything. **Never upload medical records, participant-level data or credentials.** Use public accessions and aggregate estimates.

Original code is available under the [MIT license](LICENSE). Original datasets, third-party material and access conditions remain with their providers. Cite [this project](CITATION.cff) and the [underlying datasets and papers](docs/SOURCES.md).
