# Alzheimer’s Resilience Project

**Can surviving neurons still respond when memory declines?** We study human brain tissue, stimulated neurons in culture and simulated memory networks. Our first question is how to tell a change in a cell from a change in which cells we can measure.

[Español](README.es.md) · [Four hypotheses](docs/QUESTIONS.md) · [Methods and limitations](docs/METHODS.md) · [Data sources](docs/SOURCES.md) · [Contribute](CONTRIBUTING.md) · [Open questions](https://github.com/ratonxi/alzheimers-resilience/issues)

**[Download the offline explorer](https://github.com/ratonxi/alzheimers-resilience/releases/download/v0.4.1/alzheimers-resilience.html)** · One HTML file, 46.6 MB, English and Spanish. Search 30,240 gene labels and export results. [Guide and source code](explorer/README.md)

**[Run the first checks in Colab](https://colab.research.google.com/github/ratonxi/alzheimers-resilience/blob/main/notebooks/first-checks.ipynb)** · Look up genes, compare responses after stress or remove support in a simulated memory task. Select `all` in cell 8 to run 18 checks on a CPU. [Read the notebook](notebooks/first-checks.ipynb) · [Fixed data and code](https://github.com/ratonxi/alzheimers-resilience/tree/93d09e08b5ea670cccff1ad170f72aa0919f68c0)

Independent, AI-assisted research. These are exploratory analyses. We report failed predictions and sensitivity checks alongside positive results. No result here establishes that a treatment restores memory or reverses Alzheimer's disease.

## Try changing just the measurement

Open **Measurement** and switch from 100% to 50%. The same 1,101,079 neuronal nuclei remain in the experiment. Only the chance of retaining each observed RNA molecule changes. After applying the same marker filter, the apparent inhibitory-to-excitatory ratio rises by **23.9% in the UK and 22.4% in Chicago**. This tells us what the measurement can do. It cannot tell us how much of a real disease difference it explains.

- [Check the loss and gain calculation](studies/molecule-retention/README.md). The filter can also admit new cells when a conflicting marker becomes undetectable.
- [Inspect the two denominators in a culture experiment](studies/regulator-response/README.md). Our rule selected 1,191 inhibitory cells at baseline and 1,617 six hours later. The study's own labels went from 2,497 to 2,210. Over 99% of selected cells agreed with the labels at both times.
- [Repeat the selection check in adult tissue](studies/marker-selection/README.md). The filter retained 54–79% of labelled nuclei across groups. Only one of ten tests passed correction, a score difference in Chicago excitatory cells that did not repeat in the UK.

**An accessible first contribution** is to [find a study that measures recovery after stimulation](https://github.com/ratonxi/alzheimers-resilience/issues/3). A public accession, time points and a reason the dataset can distinguish recovery from selection would help.

## What repeats across experiments?

| Question | Finding | Check it |
| --- | --- | --- |
| Do human neurons respond consistently to stimulation? | VGF and SCG2 RNA rose at later time points in three experiments. ATP8B1 decreased in every one of 19 eligible excitatory pools in one experiment, yet increased in the other two studies. | [301,928 estimates and 70,355 cross-study comparisons](studies/activity-screen/README.md) |
| Does the score predict the direction of a response? | In 20 inhibitory culture pools the score rose at one hour and VGF/SCG2 rose at six hours. Both cell lines in a separate experiment met six predictions. The pools shared five batches, and the lines shared a library per condition and time. | [20 pools](studies/culture-response/README.md) · [Six predictions](studies/regulator-response/PLAN.md) |
| Does a higher VGF/SCG2 ratio show functional recovery? | At 24 h after acute stress the ratio was 2.27× and 6.60× baseline in two preparations from a single human cell line. The stimulation score moved in opposite directions. The count file has no electrical readout. | [18 libraries, three time points](studies/stress-recovery/README.md) |
| Does the same signal appear in two brain atlases? | The late-stage VGF estimate in VIP cells was more clearly negative in Chicago than Seattle. No gene–class pair passed the shared correction. All six UK estimates had the predicted sign and none passed Holm correction. | [421,036 tissue estimates](studies/atlas-replication/README.md) · [UK follow-up](studies/uk-temporal/README.md) |
| Can we narrow down a region near ATP8B1? | Detecting either of two nearby chromatin peaks was associated with a 2–4 percentage point higher probability of detecting ATP8B1 RNA in both datasets. Their difference passed correction in only one. We selected the second peak after seeing the ranking. | [Paired nuclei and all six tests](studies/atp8b1/README.md) |

[![VGF RNA estimates in four inhibitory cell groups in Seattle and Chicago](explorer/paper_en.png)](explorer/README.md)

<details>
<summary><strong>Does a molecular response predict memory?</strong> None of eight planned memory tests passed correction.</summary>

Two human neuronal culture studies showed a larger response of **VGF** RNA than **SCG2** RNA after stimulation. We selected 100 increasing and 100 decreasing genes from those studies, excluding both targets. We then asked three separate questions.

| Question | What we observed | Where the interpretation stops |
| --- | --- | --- |
| Does the [frozen score](evidence/signature.tsv) track VGF/SCG2 in adult tissue? | In [prefrontal PVALB neurons](evidence/prefrontal.tsv), partial r = 0.344 across 307 samples. In [Seattle](evidence/seattle.tsv), partial r = 0.414 across 83 people, or 0.428 comparing regions within 82 people. | RNA abundance at death does not measure a cell's capacity to respond in life. Shuffling score directions weakens the specificity claim. |
| Is the association the same for RNA and chromatin? | In [6,536 Chicago PVALB nuclei](evidence/paired.tsv), detection of SCG2 accompanied a 4.96 percentage point increase in VGF RNA detection. For a nearby accessible DNA window the estimate was +0.12 points. | These are different readouts. Even within paired nuclei, evidence for the chromatin association is weak. |
| Is there evidence for better memory? | **[0 of 8 planned memory tests](evidence/memory.tsv)** passed Holm correction. A [peptide contrast](evidence/cognition.tsv) correlated with cognition across groups (r = 0.336), but weakly within groups (r = 0.013). | A molecular association alone does not establish cognitive resilience. |

These numbers are our analyses of the [original studies](docs/SOURCES.md). The cultures, brain regions and assays differ. Never count multiple tissues or assays from one person as independent replications.

</details>

## When does a change look reversible?

In [mouse hippocampal proteomics after P7C3-A20](studies/shared-reference/README.md), reusing one group twice can make two changes appear to cancel. Separating the reference columns reduced our measure of opposing changes by **72.3% in females and 59.5% in males**. Neither score stood out against reassigned labels. These percentages concern a statistical measure. They tell us nothing about the size of any memory benefit. [Check all 504 assignments](studies/shared-reference/aggregates/reference_permutations.tsv).

In a [second test across 2,692 matched symbols](studies/mouse-agreement/README.md), the genotype pattern repeated across sexes under both vehicle and P7C3-A20. The treatment pattern did not meet the same criterion. Each group had only five columns per sex.

## Recheck the numbers offline

Use Python 3.10 or later. No account, package installation, GPU or download of participant data is required after cloning.

```sh
git clone https://github.com/ratonxi/alzheimers-resilience.git
cd alzheimers-resilience
python reproduce.py
python -m unittest discover -s tests -v
```

**[Check all studies offline](docs/CHECKS.md)** with `python check_all.py` on Python 3.11+. For a short example use `python check_all.py --only detection mouse --verbose`. No additional packages are needed.

The [offline audit](reproduce.py) verifies file checksums and recomputes multiple-testing adjustments, fold changes, permutation probabilities and changes in prediction error from aggregate results. It also exposes a function for scoring a new pseudobulk sample. A passing audit says nothing about the correctness of upstream cell labels, confounder control or raw-data processing.

<details>
<summary>Rebuild the score from GEO and refit the Seattle models</summary>

### Rebuild the signature from the source studies

```sh
python cultures.py --download
```

[This script](cultures.py) retrieves [six pinned GEO files](evidence/geo.tsv) totaling about 12 MB. It recomputes all ten paired culture contrasts, tests 21,039 shared genes and reconstructs the exact rank and direction of the 200 genes. Only the Python standard library is required. Run `python cultures.py` again to use the verified local cache. See [the methods](docs/METHODS.md#1-culture-response) for how lines and replicates differ.

### Refit the brain tissue models

[Run the independent SEA-AD refit](docs/SEATTLE.md) from the eight provider files (about 1.31 GB, optional dependencies). It repeats the regional RNA analysis and the eight memory models, including held-out predictions. A follow-up check gives a reason for caution. In the middle temporal gyrus, removing the MRI covariates changes the two associations little in the same participants. Including five more people without complete MRI data weakens both. See the [complete comparison](evidence/selection.tsv).

</details>

## Test an alternative explanation in a simulated network

In a [separate set of synthetic memory experiments](studies/synthetic-memory/README.md), activity fell silent even though learned connections still carried information. Repeating the cue retrieved more associations than a nonspecific input. A stable answer could also be wrong twice. All eight synthetic matrices and 23 reference tables are included for independent checks.

[Test what happens when two cues conflict](studies/memory-tradeoff/README.md). In 5,120 simulated decisions a change that helped the network switch answers also reduced its ability to keep an answer under ambiguity. On two systems the total number of joint successes differed by just one, but 125 individual decisions changed.

[What if a third cue competes for the answer?](studies/simulation-controls/README.md) Responses rose from 370 to 686 out of 1,024 questions while correct answers fell from 323 to 266. A second simulation series showed the same pattern. The independent analysis starts from the spike counts.

[Track the answers that changed](studies/branch-effects/README.md). In the first of two series, fully correct pairs rose from 8 to 503 of 4,096 when both choices received extra input. Without it, individual correct answers fell from 2,391 to 815 of 8,192. The matched table shows which errors became correct and which became silence.

## Explore the history behind these tests

The [research archive](archive/README.md) contains **638 research notes, 1,196 scripts and 122 selected tables** in 28 groups. Most notes are in Spanish. Follow the [surviving-cell analyses](archive/topics/resistencia19.md), [brain tissue and genetic evidence](archive/topics/R84.md) or [trials of the score](archive/topics/R90.md). These include unfinished plans, alternative models, negative findings and corrections. Some require intermediate data or modules that are absent from this release. Use `python verify_archive.py` to verify the collection without executing the archived code.

## Where a collaborator can make a difference

- **[Single-cell analysts](https://github.com/ratonxi/alzheimers-resilience/issues/1)** can try the fixed score in an untouched cohort and compare against genes matched for expression, detection and cell subtype.
- **[Statisticians](https://github.com/ratonxi/alzheimers-resilience/issues/2)** can test whether missing tissue measurements or shared changes in RNA quality explain the memory results. Keep the donor as the unit of inference.
- **[Neuroscientists](https://github.com/ratonxi/alzheimers-resilience/issues/3)** can identify public datasets with measurements before stimulation, during it and after recovery, ideally including an independent functional readout.
- **Reviewers** can examine [the most fragile assumptions](docs/METHODS.md#failure-modes) or submit a failed replication. Negative results are welcome.

Please read [how to contribute](CONTRIBUTING.md) before sharing anything. **Never upload medical records, participant-level data or credentials.** Use public accessions and aggregate estimates.

Original code is available under the [MIT license](LICENSE). Original datasets, third-party material and access conditions remain with their providers. Cite [this project](CITATION.cff) and the [underlying datasets and papers](docs/SOURCES.md).
