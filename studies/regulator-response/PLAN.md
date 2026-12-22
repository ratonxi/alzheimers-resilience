# Can the RNA ratio and the activity score come apart?

22 December 2026 UTC. This project plan precedes downloading or looking at the expression counts from [GSE312445](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE312445). It is a dated prediction, not a clinical trial registration. We inspected GEO series descriptions, the design and metadata schema, including the number of cells, lines, samples, labels and times. We know the study design and results from other preparations. We have already analysed 20 multiome culture pools from [the same publication](https://doi.org/10.1126/science.adw3949). That analysis motivated this question. The series are different assays from a common research programme. Biological independence is uncertain.

## What would change our view

The previous pools showed an early increase in a [frozen score](../../evidence/signature.tsv) and a later increase in the VGF to SCG2 RNA ratio. Predict the following signs for the wild-type preparations in both GABA and Glut.

1. The score rises from baseline to one hour.
2. The ratio rises from baseline to six hours.
3. The ratio rises further between one and six hours.

For each of those six tests report both the equally weighted mean change across the two lines and whether both changes are strictly positive. A zero or negative change in a line fails the strict consistency check. Report all available intervals in time, both genes separately, and changes of each score arm. A failure limits transport of the result to this preparation. No molecular outcome measures cognitive resilience.

The other three backgrounds in this public dataset are labelled MEF2C, RORB and TCF4 loss of function. For each background, each class and each of the three time intervals, calculate the change from the earlier time minus the corresponding change in wild type, separately for the ratio and score. This is a difference of two changes, within the same line. We do not predict which background will have a specific effect.

* A candidate separation requires the change in the ratio to differ from wild type in the same direction in both lines by at least 0.25 log2 units per line. The score must remain within 0.25 units of its wild-type change in each line. Look also for the reverse pattern using the same thresholds and for opposite shifts of at least 0.25 in both measurements.
* Report the whole grid of 18 comparisons. Show sensitivity to 0.125 and 0.5 and to basic quality filters. These thresholds label descriptive patterns. They are arbitrary, are not equivalence bounds and do not establish specificity, normal function or rescue.
* Check how often an apparent separation occurs in comparisons of ordinary culture groups from the earlier multiome study. Use two disjoint pairs of groups from the same GEO batch within each pair as a descriptive control for two line-wise contrasts. Give each allowed ordered choice equal weight. These controls reuse groups, are not independent replicates and do not supply a formal p value.

## Data and measurement

Use the author-assigned GABA and Glut classes, time, line and library labels, with no inference about individual donors. Confirm one-to-one mapping between matrix columns and annotated barcodes within libraries. Verify the mapping against reported UMI and feature counts, accounting for different feature universes if necessary. Describe annotated cells omitted or unassigned. Use one aggregate per line, background, class and time. Require at least 50 labelled cells per aggregate and positive summed counts for both targets for the ratio. Report missing support explicitly. For sensitivity, also require at least 1,000 human RNA molecules and 500 detected human genes per cell. Repeat with marker-based class definitions from the other pools if supported.

Use log2 of the ratio of summed raw VGF and SCG2 counts without pseudocounts. Use log2(0.5 + counts per million human RNA molecules) for individual transcripts and the two mean score arms. The score subtracts the mean of the decreasing arm from the mean of the increasing arm. Exclude ambiguous symbols and require at least 80 of the 100 frozen markers in each arm. The two targets and three regulators are absent from this score. Do not fit markers on this dataset.

A shared library contains the two lines. Cells in each library are subsamples. With a single library for a background and time, batch, processing effects and condition cannot be separated. Show only descriptive estimates. Do not count individual cells as independent evidence or publish cell or line identifiers, individual records or input matrices. No therapeutic recommendation follows from this work.

## En español

Esperamos que en los cultivos de referencia suba primero el índice de actividad, y que la razón de ARN VGF/SCG2 aumente a las seis horas y también entre una y seis horas. Publicaremos los seis contrastes aunque fallen. En las tres condiciones restantes comprobaremos si esas dos medidas se pueden separar. La comparación incluye dos líneas que comparten biblioteca en cada condición. Solo permite describir lo observado en estas preparaciones.
