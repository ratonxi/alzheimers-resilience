# Can the same nuclei disappear or appear under a change in measurement alone?

22 December 2026 UTC. This follow-up comes after our [adult selection comparisons](../marker-selection/README.md). We have seen how many labelled neurons meet a five-gene rule. Here we will hold the underlying set of nuclei fixed and change the observation process by calculation. The check is deliberately simple enough to audit without the source matrices.

## Fixed question and predictions

Retain every previously labelled inhibitory or excitatory nucleus in the two [adult datasets](../marker-selection/PLAN.md). Freeze eligibility at the original 1,000 RNA molecules and 500 detected genes. This isolates what happens to the five-gene gate. Present counts for all labelled nuclei, the number meeting eligibility and the number getting through both gates. Do not silently drop quality failures. Use no other clinical attributes.

Let k be the sum of molecules for the annotated class and m the sum for its opposite class. The rule is k ≥ 2 and m = 0. With independent retention probability r for each already observed molecule, the probability of passing the same gate after thinning is

```text
[1 − (1−r)^k − k r (1−r)^(k−1)] (1−r)^m
```

Use zero when k < 2. At r = 1 use the observed rule. Show r of 0.25, 0.50, 0.75, 0.90 and 1, including a decomposition by whether the nucleus originally passed. The main illustration is 0.50. We predict losses among original passes, gains from cells that missed only because the opposite set was detected, and net losses in all four study-by-class sets. We do not predict the sign of a change in the apparent I/E ratio.

In addition to pooled counts, calculate paired changes per person, first summing across all their regions and then weighting each person equally. Require at least 50 labelled nuclei of each class per person. Report the mean change in the fractions retained and in log2 I/E based on expected counts with 0.5 added. Show the sign counts and the number of people. These summaries are descriptive and the log of expected counts is different from the expectation of the log. No tests of disease status.

Do not release rows for people, tissue samples or cells. Publish only aggregate results. Provide an independent check against explicit enumeration of all retention patterns in small examples. Test r = 1 against the already committed counts. This experiment cannot model cells lost before observation, restore missing molecules, quantify in vivo cell death, or estimate how much of any real disease effect is caused by measurement.

## En español

Conservamos exactamente las mismas neuronas observadas en los dos estudios y preguntamos qué cambiaría si solo leyésemos la mitad de sus moléculas. Una neurona puede dejar de pasar el filtro al perder señales a favor de su clase. También puede empezar a pasarlo al perder la única señal que la excluía. Las predicciones se refieren a esta simulación de la lectura del ARN.
