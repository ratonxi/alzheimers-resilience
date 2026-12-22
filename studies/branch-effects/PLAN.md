# Which of two coupled terms affects retrieval in a simulated network?

The [earlier five-factor experiment](../../archive/notes/reversion19/R8_CINCO_RESULTADOS.md) changed two slow terms together. A single product sets their shared gain. Two factors that enter only via a product cannot be separated from these outputs. Here we change the model so that each **term** has its own gain. These terms describe a simulation. They have no validated quantitative correspondence to a treatment or to disease.

We specified this comparison locally on 21 December 2026 after seeing the earlier experiment. This public summary was added while the new simulations were running and before estimating the new contrast table. The original plan's SHA-256 is `e45648e97e1a68147e9dc324254a58cb01d77386da68f57a6bb8c3ed35242741`. This is a follow-up, with known results for some endpoints. It is not a prospective registration of the earlier study.

## Model and control

We vary the gain on one slow postsynaptic conductance (post) separately from the gain on a shared presynaptic attenuation term (pre). Each gain is either 0.42 or 1. The attenuation term acts on recurrent excitatory input. At the two equal-gain settings, compare the original and modified engines on the same machine using the same seeds. Require exact agreement on all numeric outputs in the initial check. Also compare overlapping runs from a second machine and record disagreements.

Use four histories per architecture. Each has two questions, A and C, whose correct choices are B and D in the first two histories and D and B in the other two. Classify no response, nonzero tie, correct and incorrect separately. **Primary outcome** per architecture is (histories with both correct − histories with both incorrect) / 4. A silent or tied question disqualifies a pair from either count. Keep such histories in the denominator. Use the 200–600 ms readout. Report the two earlier windows separately.

## Comparisons

* Use 128 architectures per series, from two consecutive runs of 64 seeds with the following starting values. The first demanding series starts at 98000 and 99000. A second series with the same design starts at 111000 and 112000. History endpoints are matched, effective weights have a zero floor, and support excites **both** alternatives only during the question. Test no support as well. Use two levels of current in each case.
* For the main contrasts average equally over the four combinations of ATP and small-vesicle settings with filling and plasticity held at their reference values. Use matched architectures throughout. Also test the altered background with all four other factors low. For sensitivity, repeat the four-setting comparison with the earlier history and weight rules on the 88000 and 89000 seeds. In that earlier design the assisted setting includes extra input after the cue.
* Denote the four outcomes by a = both low, b = post high, c = pre high, d = both high. Estimate post as ((b − a) + (d − c)) / 2, pre as ((c − a) + (d − b)) / 2 and the interaction as d − b − c + a. Check that the two average effects sum to d − a for **every** architecture. Also report the four simple effects, b − c, and d − a.
* The 24 primary tests are 3 contrasts × 2 current levels × 2 support levels × 2 demanding series. Use Holm correction across these tests and again across all 180 late-window contrasts. Calculate two-sided exact sign-flip probabilities using the architecture as the unit. Use 9,999 bootstrap samples of architectures for pointwise percentile intervals. A repeated sign across the demanding series is a separate question from significance in either one.
* Check changes in firing, silence, incorrect answers and performance on each question. More output can coexist with more mistakes. Keep the assistance requirement visible. The purpose is to identify how equations generate apparent recovery in this task. No animals, patients or medicines are involved.

## En español

En el modelo anterior dos parámetros solo entraban como producto. El nuevo experimento separa las acciones que se atribuían a ese producto. Cada red recibe cuatro historias y dos preguntas por historia. El resultado principal es la fracción de historias con dos aciertos menos la fracción con dos errores. Los silencios y empates permanecen en el denominador. Distinguimos las pruebas en las que se estimulan las dos respuestas candidatas de aquellas sin ayuda. Las dos series con el mismo diseño son la comprobación principal. Las inferencias se limitan a la simulación.
