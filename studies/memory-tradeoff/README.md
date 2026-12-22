# Changing the answer can cost the memory of the first cue

[Decisions](aggregates/r75_decisions.tsv) · [All contrasts](aggregates/r75_cruce_pruebas.tsv) · [Counts](aggregates/r75_cruce_descriptivos.tsv) · [Portability](aggregates/portabilidad75_cruce_acuerdos.tsv) · [Resumen en español](#en-español)

**The simulated networks made fewer errors when asked to switch. They also made many more errors when asked to keep the first answer.** Counting only failures to switch would suggest an improvement. This is a test of how we measure performance in a model. No participants or drugs are involved.

## Two questions about the same state

A cue first selects pattern 0. At 1,850 ms two alternative continuations start from the same state with matched noise. An unambiguous cue asks for pattern 1. An ambiguous input to patterns 2 and 3 leaves the previous answer valid. We require the intended population to win strictly during 200 to 600 ms after the second input ends. Silence and ties stay in the denominator. Without the first cue the same scoring rule measures a preference for a particular output.

We compared two batches of 64 synthetic architectures. The table shows changes in percentage points averaged over capacity and refill time, when multiplying the fusion probability by 1.30 instead of 0.70 and capping the result at one.

| Outcome | Batch 80000 | Batch 81000 |
| --- | ---: | ---: |
| Switch when asked (`actualiza`) | +29.30 | +33.59 |
| Keep the first answer under ambiguity (`retiene`) | −51.95 | −51.17 |
| Pass both branches (`ambas`) | −22.66 | −17.58 |
| Repeat 0 despite a switch cue (`persevera`) | −29.30 | −33.98 |
| Pass both, still switch without the first cue and lose preference for 0 under ambiguity (`ambas_especificas`) | −1.56 | −3.91 |

The first input matters for interpreting the difference. Even without that cue, the change in switch success was +35.94 and +29.30 points. The change in keeping answer 0 under ambiguity was 48.83 and 50.78 points more negative with the prior cue than without. Applying the same multiplier to post-release efficacy instead of fusion probability gave similar changes. We could not reliably distinguish their effects in this test. This does not establish equivalence.

## What was tested

Each batch includes 20 parameter combinations and two first-cue conditions. The factorial analysis uses 16 combinations. Cross two multipliers (0.70 or 1.30) applied at either of two sites (the other stays at 1), two capacities (0.70 or 1) and two refill times (20 or 80 seconds). Four neutral combinations with both multipliers at 1 are descriptive. The fixed background gain, activation, metabolic parameter and reserve were 0.45, 1.20, 0.85 and 10. These are simulation settings.

For each architecture we average across the other factors before calculating six differences. These compare capacity, refill time, efficacy, fusion probability, the difference between the latter two effects and the change in that difference at lower capacity. Two endpoints with the first cue, joint success and repeating 0 in error, give 24 primary tests in the two batches. We report two-sided sign tests, an additional exact sign flip using the magnitudes, and Holm adjustment separately over the 24 results of each method. The remaining contrasts and individual percentile intervals are descriptive. Only effects on repeating 0 in error for capacity, efficacy and fusion passed both adjustments in both batches. The drop in joint success for fusion passed only the weighted test in the first batch. Batches sample variation in a shared model.

## Recheck the decisions

```sh
python studies/memory-tradeoff/verify.py
python studies/memory-tradeoff/verify.py --bootstrap
```

The first command uses only the Python standard library. It checks hashes, derives the 216 contrasts from 5,120 binary outcome records, recalculates both test families and checks overlapping totals. The second also checks intervals from 19,999 resamples of architectures using NumPy 2.5.5 and seed 20261221. A row is an architecture and condition with both alternative outcomes. `prior` indicates whether pattern 0 was shown. `gain` and `capacity` are percentages. The four tie and silence flags refer to the unambiguous and ambiguous branches. The repository provides this analysis from the decision stage. It does not redistribute the upstream third-party circuit engine. The [other synthetic memory study](../synthetic-memory/README.md) uses a separate model.

Among 1,792 overlapping pairs of architecture and condition with the prior cue, Windows and Linux runs gave 659 and 660 joint successes. **125 decisions differed**, even though the totals differed by one. We use only the completed Linux batches for the main comparisons. The earlier Windows run was partial. Such numerical sensitivity makes it risky to interpret a single architecture.

## En español

Con el mismo estado de partida probamos dos futuros. En uno la red tiene que cambiar de respuesta. En el otro tiene que conservarla. Subir el multiplicador de fusión reduce la perseveración en 29,30 y 33,98 puntos en las dos tandas. También reduce la conservación de la primera respuesta en 51,95 y 51,17 puntos. La caída de aciertos dobles es menos sólida tras corregir por las pruebas realizadas. Una parte del cambio aparece incluso cuando quitamos la primera pista.

Publicamos las 5.120 decisiones, los 216 contrastes y la comprobación entre equipos. De 1.792 resultados que se pudieron comparar, cambiaron 125 aunque los totales solo diferían en uno. Las tandas sirven para comprobar qué mide una prueba en una simulación. No permiten estimar mejoras de memoria en personas.
