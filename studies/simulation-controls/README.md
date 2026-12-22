# More responses can come with fewer correct answers

**A simulated network answered 686 of 1,024 questions after a change in the cue, up from 370. Correct answers fell from 323 to 266.** In a second series, responses rose from 338 to 650 while correct answers fell from 312 to 244. The extra option was itself a previously learned cue. It could compete with the intended answer.

These are controls on a synthetic memory task. They say nothing about a particular person. Neither firing rates nor more frequent responses by themselves establish that a memory has been recovered.

[First series](aggregates/r8_claves_inicial_decisiones.tsv) · [Second series](aggregates/r8_claves_nueva_decisiones.tsv) · [Earlier design in Spanish](../../archive/notes/reversion19/R8_CLAVES.md) · [Independent count decoder](decode.py)

## What did we change?

Each of 128 network architectures receives four histories with two questions (A and C) per history. There are 512 paired histories and 1,024 questions per series and condition. B and D are the two answer populations. The other question group is a possible third winner. When A is queried, C can win, and vice versa. A response requires some activity in the candidate groups. The unique largest spike count wins. A positive tie counts as a response with no correct choice. Silence remains in the denominator.

The table uses the original current setting, three-way scoring and a readout from 200 to 600 ms. The two intended answer groups receive full support in the first row of each series. The next rows reduce both to two thirds of that strength, then also stimulate the competing cue to keep total candidate input equal to the first row.

| Series | Input | Correct | Wrong | Tied | Silent | Both correct / 512 | Both inverted / 512 |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | Full support to B and D | 323 | 47 | 0 | 654 | 66 | 0 |
| 1 | Reduced B and D | 286 | 47 | 0 | 691 | 54 | 0 |
| 1 | Reduced B and D plus competing cue | 266 | 415 | 5 | 338 | 7 | 0 |
| 2 | Full support to B and D | 312 | 26 | 0 | 686 | 63 | 0 |
| 2 | Reduced B and D | 276 | 23 | 0 | 725 | 45 | 0 |
| 2 | Reduced B and D plus competing cue | 244 | 400 | 6 | 374 | 8 | 1 |

**Both inverted** requires selecting the other member of the B/D pair on each question. Losing to the third candidate is a different error. The primary margin is the fraction of histories with two correct responses minus the fraction with both inverted. To see the limitation of this margin, compare the error and silence columns too.

With B and D already reduced, activating the competitor changed this margin by −9.18 and −7.42 percentage points in the two series. The seven key comparisons were tested at two current settings, with a separate 14-test Holm correction in each series. [First set](aggregates/r8_claves_inicial_efectos.tsv) · [Second set](aggregates/r8_claves_nueva_efectos.tsv)

## Did the routing of the signal matter?

We also replaced learned changes in connections from the competing cue to the answers. One source history preserved the answer mapping (X1). The other reversed it so that the competing cue pointed to the desired answer (X2). **That intervention uses information about the correct answer.** Its large effect is a diagnostic of the simulation, with no method here for discovering a lost answer.

After the X2 replacement, we moved the same weights to different locations. For each eligible source we matched one destination in the intended group and another in the opposite group. An initial pilot found no exact zeros that met the original rule. Before testing the relocations, we expanded eligibility to effective zeros with matched nonpositive increments under the model's zero floor. Only about 19% of eligible entries could be paired at the original current. We kept the presynaptic unit and postsynaptic unit type fixed, then averaged two rotations within each architecture.

| Difference in paired margin, same versus opposite destination | Series 1 | Series 2 |
| --- | ---: | ---: |
| Original current with competing cue | +5.37 points [3.32, 7.62] | +4.88 [2.83, 7.13] |
| Reduced current with competing cue | +3.13 [1.66, 4.79] | +5.76 [3.42, 8.20] |
| Without competing cue, either current | 0 | 0 |

Intervals are pointwise 95% bootstrap intervals. Six tests per series include these four comparisons and two interaction contrasts. The zero differences without the cue make each interaction numerically identical to its corresponding comparison with the cue. These are not independent replications. [Tests 1](aggregates/r8_destino_inicial_pruebas.tsv) · [Tests 2](aggregates/r8_destino_nueva_pruebas.tsv) · [Matching 1](aggregates/r8_destino_inicial_destinos.tsv) · [Matching 2](aggregates/r8_destino_nueva_destinos.tsv)

## A smaller effect and a non-identifiable product

In a separate series we evaluated all 16 combinations of four plasticity parameters. Averaging over all 24 orders gives the contribution of each change between two fixed settings. With candidate support at the original current, increasing the upper limit on the learned increment contributed **+0.553 percentage points** to the paired margin. Eleven networks improved, 117 were unchanged and none declined. At reduced current its contribution was +0.293 points. The Holm probabilities were 0.00781 and 0.109 across eight tests. [All 32 contributions](aggregates/r8_plasticidad_aportacion.tsv) · [16 settings per condition](aggregates/r8_plasticidad_vertices.tsv)

Two other parameters entered the original model only through their product. Replacing 0.6 × 0.7 with 1 × 0.42 on one group of 16 architectures and with 0.42 × 1 on a different group of 16 left 105,984 recorded elements unchanged compared to each group's own reference. The outputs cannot distinguish those factors. [Recorded equivalence checks](aggregates/r8_no_identificable.tsv) · [Follow-up separating two downstream terms](../branch-effects/PLAN.md)

## Recheck the results

From the repository root, use Python 3.10+ for the default check. Add NumPy for the optional second command.

```sh
python studies/simulation-controls/verify.py
python studies/simulation-controls/verify.py --bootstrap
```

The [verifier](verify.py) works from the synthetic [cue](aggregates/r8_key_counts.tsv), [destination](aggregates/r8_destination_counts.tsv) and [plasticity](aggregates/r8_plasticity_counts.tsv) spike counts. It reconstructs 424 summaries, 456 paired contrasts with exact two-sided sign-flip probabilities by architecture, 256 marginal contributions and the multiplicity adjustments. The optional interval check uses 9,999 resamples of 128 architectures with NumPy's default generator seeded at 8150021. We also check the six spike-array digests from the product comparison. Other internal-state digests and wiring invariants are records from the original run. The separate engine and its internal states are not distributed here. Readers can reproduce the analysis from the recorded outputs.

**How to read the inputs.** Each row stores a series, a variant, a time window and a synthetic architecture seed. Columns A0 through D31 give spike counts by population. Within a population the column number is 16 × current + 4 × history + 2 × mode + question, starting at zero. In order, the questions are A, C. Correct responses are B, D for histories 0 and 1 and D, B for histories 2 and 3. In the key table each variant indexes a pair of modes in `KEYS` in [decode.py](decode.py). In the destination table it indexes `DEST` and the mode turns the competing cue off or on. The plasticity variant is a four-bit mask ordered from the least significant bit by `TAGS`. Mode controls candidate support. `sp_cue` covers the 220 ms cue. `sp_early` and `sp_late` cover the first 200 ms and next 400 ms after it.

Many controls reuse the same architectures and histories as [earlier work](../../archive/notes/reversion19/R8_CINCO_RESULTADOS.md). Comparisons between series can change seeds as well as procedures. We selected the third-candidate follow-up after observing a loss of discrimination, and the relocation follow-up after seeing the replacement results.

## En español

En dos tandas de redes artificiales, repartir el estímulo entre las dos respuestas y una pista competidora produjo muchas más respuestas y menos aciertos. Con la misma intensidad total cambiaba el rendimiento según dónde recibía la red el estímulo. En otra prueba importó el destino de las conexiones, pero se había usado información sobre la solución correcta para reescribirlas. La utilidad de estos controles está en separar respuesta, error, silencio y recuperación aparente dentro de la simulación. No permiten estimar la eficacia de un tratamiento.
