# A network can get more pairs right and answer fewer questions

[En español](#en-español) · [Plan before estimating contrasts](PLAN.md) · [Paired transitions](aggregates/r89_transitions.tsv) · [All 180 comparisons](aggregates/r89_contrastes.tsv) · [Verify from synthetic counts](verify.py)

**In one series of simulated networks, increasing a slow postsynaptic conductance took the number of fully correct pairs from 8 to 503 of 4,096 when both answer groups received support.** Individual correct answers rose only from 2,473 to 2,646 of 8,192. Without support, correct answers fell from 2,391 to 815. A second series showed the same trade-off.

The task asks a network two questions about the same history. Opposite answers are correct. A network that always picks one answer can get one question right and the other wrong, without ever recalling both. A different network can get both right on a smaller set of histories and stay silent on the rest. The two scoring rules can therefore move in different directions.

**This experiment tests equations in a simulated memory task.** It does not measure a biological effect, predict a treatment response or model an individual.

## Two terms that previously moved together

An [earlier simulation](../../archive/notes/reversion19/R8_CINCO_RESULTADOS.md) multiplied the same two factors together for two terms. That setup could only identify their product. Here the two terms get separate gains, either 0.42 or 1.

* **Post** sets the strength of a slow GIRK conductance in connected excitatory units.
* **Pre** sets the strength of a shared signal that attenuates recurrent excitation.

For each of 128 network architectures per series we varied both gains in a two-by-two design. We averaged equally across four backgrounds varying two other parameters, ATP and small-vesicle release. Filling and plasticity were kept at the reference settings. Each network received four histories, each with two questions. Support excited **both** candidate answer groups during the question. It supplied no information about which choice was correct. The primary readout used counts 200–600 ms after the cue.

For each history we scored +1 for both right, −1 for both wrong and 0 otherwise. All histories, including silence and ties, stayed in the denominator. The table shows the change in this average in percentage points when the post gain rose from 0.42 to 1, averaging over both pre settings. Intervals are pointwise 95% bootstrap intervals over architectures. The two p columns use the 24 primary and all 180 late-window contrasts respectively.

| Series | Current | Support | Post effect, pp | 95% interval | Holm 24 | Holm 180 |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| First | Original | Yes | +12.01 | +8.06 to +16.24 | <0.000001 | <0.000001 |
| Second | Original | Yes | +11.96 | +8.30 to +15.87 | <0.000001 | <0.000001 |
| First | Reduced | Yes | +12.08 | +7.67 to +16.85 | <0.000001 | <0.000001 |
| Second | Reduced | Yes | +11.06 | +7.69 to +14.65 | <0.000001 | <0.000001 |
| First | Original | No | +0.39 | +0.15 to +0.68 | 0.0352 | 0.2617 |
| Second | Original | No | +1.22 | +0.49 to +2.12 | 0.0195 | 0.1338 |
| First | Reduced | No | +0.29 | +0.02 to +0.73 | 1 | 1 |
| Second | Reduced | No | +0.76 | +0.27 to +1.46 | 0.0195 | 0.1338 |

Seven of the 24 primary contrasts passed their own correction, all for the post term. Only the four supported contrasts among these 24 survived correction over 180. Neither the pre effect nor the interaction passed the primary correction. With support, the **direct post-minus-pre comparison** was +11.18 to +12.35 points across series and current levels and passed the broader correction in all four cases. The results describe only these chosen gain ranges. The terms enter the equations with different coefficients and dynamics.

## Which answers changed?

We examined matched transitions after viewing the primary results. For each series, current and support condition we held the pre setting, architecture, other parameters, history and question fixed and changed only the post setting. Across 128 architectures × four backgrounds × two pre settings × four histories we have 4,096 matched pairs of questions. These are repeated measurements of 128 networks. The following counts are at the original current.

| Series and support | Both right / 4,096 | Individual right / 8,192 | Wrong / 8,192 | Silent / 8,192 | Tied / 8,192 |
| --- | ---: | ---: | ---: | ---: | ---: |
| First, supported | 8 → 503 | 2,473 → 2,646 | 2,495 → 451 | 3,222 → 5,082 | 2 → 13 |
| Second, supported | 0 → 492 | 2,268 → 3,050 | 2,274 → 645 | 3,650 → 4,484 | 0 → 13 |
| First, unsupported | 0 → 16 | 2,391 → 815 | 2,438 → 361 | 3,363 → 6,971 | 0 → 45 |
| Second, unsupported | 0 → 58 | 2,157 → 936 | 2,170 → 383 | 3,865 → 6,835 | 0 → 38 |

The [matched counts](aggregates/r89_transitions.tsv) distinguish genuine corrections within the task from suppressed responses. In the first supported series **804 incorrect answers became correct** and **1,392 became silent**. At the same time **1,407 previously correct answers became silent** and 833 silent answers became correct. The small net change in accuracy conceals a large rearrangement of individual decisions. In the second supported series, 729 errors became correct, 1,213 errors became silent and 1,013 formerly correct answers became silent.

In the table, `C` means correct, `W` wrong, `S` silent and `T` a nonzero tie. Paired codes are in A and C query order. Each group includes all 16 single-question transitions and all 256 paired transitions, including zero counts. [transitions.py](transitions.py) checks their margins against the planned profiles.

## Where the result weakens

With the four other parameters at their altered settings, the supported post effect was only +1.17 to +2.64 points. One of these four sensitivity comparisons passed correction over all 180 tests. With no support the altered-background effect was zero in both series and at both currents. The earlier, less constrained task gave much larger supported estimates (+47.95 and +44.26 points). Its histories, gain constraints, seeds and timing of support differ. We cannot assign that difference to a single change.

A useful follow-up would fix a criterion that rewards more correct pairs **and** preserves correct single answers without support. Report the full transition table, introduce additional plausible competing answers and test untouched architectures. The related [competing cue experiment](../simulation-controls/README.md) shows why the set of allowable answers matters.

## Reproduce

From the repository root, no packages or network access are needed for the first two commands.

```sh
python studies/branch-effects/verify.py
python studies/branch-effects/transitions.py
```

With NumPy installed (tested with 2.5.5 on Python 3.13) run `python studies/branch-effects/verify.py --bootstrap` to check all 180 percentile intervals using the original 9,999 resamples. The two-sided sign-flip calculations assume independent sign symmetry of paired architecture effects under the null. The inference concerns variability across simulated architectures. Secondary analyses share data with the main tests.

* [Stimuli](aggregates/r89_stimuli.tsv) and [late-window spike counts](aggregates/r89_split_sp_late.tsv) contain only synthetic values. The files suffixed `sp_cue` and `sp_early` cover the earlier windows. A row is keyed by series, background, gain combination and seed. [scores.py](scores.py) maps the 128 count fields to queries.
* In [setting summaries](aggregates/r89_esquinas.tsv), `exigente` is the first demanding series, `nueva` the second and `origen` the earlier design. Masks 24 through 27 encode the four settings. Mask 0 is the altered background. `bajo` has both gains low, `post` and `pre` raise just one, and `alto` raises both. [Background-specific results](aggregates/r89_por_estado.tsv) and [all profiles](aggregates/r89_perfiles.tsv) preserve the different outcomes.
* At equal gains the initial same-machine [control](aggregates/r89_control.tsv) matched all 28 numerical fields across two settings on the first 16 architectures. The [cross-machine comparison](aggregates/r89_diagonales.tsv) also matched all 252 array comparisons at overlapping settings. The public verifier checks the shared counts and the [resulting decisions](aggregates/r89_portabilidad.tsv). It can check the corresponding digests for seeds, inputs and spike counts. Other internal state arrays and the underlying simulator are outside this release. These scripts reproduce scoring and statistics from the archived counts.

## En español

Al aumentar el término postsináptico, el margen de aciertos dobles sube entre 11 y 12 puntos cuando se estimulan las dos respuestas candidatas. La ganancia en parejas correctas se repite, pero cuesta muchas respuestas perdidas. Sin apoyo y con la corriente original, los aciertos individuales pasan de 2.391 a 815 en la primera serie y de 2.157 a 936 en la segunda, sobre 8.192 preguntas. En ambos casos aumenta el silencio.

Una red puede responder mejor a dos preguntas opuestas sobre unas pocas historias y dejar de contestar a muchas otras. Por eso publicamos también la trayectoria de cada tipo de respuesta entre condiciones. Son resultados de una simulación con 128 arquitecturas por serie. No permiten elegir una intervención clínica.
