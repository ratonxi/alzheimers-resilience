# Can a silent network still store a usable association?

Three synthetic experiments distinguish a learned connection from the activity measured at one instant and from the answer a scoring rule accepts. They are toy networks. None of their parameters estimates a drug effect, a human synapse or the physiology of Alzheimer's disease.

| Test | Result on held-out simulated networks | Limitation |
| --- | --- | --- |
| [Cue and delay](R8_GPU_RESULTADOS.md) | 238,313 of 262,144 unsupported queries were correct during the cue. All 262,144 were silent in the late window. | The equations force activity to die out. The weights can remain informative. |
| [Ask again](R82_RESULTADOS.md) | Repeating the cue recovered both opposing answers in 38,833 of 65,536 paired histories. A common drive at 0.26 did so in 97. | The two inputs enter the model by different paths. The shared input also elicits choices when no question is asked. |
| [Demand agreement](R83_RESULTADOS.md) | When study pairings were balanced, the same choice won twice under independent noise in 92,311 of 131,072 queries. Requiring a margin lowered the response rate for this control to 3.77%. | Confidence filters also discard correct answers. Agreement can reflect a stable bias. |

## Verify or reanalyse

From this directory, the first command verifies the immutable inventory. Python 3.11+ provides the required standard library. The second runs the analysis of all eight bundled synthetic matrices, including CPU spot checks and comparisons with the 23 reference tables. Use an isolated environment with NumPy, pandas and PyTorch. Choose a new output directory on each run.

```sh
python r8_gpu_verificar.py
python r8_gpu_verificar.py --salida ../../results/one-run
```

For a faster check of the table calculations alone, add `--solo-tablas` and use a different output directory. The reference verification on Linux CPU reproduced all 23 tables (37,399 cells), including the CPU checks. Versions were Python 3.13, NumPy 2.5.5, pandas 3.1.2 and PyTorch 2.14.1+cpu. The synthetic training and held-out arrays in this directory were previously generated in three GPU experiments and one CPU comparison. The verification command does not regenerate the entire training grid. See [the reproduction notes in Spanish](R8_GPU_LEEME.md) for generator entry points, hashes and tolerances.

The archive preserves the original line endings because the verifiers check byte-level hashes. `INVENTARIO.tsv` covers the original 55 files. This English guide and the inventory itself are outside that list.

[Back to the human analyses](../../README.md) · [Contributing](../../CONTRIBUTING.md)
