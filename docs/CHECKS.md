# Checking a result locally · Cómo comprobar un resultado

[English overview](../README.md) · [Guía en español](../README.es.md) · [Manual runner](../check_all.py) · [Sources](SOURCES.md)

You can check the public results from a clean checkout with Python 3.11 or later. Run the commands from the repository root. Once the files are on disk the checks need no network, external data, GPU or installed packages. They run one at a time. No historical scripts in the archive are executed.

```sh
python check_all.py --list
python check_all.py --only core detection mouse --verbose
python check_all.py
```

The example runs three checks. Remove `--only` to run the full set. Use `--json` for a short record containing only check names and pass or fail. Exit status is nonzero if any requested check fails. For a smaller entry point on Python 3.10, run `python reproduce.py`.

## Choose a question

| Check | What it verifies | Read the interpretation |
| --- | --- | --- |
| `core` | Selected aggregate effects, corrections, permutations and prediction errors | [Methods](METHODS.md) |
| `files` | Each listed study file and coverage of the aggregate TSV tables in those directories | [Sources](SOURCES.md) |
| `archive` | Historical inventory, byte digests and local links | [Archive guide](../archive/README.md) |
| `tests` | Small examples, edge cases, the UK six-test family and other checks in the test suite | [UK temporal cortex](../studies/uk-temporal/README.md) |
| `cultures` | Matched changes in 20 culture pools and their batch structure | [Stimulated cultures](../studies/culture-response/README.md) |
| `regulators` | Responses in two cell lines under alternative selection rules | [Cell line experiment](../studies/regulator-response/README.md) |
| `stress` | Coverage, changes after stress and the direction of RNA trajectories | [Recovery time course](../studies/stress-recovery/README.md) |
| `selection` | Agreement with labels, inclusion and score differences in adult tissue | [Marker selection](../studies/marker-selection/README.md) |
| `detection` | Losses and gains from changing the chance of retaining molecules | [Detection model](../studies/molecule-retention/README.md) |
| `chromatin` | Reported estimates and checks for two accessible regions | [ATP8B1](../studies/atp8b1/README.md) |
| `mouse` | The effect of sharing a reference and 504 assignments of mouse treatment labels | [Mouse proteomics](../studies/shared-reference/README.md) |
| `agreement` | Two-way agreement of mouse genotype and treatment changes across sexes | [Mouse agreement](../studies/mouse-agreement/README.md) |
| `retention` | Contrasts between retaining an association and switching to a new one | [Memory trade-off](../studies/memory-tradeoff/README.md) |
| `controls` | Rescoring simulated answers, including wrong choices and silence | [Simulation controls](../studies/simulation-controls/README.md) |
| `branches` | Effects of changing two gains separately and matched transitions between simulated answers | [Paired question task](../studies/branch-effects/README.md) |
| `arrays` | The synthetic inventory, including eight simulated result arrays | [Synthetic memory](../studies/synthetic-memory/README.md) |
| `atlas` | The adjustment for multiple comparisons in the adult tissue screen | [Adult atlas](../studies/atlas-replication/README.md) |
| `stimulation` | Multiple-testing adjustments and coverage of the culture screen | [RNA screen](../studies/activity-screen/README.md) |

## What a successful run means

Checksums show that a file matches a recorded version. A numerical check shows whether published quantities agree with other tables or can be reproduced from the supplied inputs. The level varies across studies. For example, `mouse` reconstructs an exact label test from cross-products. The `arrays` check verifies file content. It does not rerun a simulation. The runner omits source downloads, optional bootstrap intervals, source-model refits and any analysis requiring private inputs. Consult each linked study for full commands and prerequisites.

To report a failure, try the named check alone with `--verbose`. Include the project revision, Python version, name of the check and the smallest reproducible discrepancy. Review output for local paths and identifiers before sharing. Do not upload source data or medical information. [How to contribute](../CONTRIBUTING.md)

## En español

Con Python 3.11 o posterior basta con ejecutar `python check_all.py` en la carpeta principal. Se ejecuta una comprobación cada vez sin instalar paquetes ni descargar datos. Para empezar por el efecto de medir menos moléculas y por las muestras compartidas en ratones, usa `python check_all.py --only detection mouse --verbose`. Para obtener solo la lista de pruebas con su resultado, usa `python check_all.py --json`.

Un archivo puede coincidir con su huella y aun así contener un error de origen. Una estimación también puede estar bien calculada y admitir otras explicaciones. Esta herramienta comprueba los archivos y los cálculos indicados en la tabla. Los análisis que necesitan volver a las fuentes o repetir los remuestreos se explican en cada estudio. Si encuentras una diferencia, comparte la versión, la prueba y el resultado esperado sin incluir rutas locales, datos personales o información médica.
