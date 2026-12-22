# Can an apparent change in neuron counts come from measurement alone?

[Plan before calculation](https://github.com/ratonxi/alzheimers-resilience/blob/5fb37dc81c481bc31908729452d7b3c8232b6a26/studies/molecule-retention/PLAN.md) · [Expected counts](aggregates/r90_marker_thin_totals.tsv) · [Equal weights per person](aggregates/r90_marker_thin_people.tsv) · [Resumen en español](#en-español)

We kept the same **1,101,079 neuronal nuclei** in two datasets. We calculated what an RNA marker filter would select if each observed molecule had a 50% chance of still being read. The apparent inhibitory to excitatory count ratio rose by **23.9% in the UK and 22.4% in Chicago**. The increase occurred in 36 of 40 and 106 of 108 people, respectively. The set of nuclei in the experiment never changed.

This is a measurement control. Nobody in these studies was assigned to lower sequencing depth. It does not show that an observed disease difference is caused by measurement, or that tissue gained or lost neurons.

## A three-molecule example

The rule keeps a nucleus with at least two molecules supporting its original class and none supporting the opposite class. A nucleus starting with two supporting molecules and zero opposing molecules passes. Thinning at 50% leaves only a **one in four** chance of still passing. A second nucleus with two supporting molecules and one opposing molecule starts out excluded. It now has a **one in eight** chance of passing, when the two supporting molecules remain and the opposing one disappears. The filter can both lose and gain nuclei.

## The expected counts at half depth

The [input analysis](../marker-selection/README.md) labels nuclei independently of this additional rule. We freeze quality eligibility at the original 1,000 RNA molecules and 500 detected genes. We change only the measurement used for the five-gene rule. Counts in the final three columns are expectations rounded individually.

| Source and original class | Labelled | Eligible | Passed initially | Leave selection | Enter selection | Expected to pass |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| UK inhibitory | 16,218 | 16,085 | 12,112 | 2,289 | 459 | 10,282 |
| UK excitatory | 51,391 | 51,041 | 31,630 | 11,227 | 823 | 21,226 |
| Chicago inhibitory | 295,717 | 281,512 | 188,044 | 44,240 | 5,773 | 149,576 |
| Chicago excitatory | 737,753 | 736,583 | 404,147 | 148,581 | 11,027 | 266,593 |

In every group, more nuclei leave than enter. The original filter captured 635,933. The same nuclei at half depth give about 206,337 losses and 18,081 gains. Excitatory counts decline proportionately more, increasing the ratio.

## Comparing the same people

For each person, first add expected counts across their regions. Keep people with at least 50 original nuclei in each class. Calculate log2((I + 0.5) / (E + 0.5)) for selected counts at each depth. Take the average paired difference across people and raise 2 to that power for the multiplicative change. This gives a geometric mean of ratios based on expected counts. An expectation taken after dividing two random counts would answer a different question. These numbers also differ from simply dividing the totals above. No adjustments for disease or other covariates are used here.

| Probability of observing each original molecule | UK log2 change | Chicago log2 change |
| ---: | ---: | ---: |
| 100% | 0 | 0 |
| 90% | +0.037 | +0.037 |
| 75% | +0.110 | +0.106 |
| 50% | +0.309 | +0.292 |
| 25% | +0.757 | +0.693 |

At 50%, the mean fraction retained fell by 13.43 percentage points for inhibitory and 19.81 points for excitatory nuclei in the UK, and by 13.49 and 18.95 points in Chicago. The sign of the ratio change was left open in the plan. These are descriptive estimates under a specific model of independent molecular loss. Differential RNA decay, losses of whole cells and changes in marker expression are separate processes. Reducing the reads a second time cannot recover the unobserved truth.

## Check the calculation

For k supporting and m opposing molecules, the [function](thinning.py) multiplies the binomial probability of at least two retained supporting molecules by the probability of no retained opposing molecules. It uses no random seed. The source run independently checks the formula against a binomial survival function for every observed pair of counts.

```sh
python studies/molecule-retention/audit.py
python studies/molecule-retention/thinning.py --uk ../geo297004 --liu ../liu/02.h5ad
```

The first command is offline with the standard library. It enumerates all possible retained subsets for 252 small cases, checks that the original counts match the previous study, and verifies the loss and gain arithmetic. To reproduce the expectations and per-person summaries from source, follow the [adult input instructions](../marker-selection/README.md#reproduce) for the second command. Only aggregates go to `results/molecules`. This follow-up reuses the same people and labels.

## En español

Con exactamente las mismas neuronas, simulamos leer cada molécula con una probabilidad del 50 %. La razón aparente de núcleos inhibitorios frente a excitatorios aumenta un 23,9 % en Reino Unido y un 22,4 % en Chicago. El cambio tiene ese sentido en 36 de 40 y 106 de 108 personas. La fracción de excitatorias que supera el filtro baja más que la de inhibitorias.

El recuento puede cambiar incluso en las dos direcciones a la vez. Si se dejan de leer dos señales a favor, un núcleo antes seleccionado puede quedarse fuera. Si se deja de leer la única señal que lo excluía, puede entrar. Se mantiene la calidad inicial de cada célula para aislar ese efecto. El resultado depende del filtro elegido y de cómo simulamos la lectura. No mide la pérdida real de neuronas en el alzhéimer.
