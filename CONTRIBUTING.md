# Join the project · Participa

We welcome replication attempts, criticism, software fixes, Spanish and English explanations, and null results. You can start by checking one table or one model assumption. No private information is needed.

1. Choose an [open question](https://github.com/ratonxi/alzheimers-resilience/issues) or open an issue before a large analysis. State what result would change your mind.
2. Identify the public source, accession and release. Check its terms, cohort overlap and required attribution.
3. Define the independent unit, inclusion rules, primary outcome, adjustment set, family of tests and validation split before looking at a new outcome. Label later changes. For human studies, split by person across all regions and modalities.
4. Work outside the checkout for input matrices. Add code, a small synthetic test and aggregate results only. Describe missing data, sensitivity to preprocessing and any failed comparisons.
5. Run `python reproduce.py` and `python -m unittest discover -s tests -v`. Submit a focused pull request with your command, environment and interpretation. Explain any AI assistance and what you checked.

Please keep changes respectful and evidence-based. Original code contributions should be yours to share under MIT. Cite methods, software and datasets. Do not copy papers or supplementary files into the repository. Donors, cultures, assay repeats, brain regions and individual nuclei are different units.

[Check one study or all of them](docs/CHECKS.md) with `python check_all.py` using Python 3.11 or later. To report a compact result without local paths, use `python check_all.py --json`. The guide links each check to its source and scope.

## Reproduce an example in a browser

[Run the bilingual notebook in Colab](https://colab.research.google.com/github/ratonxi/alzheimers-resilience/blob/main/notebooks/first-checks.ipynb) or [read its source](notebooks/first-checks.ipynb) first. It fetches [a fixed public revision](https://github.com/ratonxi/alzheimers-resilience/tree/93d09e08b5ea670cccff1ad170f72aa0919f68c0) into a temporary directory, verifies the commit before running code and leaves your Drive untouched. A CPU is sufficient. The last cell starts with the stress study. Choose `all` to run the [18 checks](docs/CHECKS.md). Include the revision, cell, filters and expected versus observed result when reporting a discrepancy. Keep notebook outputs and metadata out of public submissions.

[Abre el cuaderno en Colab](https://colab.research.google.com/github/ratonxi/alzheimers-resilience/blob/main/notebooks/first-checks.ipynb) para comprobar un ejemplo con una CPU. Si encuentras una diferencia indica la versión, la celda, los filtros y qué resultado esperabas. Comparte únicamente la información necesaria para reproducirla, sin datos personales ni salidas del cuaderno.

## Public by default

Git history, issues, pull requests, screenshots, logs and notebook outputs are public. **Do not post medical histories, facial images, individual records, specimen identifiers, individual genetic information, dates of care, names, credentials or private links.** Pseudonymous and hashed identifiers can still link records. Do not try to reidentify anyone. Do not submit restricted data, even in a closed issue. Keep source data in your authorized environment. Use synthetic examples instead. If you see a possible disclosure, avoid quoting or linking the exposed content in public.

This is a research collaboration. Do not use issues to request diagnoses, purchase compounds, suggest self-experimentation or promote products.

## En español

Las [cuatro hipótesis](docs/QUESTIONS.md#en-español) y el [cuaderno bilingüe](notebooks/first-checks.ipynb) sirven de punto de partida. Puedes abrir una incidencia o una propuesta de cambios en español. Indica qué hipótesis quieres contrastar, qué resultado la debilitaría y qué datos públicos usarías. Explica las exclusiones y la unidad de análisis. Incluye las réplicas negativas. Para los ejemplos usa datos inventados que estén marcados como sintéticos. Comparte únicamente resultados agregados sin identificadores. No publiques historias clínicas ni mensajes personales.
