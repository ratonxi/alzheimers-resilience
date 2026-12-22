# Offline RNA explorer · Explorador de ARN sin conexión

[Download the bilingual explorer / Descargar el explorador](https://github.com/ratonxi/hacking-alzheimers/releases/download/v0.2.0/hacking-alzheimers.html) · [Analysis](../studies/atlas-replication/README.md) · [UK follow-up](../studies/uk-temporal/README.md) · [Sources](../docs/SOURCES.md)

Save the HTML file and open it in a browser. The explorer reads 421,036 aggregate results for 27,896 labels in memory. It does not upload searches or request data. Use the language switch for English or Spanish. The external links open the project on GitHub if you choose to follow them.

Guarda el archivo y ábrelo en el navegador. Busca un símbolo, selecciona el estadio de patología y compara en qué dirección cambia la cantidad de ARN. Puedes desplegar el tamaño de las muestras y exportar las filas visibles. Una línea que atraviesa el cero indica que el intervalo incluye diferencias en ambas direcciones. La q conjunta tiene en cuenta las 68.583 combinaciones comparables de cada estadio. Ninguna superó la corrección.

![Comparison of VGF in two atlases, with 95% confidence intervals](paper_en.png)

## Build from the repository

From the repository root, using only Python 3.10+ and the checked-in aggregate tables, run

```sh
python explorer/build.py
```

The output is `results/hacking-alzheimers.html`. Use `--out` to choose another destination. The builder checks the input manifest, recomputes the exploratory conjunction adjustment separately per stage, checks its minima against the published [summary](../studies/atlas-replication/aggregates/r90_vip_familias.tsv) and verifies the packed records. A shared q value of 1 can arise from discordant signs or from the multiple-testing adjustment.

The display uses 32-bit coefficients and confidence limits, retaining 64-bit p and q values. The exported TSV gives coefficients with six significant figures. Use the [source tables and Python lookup](../studies/atlas-replication/README.md) for precise comparisons. One coefficient comes from a model adjusted for stage, tissue, sample and assay covariates. It does not quantify the benefit of changing a gene.

## Integrity of the distributed file

SHA-256 of the HTML in v0.2.0 is `c955c54d78c6c69c8be56ff10a3bf6c99bd8d4e8ab8bcd711322bd1dc4232853`.
