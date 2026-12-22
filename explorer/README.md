# Offline RNA explorer · Explorador de ARN sin conexión

**[Download the bilingual HTML / Descargar el HTML bilingüe](https://github.com/ratonxi/alzheimers-resilience/releases/download/v0.4.1/alzheimers-resilience.html)** · 46.6 MB · [Sources](../docs/SOURCES.md)

Save the file and open it locally in a current desktop browser. It contains aggregate results, with no sign-in, tracking, server or additional downloads. Only the links to the project need an internet connection. Switch the language, search for a symbol and export the rows you see as a TSV file.

Guarda el archivo y ábrelo con el navegador. Todo funciona sin conexión, salvo los enlaces externos a GitHub. Puedes cambiar de idioma y exportar las filas que ves en pantalla en formato TSV.

## Three questions to try · Tres preguntas

1. **Measurement · Medición** — What happens if you read less RNA from the same cells? Switch from 100% to 50%. The apparent ratio of inhibitory to excitatory nuclei rises in both samples. Each molecule already seen is retained independently with the selected probability. Counts are expectations, so fractions are possible. The percentage is based on the geometric mean of within-person ratio changes, with 0.5 added to both counts. [Calculation and assumptions](../studies/molecule-retention/README.md)

   Pasa del 100 % al 50 %. Mira cuántos núcleos dejan de cumplir el filtro y cuántos empiezan a cumplirlo. El cociente cambia sin añadir ni perder una sola neurona de la muestra original. Este ejercicio no permite saber qué parte de las diferencias entre enfermos y controles se debe a la medición.

2. **Cultures · Cultivos** — Search for **VGF** and then **ATP8B1** in excitatory cultures at 0–6 h. ATP8B1 fell in all 19 eligible pools. The other two studies went in the opposite direction. Only compare signs across studies, since the measurement scales and late time points differ. The intervals treat pools as independent, although they came from just five batches. [All 301,928 estimates and 70,355 cross-study comparisons](../studies/activity-screen/README.md)

   Busca **VGF** y **ATP8B1** en las excitadoras entre 0 y 6 h. Uno de los cambios se repite en los tres experimentos y el otro cambia de signo. Un intervalo estrecho en un estudio no asegura que se repita en los demás. Cuando una comparación no está disponible, el explorador lo indica.

3. **Adult tissue · Tejido adulto** — Look up **VGF** in VIP cells at the advanced stage. The estimates for Chicago and Seattle point in the same direction. The shared test accounts for 68,583 comparable pairs per stage. No pair passed this correction. A shared q of 1 can reflect opposite signs or multiple testing. The [UK follow-up](../studies/uk-temporal/README.md) is available for two targets. [All 421,036 estimates](../studies/atlas-replication/README.md)

   Prueba con **CCNT2-AS1**. Aunque destaque dentro de una clase de neuronas, la evidencia se debilita al exigir una señal común entre atlas y corregir por todas las comparaciones. Un intervalo que cruza el cero admite cambios en ambos sentidos.

![Estimates for VGF in two human brain atlases with 95% confidence intervals](paper_en.png)

## What is searchable?

There are 30,240 distinct labels across the two searches. Of these, 27,896 occur in tissue, 29,156 in culture and 26,812 in both. The counts use exact labels. We do not merge gene aliases. An absent result can mean that the symbol, cell group or comparison failed an eligibility rule. None of these comparisons measures the benefit of a therapy.

## Rebuild and verify

From the repository root, with Python 3.10+ and the checked-in aggregate tables, run

```sh
python -m unittest discover -s tests -q
python explorer/build.py
```

Output goes to `results/alzheimers-resilience.html`. Use `--out` to choose another file. The builder refuses to replace a different build. It checks aggregate tables, recomputes the exploratory conjunction adjustment per stage, checks its minima against the [reference summary](../studies/atlas-replication/aggregates/r90_vip_familias.tsv) and checks the packed records. The browser decodes only the requested gene.

Coefficients, limits and standard errors are packed as 32-bit numbers. Probabilities use 64 bits. TSV exports use rounded values. Use the linked source tables for precise numerical comparisons.

SHA-256 of the distributed HTML at tag `v0.4.1` is `6d3a6a149ced9345b1dbe51f8326dc43900dd57519f470aaaf8b3f9aa7053fb3`. The file is 46,619,960 bytes.
