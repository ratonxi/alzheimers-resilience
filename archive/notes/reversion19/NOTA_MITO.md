[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# El mismo problema de nombres limita dos análisis de la resiliencia al alzhéimer

**Informe técnico de reanálisis · 20 de diciembre de 2026 · Evidencia documental y estadística.** Las observaciones proceden de tablas públicas de autopsias. El resultado más firme es qué mediciones vuelven a estar disponibles. La interpretación biológica requiere más pruebas.

## Hallazgo principal

Reproduje el contraste de la corteza prefrontal de [Mandal y colaboradores, 2026](https://doi.org/10.1038/s42003-026-10474-8) con dos tablas de [Johnson y colaboradores, 2022](https://doi.org/10.1038/s41593-021-00999-y). Comparé los nombres de las proteínas de dos maneras. El cruce literal de los nombres originales con los de [MitoCarta 3.0](https://doi.org/10.1093/nar/gkaa1011) da **exactamente las 836 filas numéricas del suplemento 1 de 2026**. Las tres filas que separan las dos secciones del libro se descartan.

Al añadir enlaces por accesión UniProt exacta aparecen **58 genes catalogados como mitocondriales** que tenían datos y estaban fuera de esa lista, tanto por su etiqueta original como por su nombre de MitoCarta. Se obtienen 894 candidatos en la unión. Las 58 accesiones no representan personas nuevas. El mismo estudio ya las había considerado dentro de la comparación del proteoma global.

El cruce con otro libro permite comprobar cómo afecta la nomenclatura a otra fuente. Se tomaron solo las 773 accesiones exactas y únicas de MitoCarta que tienen medidas en Johnson y que figuran con marca de inclusión en S19 de [Hurst y colaboradores, 2023](https://doi.org/10.1016/j.mcpro.2023.100542). Se contó cuántas tienen todas las celdas vacías o NA en esa tabla de intensidades.

| Situación de los nombres | Accesiones en ambos libros | Vacías en S19 | Con datos en S19 |
|---|---:|---:|---:|
| La correspondencia por accesión añade el gen al conjunto mitocondrial | 54 | **54** | 0 |
| Las demás comparables | 719 | **1** | 718 |

Los 773 nombres antiguos coinciden entre ambos libros. La única excepción entre las otras 719 es Q4G0I0. Su símbolo era C16orf91 en MitoCarta y pasó a UQCC4 en septiembre de 2022 según [HGNC](https://hgnc.genenames.org/download/archive/). Al quitar el filtro de inclusión de Hurst se obtienen 56 de 56 frente a 1 de 744. Al retirar las agrupaciones ambiguas y conservar el filtro son 50 de 50 frente a 1 de 678. La comparación complementaria con [PRIDE PXD040224](https://www.ebi.ac.uk/pride/archive/projects/PXD040224) permite recuperar todas las filas vacías que tenían la marca de inclusión. Está documentada en el paquete `Recuperacion_proteinas_Chicago_20261220.zip`.

Se trata de dos manifestaciones diferentes. En 2023 hay filas sin intensidades en un suplemento, aunque sus comparaciones están publicadas. En 2026 hay genes medidos que no pasan a una lista construida por correspondencia de nombres. Las tablas comparten convenciones de nombres y una parte de las cohortes. La coincidencia no demuestra dos replicaciones biológicas ni que la causa informática sea la misma. El código de 2026 usa un filtro por pertenencia a una lista. La coincidencia exacta de conjuntos respalda esta explicación, pero no conocemos todos los detalles de preparación de cada archivo.

## Cuánto se ha podido reproducir

Se usaron las 8.619 filas con alguna medida entre los 488 canales de personas. Al promediar por los nombres originales dentro de cada muestra quedan 7.858 símbolos. Se calculó la media de los marcadores de cada uno de cinco grupos celulares de la tabla 7, ignorando solo las ausencias. El contraste usa 200 AsymAD y 182 AD. Quedan fuera 106 controles. El modelo incluye intercepto, grupo, astrocitos, microglía, neuronas, oligodendrocitos y endotelio. El coeficiente positivo indica mayor señal en AsymAD. El número efectivo varía por valor faltante.

Se usó la moderación empírica de varianza para grados de libertad desiguales según el modelo estadístico de [limma](https://bioconductor.org/packages/3.21/bioc/html/limma.html) 3.64.3. El verificador independiente utiliza mínimos cuadrados por patrón de observaciones, media ponderada de logaritmos y optimización de la verosimilitud F en SciPy. La corrección BH utiliza las 7.858 pruebas. Se reproduce el total de 1.757 diferencias del proteoma, de las que 258 pertenecían al panel mitocondrial original, 229 positivas y 29 negativas.

| Magnitud en las 836 filas numéricas de 2026 | Error absoluto máximo |
|---|---:|
| Coeficiente | 4,63 × 10⁻¹⁵ |
| Media de expresión | 8,89 × 10⁻¹⁶ |
| Estadístico t moderado | 1,48 × 10⁻¹³ |
| Probabilidad bilateral | 6,06 × 10⁻¹⁴ |
| P ajustada por BH | 1,54 × 10⁻¹³ |

La estimación por momentos anterior modifica las probabilidades ajustadas en menos de 0,0006 en esas filas. No cambia ninguna decisión respecto a 0,05 en las 836. Se calculó además por separado la incertidumbre robusta HC3 y su propia corrección BH de 7.858. Ambos procedimientos utilizan a las mismas personas.

## Qué añade el cruce

De los 58 enlaces, 54 tienen un único registro para el símbolo de partida y para el destino. Estos 54 no son exactamente los 54 del primer cuadro. Comparten 50. De las 54 asignaciones inequívocas, 46 tienen coeficiente positivo y **once** tienen ambos valores ajustados por debajo de 0,05. Sumarlas a la clasificación mitocondrial amplía de 258 a 269 las asociaciones significativas bajo la misma prueba global, sin cambiar un solo coeficiente de las 836 publicadas.

| Nombre en 2022 | En MitoCarta 3.0 | UniProt | n | Diferencia log₂ | BH moderada | BH HC3 |
|---|---|---|---:|---:|---:|---:|
| FAM73A | MIGA1 | Q8NAN2 | 382 | +0,07170 | 1,36 × 10⁻⁷ | 6,16 × 10⁻⁷ |
| CCRN4L | NOCT | Q9UK39 | 376 | +0,07280 | 3,32 × 10⁻⁶ | 1,12 × 10⁻⁵ |
| LACE1 | AFG1L | Q8WV93 | 382 | +0,04108 | 0,000133 | 0,000283 |
| USMG5 | ATP5MD | Q96IX5 | 361 | +0,10748 | 0,000199 | 0,000581 |
| FDX1L | FDX2 | Q6P4F2 | 382 | +0,05620 | 0,000437 | 0,000948 |
| ATP5S | DMAC2L | Q99766 | 382 | +0,04728 | 0,00204 | 0,00415 |
| C2orf47 | MAIP1 | Q8WWC4 | 382 | +0,02419 | 0,00359 | 0,00997 |
| C19orf52 | TIMM29 | Q9BSF4 | 382 | +0,03199 | 0,01038 | 0,02035 |
| ICT1 | MRPL58 | Q14197 | 382 | +0,04015 | 0,01286 | 0,02459 |
| MUT | MMUT | P22033 | 382 | +0,05057 | 0,02010 | 0,04131 |
| ATP5J | ATP5PF | P18859 | 382 | +0,02738 | 0,02284 | 0,04042 |

Los nombres identifican la versión de la tabla empleada. Q96IX5, por ejemplo, también se conoce como ATP5MK. Un efecto de 0,07170 log₂ equivale a cerca de un 5,1 % en la escala relativa normalizada. No se puede trasladar a porcentajes de función conservada. Para elegir qué estudiar después hay que separar los cinco grupos celulares de la cantidad de mitocondrias y de la gravedad de las lesiones.

MIGA1 ya figuraba como número 38 para cognición global en la [eTabla 1 de Zammit y colaboradores](https://links.lww.com/WNL/D260), vinculada a su [artículo de 2024](https://doi.org/10.1212/WNL.0000000000207816). No reclamo prioridad en esa asociación ni en la relación general entre metabolismo y resiliencia. Tampoco se sabe a partir de este análisis si las proteínas favorecen la conservación o aumentan porque se han conservado las células que las expresan.

## La familia más afectada y un contraste adicional

En la categoría de subunidades de ATP sintasa de MitoCarta se identifican 18 accesiones canónicas con medidas. Los nombres MT-ATP6 y MT-ATP8 ya aparecían en el suplemento. Las otras 16 quedan fuera por el cruce literal. En las categorías de subunidades I a IV el enlace por accesión exacta no añade ningún gen. En este recuento no se incluyen todos los factores de ensamblaje. La comparación publicada sobre I a IV tiene otro alcance.

Se calculó la media de log₂ por persona de los complejos I–IV y se restó la del complejo V. Se mantuvieron solo proteínas de asignación inequívoca, con valores completos y accesión exacta. Para el segundo grupo se dejaron aparte ATP5IF1 y DMAC2L. Hay 30, 2, 7, 10 y 9 proteínas de los cinco complejos, respectivamente. La ponderación es por proteína. El modelo clínico es el del suplemento y los intervalos bilaterales del 95 % se calculan con HC3.

| Variable | Diferencia AsymAD frente a AD | IC 95 % | p nominal |
|---|---:|---:|---:|
| Cadena I–IV | +2,59 % | +1,30 a +3,90 % | 0,000089 |
| ATP sintasa V | +1,18 % | +0,08 a +2,30 % | 0,0352 |
| Cociente I–IV sobre V | **+1,39 %** | +0,43 a +2,36 % | 0,00451 |

Esto ilustra una distinción importante. Las dos cantidades pueden ser mayores a la vez. El contraste es exploratorio y utiliza los mismos datos que motivaron el análisis. No informa sobre el consumo de oxígeno, el estado del NADH, la producción de ATP, la dirección de la ATP sintasa o qué pasaría si se interviniera en ella. No justifica tratar a una persona ni inhibir un complejo.

## Cómo verificar

El archivo `auditar_mito.py` es autónomo y solo requiere Python, python-calamine, NumPy, pandas y SciPy. Se probó con Python 3.12.9, python-calamine 0.11.0, NumPy 2.5.5, pandas 3.1.2 y SciPy 1.18.1. Se recomienda disponer de 4 GB libres de memoria durante la lectura del libro grande. El script comprueba tamaño y SHA-256 antes de leer cada versión. Solo exporta resultados agregados y por proteína.

```text
python auditar_mito.py datos --download --output mi_resultado.json --table mi_enlace.tsv
```

Al omitir `--download` usa los cuatro archivos locales. `--no-hurst` permite verificar solo la reconstrucción y la ampliación mitocondrial. `resultado.json` y `enlace.tsv` son las salidas de referencia. Los archivos de decisiones contienen observaciones preliminares, incluidas correcciones posteriores en este informe. Las rutas de descarga y huellas están en el programa.

- `new_link` designa los 58 enlaces por accesión literal. `new_link_base` contempla también el sufijo de isoforma y no se usa en los recuentos principales. `unambiguous` indica una sola fila por nombre de partida y nombre de destino.
- `n` describe la cobertura de la accesión concreta entre las 488 personas. `n_group` describe la cobertura del grupo de proteínas agregado por su nombre de partida entre las 382 del modelo. No se puede asignar el coeficiente exclusivamente a una isoforma cuando se combinaron varias.
- `effect`, `qEB` y `qHC3` son el coeficiente y las dos probabilidades ajustadas. `cutoff19` y `measured19` son la marca de inclusión y el número de valores de esa accesión en S19. Un espacio en blanco indica que esa accesión no se enlazó.

**Material original.** [Johnson, tablas 2 y 7](https://pmc-oa-opendata.s3.amazonaws.com/PMC8825285.1/41593_2021_999_MOESM3_ESM.xlsx) · [Inventario MitoCarta](https://sites.broadinstitute.org/files/mitocarta/files/documents/human.mitocarta3.0.xls) · [Mandal, suplemento 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC13594174.1/42003_2026_10474_MOESM4_ESM.xlsx) · [Código depositado por el equipo](https://doi.org/10.5281/zenodo.19633113) · [Hurst, suplemento S19](https://pmc-oa-opendata.s3.amazonaws.com/PMC10233303.1/mmc11.xlsx).
