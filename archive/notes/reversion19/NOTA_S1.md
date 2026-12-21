[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# El sentido de los cambios en la tabla S1

**Auditoría de dirección · 20 de diciembre de 2026**

Este control se refiere exclusivamente al archivo `NIHMS1932299-supplement-2.xlsx`, versión PMC10750427.1, [del artículo de Higginbotham y colaboradores](https://pmc.ncbi.nlm.nih.gov/articles/PMC10750427/). Quien reutilice las medidas de las tres últimas columnas de su tabla S1 puede obtener una interpretación distinta según siga el encabezado o la aritmética. Los datos no permiten decidir aquí dónde se originó la incompatibilidad, ni extrapolarla a las figuras o las conclusiones de los autores.

## Comprobación exacta

Sean u, v, w las columnas L, M y N, respectivamente. Sus rótulos indican log₂(NCI/AD), log₂(NCI/MCI) y log₂(AD/MCI). NCI designa a participantes sin deterioro cognitivo, MCI a los de deterioro leve y AD a los que tienen demencia de tipo alzhéimer.

La igualdad exigida por esos tres rótulos es **u − v + w = 0**. Ninguna de las 7.814 filas se ajusta a esa igualdad dentro de una tolerancia de 10⁻¹⁰. La mediana del error absoluto es 0,03318 y el máximo, 0,784 unidades log₂.

En cambio, **u − v − w = 0** en las 7.814 filas, con un error máximo de 1,03 × 10⁻¹⁵. En la tabla S7, las tres igualdades equivalentes que involucran las clases A, B y C sí cierran según sus rótulos. Esta prueba detecta una incompatibilidad interna en S1. Por sí sola no distingue entre invertir w o invertir simultáneamente u y v.

## Dos comprobaciones del sentido

En S1 se combina (204u + 173v)/377 y en S7 se calcula la media de las clases A, B y C, ponderada por 128, 71 y 158, menos la media del grupo sin deterioro. Son los tamaños publicados. Las muestras de los dos análisis se solapan parcialmente. Hay 20 casos sin clase asignada y las ponderaciones exactas por proteína pueden variar con las observaciones ausentes. Esta comparación aproxima la señal del deterioro combinado y sirve para orientar las columnas, sin reconstruir exactamente cada contraste.

| Comparación contra S7 | Lectura literal de S1 para deterioro menos NCI | Invirtiendo u y v |
|---|---:|---:|
| Correlación con las diferencias de medias de S7 | −0,97607 | +0,97607 |
| Signos concordantes | 707 de 7.814 | 7.107 de 7.814 |
| Mediana del error absoluto en log₂ | 0,02888 | 0,00394 |
| Correlación con los cambios de S7 ya calculados | −0,96119 | +0,96119 |

La lectura de trabajo mejor respaldada usa **u para AD respecto a NCI, v para MCI respecto a NCI y w para AD respecto a MCI**. Así se interpreta también el contraste de NDUFS8. El de MCI respecto a NCI sería de −0,0239 unidades log₂, pequeño y negativo. Interpretar el rótulo de la columna M de forma literal cambiaría el signo de esa comparación. Conservo el archivo original y esta salvedad. Sería útil confirmar la orientación con el código de cálculo y los autores. No se ha contactado con ellos.

## Archivos

El programa reproduce la comparación a partir del [suplemento de acceso público](https://pmc-oa-opendata.s3.amazonaws.com/PMC10750427.1/NIHMS1932299-supplement-2.xlsx), leyendo solo S1 y S7. Dentro del paquete se usa `python auditar_S1.py fuentes --download --salida sentido_nuevo.tsv`. Requiere Python con numpy, scipy y openpyxl. La función de comprobación de la huella está en `auditar_S10.py`. Si ya se descargó el libro oficial para la otra auditoría no se necesita `--download`. No se incluyen observaciones de personas ni se modifica el suplemento.
