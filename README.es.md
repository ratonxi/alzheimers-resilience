# Alzheimer’s Resilience Project

**¿Qué capacidad de respuesta conservan las neuronas que sobreviven al alzhéimer?** Estudiamos tejido cerebral humano, neuronas en cultivo y redes de memoria simuladas. El primer reto es separar los cambios dentro de una neurona de los cambios en qué neuronas conseguimos medir.

[English](README.md) · [Cuatro hipótesis](docs/QUESTIONS.md#en-español) · [Métodos y límites](docs/METHODS.md) · [Fuentes](docs/SOURCES.md) · [Cómo participar](CONTRIBUTING.md) · [Tareas abiertas](https://github.com/ratonxi/alzheimers-resilience/issues)

**[Descargar el explorador sin conexión](https://github.com/ratonxi/alzheimers-resilience/releases/download/v0.4.1/alzheimers-resilience.html)** · Un archivo HTML de 46,6 MB en español e inglés. Busca entre 30.240 etiquetas de genes y exporta los resultados. [Guía y código](explorer/README.md)

**[Comprobar los resultados en Colab](https://colab.research.google.com/github/ratonxi/alzheimers-resilience/blob/main/notebooks/first-checks.ipynb)** · Busca genes, compara la respuesta al estrés o retira la ayuda en una prueba de memoria simulada. Elige `all` en la celda 8 para ejecutar las 18 comprobaciones con una CPU. [Ver el cuaderno](notebooks/first-checks.ipynb) · [Versión fija de datos y código](https://github.com/ratonxi/alzheimers-resilience/tree/d4e5a63fdbf3c101de59c0a76a6d68bc6ded87e4)

Proyecto independiente de investigación con ayuda de IA. Compartimos los resultados favorables, las predicciones fallidas y las comprobaciones que nos hicieron cambiar de opinión. Ninguno demuestra que un tratamiento devuelva la memoria o revierta la enfermedad.

## Prueba a cambiar solo la medición

En **Medición**, pasa del 100 % al 50 %. Seguimos teniendo los mismos 1.101.079 núcleos neuronales. Solo cambia la probabilidad de conservar cada molécula de ARN observada. Al aplicar el mismo filtro, el cociente aparente entre neuronas inhibitorias y excitadoras sube **un 23,9 % en el Reino Unido y un 22,4 % en Chicago**. Esto muestra cuánto puede cambiar el recuento en este escenario. Queda por saber cuánto explica de las diferencias reales entre grupos.

- [Revisa quién entra y quién sale del recuento](studies/molecule-retention/README.md). Si se deja de detectar un marcador incompatible, un núcleo antes excluido puede pasar el filtro.
- [Compara dos maneras de contar las células de un cultivo](studies/regulator-response/README.md). Nuestra regla seleccionó 1.191 inhibitorias al inicio y 1.617 a las seis horas. Las etiquetas del estudio pasaron de 2.497 a 2.210. Más del 99 % de las células seleccionadas coincidía con sus etiquetas en ambos momentos.
- [Prueba el mismo filtro en tejido adulto](studies/marker-selection/README.md). Retuvimos entre el 54 % y el 79 % de los núcleos según el grupo. Solo una de diez pruebas superó la corrección, una diferencia en el índice de las excitadoras de Chicago que no se repitió en el Reino Unido.

**Una primera forma de colaborar** es [encontrar un estudio que mida la recuperación tras el estímulo](https://github.com/ratonxi/alzheimers-resilience/issues/3). Basta con indicar la referencia pública, cuándo se hicieron las mediciones y cómo se podría distinguir recuperación de selección.

## Qué se repite entre experimentos

| Pregunta | Resultado | Compruébalo |
| --- | --- | --- |
| ¿Responden igual las neuronas en cultivo? | El ARN de VGF y SCG2 subió a las 4–6 h en tres experimentos. ATP8B1 bajó en las 19 mezclas excitadoras aptas de un experimento y subió en los otros dos. | [301.928 estimaciones y 70.355 comparaciones entre estudios](studies/activity-screen/README.md) |
| ¿El índice anticipa la dirección del cambio? | En 20 mezclas inhibitorias subió el índice a una hora y la razón VGF/SCG2 a seis horas. Se cumplieron seis predicciones en dos líneas de otro experimento. Las mezclas proceden de cinco lotes y las líneas compartían una biblioteca por condición y momento. | [20 mezclas](studies/culture-response/README.md) · [Seis predicciones](studies/regulator-response/PLAN.md) |
| ¿Una subida de VGF/SCG2 demuestra recuperación? | A las 24 h de un estrés, el cociente era 2,27 y 6,60 veces el inicial en dos preparaciones de una misma línea humana. El índice de estimulación se movió en sentidos opuestos. El archivo no mide actividad eléctrica. | [18 bibliotecas y tres momentos](studies/stress-recovery/README.md#en-español) |
| ¿Aparece la misma señal en dos atlas cerebrales? | En VIP, el descenso de VGF en el estadio avanzado fue más claro en Chicago que en Seattle. Ningún par de gen y clase superó la corrección conjunta. En el Reino Unido acertamos la dirección de las seis estimaciones y ninguna superó la corrección de Holm. | [421.036 estimaciones](studies/atlas-replication/README.md) · [Reino Unido](studies/uk-temporal/README.md) |
| ¿Podemos acotar la región de ATP8B1? | Detectar cualquiera de dos regiones cercanas de ADN accesible se asoció en ambas muestras con 2–4 puntos porcentuales más de probabilidad de detectar su ARN. La diferencia entre regiones solo superó la corrección en una muestra. Elegimos la segunda región después de ver la clasificación. | [Seis pruebas en núcleos con ambas mediciones](studies/atp8b1/README.md) |

[![Estimaciones de ARN de VGF en cuatro clases inhibitorias de Seattle y Chicago](explorer/paper_es.png)](explorer/README.md)

<details>
<summary><strong>¿Se relaciona la respuesta molecular con la memoria?</strong> Ninguna de las ocho pruebas previstas superó la corrección.</summary>

En dos estudios de neuronas humanas en cultivo, al estimularlas subió más el ARN de **VGF** que el de **SCG2**. Elegimos [100 genes que subían y 100 que bajaban](evidence/signature.tsv) y dejamos fuera los dos genes que queríamos comprobar. Fijamos esa lista antes de calcular el índice en los atlas de adultos.

| Pregunta | Resultado | Límite |
| --- | --- | --- |
| ¿El índice se relaciona con la proporción VGF/SCG2? | En [PVALB de corteza prefrontal](evidence/prefrontal.tsv), r parcial = 0,344 en 307 muestras. En [Seattle](evidence/seattle.tsv), r = 0,414 en 83 personas y 0,428 al comparar regiones de las mismas 82 personas con datos repetidos. | Una autopsia no mide cuánto podría responder una neurona viva. El control que cambia el signo de los genes debilita la interpretación del índice. |
| ¿El ARN y la accesibilidad del ADN cuentan la misma historia? | En [6.536 núcleos PVALB de Chicago](evidence/paired.tsv), detectar SCG2 se asocia a 4,96 puntos porcentuales más de detección de ARN de VGF. Para la ventana de ADN estudiada son +0,12 puntos. | La segunda estimación es compatible con cero. |
| ¿Se observa una ventaja en memoria? | **[Ninguna de las ocho pruebas](evidence/memory.tsv)** supera la corrección por comparaciones múltiples. En [proteínas](evidence/cognition.tsv), la asociación con cognición pasa de 0,336 a 0,013 al comparar personas dentro de los grupos. | Sigue abierta la pregunta que más nos importa. |

</details>

## Cuándo parece que un cambio se revierte

Al estudiar [proteínas del hipocampo de ratones tratados con P7C3-A20](studies/shared-reference/README.md#en-español), vimos que usar dos veces el mismo grupo de referencia puede hacer que dos cambios parezcan compensarse. Al separar las muestras, nuestro indicador de cambios opuestos bajó **un 72,3 % en hembras y un 59,5 % en machos**. En ninguno de los dos casos destacaba frente a los repartos aleatorios de las etiquetas. Estos porcentajes no miden una mejoría de memoria. [Comprueba los 504 repartos](studies/shared-reference/aggregates/reference_permutations.tsv).

En [otra prueba con 2.692 etiquetas comunes](studies/mouse-agreement/README.md#en-español), la diferencia entre ratones 5xFAD y silvestres se repitió en ambos sexos con y sin P7C3-A20. El patrón de respuesta al compuesto no superó el mismo criterio. Solo había cinco columnas por grupo y sexo.

## Compruébalo

Con Python 3.10 o posterior, sin instalar dependencias ni solicitar datos personales, ejecuta desde la carpeta del proyecto los siguientes comandos.

```sh
git clone https://github.com/ratonxi/alzheimers-resilience.git
cd alzheimers-resilience
python reproduce.py
python -m unittest discover -s tests -v
```

**[Comprueba los estudios sin conexión](docs/CHECKS.md#en-español)** con `python check_all.py` y Python 3.11 o posterior. Para revisar solo la detección de moléculas y la comparación en ratones, usa `python check_all.py --only detection mouse --verbose`.

La [comprobación](reproduce.py) verifica las huellas de las tablas y recalcula ajustes estadísticos, cambios relativos, probabilidades de permutación y cambios del error de predicción. Para repetir los modelos por persona hay que partir de las [fuentes originales](docs/SOURCES.md) y respetar sus condiciones.

<details>
<summary>Recalcular el índice desde GEO y repetir los análisis de Seattle</summary>

### Reproduce los cultivos desde las fuentes

```sh
python cultures.py --download
```

[El programa](cultures.py) descarga [seis archivos de GEO](evidence/geo.tsv) de unos 12 MB en total. Vuelve a calcular los diez contrastes, examina 21.039 genes comunes a los dos estudios y comprueba la dirección y el puesto de los 200 genes del índice. Funciona con la biblioteca estándar de Python. Una vez descargados los datos, basta con `python cultures.py`.

### Repite el análisis de Seattle

[El análisis de SEA-AD](docs/SEATTLE.md) permite recalcular desde las fuentes los ocho contrastes moleculares y los ocho de memoria con sus predicciones. Requiere unos 1,31 GB y librerías adicionales.

Una [comprobación posterior](evidence/selection.tsv) explica parte de la fragilidad del resultado. En las mismas personas, al retirar el ajuste por volumen cerebral la asociación del temporal medio apenas cambia en Pvalb y aumenta en Sst. Al incluir cinco personas más sin datos completos de resonancia, ambas asociaciones se debilitan. En Sst, la reducción del error de predicción baja del 9,66 % al 0,61 % con el mismo modelo sin resonancia. Esta comparación no permite saber por qué faltan esas mediciones.

</details>

## Experimentos de memoria simulada

[El simulador y sus tablas](studies/synthetic-memory/R8_GPU_LEEME.md) permiten comprobar que una red puede guardar una asociación aunque deje de mostrar actividad. Una misma respuesta también puede repetirse por un sesgo de la red. Estas pruebas sirven para evaluar métodos. No representan a una persona ni permiten estimar el efecto de un tratamiento.

[Comprueba qué pasa cuando entran en conflicto dos pistas](studies/memory-tradeoff/README.md). En 5.120 decisiones simuladas el cambio que facilitó actualizar una respuesta dificultó conservarla ante la ambigüedad. Al comparar dos equipos los aciertos dobles solo diferían en uno, aunque cambiaron 125 decisiones individuales.

[¿Qué ocurre si otra pista compite con la respuesta?](studies/simulation-controls/README.md) En 1.024 preguntas las respuestas pasaron de 370 a 686, mientras los aciertos bajaron de 323 a 266. La segunda serie de redes mostró el mismo patrón. Se puede recalcular desde los recuentos de disparos simulados.

[Sigue los aciertos y errores entre dos condiciones](studies/branch-effects/README.md#en-español). En la primera de dos series los pares correctos pasan de 8 a 503 de 4.096 al cambiar una conductancia con ayuda a ambas opciones. Sin la ayuda, los aciertos individuales caen de 2.391 a 815 de 8.192. La tabla distingue los errores corregidos de los que se convierten en silencio.

## Qué hemos probado ya

El [archivo de investigación](archive/README.md) contiene **638 notas, 1.196 programas y 122 tablas seleccionadas** organizados en 28 grupos. Incluye hipótesis descartadas, resultados negativos y planes pendientes. Puedes empezar por el [sesgo al contar las células supervivientes](archive/topics/resistencia19.md), [la evidencia genética y de tejido](archive/topics/R84.md) o [los controles del índice de actividad](archive/topics/R90.md). Algunos programas necesitan datos intermedios o módulos externos. Ejecuta `python verify_archive.py` para comprobar la integridad del archivo sin ejecutar el código histórico.

## Cómo ayudar

- [Repetir el análisis en otra cohorte](https://github.com/ratonxi/alzheimers-resilience/issues/1) con controles de expresión, detección y subtipo.
- [Investigar los datos ausentes](https://github.com/ratonxi/alzheimers-resilience/issues/2) y el papel de la calidad del tejido en el análisis de memoria.
- [Buscar series públicas que midan recuperación](https://github.com/ratonxi/alzheimers-resilience/issues/3) antes, durante y después de un estímulo.

También necesitamos las réplicas que fallen. Puedes escribir en español o en inglés. Consulta [cómo participar](CONTRIBUTING.md) y cita [el proyecto](CITATION.cff) y las [fuentes originales](docs/SOURCES.md).

**No compartas historiales clínicos, datos individuales ni credenciales.** El código original tiene [licencia MIT](LICENSE). Las fuentes externas conservan sus condiciones de acceso y uso.
