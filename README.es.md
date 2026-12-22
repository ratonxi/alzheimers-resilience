# Hacking Alzheimer's

**¿Qué capacidad de respuesta conservan las neuronas que sobreviven al alzhéimer?** Para estudiarlo tenemos que separar el estado de las células de otros factores, como qué neuronas quedan, cuáles se recuperan al preparar el tejido y cuánta señal llega al instrumento.

[English](README.md) · [Métodos y límites](docs/METHODS.md) · [Fuentes](docs/SOURCES.md) · [Cómo participar](CONTRIBUTING.md) · [Tareas abiertas](https://github.com/ratonxi/hacking-alzheimers/issues)

Proyecto independiente de investigación con ayuda de IA. Compartimos análisis exploratorios, comprobaciones y predicciones fallidas. Ninguno de estos resultados demuestra que un tratamiento devuelva la memoria o revierta la enfermedad.

**[Descargar el explorador sin conexión](https://github.com/ratonxi/hacking-alzheimers/releases/download/v0.2.0/hacking-alzheimers.html)** · Abre el archivo en el navegador para buscar entre 27.896 etiquetas de genes, comparar estadios y exportar una selección. [Guía de lectura](explorer/README.md)

## Qué encontramos

En dos estudios de neuronas humanas en cultivo, al estimularlas subió más el ARN de **VGF** que el de **SCG2**. Elegimos [100 genes que subían y 100 que bajaban](evidence/signature.tsv) y dejamos fuera los dos genes que queríamos comprobar. Fijamos esa lista antes de calcular el índice en los atlas de adultos.

| Pregunta | Resultado | Límite |
| --- | --- | --- |
| ¿El índice se relaciona con la proporción VGF/SCG2? | En [PVALB de corteza prefrontal](evidence/prefrontal.tsv), r parcial = 0,344 en 307 muestras. En [Seattle](evidence/seattle.tsv), r = 0,414 en 83 personas y 0,428 al comparar regiones de las mismas 82 personas con datos repetidos. | Una autopsia no mide cuánto podría responder una neurona viva. El control que cambia el signo de los genes debilita la interpretación del índice. |
| ¿El ARN y la accesibilidad del ADN cuentan la misma historia? | En [6.536 núcleos PVALB de Chicago](evidence/paired.tsv), detectar SCG2 se asocia a 4,96 puntos porcentuales más de detección de ARN de VGF. Para la ventana de ADN estudiada son +0,12 puntos. | La segunda estimación es compatible con cero. |
| ¿Se observa una ventaja en memoria? | **[Ninguna de las ocho pruebas](evidence/memory.tsv)** supera la corrección por comparaciones múltiples. En [proteínas](evidence/cognition.tsv), la asociación con cognición pasa de 0,336 a 0,013 al comparar personas dentro de los grupos. | Sigue abierta la pregunta que más nos importa. |

**[El filtro puede invertir la tendencia de un recuento](studies/regulator-response/README.md)** · Al principio seleccionamos 1.191 células inhibitorias por sus marcadores y seis horas después, 1.617. En las mismas muestras el número que el estudio clasificaba como inhibitorias bajó de 2.497 a 2.210. En ambos tiempos más del 99 % de las células seleccionadas coincidía con las etiquetas del estudio. [Comprueba los dos denominadores](studies/regulator-response/aggregates/r90_ko_overlap.tsv).

[Probamos el mismo filtro en tejido cerebral adulto](studies/marker-selection/README.md). Con 1.101.079 núcleos neuronales ya clasificados, la fracción retenida varió del 54 % al 79 % según el grupo. Entre diez pruebas solo superó la corrección la diferencia en el índice de ARN de las excitatorias de Chicago. No se repitió en Reino Unido.

[Cambia la medición manteniendo las mismas neuronas](studies/molecule-retention/README.md). Al simular que leemos cada molécula con un 50 % de probabilidad, la razón aparente de inhibitorias frente a excitatorias tras el filtro sube un 23,9 % en Reino Unido y un 22,4 % en Chicago. El conjunto de núcleos permanece intacto.

En [otras 20 mezclas de cultivos](studies/culture-response/README.md) subió el índice en las inhibitorias a una hora y la razón VGF/SCG2 a seis horas en todas las mezclas. Se cumplieron [las seis predicciones](studies/regulator-response/PLAN.md) en las dos líneas de un experimento separado de la misma publicación. Los resultados sobre reguladores dependían de cómo se elegían las células. Las dos líneas compartían biblioteca en cada condición y hora.

[Busca cualquier gen en 301.928 comparaciones de ARN](studies/activity-screen/README.md). Pudimos contrastar 70.355 resultados entre tres experimentos. VGF y SCG2 subieron de manera consistente a las cuatro o seis horas. ATP8B1 bajó en las 19 mezclas excitatorias elegibles en uno de los experimentos. Los otros dos discrepan.

**[Consulta cualquier gen del análisis de Seattle y Chicago](studies/atlas-replication/README.md)** · Publicamos las 421.036 comparaciones por gen, clase y estadio. La bajada de VGF en VIP es más clara en Chicago que en Seattle. Al corregir por todas las comparaciones de ambos atlas, ninguna combinación de gen y clase supera la prueba de replicación.

**[Nueva comprobación en 53 donantes del Reino Unido](studies/uk-temporal/README.md)** · Publicamos seis predicciones antes de hacer los cálculos. Las seis estimaciones apuntaron en la dirección prevista y ninguna superó la corrección por pruebas múltiples. En la comparación de VGF en neuronas VIP quedaron 44 personas. El número total de núcleos recuperados ayuda a explicar a quién dejó fuera el filtro.

[![Estimaciones de ARN de VGF en cuatro clases inhibitorias de Seattle y Chicago](explorer/paper_es.png)](explorer/README.md)

## Compruébalo

Con Python 3.10 o posterior, sin instalar dependencias ni solicitar datos personales, ejecuta desde la carpeta del proyecto los siguientes comandos.

```sh
python reproduce.py
python -m unittest discover -s tests -v
```

La [comprobación](reproduce.py) verifica las huellas de las tablas y recalcula ajustes estadísticos, cambios relativos, probabilidades de permutación y cambios del error de predicción. Para repetir los modelos por persona hay que partir de las [fuentes originales](docs/SOURCES.md) y respetar sus condiciones.

## Reproduce los cultivos desde las fuentes

```sh
python cultures.py --download
```

[El programa](cultures.py) descarga [seis archivos de GEO](evidence/geo.tsv) de unos 12 MB en total. Vuelve a calcular los diez contrastes, examina 21.039 genes comunes a los dos estudios y comprueba la dirección y el puesto de los 200 genes del índice. Funciona con la biblioteca estándar de Python. Una vez descargados los datos, basta con `python cultures.py`.

## Repite el análisis de Seattle

[El análisis de SEA-AD](docs/SEATTLE.md) permite recalcular desde las fuentes los ocho contrastes moleculares y los ocho de memoria con sus predicciones. Requiere unos 1,31 GB y librerías adicionales.

Una [comprobación posterior](evidence/selection.tsv) explica parte de la fragilidad del resultado. En las mismas personas, al retirar el ajuste por volumen cerebral la asociación del temporal medio apenas cambia en Pvalb y aumenta en Sst. Al incluir cinco personas más sin datos completos de resonancia, ambas asociaciones se debilitan. En Sst, la reducción del error de predicción baja del 9,66 % al 0,61 % con el mismo modelo sin resonancia. Esta comparación no permite saber por qué faltan esas mediciones.

## Experimentos de memoria simulada

[El simulador y sus tablas](studies/synthetic-memory/R8_GPU_LEEME.md) permiten comprobar que una red puede guardar una asociación aunque deje de mostrar actividad. Una misma respuesta también puede repetirse por un sesgo de la red. Estas pruebas sirven para evaluar métodos. No representan a una persona ni permiten estimar el efecto de un tratamiento.

[Comprueba qué pasa cuando entran en conflicto dos pistas](studies/memory-tradeoff/README.md). En 5.120 decisiones simuladas el cambio que facilitó actualizar una respuesta dificultó conservarla ante la ambigüedad. Al comparar dos equipos los aciertos dobles solo diferían en uno, aunque cambiaron 125 decisiones individuales.

## Qué hemos probado ya

El [archivo de investigación](archive/README.md) contiene **638 notas, 1.196 programas y 122 tablas seleccionadas** organizados en 28 grupos. Incluye hipótesis descartadas, resultados negativos y planes pendientes. Puedes empezar por el [sesgo al contar las células supervivientes](archive/topics/resistencia19.md), [la evidencia genética y de tejido](archive/topics/R84.md) o [los controles del índice de actividad](archive/topics/R90.md). Algunos programas necesitan datos intermedios o módulos externos. Ejecuta `python verify_archive.py` para comprobar la integridad del archivo sin ejecutar el código histórico.

## Cómo ayudar

Nos interesa repetir el resultado en otra cohorte, investigar el efecto de la calidad del tejido y encontrar series públicas con medidas funcionales antes, durante y después de un estímulo. También necesitamos que se publiquen las réplicas que fallen. Puedes escribir en español o en inglés en [las tareas abiertas](https://github.com/ratonxi/hacking-alzheimers/issues).

**No compartas historiales clínicos, datos individuales ni credenciales.** El código original tiene [licencia MIT](LICENSE). Las fuentes externas conservan sus condiciones de acceso y uso.
