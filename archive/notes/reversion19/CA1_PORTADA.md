[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Cuando una neurona parece reaparecer

**Reanálisis del hipocampo en ratones · 20 de diciembre de 2026**

La actividad registrada depende de cuánto dure la observación. En el campo abierto, 227 de 236 etiquetas que parecían incorporarse el tercer día ya habían registrado eventos al alargar la observación del primer día. Se puede recuperar algo de información sobre la posición desde la actividad de la población. La contribución adicional de las etiquetas inicialmente sin eventos es pequeña e incierta. Son preguntas distintas.

Abra `Neuronas_CA1_20261220.html`, sin conexión, para explorar los 21 animales del campo abierto. Elija una población, alargue la observación, cambie la posición de las ventanas y compare las ganancias de lectura por ratón.

## Fuente y alcance

Plusnin V, Rogozhnikova O, Sotskov V, Pospelov N, Ivanova A, Savelev N, Toropova K, Ivashkina O y Anokhin K (2026). [Hippocampal CA1 one-photon calcium imaging and pose-tracked behavior in wild-type and 5xFAD mice across four behavioral paradigms](https://doi.org/10.48324/dandi.002047/0.261106.0903), versión 0.261106.0903. DANDI Archive, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Las selecciones de ventanas, cálculos, tablas y visualización de este paquete son derivados nuevos del conjunto anterior. Los autores del depósito no han avalado este análisis.

El inventario abarca 201 archivos NWB, 47 animales y cuatro tareas. La comparación principal usa 63 sesiones en campo abierto y los 4.903 componentes admitidos los tres días. Ocho de los 21 ratones pertenecen al modelo 5xFAD. La unidad experimental es el animal. No se cuenta una célula por cada repetición de la tarea. Los eventos son inferencias de señales de calcio ya procesadas por el estudio original. La continuidad de la etiqueta, la calidad de la segmentación y la cobertura del comportamiento limitan la inferencia. Las etiquetas que nunca fueron extraídas del vídeo quedan fuera del análisis.

Los resultados se refieren a actividad observada y a lectura de posición en ratones. No estiman un efecto del tratamiento en personas, una memoria recuperada ni el número de neuronas recuperables en el alzhéimer.

## Comprobaciones

* `python ca1_rehacer.py --only-check` utiliza solo la biblioteca estándar de Python y las tablas distribuidas. Comprueba los extremos por programación dinámica y los controles por enumeración. Este paso no vuelve a extraer los eventos.
* `python ca1_web.py` reconstruye la página desde `tablas/` con NumPy y pandas.
* Para partir de los datos públicos, use primero `python ca1_rehacer.py --download`. La descarga requiere aproximadamente 14,85 GB más espacio de trabajo. El uso de `--only-counts` limita el cálculo a recuentos y cotas. Si ya tiene los NWB y los metadatos de esta versión en `datos/dandi47/`, omita `--download`. El inventario `origen.tsv` contiene las direcciones, los tamaños y las huellas SHA-256 de los NWB.
* Tras el cálculo completo ejecute `python ca1_aparicion.py` para añadir las tres tablas de detección. Las salidas se generan en `res/`. Compare sus nombres y valores con `tablas/`. En una segunda ejecución completa en el equipo de trabajo, 92 de las 96 tablas fueron idénticas byte a byte. En las otras cuatro, todas sobre el aporte al lector, la diferencia numérica máxima fue inferior a 1,1 × 10⁻¹⁰.
* Entorno de comprobación de los cálculos completos en Windows con Python 3.12.9, NumPy 2.5.5, pandas 3.1.2, SciPy 1.18.1, h5py 3.16.0 y requests 2.34.2. Ejecute sin la opción de optimización `-O` para mantener las aserciones. Los archivos `decisiones/` describen la secuencia de hipótesis y controles internos. Los hashes permiten cotejar los archivos. No certifican registro externo previo.

## Pistas para revisar los resultados

* `ca1_aparicion.tsv`, `ca1_primera_deteccion.tsv` y `ca1_actividad_larga.tsv` contienen recuentos por inicio, detecciones y cobertura de sesiones. Los inicios comunes tienen resolución de un segundo. En las cotas se recorren todos los cambios de estado.
* `ca1_ct_OF_grupos.tsv` contiene las cotas por grupo. El lector `ca1_testigos.py` verifica los intervalos extremos desde los archivos originales. Las sensibilidades a los enlaces en otras tareas son parte esencial de la interpretación.
* `ca1_precision.tsv` y `ca1_aporte.tsv` permiten revisar los resultados por ratón. `par=13` indica el contraste del primer día con el tercero. `actual` representa el lector reajustado, evaluado en bloques del tercer día no usados para entrenarlo. `comun` usa los pesos neuronales anteriores con una referencia de movimiento del tercer día.

Los apartados siguientes conservan la numeración del cuaderno completo. Los mínimos seguidos de recuperación del apartado 109 se definieron en el estudio de fluctuaciones de tres días. Constituyen un análisis distinto de la primera detección.
