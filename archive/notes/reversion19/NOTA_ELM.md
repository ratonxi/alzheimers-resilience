[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Proteínas en terminaciones nerviosas y material insoluble

**Qué puede cambiar una interpretación.** Una proteína puede aparecer en las dos fracciones en proporciones distintas por su localización o por las células presentes en la muestra. También afectan la extracción, el tipo de fracción y la escala de medida. Antes de hablar de redistribución, probamos cuáles de las direcciones resisten cambios de cálculo. La observación de mayor interés se concentra en proteínas de la mitocondria.

Esta es una relectura independiente de [Elmkvist y colaboradores, 2026](https://doi.org/10.1021/acs.jproteome.5c01160). El artículo ya describe alteraciones en proteínas mitocondriales y sinápticas. Los recuentos de sensibilidad y las comprobaciones de las hojas se han hecho aquí. Fecha de comprobación, 20 de diciembre de 2026.

## Cómo verificar

Descargar [el suplemento público](https://doi.org/10.1021/acs.jproteome.5c01160.s002) o [el mismo ZIP en Figshare](https://ndownloader.figshare.com/files/66403092). Con Python, NumPy, pandas y python-calamine, usar en la carpeta descomprimida, en este orden

```text
python auditar_elmkvist.py pr5c01160_si_002.zip --output auditoria_local.json
python auditar_elm_perfil.py pr5c01160_si_002.zip --output claves_local.tsv
```

El primer programa comprueba las intensidades y la selección por umbral de las cuatro tablas. El segundo reconstruye las listas mediante el borrado efectivo de cada columna, independiente de las fórmulas abreviadas de nuestro análisis principal. Se entregan los resultados esperados para comparar. Las demás tablas son cálculos adicionales del proyecto, fuera del alcance de los dos verificadores. No se distribuye tejido, intensidades individuales ni identificadores personales.

## Qué encontramos en el suplemento

| Hoja | Control y alzhéimer | Estimador observado | Filas | Cambios de signo al cambiar de estimador | Cruces de umbral de magnitud |
|---|---|---|---:|---:|---:|
| S2 · insoluble | 5 y 5 | Geométrico | 4.325 | 121 | 59 |
| S5 · sinaptosomas | 5 y 6 | Geométrico | 3.786 | 32 | 97 |
| S3 · insoluble | 10 y 10 | Aritmético | 3.161 | 434 | 633 |
| S6 · sinaptosomas | 9 y 10 | Aritmético | 2.817 | 230 | 268 |

El estimador geométrico resta la media de log₂ de los controles de la de los casos. El aritmético vuelve a la intensidad original antes de promediar y calcula después el log₂ del cociente de medias. Ambos tienen sentido para preguntas distintas. Las 14.088 cifras numéricas de cambio se reproducen con error absoluto inferior a 0,00000015. Las cuatro listas B coinciden con las que resultan de las columnas A con FDR < 0,05 y magnitud > 0,3785. El último recuento de la tabla solo comprueba la magnitud.

S5 registra dos columnas con el mismo rótulo 131N AD. Difieren en 3.784 de las 3.786 filas. Se mantuvieron como dos columnas por posición. Repetir ambos rótulos al seleccionar por texto duplica las dos columnas en pandas y cambia 88 signos. Es un riesgo al reutilizar datos. No hay prueba de que los autores lo hicieran. En la columna del cambio de SNAP25 (P60880) figura `tx1a`. El valor reconstruido es +0,239865 log₂ y queda por debajo del umbral. Las decisiones en las listas B son compatibles con esta lectura.

## Cuatro contrastes para cada proteína

Entre las cuatro tablas hay 1.819 accesiones canónicas sin ambigüedad. Para la misma proteína exigimos signos opuestos entre el cambio en sinaptosomas y el del insoluble, repetidos en las dos etapas. El criterio estricto pide que se mantengan con la media en ambas escalas, con la mediana y al retirar cualquier columna individual en cada tabla.

| Patrón en alzhéimer | Inicial | Estricto | Estricto tras centrar | Ambos estrictos |
|---|---:|---:|---:|---:|
| Más en sinaptosomas y menos en insoluble | 378 | 164 | 73 | 67 |
| Menos en sinaptosomas y más en insoluble | 96 | 19 | 85 | 18 |

Centrar significa restar en cada muestra la mediana de las mismas 1.819 proteínas. En S5 esa mediana es, en promedio, 0,281 unidades de log₂ mayor entre los casos. Por tanto, importa mucho de qué referencia se parta. EEF1A2 deja de cumplir el criterio al centrar.

De las 19 del segundo grupo estricto, 17 tienen etiqueta mitocondrial de UniProt y 14 de Human Protein Atlas. Dieciséis de esas 17 tienen el mismo patrón estricto tras centrar. La comparación con el fondo de proteínas que tienen anotación se detalla en `elm_categoria.tsv`. Son proteínas correlacionadas. Los enriquecimientos describen la composición de una lista seleccionada. No identifican una causa ni se pueden leer como ensayos independientes.

Para exigir evidencia simultánea en las cuatro hojas se tomó la mayor p unilateral por sentido, el mejor de los dos sentidos corregido por dos y después BH entre accesiones. La menor p sin BH fue 0,0549 con Welch. Ninguna proteína supera el umbral conjunto. Emparejando solo condicionalmente las columnas con código coincidente en la fase de validación tampoco se confirma una interacción después de multiplicidad. El emparejamiento requeriría confirmación del estudio. Los efectos de fracción no miden movimiento de proteínas ni la posibilidad de restablecer una conexión neuronal.

Los símbolos `dos` y `dos_centro` indican los dos criterios estrictos en la tabla de pesos. El valor +1 corresponde al primer patrón y −1 al segundo. `ambos` exige el mismo valor en los dos. La proyección `continua` promedia las dos diferencias entre fracciones, cada una estandarizada entre proteínas.
