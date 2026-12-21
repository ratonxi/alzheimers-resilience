[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Qué se reproduce al comparar los genes por parejas cerca de los ovillos

**Cuaderno de resiliencia neuronal · 20 de diciembre de 2026 · Segunda entrega para auditar el análisis de ovillos**

En tres series de tejido humano, tres cocientes de ARN disminuyen en 27 de 28 comparaciones dentro de una misma persona. El resultado se conserva al volver a clasificar los somas sin proporcionar al clasificador ninguno de los cinco genes implicados. Se trata de una búsqueda exploratoria. Estos datos no permiten afirmar que alguna molécula sea un tratamiento ni que restaurar un cociente recupere una conexión.

## Por qué cambiamos el análisis

El equipo que ejecutó el primer paquete reprodujo la comparación de cada gen con la matriz de expresión depositada. En ella RSRP1 bajaba y LONP1 subía en 27 comparaciones de 28. Al volver a las intensidades originales de las sondas de la corteza entorrinal y probar tres cálculos adicionales, los recuentos de cada gen por separado pasan a 24–25 y 24–26 respectivamente en la selección amplia de somas frontales. El descenso de **RSRP1 respecto a LONP1** resiste las cuatro formas de resumir esas mismas muestras. La primera distribución queda archivada sin cambios.

Aquí partimos de las mismas tres series, incorporamos los archivos CEL y consideramos las 147.584.790 parejas de 17.181 genes. Solo 16.701.310 parejas tienen ambos genes detectados en los dos lados de las 28 comparaciones en todas las variantes principales. Cada persona aporta un signo por pareja. Pedimos que el cociente disminuya en todos los análisis de la muestra de esa persona. El orden de los dos genes se puede invertir al evaluar ambas direcciones.

| Cociente | Frontal BA9 | Entorrinal II | Temporal superior | Descenso superior al 1 % | Superior al 5 % | Superior al 10 % |
|---|---:|---:|---:|---:|---:|---:|
| CAP2 / DDIT3 | 8/8 | 10/10 | 9/10 | 27 | 24 | 20 |
| FBXW7 / DDIT3 | 8/8 | 9/10 | 10/10 | 26 | 25 | 22 |
| RSRP1 / LONP1 | 8/8 | 10/10 | 9/10 | 26 | 24 | 24 |

**El tamaño importa.** Para RSRP1/LONP1 el descenso número 27, ordenado de mayor a menor, es del 0,69 %. Para FBXW7/DDIT3 es del 0,23 % y para CAP2/DDIT3 es del 2,36 %. En BA9 aumenta CAP2 en la preparación amplia y sube DDIT3 mucho más. Una disminución de CAP2/DDIT3 no demuestra que falte CAP2. También hay cambios junto a las placas, de modo que está abierta la especificidad para tau.

## Cuánto depende de las etiquetas

Las dos lecturas principales del frontal son el conjunto que pasa calidad y su subconjunto clasificado con alta confianza como excitadoras de capas 2 y 3. De los cinco genes, los clasificadores usaron solo FBXW7, en cuatro de los siete modelos. Al ocultar los cinco cambian de clase 644 de 34.904 somas de los casos, independientemente de la confianza. El número de excitadoras de alta confianza pasa de 874 a 878 en AT8 y de 523 a 525 en MAP2. Las dos poblaciones se solapan y esta comprobación no aporta nuevos donantes.

| Opción de análisis | Genes | Parejas con todos los datos | Parejas con ≥27 | Parejas con 28 | Intercambios con alguna pareja ≥27 |
|---|---:|---:|---:|---:|---:|
| Ambas selecciones frontales | 17.181 | 16.701.310 | 3 | 0 | 196.590 |
| Ocultar los cinco genes en la clasificación | 17.181 | 16.128.360 | 3 | 0 | 198.524 |
| Exigir ambas clasificaciones y la selección amplia | 17.181 | 15.913.261 | 3 | 0 | 149.732 |
| Excluir del barrido todos los genes del clasificador identificados por símbolo o identificador | 16.439 | 15.265.575 | 2 | 0 | 180.680 |
| Solo la preparación amplia de BA9 | 17.181 | 68.287.141 | 30 | 2 | 8.276.130 |

Las primeras tres filas dan los mismos cocientes. La cuarta excluye FBXW7 por construcción y mantiene los otros dos. En la última destacan **TRMT11/COPS8** y **KIFC2/FLRT1** en las 28 comparaciones, con descensos mínimos del 0,45 % y 0,18 %. En el subconjunto de excitadoras de alta confianza, TRMT11/COPS8 baja en 5 de 7 personas medibles en BA9. KIFC2/FLRT1 baja en las dos medibles y faltan seis. Esta escasez impide verificar su comportamiento dentro de esa clase. En otra clasificación o región podrían destacar otras parejas.

## Cuánto depende de elegir el método

Se invierten en bloque las etiquetas de las dos muestras de cada persona, de manera idéntica para todos los genes y todos los procesamientos. Hay 268.435.456 orientaciones posibles. Se usa una hipótesis nula global de simetría bajo esos cambios. Las preparaciones no se asignaron al azar y las diferencias de muestreo pueden romper esa simetría. En particular, una señal de composición o de procesamiento puede ser reproducible sin constituir un mecanismo de tau.

- En la opción principal sin pseudocuenta, 196.590 intercambios, un 0,0732 %, logran alguna pareja con 27 o más coincidencias. Dos algoritmos coinciden para cada una de las 268.435.456 orientaciones, tanto en el corte 27 como en 28.
- Se consideran siete opciones de procesamiento y dos mínimos de coincidencia. Se añaden 25 combinaciones de cinco márgenes de cambio y cinco mínimos de coincidencia en genes con cobertura completa. La tabla `union_39.tsv` contabiliza la unión de los sucesos con una fracción nula igual o menor a la de cada opción. El primer resultado observado al ordenar por esa fracción corresponde al descenso superior al 1 % en al menos 27 comparaciones. Se cumple en 91.894 intercambios antes de considerar las demás opciones, y en 140.232 al permitir las 39 opciones con ese criterio de extremidad, un 0,0522 %. Para el corte de 27 sin margen del análisis principal, la unión da 293.446, un 0,1093 %.
- Ninguna fracción estima la probabilidad de que un cociente concreto sea causal. Se ha estudiado si hay **alguna pareja** tan consistente en el conjunto. La búsqueda de las series, las ideas y las elecciones de las revisiones anteriores quedan fuera de esta corrección. La alternativa más útil es una validación con preparaciones y personas nuevas.

## Fuentes y alcance

- [GSE129308](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE129308) y [artículo](https://pmc.ncbi.nlm.nih.gov/articles/PMC9509477/). Dentro de ocho casos, comparar somas de la preparación AT8 con la de MAP2. Cada soma entra si hay al menos 1.000 lecturas, al menos 500 genes y menos de un 5 % de cuentas mitocondriales. Se repite en excitadoras de capas 2 y 3 usando una clasificación de ARN entrenada en datos del proyecto [SEA-AD](https://brain-map.org/consortia/sea-ad/our-data), con al menos cinco votos concordantes de siete, confianza media de la clase elegida de al menos 0,90 y al menos diez predictores detectados por modelo. Las etiquetas son estimadas. Esta comparación no se puede atribuir a interneuronas Sst.
- [GSE4757](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE4757) y [GPL570](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL570). Diez pares de muestras con neuronas seleccionadas por láser en corteza entorrinal. El [artículo](https://pmc.ncbi.nlm.nih.gov/articles/PMC2259291/) y la descripción de las plataformas en el depósito no encajan del todo. Aquí se procesan exactamente los diez pares del depósito. La matriz publicada usa normalización por cuantiles del logaritmo. A partir de CEL se usan intensidades de coincidencia perfecta, con cuantiles, con estimación aproximada del fondo y cuantiles, o sin cuantiles con centrado. Se resumen por medianas iterativas y se agregan por mediana los conjuntos de sondas de símbolo único. Las cuatro versiones usan los mismos chips.
- [GSE226901](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE226901). Diez pares de tejido temporal superior de la zona con ovillo y la zona distante. Hay neuropilo y otras células. El depósito no ofrece una segunda medición de la misma neurona viva.
- [Anotación de sondas de Bioconductor](https://bioconductor.org/packages/3.24/data/annotation/src/contrib/hgu133plus2probe_2.18.0.tar.gz). Se lee el paquete de anotaciones original en memoria para identificar las coordenadas. Las secuencias comerciales y los archivos moleculares de personas no se redistribuyen.

## Cómo repetirlo

Se probó con Python 3.12.9, NumPy 2.5.5, pandas 3.1.2, SciPy 1.18.1, h5py 3.16.0 y rdata 1.1.0, en arquitectura de 64 bits. Conservar los archivos del paquete en una sola carpeta tras extraerlos. No usar Python con optimización que desactive las comprobaciones. En Windows, los comandos se ejecutan desde la carpeta extraída. 

```text
python verificar_integridad.py
python auditar_pares.py --entradas carpeta_GSE129308 carpeta_de_GEO carpeta_de_GPL570 --texto
```

Los nombres de carpetas del ejemplo representan directorios que hay que sustituir por los locales. Se buscan las fuentes por nombre y SHA-256 en todos los directorios. La opción `--texto` compara además todas las intensidades CEL con la segunda descarga en formato texto. Para obtener las fuentes públicas que falten en una carpeta nueva puede usarse la siguiente llamada.

```text
python auditar_pares.py --entradas entradas --descargar --texto
```

Las seis entradas del paquete anterior son idénticas. Los dos CEL adicionales y la anotación suman unos 288 MB con la opción de texto. La descarga comprueba los nueve archivos por huella y no busca alternativas si una publicación cambia. `fuentes.tsv` contiene las direcciones. Si rdata indica que no se conoce el constructor de las clases R AsIs y probetable, se usan los datos subyacentes del data.frame. El programa comprueba las dimensiones, las coordenadas y el emparejamiento de los 20 chips. La opción `--rapido` reproduce solo el primer barrido y omite la comparación final de las once tablas.

## Archivos de auditoría

- `auditar_pares.py` es el punto de entrada. Incluimos `auditar_ovillos.py` sin cambios como lector de las seis fuentes. El mapa de 17.181 genes es el del primer paquete. Se conserva la correspondencia previa de símbolos e identificadores. No se repite el entrenamiento de los siete modelos. Los pesos fijos solo contienen matrices de parámetros numéricos y selección de variables. Los ficheros individuales se procesan en memoria.
- `materias_pares.py` clasifica los somas, lee las intensidades y reconstruye los cuatro procesamientos. `pares_exactos.py` y `escenarios.py` enumeran pares con reducción de simetría. `segundo_pares.py` y `esfera_pares.py` llevan una cuenta por orientaciones usando bloques de bits y sin esa reducción. Cuando no puede haber 27 coincidencias por faltas o discrepancias, la primera búsqueda descarta la pareja. Se verifican 105, 70 y 210 comprobaciones pequeñas por enumeración directa.
- `resultados/componentes.tsv` muestra cambios por procesamiento y gen, con 0,5 de corrección para los genes de RNA-seq individuales y ajuste por biblioteca. Los cocientes de esa tabla exigen cuentas positivas de los dos genes y usan tasas sin pseudocuenta. `control.tsv` y `extremos.tsv` recogen la situación que menos favorece cada descenso. Un valor negativo de `piso27` significa que para cubrir 27 habría que admitir algún aumento. Los vacíos indican cobertura insuficiente. `margen_pares.tsv` contiene las 1.372 parejas con al menos 24 signos concordantes en alguna dirección en el conjunto completo de la opción principal.
- La ejecución completa guarda nuevos agregados en `recalculo`. Compara los once archivos con las referencias con tolerancias numéricas. Un entorno matemático distinto puede cambiar alguna clasificación cercana al corte. Las decisiones y sus huellas se guardan en `decisiones`. Son registros locales generados en etapas sucesivas de un análisis exploratorio.
