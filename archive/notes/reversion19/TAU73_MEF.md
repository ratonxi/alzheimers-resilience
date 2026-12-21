[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# ¿Qué neuronas faltan al comparar ráfagas?

**21 de diciembre de 2026 · Reanálisis de Meftah y colaboradores.** [Communications Biology (2026)](https://www.nature.com/articles/s42003-026-09918-y) · [Datos de las figuras](https://data.mendeley.com/datasets/dpy4jt7d7v/1) · [Tabla de estadística de los autores](https://pmc-oa-opendata.s3.amazonaws.com/PMC13195132.1/42003_2026_9918_MOESM3_ESM.xlsx) · Preguntas pendientes (`TAU73_MEF_CONSULTA.md`).

**La media de las unidades con ráfagas no permite reconstruir la población completa.** En el modelo APP/PS1 temprano, el trabajo señala una tendencia hacia ráfagas más intensas en algunas situaciones y expone la incertidumbre entre ratones y sesiones. He comprobado qué aspecto de esa tendencia es sensible a las unidades ausentes y al peso de un animal. Es un caso concreto de la selección que preocupa en nuestro estudio de las neuronas supervivientes. Aquí la selección es por disponibilidad de registros, sin información sobre muerte celular.

## 1. El dato que más condiciona la comparación

En reposo se publican 130 filas de APP/PS1 y 229 WT. Las medias de tasa de ráfagas son 0,0901 Hz y 0,0222 Hz. Las medianas son 0,00522 y 0,00336. En el primer grupo, **una unidad contribuye el 45,1 % de la suma de las tasas registradas y un ratón el 87,5 %**. Ese ratón aporta 46 de las 130 filas. En movimiento, el mismo animal aporta el 87,9 % de la suma. No se pueden sumar estas tasas para calcular cuántas ráfagas hubo en el cerebro. Faltan, entre otras cosas, duraciones comparables.

| Tasa en reposo a 5 ms, Hz | APP/PS1 | WT | Qué se ha ponderado por igual |
|---|---:|---:|---|
| Todas las observaciones publicadas | 0,0901 | 0,0222 | Cada fila |
| Medias por ratón | 0,0502 | 0,0198 | Cada ratón con datos |
| Una media por sesión y luego por ratón | 0,0432 | 0,0173 | Sesiones dentro de ratón y luego ratones |
| Sin el ratón APP/PS1 con más peso | 0,0215 | 0,0198 | Ratones, solo como diagnóstico de influencia |
| Si toda unidad ausente tuviera tasa cero | 0,0191 | 0,00688 | Ratones y denominadores condicionales del apartado 2 |

Excluir el ratón influyente no es el análisis principal. Entre los siete y ocho animales con registros en reposo, la diferencia de medias por ratón tiene p exacta de 0,332. El modelo jerárquico del artículo da p de 0,234. Para el índice de ráfagas, el contraste por animal pasa de p de 0,058 a 0,255 al equilibrar también las sesiones. Para el índice y para la tasa, las comparaciones de 5 frente a 15 ms tampoco dan evidencia convincente de que los grupos respondan de manera distinta al cambio de umbral.

Comparación por animal y sesión (`tau73_meftah_animales.tsv`) · Medianas y extremos (`tau73_meftah_celulas.tsv`) · Peso de los animales (`tau73_meftah_extremos.tsv`) · Cobertura (`tau73_meftah_soporte.tsv`) · Contraste de umbrales (`tau73_meftah_compara.tsv`).

## 2. Un límite que se puede comprobar sin saber qué célula es cuál

Los autores identifican 948 unidades piramidales putativas. Una ráfaga compleja exige al menos tres espigas con intervalos inferiores a 5 ms. El índice cuenta la fracción de espigas incluidas en ráfagas y la tasa divide los eventos por tiempo. Los umbrales de 10 y 15 ms proceden de S5. Estos índices y criterios difieren de los de [Harris](TAU73_HARRIS.md).

| Umbral | Filas en reposo | Filas en movimiento | APP/PS1 y WT, medias del índice en reposo por ratón con datos | p exacta |
|---|---:|---:|---:|---:|
| 5 ms | 359 | 314 | 4,28 % y 2,09 % | 0,058 |
| 10 ms | 636 | 556 | 5,95 % y 4,52 % | 0,144 |
| 15 ms | 715 | 634 | 7,32 % y 5,98 % | 0,225 |

Todos los índices y tasas son positivos. En las 55 combinaciones de ratón y sesión presentes en el conjunto ampliado, dentro de cada estado, el número de filas nunca disminuye al relajar el criterio. También es posible emparejar los índices sin que ninguno tenga que bajar. Esta condición necesaria no identifica correspondencias reales. Al ampliar el umbral, dos ráfagas podrían quedar agrupadas.

**Prueba de los denominadores.**

1. Supuse que las tres proporciones de 6F se redondearon al cuarto decimal y que los números de unidades de los 16 ratones suman 948. Para cada denominador de 1 a 948 comprobé si existen tres recuentos enteros que sumen el denominador y reproduzcan las tres proporciones dentro de 0,00005. Hay 2.415 soluciones conjuntas.
2. Al exigir que cada ratón pueda alojar todas sus filas de 7 en cada estado quedan 355 soluciones. Para cada una, la proporción de unidades presentes al menos una vez no puede superar la suma de las filas de reposo y movimiento dividida por el denominador, limitada a 1. Es el caso más favorable para una unión grande, incluso si apenas hubiese solapamiento. Al promediar primero por ratón y maximizar por separado en cada grupo, los techos son **73,10 % y 76,60 %**. Los porcentajes de células con ráfagas del texto son 78,4 % y 77,7 %. En ninguna de las 355 asignaciones alcanza la unión esos porcentajes.
3. Al exigir también capacidad para los registros de S5 queda una sola distribución compatible, con 364 unidades APP/PS1 y 584 WT. La misma se obtiene usando como mínimos los que exigen las barras de 6D. Las cotas superiores de unión pasan a 68,06 % y 68,60 %. Las dos enumeraciones se han hecho además con otro lector, aritmética entera para las proporciones, fracciones exactas para los techos y programación dinámica.
4. Podemos prescindir de 948 y 6F si suponemos que las sesiones se suman sin fusionar registros entre días. En cada sesión, el máximo de los recuentos publicados impone una capacidad mínima. El mayor cociente de unión compatible se obtiene con capacidad igual al mayor de ese mínimo y la suma de filas a 5 ms de los dos estados. Con menos capacidad hay solapamiento obligatorio y con más crece el denominador. Promediando por ratón, los máximos son 78,04 % y 75,76 %. La diferencia del primer grupo es pequeña e interesa verificar especialmente la definición.

**Conclusión del límite.** Los porcentajes publicados podrían abarcar todo el registro, periodos fuera de los dos estados, otra definición de célula con ráfagas o una población con filtros distintos. La cota impide identificar sin más los tres conjuntos. No indica que el porcentaje del artículo sea erróneo. Una unidad ausente no se puede clasificar de oficio como silenciosa.

Si se asigna cero hipotéticamente a todas las filas faltantes usando la distribución condicional de S5, a 5 ms las medias de cobertura por animal en reposo son 36,80 % y 36,84 %. Las medias del índice quedarían en **1,50 % y 0,81 %**, p de 0,145. La diferencia procede casi enteramente del valor medido entre los incluidos bajo esa hipótesis. Si las unidades ausentes de los controles tuviesen un índice medio del 1,10 % y las ausentes APP/PS1 cero, desaparecería la diferencia. En las 355 asignaciones menos restrictivas y con todos los ausentes a cero, permanece el signo de la diferencia en reposo. Hay tanto incertidumbre de muestreo como incertidumbre sobre qué se mide.

Combinatoria y verificaciones (`tau73_meftah_pisos.tsv`) · Segunda enumeración (`tau73_meftah_entera.tsv`) · Cotas de la unión (`tau73_meftah_union.tsv`) · Compatibilidad por sesión (`tau73_meftah_conjuntos.tsv`) · Supuestos sobre ausentes (`tau73_meftah_ausentes.tsv`) · Resultados por umbral (`tau73_meftah_umbral.tsv`) · Descomposición (`tau73_meftah_partes.tsv`).

## 3. Qué dice esto de la inhibición y de las células SST

En 6G el porcentaje de interneuronas putativas de disparo rápido en la banda de 25 a 40 Hz cae de 14,77 % en WT a 4,58 % en APP/PS1. La diferencia es de −10,19 puntos, intervalo de remuestreo por animal de −15,56 a −4,73. En las 11.440 asignaciones de 7 frente a 9 animales, p de 0,0054 y 0,0325 con Holm sobre seis proporciones de 6F y 6G. Es un cambio de **distribución de frecuencias en esa clasificación**. Las tres proporciones equivalentes de las piramidales, por debajo de 1, entre 1 y 5 y por encima de 5 Hz, no muestran una diferencia clara. El archivo no proporciona aquí la frecuencia sin agrupar de todas las unidades.

¿Los ratones con menos unidades de esa banda presentan las ráfagas más fuertes? Al retirar la media de cada genotipo, la correlación con el índice observado en reposo a 5 ms es +0,048 entre los 15 ratones con datos. La p por permutación dentro de genotipo es de 0,871. Si todas las ausencias fuesen ceros y usáramos los denominadores condicionales, r sería −0,285, con p de 0,276. Ninguno de los 30 contrastes del análisis por estado y umbral supera la corrección por multiplicidad. La muestra deja margen para asociaciones que no se vean.

* En la figura 1, bajo anestesia, primero promedié las neuronas por ratón. La frecuencia de corrientes inhibitorias espontáneas en las células piramidales es 2,65 frente a 4,41, en 13 y 15 animales. La p estimada por 49.999 permutaciones con corrección de una unidad es 0,038 y sube a 0,305 al considerar los ocho contrastes de medias. La frecuencia de corrientes excitadoras es 10,25 y 10,46. Estas mediciones no separan la entrada procedente de células PV de la de células SST.
* En las hojas de anatomía de animales de cuatro a cinco meses, con cuatro animales por grupo, la densidad de células SST positivas es un 19,2 % mayor en el grupo APP/PS1, la de PV un 12,7 % menor y la de sinapsis inhibitorias de S8 un 6,3 % menor. Las p exactas son 0,17, 0,37 y 0,86. Estos datos no establecen conservación, pérdida, aumento o normalidad funcional. Se emplean comparaciones relativas porque no se han certificado las unidades físicas absolutas. Las claves de las ocho muestras de SST y S8 coinciden. En la tabla de PV coinciden siete. En las de registro despierto, corrientes y anatomía **no hay claves comunes** que permitan emparejar estos fenotipos.
* S10 se limita a una clasificación tentativa de células en cesta positivas para PV. Dos de los 16 animales no tienen valores. Las 55 columnas pobladas llevan rótulos de 5 a 59, con el rótulo 60 vacío. Tratar las distribuciones como proporciones exactas de las mismas 40 células mencionadas en métodos exigiría al menos 52 en la sesión completa. En 6E y 6G, combinar los mínimos impuestos por barras y tres categorías exigiría al menos 311 frente a 264. La interpretación de los bordes de intervalos cambia el resultado. No he inferido denominadores para estas neuronas. En 6D, el supuesto adicional de omitir la cola superior y renormalizar las barras sería compatible con 14 de 16 distribuciones. Para las dos restantes falta una explicación.

## 4. Control de versiones y alcance

La segunda lectura, con OpenPyXL, reproduce las 28 medias y errores estándar por grupo, variable, umbral y estado de las tablas estadísticas de 7 y S5 con el redondeo de cuatro decimales. Para la tasa APP/PS1 en reposo a 5 ms el error estándar es **0,0426 Hz**, coincidente con la tabla de estadística de los autores. En el cuerpo del artículo figura 0,003 Hz. Para WT en movimiento a 5 ms el error estándar del intervalo entre espigas es 0,0316 ms frente a 0,003 ms en el texto. Las pruebas sin agrupación por ratón sirven como cotejo. El contraste bilateral de rangos de la tasa en reposo da 0,01354 en vez de 0,0183. Redondear de seis a quince decimales no cambia ese cálculo. Mantengo como referencia la prueba jerárquica de los autores.

En S8 se reconstruyen las tres medias de densidad de cada animal con las tres secciones disponibles. Las correspondientes medias por grupo no coinciden con las que muestra la tabla estadística para esos tres marcadores. Por ejemplo, la media global de ocho densidades de VGAT es 2,8002 × 10⁸, frente a la semisuma de las dos medias estadísticas de 2,8148 × 10⁸. Dejo abierta la posibilidad de otra selección, versión o edad. Las comparaciones de S7 y S8 de aquí se circunscriben al libro público. Las distinciones metodológicas importan más que las diferencias numéricas para la pregunta clínica.

Proporciones y corrientes (`tau73_meftah_animales.tsv`) · Asociaciones con la banda intermedia (`tau73_meftah_inhibicion.tsv`) · Histología (`tau73_meftah_marcadores.tsv`) · Cruce de claves (`tau73_meftah_claves.tsv`) · Barras (`tau73_meftah_barras.tsv`) · Límites (`tau73_meftah_histo.tsv`) · Compatibilidad (`tau73_meftah_compatibilidad.tsv`) · Cola superior (`tau73_meftah_cola.tsv`) · Segunda lectura (`tau73_meftah_segundo.tsv`) · Sensibilidad de rangos (`tau73_meftah_rangos.tsv`).

**Decisiones previas y posteriores.** [Alcance](TAU73_CONTEXTOS.md) · [Denominadores](TAU73_DENOMINADOR.md) · [Extensión con S5](TAU73_UMBRAL.md). Las cotas de unión fueron una comprobación posterior al observar que los porcentajes se referían a poblaciones posiblemente distintas. Los archivos de resultados contienen estadísticas elaboradas para este análisis. El material original está en el [repositorio de sus autores](https://data.mendeley.com/datasets/dpy4jt7d7v/1).
