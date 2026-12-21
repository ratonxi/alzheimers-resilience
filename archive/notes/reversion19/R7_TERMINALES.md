[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Qué queda de la hipótesis al identificar bien las fracciones

**Revisión del 20 de diciembre de 2026.** La Ronda 7 atribuye los dos valores t de VGF y RPH3A a terminales nerviosas. La clasificación del programa, línea 662 (`round7_granin_dcv_vs_ssv_dissection.py`), se equivoca con S2 y S6. **Aun así, hay una comparación interesante en las dos fracciones correctas.** Con alzhéimer hay alrededor de un tercio menos de VGF respecto a las otras dos graninas. RPH3A también es menos abundante respecto al conjunto de cinco proteínas sinápticas. Cuánto material queda y cuánto se libera son preguntas diferentes.

## 1. De dónde vienen los números

El [artículo de Elmkvist y colaboradores](https://pubs.acs.org/doi/10.1021/acs.jproteome.5c01160) y su [suplemento de tablas](https://doi.org/10.1021/acs.jproteome.5c01160.s002) permiten rehacer la comparación por posición de muestra y por accesión de proteína. O15240 es VGF y Q9Y2J0 es RPH3A. En S6 varios nombres de gen están vacíos. Es importante recuperar las filas también por accesión.

| Tabla y material | Columnas control / alzhéimer | VGF · t y p | RPH3A · t y p |
|---|---:|---:|---:|
| S2 · insoluble | 5 / 5 | −3,52 · 0,0126 | −3,10 · 0,0255 |
| S3 · insoluble | 10 / 10 | −1,58 · 0,136 | −2,16 · 0,0448 |
| S5 · sinaptosomas F4 | 5 / 6 | −1,26 · 0,250 | −0,46 · 0,658 |
| S6 · sinaptosomas F3 | 9 / 10 | −2,86 · 0,0113 | −1,44 · 0,177 |

Prueba bilateral de Welch sobre log₂ de intensidad. Las cifras de S2 reproducen las que cita el equipo. Las pruebas de los autores usan métodos distintos. En S6 los valores q publicados de VGF y RPH3A son 0,00012 y 0,0240. El cambio publicado de RPH3A de −0,296 en log₂ no alcanza el umbral adicional de magnitud 0,3785 de la tabla B. La [primera auditoría](NOTA_ELM.md) explica por qué las medidas de cambio del artículo para S5 y S6 emplean dos formas de promediar, y por qué las dos columnas 131N AD de S5 se conservan una vez cada una. En ninguna etapa se han contado las dos fracciones como dos conjuntos de personas independientes.

## 2. Lo que cambia al comparar dentro de la misma muestra

Calculo la razón de cada proteína respecto a la media geométrica de las de referencia en cada muestra. Después comparo esas razones entre alzhéimer y controles en escala log₂. Los porcentajes son 100 × (2 elevado a la diferencia menos 1). «Rápidas» designa el conjunto SYP, SYN1, SYT1, SNAP25 y STXBP1, que también puede participar en otras funciones.

| Comparación | S5 · cambio e IC 95 % | S6 · cambio e IC 95 % | p exacta S5 / S6 |
|---|---:|---:|---:|
| VGF / (SCG2, SCG3) | **−34,8 % [−47,8, −18,6]** | **−34,8 % [−51,8, −11,7]** | 0,0022 / 0,0084 |
| VGF / rápidas | −33,8 % [−48,8, −14,5] | −36,4 % [−57,1, −5,6] | 0,0043 / 0,0280 |
| RPH3A / rápidas | −26,2 % [−43,2, −4,2] | −29,5 % [−48,5, −3,6] | 0,0368 / 0,0333 |
| RAB3B / rápidas | −19,7 % [−43,3, +13,7] | −19,9 % [−32,4, −5,1] | 0,1861 / 0,0142 |
| (SCG2, SCG3) / rápidas | +1,5 % | −2,5 % | 0,916 / 0,815 |
| VGF / RPH3A | −10,3 % | −9,8 % | 0,299 / 0,618 |

Intervalos de Welch, sin corrección múltiple. La columna p es bilateral por permutación completa de las 462 y 92.378 asignaciones de grupo, bajo intercambiabilidad. No garantiza comparabilidad clínica. Hay muchas comparaciones y ya habíamos visto otras versiones de estos datos. Los índices V y S de la [investigación de graninas](R6_NOTA_GRANULOS.md) preceden a esta pregunta. El [plan de sensibilidad](R7_PLAN_ELM_EXT.md) se escribió después de ver las primeras magnitudes. Las coincidencias al decimal ocultan diferencias pequeñas.

* Al retirar una columna cada vez, VGF respecto a SCG2 y SCG3 queda entre −38,7 y −30,7 % en S5 y entre −39,0 y −30,1 % en S6. RPH3A frente a las cinco referencias queda entre −30,6 y −22,3 % y entre −34,2 y −25,3 %.
* Usando como referencia cada una de las cinco proteínas, SCG2 o SCG3 por separado, los 42 cambios de VGF, RPH3A y RAB3B son negativos. Esas comparaciones comparten muestras y proteínas. La magnitud del descenso de VGF respecto a las cinco referencias ocupa el lugar 502 de 3.786 en S5 y 185 de 2.779 en S6, empezando por la mayor caída. Hay muchas otras proteínas con un descenso más grande.
* Para descartar correlaciones creadas por compartir el denominador, comparo VGF / (SCG2, SCG3) con RPH3A / rápidas. Tras descontar la diferencia entre diagnósticos, r es 0,50 y 0,31. En S6 la correlación de rangos de los residuos baja a 0,15. Hay poca precisión para inferir que ambos procesos cambien juntos en cada persona.

En [Podvin y colaboradores](https://pmc.ncbi.nlm.nih.gov/articles/PMC9264367/) la comparación de fragmentos endógenos VGF respecto a las dos secretograninas fue −52,8 % en nuestro cálculo por persona, cuatro frente a cuatro, p exacta 2/70 y p ajustada de Holm 0,771. El valor absoluto de VGF y su valor frente a otras proteínas responden a preguntas distintas. Los fragmentos ya presentes en un cerebro tras la muerte también dependen de la degradación. Una concentración alta alrededor de la placa tampoco establece secuestro o el lugar de procedencia.

## 3. El signo de RPH3A se tiene que medir

El modelo de la Ronda 7 (`round7_fast_gaba_vs_peptidergic_dcv_circuit.py`) multiplica una ganancia de 0,45 por 0,70. Si RPH3A disminuye, la respuesta lenta en el modelo pierde fuerza por construcción. El papel biológico puede ser distinto. En el [trabajo sobre vesículas de núcleo denso en neuronas de ratón](https://pmc.ncbi.nlm.nih.gov/articles/PMC11483123/) eliminar RPH3A **aumentó** las fusiones. La misma proteína también participa en la [estabilidad postsináptica de receptores GluN2A](https://pmc.ncbi.nlm.nih.gov/articles/PMC4703873/).

Volví a las [tablas originales de las figuras](https://doi.org/10.34894/CHFSZX). El número medio de eventos de fusión en la figura 3G se multiplica por 2,47. Al considerar la reserva de vesículas de 3H, el cociente se reduce a 1,27 con p = 0,068 por célula. Con el estímulo continuo de 3J, la razón es 2,94. Al ponderar igual los cuatro lotes semanales sale 2,92, con aumento en tres y p exacta de cambios de signo de 0,25. Las neuronas también difieren en su desarrollo y en la cantidad de gránulos. Esas cifras no permiten predecir la respuesta a modificar RPH3A parcialmente en una interneurona humana adulta con tau.

**Mi interpretación provisional** es que la proporción de las proteínas cambia de forma reproducible en estas preparaciones. Una terminal puede contener menos VGF si lo fabrica menos, si no llega hasta allí, si lo libera más, si se degrada antes o si se han perdido preferentemente las neuronas que lo aportaban. Las comparaciones identifican qué distinguir. No establecen que falte liberación ni que sea beneficioso estimularla.

## Archivos

Pruebas por fracción (`r7_elm_pruebas.tsv`) · Sensibilidad (`r7_elm_sensibilidad.tsv`) · Cambios conjuntos (`r7_elm_conjuntas.tsv`) · Correlaciones (`r7_elm_correlacion.tsv`) · Posición en el proteoma (`r7_elm_proteoma.tsv`) · Eventos de fusión (`r7_rph3a_comparaciones.tsv`) · Sensibilidad por lote (`r7_rph3a_sensibilidad.tsv`). Reproducción en Python con [lector](../../code/reversion19/auditar_elmkvist.py), [contrastes](../../code/reversion19/r7_elm.py), [controles](../../code/reversion19/r7_elm_sens.py) y [análisis de fusiones](../../code/reversion19/r7_rph3a_datos.py).
