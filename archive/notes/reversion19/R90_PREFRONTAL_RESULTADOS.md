[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Un contraste de activación que se detecta en tejido prefrontal

21 de diciembre de 2026 · [Datos de cultivo](R90_COMPARAR_RESULTADOS.md) · [Plan en tejido](R90_ACTIVIDAD_ADULTA.md) · [Controles posteriores](R90_ACTIVIDAD_CONTROLES.md)

**En neuronas PVALB, el balance entre VGF y SCG2 guarda relación con una lista independiente de genes que responden en cultivo.** Hay 307 muestras con al menos 50 núcleos de esa clase, que suman 54.893 núcleos. La correlación parcial es 0,344. Con el índice y el cociente expresados en logaritmos de base dos, la pendiente es 2,175 (IC 95 % de 1,271 a 3,079). Las correcciones de Holm son 0,00006 para 18 contrastes y 0,00248 para toda la tabla de 792 análisis. En 286 muestras se detectan ambos genes. Una observación corresponde a una persona.

Este análisis mide ARN en el momento de la autopsia. Desconocemos cuánto respondía cada neurona a un estímulo, cuántas proteínas se tradujeron y si se liberaron péptidos. La expresión puede haber cambiado antes o después del fallecimiento. Las neuronas clasificadas como inhibidoras en cultivo no se pueden identificar automáticamente con PVALB adultas.

## El índice se construyó fuera del tejido

Se tomaron 100 genes que suben y 100 que bajan en [dos estudios de activación](R90_COMPARAR_RESULTADOS.md). Ninguno de los 51 candidatos previos entró en la selección. Los genes se ordenaron por evidencia concordante a cuatro horas. Se restó la media de log₂(0,5 + CPM) de los que bajaban a la de los que subían. En el [atlas prefrontal](https://zenodo.org/records/20834804) se pudieron usar 97 y 96 respectivamente. La razón de interés es log₂[(cuentas de VGF + 0,5)/(cuentas de SCG2 + 0,5)].

Ajustes por edad, sexo, banco de cerebros, lote, intervalo post mortem, logaritmo de núcleos y logaritmo de cuentas medias por núcleo. Se empleó HC3 para la incertidumbre. Se examinó a la vez la relación con edad del índice y del cociente, lo que da 18 contrastes en seis grupos. Las inhibitorias totales incluyen a los cuatro grupos de interneuronas.

| Grupo | Muestras | Correlación parcial del índice y el cociente | p corregida por 18 |
|---|---:|---:|---:|
| Inhibidoras | 337 | 0,328 | 0,00032 |
| PVALB | 307 | 0,344 | 0,00006 |
| SST | 299 | 0,163 | 0,217 |
| LAMP5 | 263 | 0,226 | 0,129 |
| VIP | 275 | 0,221 | 0,026 |
| Excitatorias | 341 | 0,242 | 0,040 |

## Qué se mantiene en PVALB

* Al quitar un gen del índice por vez, r queda entre 0,322 y 0,356. Exigir 100 núcleos deja r en 0,352. El cociente sin seudocuentas en quienes expresan ambos da 0,349. Con proporción de núcleos positivos da 0,333. El ajuste por un índice de estrés mantiene 0,389. Controlar marcadores de identidad y calidad técnica deja r en 0,267.
* El índice se correlaciona más con VGF (0,522) que con SCG2 (0,368). Al descontar SCG2, mantiene r = 0,408 con VGF. En sentido opuesto, al descontar VGF, la correlación con SCG2 es 0,095 y p = 0,092. Parte de la señal refleja un cambio compartido y parte parece estar más ligada a VGF. Incluir el otro ARN en la regresión puede también alterar esa relación.
* Al controlar el índice de las SST de la misma persona, queda r = 0,224 entre el índice PVALB y su propio cociente, p corregida = 0,0162. Al restar PVALB y SST en las dos medidas y comparar las diferencias, r = 0,050 y p = 0,530. Esto **limita la atribución exclusiva a PVALB**. En glía la falta de detección simultánea impide aplicar los mismos filtros a casi todos los grupos. No aporta un control negativo concluyente.

## Qué pasa al cambiar los genes del índice

Por cada componente se eligieron 60 genes próximos en abundancia, dispersión y fracción detectada. De 4.999 índices sorteados sin repetir un gen dentro de una lista, ninguno igualó la magnitud de la correlación de 0,344 en PVALB. La p empírica con corrección de una unidad es 0,0002 y la de Holm por 36 es 0,0072. Para VGF solo, 27 la igualan o superan y la p corregida es 0,179. La correlación de VGF solo es mayor en valor absoluto, pero es más fácil verla con otros conjuntos de ARN.

El control más exigente mantiene los mismos 193 genes y permuta las etiquetas de subida y bajada. En ese caso 89 de 4.999 alcanzan la magnitud observada (p = 0,018, Holm por 36 = 0,546). El conjunto de genes sí distingue esta asociación de listas comparables. **La orientación exacta de la respuesta en cultivo no queda confirmada tras corregir todas las comparaciones de signos.** Un programa general de expresión común a las muestras sigue siendo una explicación plausible.

## Edad y personas mayores

En la muestra completa de PVALB el cociente disminuye en 0,176 unidades log₂ por década (IC 95 % de −0,262 a −0,091, Holm por 18 = 0,00098). El índice disminuye 0,0348 por década, Holm por 18 = 0,0186. Ajustar también por marcadores de identidad reduce la asociación del cociente con edad. Es una comparación entre personas, no seguimiento del cambio en la misma persona.

Había 65 personas de al menos 65 años. En una de ellas las variables de ajuste predecían perfectamente su fila. Esto impedía calcular el error HC3, que divide entre uno menos la influencia de cada fila. Al retirar esa fila, sin usar el resultado para elegirla, la pendiente se mantiene numéricamente. Entre las 64 restantes se observa r = 0,350 entre índice y cociente, p = 0,0139, Holm por 18 = 0,250. No hay evidencia clara de interacción con la edad ni de que el cociente siga disminuyendo con la edad en ese grupo. La incertidumbre en las personas mayores sigue siendo grande.

## Datos y código

Cobertura (`r90_pfc_cobertura.tsv`) · [Estimaciones principales](../../tables/reversion19/res/r90_pfc_indice.tsv) · [Otras medidas](../../tables/reversion19/res/r90_pfc_sensibilidad.tsv) · [Clases de la misma persona](../../tables/reversion19/res/r90_pfc_cruces.tsv) · Retirar genes (`r90_pfc_dejar_gen.tsv`) · Edad (`r90_pfc_edad_revisada.tsv`) · [Interacción](../../tables/reversion19/res/r90_pfc_interaccion.tsv) · [Composición](../../tables/reversion19/res/r90_pfc_mezcla.tsv) · [Listas de control](../../tables/reversion19/res/r90_pfc_listas.tsv) · [Comparabilidad](../../tables/reversion19/res/r90_pfc_equilibrio.tsv)

[Estimación](../../code/reversion19/r90_pfc.py) · [Comprobaciones](../../code/reversion19/r90_pfc_controles.py) · [Auditoría del material de partida](R84_PFC_REPRODUCIR_RESULTADOS.md) · [Pruebas fijadas para Chicago y Seattle](R90_ACTIVIDAD_ATLAS.md)
