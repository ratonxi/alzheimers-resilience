[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# SCG2 y VGF en las interneuronas PVALB humanas

**Al detectar SCG2 en una interneurona PVALB encontramos más a menudo dos señales en ese mismo núcleo, el ARN de VGF y una zona accesible del ADN cerca de VGF.** El vínculo con esa zona supera el observado en cada una de 50 ventanas externas en las dos colecciones. En el grupo con la identidad celular más estricta se confirma en el estudio prefrontal y queda impreciso en Seattle. Es una pista sobre el estado de las neuronas que se pudieron medir después de la muerte. Todavía no sabemos qué función conservaban.

21 de diciembre de 2026 · [Datos de SEA-AD](https://registry.opendata.aws/allen-sea-ad-atlas/) · [Colección prefrontal de Catching y colaboradores](https://zenodo.org/records/20834804) · [Plan previo a la comparación de los dos atlas](R84_SECRECION.md) · [Prueba de memoria](R84_SCG2_MEMORIA.md).

## Qué se sabía

[Selten y colaboradores](https://pubmed.ncbi.nlm.nih.gov/40307547/) observaron que aumentar la actividad de interneuronas PV en corteza de ratón elevaba Vgf y Scg2. VGF era necesario para la adaptación de determinados contactos inhibidores. Nuestro [reanálisis de los registros públicos](R6_NOTA_PV.md) explica por qué contar contactos no basta para deducir la función eléctrica. En humanos, el [estudio de envejecimiento prefrontal](https://doi.org/10.1016/j.celrep.2026.117110) ya relacionó VGF, RUNX2 y accesibilidad con edad. También se habían descrito [fragmentos de VGF vinculados a preservación cognitiva en Chicago](https://pubmed.ncbi.nlm.nih.gov/38531951/).

Nuestra comparación añade una pregunta concreta. Dentro de una misma muestra y clase de interneurona humana, ¿hasta qué punto coinciden el ARN de SCG2, el de VGF y la accesibilidad de una zona próxima al inicio de VGF? Los tres indicadores pueden ser consecuencias de una causa común. Tampoco sabemos si la actividad en ratón produce la misma respuesta en un cerebro humano envejecido.

## La búsqueda conjunta

Se evaluaron 38 marcadores en cuatro clases, cada uno frente a dos lecturas independientes en el sentido técnico de que se miden por procedimientos distintos. ARN y accesibilidad en el mismo núcleo pueden estar muy correlacionados. Por eso se tomó el mayor de los cuatro valores bilaterales de p de cada combinación si las cuatro pendientes coincidían en signo. Se asignó 1 en caso contrario o si faltaba soporte. Se aplicó la corrección de Holm sin multiplicar entre sí las probabilidades de ARN y cromatina.

| Comparación en PVALB | Seattle, 51 personas | Prefrontal, 349 muestras |
|---|---:|---:|
| Núcleos en la prueba inicial | 36.549 | 55.849 |
| SCG2 detectado | 6.579 | 16.409 |
| Diferencia en detección de ARN de VGF | +2,89 [2,03 a 3,73] | +16,86 [15,55 a 18,15] |
| Diferencia en detección de la región accesible | +2,68 [1,35 a 4,02] | +3,73 [3,14 a 4,32] |

Diferencias ajustadas en puntos porcentuales e intervalos del 95 % por remuestreo de personas o muestras. Se ajustó por cantidad y diversidad de ARN descontando los genes de la comparación, así como por profundidad de cromatina. En Seattle se comparan además núcleos del mismo supertipo, región y técnica. Las ventanas son diferentes. La prefrontal se limita a 500 bases y el intervalo de Seattle es mucho mayor. No se debe dividir una columna por la otra para cuantificar una pérdida por enfermedad.

**SCG2 en PVALB es el único de los 152 pares que supera la corrección conjunta** con este criterio. El mayor valor de p es 0,000293, el ajustado entre los 20 pares priorizados es 0,00586 y entre los 152 es 0,04455. El último está cerca del umbral convencional. En una corrección más amplia que incluía otras lecturas y ajustes del [estudio de Seattle](R84_CROMATINA_RESULTADOS.md), la señal de cromatina quedaba en 0,586. Seattle ya se había visto al escoger la hipótesis. Es una comparación exploratoria, sin garantía de novedad ni de réplica en un tercer estudio. [Los 152 resultados](../../tables/reversion19/res/r84_secrecion_conjunta.tsv) · [Criterio y cálculos](../../code/reversion19/r84_secrecion_conjunta.py).

## Por qué la ventana merece seguimiento

Al incluir también los estratos sin variación de los dos ARN, el coeficiente de SCG2 para la accesibilidad es +2,67 puntos en Seattle y +3,73 en prefrontal. El mayor de los 50 coeficientes externos es +1,39 y +1,35 respectivamente. Frente a la **media** de las 50 ventanas, la ventaja local es +3,42 [2,04 a 4,80] y +3,25 [2,66 a 3,84]. El resultado de Seattle se mantiene al separar las cargas de biblioteca, +3,47. La media externa de Seattle tiene un coeficiente negativo. Por eso la ventaja local excede allí al valor de la propia región.

Incluir simultáneamente doce marcadores junto a profundidad, dobletes y ARN mitocondrial reduce las diferencias. El coeficiente para el ARN de VGF se queda en +2,43 y +12,80. Para la accesibilidad próxima queda en +2,35 y +2,32, con p ajustada de 0,515 entre las 464 lecturas del análisis conjunto. **El contraste local menos la media externa** queda en +3,03 y +2,19, con p ajustada de 0,0196 sobre las mismas 464 lecturas. El contraste ayuda a separar accesibilidad general de señal regional, aunque los 50 controles no representan todo el genoma.

Controles externos de Seattle (`r84_secrecion_sea_externos.tsv`) · Prefrontal (`r84_secrecion_pfc_externos.tsv`) · [Comparación](../../tables/reversion19/res/r84_secrecion_coincide_externos.tsv) · [Panel multivariable](../../tables/reversion19/res/r84_secrecion_coincide_conjunto.tsv).

### Dónde está la señal dentro de la región

Control añadido tras conocer el resultado inicial. En prefrontal se compararon cinco ventanas de 500 bases dando igual peso a cada muestra elegible. El cambio asociado a SCG2 en PVALB es +3,92 puntos en la ventana que cubre el inicio de VGF y entre +0,85 y +1,83 en las cuatro vecinas, 321 muestras. La ventaja sobre la media vecina es +2,56 [1,74 a 3,38]. Incluyendo además el ARN de VGF y SST quedan 251 muestras y la ventaja es +1,81 [1,00 a 2,62], p ajustada de 0,021 entre 1.400 posiciones reservadas. Ese ajuste puede absorber parte de la señal biológica y cambiar qué muestras participan.

Con la definición inicial de SCG2, la estimación de la propia ventana es +3,95 en HBCC y +3,90 en NABEC. La ventaja sobre el promedio vecino es +2,98 y +2,23 respectivamente. En el control distinto que compara **el ARN de VGF en SST** con la misma ventana, las cuatro diferencias frente a las vecinas son positivas en ambas colecciones. Solo al reunirlas se distinguen las cuatro con la corrección de cinco comparaciones de la [prueba inicial](R84_PREFRONTAL_RESULTADOS.md). En HBCC la diferencia frente a la más cercana es +0,52 [−1,96 a 3,00].

[Estimaciones por banco y colección](../../tables/reversion19/res/r84_pfc_vecinas_colecciones.tsv) · [Diferencias HBCC menos NABEC](../../tables/reversion19/res/r84_pfc_vecinas_heterogeneidad.tsv) · [Código](../../code/reversion19/r84_pfc_vecinas.py).

## ¿Depende de células ambiguas?

Se exigieron al menos dos moléculas detectadas de PVALB, detección de GAD1 o GAD2 y ausencia de señal de SLC17A7, con puntuación de doblete en la mitad inferior de la distribución de cada muestra. El filtro cambia qué células se comparan y reduce mucho el soporte de Seattle.

| Lectura estricta | Seattle | Prefrontal |
|---|---:|---:|
| Núcleos y personas o muestras representadas | 2.016 en 44 | 6.820 en 325 |
| Personas o muestras informativas para SCG2 | 24 | 261 |
| Detecciones de VGF y de los dos ARN juntos | 38 y 11 | 1.513 y 884 |
| Cambio de detección de VGF | +1,66 [−2,72 a 6,04] | +18,95 [16,18 a 21,72] |
| Cambio de accesibilidad | +0,45 [−7,94 a 8,83] | +4,43 [2,56 a 6,30] |

Seattle queda por debajo de los requisitos de soporte. En prefrontal las dos señales sobreviven a la corrección sobre las comparaciones de identidad del atlas. **No se ha establecido que el mecanismo sea distinto entre ambos tejidos.** En Seattle retirar por turno cada uno de los 15 supertipos deja la estimación del ARN entre +2,59 y +3,24 y la de cromatina entre +1,61 y +3,39. En Pvalb_13 hay 295 núcleos con SST entre 1.183, pero retirar ese supertipo deja +2,73 y +2,62 para SCG2.

Al separar por intervalo post mortem, las diferencias directas de las dos pendientes no son concluyentes en ninguno de los dos estudios. En Seattle comparar lesiones intermedias o altas con el resto da +0,47 [−2,10 a 3,05] para ARN y +1,84 [−1,06 a 4,73] para cromatina. Es posible que el estado de actividad previo al fallecimiento o la conservación del tejido influyan. Un ajuste por horas no recoge todas esas diferencias.

Soporte en Seattle (`r84_secrecion_sea_soporte.tsv`) · Soporte prefrontal (`r84_secrecion_pfc_soporte.tsv`) · Identidad en Seattle (`r84_secrecion_sea_identidad.tsv`) · Identidad prefrontal (`r84_secrecion_pfc_identidad.tsv`) · Contrastes de Seattle (`r84_secrecion_sea_interaccion.tsv`) · Contrastes prefrontales (`r84_secrecion_pfc_interaccion.tsv`).

Las incertidumbres de las sensibilidades usan retirada de una persona por turno y error de jackknife. Los intervalos se centran en el coeficiente estimado y la prueba usa la media de los pseudovalores, por lo que pueden diferir ligeramente. La comparación por ventanas usa t sobre las estimaciones por muestra y Welch entre colecciones. [Código de sensibilidad](../../code/reversion19/r84_secrecion_sensibilidad.py) · [Modelos y soporte](../../code/reversion19/r84_secrecion.py).

La información en las células medidas no soluciona el sesgo de supervivencia. Quedan fuera las que murieron, las que se perdieron en el procesado y las que cambiaron tanto de identidad que dejaron de clasificarse igual. Por sí sola esta coincidencia no indica que aumentar SCG2 o VGF vaya a preservar memoria o a reparar un circuito.
