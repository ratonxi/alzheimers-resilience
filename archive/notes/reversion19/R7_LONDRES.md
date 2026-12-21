[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Qué comprueba realmente la cohorte de Londres

**20 de diciembre de 2026 · Reanálisis de GSE118553**

**En Londres la señal más estable de las que destacó el equipo es RPH3A.** Hay más ARN de RPH3A respecto a varias referencias sinápticas en el grupo etiquetado como alzhéimer asintomático. La diferencia se mantiene al exigir las mismas tres regiones en cada persona. Queda una pregunta abierta importante. Los grupos también diferían mucho en estadio de tau, por lo que este contraste por sí solo no demuestra que RPH3A confiera resistencia a una misma cantidad de patología.

## Comprobación del punto de partida

Leí de nuevo la [matriz de expresión de GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE118553) y la [anotación de la plataforma](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL10558). Se reproducen las 72 comparaciones guardadas por el equipo, con errores máximos de 0,005 puntos porcentuales por redondeo en el cambio, 1,15 × 10⁻¹⁴ en p y 1,24 × 10⁻¹⁴ en el ajuste de Benjamini y Hochberg. Esto verifica cómo se calculó la tabla.

La [publicación de Patel y colaboradores](https://doi.org/10.1016/j.bbi.2019.05.009) y su [tabla clínica](https://kclpure.kcl.ac.uk/ws/files/109402581/Transcriptomic_analysis_of_probable_PATEL_Accepted3May2019_GREEN_AAM_CC_BY_NC_ND_.pdf#page=13) muestran por qué es prudente hablar de grupos diagnósticos. Los promedios que siguen son del artículo. La matriz pública incluye muestras que los autores excluyeron.

| Región | Braak medio, asintomático / sintomático | Horas medias hasta la autopsia, asintomático / sintomático |
|---|---:|---:|
| Entorrinal | 2,2 / 4,9 | 52,5 / 39,5 |
| Temporal | 2,5 / 4,9 | 54,2 / 40,4 |
| Frontal | 2,3 / 4,9 | 54,1 / 39,4 |

En las 401 muestras depositadas hay 112 identificadores de persona y 352 combinaciones distintas de persona y región. Hay 49 columnas adicionales al contar una por combinación. El artículo trabajó con 347 muestras tras otros controles. Agrupo las repeticiones por persona y región y también pruebo a excluir a quienes las tienen. Sin las variables individuales de Braak e intervalo post mortem, asignar una media a todos los miembros de un grupo daría una falsa sensación de ajuste. Tampoco se identifica esta región temporal amplia con el temporal inferior de Seattle.

## El efecto de exigir las mismas regiones

Comparación de las personas asintomáticas con las sintomáticas, ajustada por edad y sexo. Las incertidumbres son intervalos del 95 % con errores robustos HC3. Los porcentajes se calculan a partir de las diferencias en log₂. Las referencias múltiples usan media geométrica. Son análisis exploratorios relacionados entre sí.

| Medida relativa | 84 con corteza disponible | 52 con tres zonas, IC 95 % | 35 con tres zonas sin repeticiones | 52 con tres zonas y marcadores de composición |
|---|---:|---:|---:|---:|
| RPH3A / cinco referencias rápidas | +18,4 % | **+25,2 % [14,8, 36,6]** | +21,2 % | +35,3 % |
| VGF / SCG2 y SCG3 | +25,6 % | +14,4 % [−0,7, 31,8] | +0,05 % | +8,5 % |
| CAP2 / DDIT3 | +60,8 % | +39,4 % [8,1, 79,7] | +37,9 % | +0,004 % |
| RAB3B / cinco referencias rápidas | −15,6 % | −19,4 % [−27,6, −10,4] | −16,5 % | −8,3 % |

El análisis de 52 personas incluye 24 asintomáticas y 28 sintomáticas. La muestra cambia de una columna a otra. Los marcadores de composición representan neuronas, glía e inhibición, con listas separadas de los resultados. Pueden retirar también parte del propio proceso de enfermedad. Por ello la variación de CAP2/DDIT3 impide presentarlo como un índice específico de estrés neuronal. Tampoco se deduce que todo el cambio provenga de una mezcla de células.

**Por qué mantendría RPH3A sobre la mesa.** Frente a otras diez referencias rápidas el cambio en las 52 es +28,5 % [18,9, 38,8]. Frente a diez marcadores neuronales es +22,6 % [10,8, 35,6]. Al restar la lectura del mismo índice en cerebelo de cada persona quedan 41 participantes y el efecto es +25,4 % [8,2, 45,3]. Las tres pruebas utilizan a muchas de las mismas personas. Hay una sola sonda principal de RPH3A. En el tejido completo no se ve si el cambio procede de un número diferente de neuronas, del estado de las supervivientes o de otro tipo celular.

**Por qué revisaría los denominadores.** En las 52 personas, RAB3B por sí solo cambia −2,4 % [−9,5, 5,3], mientras el grupo de cinco referencias cambia +21,2 %. De ahí surge gran parte de la diferencia relativa. Para VGF, +28,1 % por separado y +12,0 % de sus referencias producen un contraste bastante menor. El estado de una interneurona de Seattle y el promedio tisular londinense no son mediciones intercambiables.

## Consecuencia

Mantendría separadas tres preguntas. La abundancia de RPH3A se asocia con el grupo clínico en otra colección de tejido. El [análisis de sinaptosomas](R7_TERMINALES.md) pregunta por abundancia proteica relativa. La dirección del cambio en la liberación de péptidos requiere una medición funcional y puede ser diferente. El [estudio de rabfilina](https://elifesciences.org/articles/95371) en neuronas de ratón es una razón concreta para comprobar ambos signos. La cohorte de Londres no decide cuál corresponde al alzhéimer humano.

[Plan](R7_PLAN_LONDRES.md) · [Código](../../code/reversion19/r7_londres.py) · Cotejo (`r7_londres_cotejo.tsv`) · Grupos (`r7_londres_grupos.tsv`) · Sondas (`r7_londres_sondas.tsv`) · Todos los contrastes (`r7_londres_estimacion.tsv`) · Posición entre sondas (`r7_londres_rangos.tsv`).
