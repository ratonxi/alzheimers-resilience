[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# RPH3A y tau · El resultado depende de la comparación

21 de diciembre de 2026 · Análisis de ARN y patología de SEA-AD. Los grupos Sst y Pvalb son dos clases de interneuronas. L2/3 IT designa neuronas excitadoras de las capas superficiales de la corteza. AT8 mide el área de tejido marcada por un anticuerpo frente a tau fosforilada. La unidad de incertidumbre de este análisis es la persona.

**El contraste más informativo es el de Sst y Pvalb en las mismas 79 personas.** En el temporal medio, al aumentar la patología del percentil 25 al 75, el cociente entre ambos grupos del ARN relativo de RPH3A es un 14,0 % menor, con intervalo del 95 % entre un 4,97 % y un 22,2 % menor. La referencia de cada grupo usa los mismos 100 genes de longitud genómica y abundancia comparables. Al comparar Sst con L2/3 IT no se ve una diferencia concluyente. Esta combinación merece estudiarse como una diferencia de respuesta entre poblaciones. Desaconseja dar por hecho que todo se explique por un defecto exclusivo de Sst.

**Grado de confianza.** Encontramos RPH3A al explorar marcadores previamente seleccionados. Luego usamos las mismas muestras para comprobar su sensibilidad a definiciones distintas. Los ajustes por pruebas múltiples controlan cada familia documentada y no todo el recorrido de selección posible. Esta observación sigue pendiente de una réplica independiente. No mide la proteína funcional, las reservas de vesículas, la capacidad de liberar un péptido ni el efecto de modificar un receptor.

## 1. En qué regiones aparece

Cociente de RPH3A frente a la media geométrica de SYP, SYN1, SYT1, SNAP25 y STXBP1. Se aplicó la misma corrección de 0,5 tras calcular cuentas por millón en cada gen. En las células Sst se usaron todos los núcleos con al menos 4.000 identificadores moleculares (UMI) sin el antiguo tope por muestra. Tienen patología local y datos en la región las personas indicadas en la tabla. Pueden ser las mismas en regiones diferentes.

| Zona | Personas | Correlación de rangos con AT8 | Intervalo del 95 % |
|---|---:|---:|---:|
| Temporal medio | 83 | −0,435 | −0,594 a −0,237 |
| Temporal inferior | 43 | −0,071 | −0,366 a +0,240 |
| Temporal superior | 43 | −0,202 | −0,446 a +0,082 |
| Frontal dorsolateral | 80 | −0,332 | −0,513 a −0,125 |
| Hipocampo | 39 | −0,001 | −0,327 a +0,310 |
| MEC | 79 | −0,061 | −0,259 a +0,143 |

En el temporal medio la p de Holm es 0,00187 entre los 48 contrastes de descomposición. Al considerar técnica, profundidad, calidad, muestras fallidas, número de núcleos y tres componentes de la mezcla de subtipos Sst, la asociación del cociente equivale a −19,2 % (intervalo aproximado de −29,6 % a −7,3 %, p de Holm en seis regiones de 0,017). El numerador por separado da −17,6 % y la referencia conjunta +1,9 %. La diferencia se sostiene al retirar cada persona. Esta estimación corresponde a la diferencia entre personas en el rango de AT8. No describe una pérdida medida en una misma neurona a lo largo del tiempo.

Componentes (`r75_rph_componentes.tsv`) · Ajustes (`r75_rph_covariables.tsv`) · [Distintas profundidades y tecnologías](../../tables/reversion19/res/r75_rph_sensibilidad.tsv) · Otras referencias (`r75_rph_descomponer.tsv`).

## 2. Qué permite decir el control del temporal inferior

En 43 personas con las tres regiones temporales, las medidas de patología del temporal medio y el inferior tienen una correlación de 0,804. Al tener en cuenta AT8 del inferior y la calidad en estas 43 personas, la estimación del cociente del temporal medio equivale a −0,222 en log2 y el intervalo va de −0,657 a +0,213. Incluye cero. Al comparar directamente la diferencia entre ambas zonas con la diferencia de AT8 tampoco se obtiene un contraste concluyente.

Después de descontar zona, persona, calidad y composición queda solo el 8,2 % de la variación de tau en escala logarítmica en las tres regiones temporales. En esa escala residual la diferencia intercuartílica se asocia a −0,0285 unidades de log2 (p = 0,277). En 366 observaciones de seis regiones de 83 personas la estimación análoga es +0,0345 (p = 0,594). Las estimaciones intraindividuales no permiten atribuir el resultado específicamente a la tau de una zona. La escasa variación limita también nuestra capacidad de excluir un efecto local.

[Comparación de zonas](../../tables/reversion19/res/r75_rph_pares.tsv) · Cargas próximas (`r75_rph_pares_cercanos.tsv`) · [Efectos dentro de cada persona](../../tables/reversion19/res/r75_rph_intrapersona.tsv).

## 3. Qué ocurre con otras neuronas y otros genes

Aquí cambia la selección. Los agregados de la técnica 10Xv3.1 exigen 50 núcleos o más sin fallo y aceptan todas las profundidades. Por eso hay 80 personas con Sst y el análisis no debe tratarse como una segunda cohorte. En los casos equivalentes se comprobaron 14.996 recuentos del panel sin una discrepancia.

* En las diez clases estudiadas, las correlaciones simples de RPH3A relativo a los cinco marcadores tienen signo negativo, de −0,078 a −0,524. Después de ajustar las covariables algunos signos cambian. Las comparaciones directas entre clases son las que permiten evaluar la diferencia.
* De los 36.601 genes de partida, 17.035 pasan los filtros de expresión en Sst. En el modelo completo, RPH3A ocupa la posición 1.001 al ordenar por pendiente de más negativa a más positiva, con q de Benjamini y Hochberg de 0,801. Si se restringe la comparación a los 100 genes que codifican proteína más próximos en longitud y abundancia, solo uno de ellos tiene una pendiente más negativa. El cociente frente a la media geométrica de esos genes se estima un 15,3 % menor, con p simple de 0,0316 y de Holm para las diez clases de 0,316. La posición entre controles no sustituye al contraste por persona.
* Cuando se utilizan los mismos 100 genes en ambos tipos, la diferencia Sst frente a Pvalb es −0,2174 en log2, p ajustada por dos comparaciones de 0,00714. La diferencia de los propios controles entre los dos tipos es −0,0056. Frente a L2/3 IT la estimación es −0,0423, con intervalo −0,275 a +0,191 (80 personas, p ajustada de 0,719). El ajuste por calidad diferencial entre tipos tiene implicaciones distintas del ajuste por calidad de cada tipo por separado.

| Pregunta | Resultado verificable |
|---|---|
| ¿Hay una señal general en ARN relacionado con el compartimento sináptico? | Hay asociaciones sin ajustar en varios tipos y una asociación relativa especialmente clara en Sst del temporal medio con la selección inicial. |
| ¿El descenso relativo en Sst se explica solo por la longitud del gen? | La diferencia frente a Pvalb persiste con controles por longitud y abundancia. Otros factores de transcripción, composición, captura y degradación siguen abiertos. |
| ¿Implica que la persona conservaría el recuerdo si aumentara la liberación? | No se ha medido esa intervención ni la evocación en esos mismos núcleos. El sentido de una intervención sigue sin determinarse. |

Control de las cuentas (`r75_rph_verificacion.tsv`) · Diez clases (`r75_rph_tipos.tsv`) · [Comparaciones directas](../../tables/reversion19/res/r75_rph_tipos_pares.tsv) · Panel (`r75_rph_panel_genes.tsv`) · Apoyo (`r75_rph_fondo_soporte.tsv`) · Cien controles (`r75_rph_control_100.tsv`) · Sensibilidad (`r75_rph_fondo.tsv`) · Controles comunes (`r75_rph_pares_100.tsv`) · Prueba por pares (`r75_rph_fondo_pares.tsv`).

## Reproducibilidad y límite de uso

[Plan por región](R75_RPH3A_ESPECIFICO.md) · [Plan del transcriptoma](R75_RPH3A_FONDO.md) · [Datos y estadística](../../code/reversion19/r75_rph_comun.py) · [Regiones](../../code/reversion19/r75_rph_regiones.py) · [Dentro de persona](../../code/reversion19/r75_rph_pareada.py) · [Tipos](../../code/reversion19/r75_rph_clases.py) · [Cálculo amplio](../../code/reversion19/r75_rph_fondo.py).

Seattle Alzheimer's Disease Brain Cell Atlas (SEA-AD) was accessed on 21 December 2026 from [the AWS Open Data registry](https://registry.opendata.aws/allen-sea-ad-atlas/). [Datos del Allen Institute](https://brain-map.org/consortia/sea-ad/our-data) y [condiciones de uso](https://alleninstitute.org/legal/terms-use/). Análisis independiente de observaciones posmortem. El material celular individual queda en local.
