[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Chicago. ¿Qué mide la relación entre los péptidos de VGF y SCG2?

21 de diciembre de 2026. **En las 102 personas de ROSMAP el cociente de señales separa a los grupos con y sin demencia, pero no ordena la cognición entre las personas de cada grupo.** Este resultado cambia dónde merece la pena buscar. En primer lugar estudiaría qué componente del tejido cambia entre grupos y cuánto de esa diferencia puede atribuirse a la composición celular. Usar el cociente para decidir un tratamiento no tiene fundamento con estos datos.

## Las preguntas dan resultados distintos

Las autopsias del giro angular se eligieron con un diseño de cuatro grupos. En Braak V–VI había 25 personas con cognición conservada y 25 con demencia. En Braak ≤ IV había 26 y 26. En este último estrato también puede haber lesiones. El diagnóstico se asignó por consenso y la puntuación continua es la última válida. El [estudio de Quinn](https://pmc.ncbi.nlm.nih.gov/articles/PMC10080684/), [la corrección](https://pmc.ncbi.nlm.nih.gov/articles/PMC10557374/), el [análisis de Morgan](https://doi.org/10.1038/s41598-024-57104-z) y los [espectros de PXD037367](https://proteomecentral.proteomexchange.org/cgi/GetDataset?ID=PXD037367) proceden aquí de las mismas personas.

Calculé, por muestra, la media de log₂ de los fragmentos de VGF menos la media de los de SCG2. Es el logaritmo del cociente de dos medias geométricas de señales relativas. La diferencia de grupos se expresa como 100 × (2 elevado a la diferencia menos 1). El porcentaje se refiere a señal del espectrómetro en tejido, sin unidades de concentración ni de mejoría cognitiva.

| Lectura | Formas de VGF y SCG2 completas | Diferencia media con cognición conservada | IC del 95 % | p de Holm en 16 contrastes |
|---|---:|---:|---:|---:|
| Procesado de los autores | 14 y 10 | +16,69 % | +6,32 a +28,06 % | 0,0218 |
| Relectura de los archivos RAW | 12 y 9 | +15,18 % | +7,45 a +23,45 % | 0,00194 |

Se promedian los dos contrastes de cognición, con un peso de un medio para cada estrato de lesiones. El ajuste incluye edad, sexo, grupo cognitivo, estrato de lesiones, su interacción, lote y canal, con errores robustos HC3. Los intervalos son individuales. En la lectura RAW la diferencia es parecida en los dos estratos, con p de interacción 0,925. El sentido se mantiene al quitar por turno cada forma y cada lote. El análisis se amplió tras encontrar la relación con SCG2 en Seattle y ver el panel de [graninas](R6_GRAN_SEPARA.md). La corrección por los 2.064 contrastes de grupo de toda la exploración deja p = 1,00 y 0,247. La familia de 16 recoge los dos ejes, las dos lecturas principales y cuatro estimaciones de grupo. Es una sensibilidad delimitada, sin independencia de lo visto con anterioridad.

| Pregunta sobre la última puntuación, con control de lesiones | r parcial | p nominal | p de Holm en 8 |
|---|---:|---:|---:|
| En el conjunto de las 102 personas | 0,336 | 0,000771 | 0,00540 |
| Después de retirar las medias de los cuatro grupos | 0,013 | 0,900 | 1,000 |

El primer p ajustado llega a 0,0717 al incluir las 116 lecturas continuas. Se usaron los productos cruzados de los modelos publicados sin reconstruir puntuaciones individuales, con 95 y 92 grados de libertad. Dentro de grupo hay menos rango de cognición y la clasificación ya usa información clínica. Al descontarla se descuenta también parte de lo que queremos explicar. Esto limita la interpretación del segundo resultado. La diferencia entre grupos es compatible con cambios de composición del tejido, estado funcional, fase de enfermedad o pérdida celular. Las autopsias no permiten distinguir esas posibilidades. Los dos precursores covarían incluso dentro de grupo, r = 0,715 con ajuste mínimo. Dividir por SCG2 puede cancelar parte de esa variación común. La lectura RAW da un contraste medio en escala log₂ de +0,200 para VGF y −0,004 para SCG2. Estos datos no respaldan una estrategia de reducir SCG2.

[Plan](R84_SCG2_ESCALAS.md) · [Grupos](../../tables/reversion19/res/r84_chsc_grupos.tsv) · [Cognición y lesiones](../../tables/reversion19/res/r84_chsc_continuo.tsv) · Controles por forma (`r84_chsc_formas.tsv`) · Lotes (`r84_chsc_lotes.tsv`) · [Prueba anterior con CCK](R6_NOTA_CHICAGO.md).

## Por qué importa la normalización

También calculé la semisuma de las dos medias de logaritmos. Una constante que se sume a todos los logaritmos de una muestra altera la semisuma pero se anula exactamente al restar las medias. Se cotejaron las mismas formas y las mismas personas eliminando las tendencias de lote, canal, edad, sexo y grupos clínicos.

* **Las 102 personas.** Entre el procesado y los RAW, la correlación residual del cociente fue 0,949. La de la semisuma fue 0,0095. Estimé el desplazamiento de cada muestra con las diferencias de señal procesada y cruda de otros siete precursores. Al aplicarlo, el acuerdo de la semisuma alcanzó 0,9895 y la varianza del desacuerdo bajó un 99,05 %. Este control usa otras moléculas de las mismas tablas procesadas y puede recoger cualquier cambio común, biológico o técnico.
* **Los tres primeros lotes, 51 personas.** Son los lotes con concordancia documental y espectral de los archivos de búsqueda. El campo `PeptideMatchesCount` valía cero en los 1.201.895 espectros, incluidos 147.425 con coincidencia de alta confianza. El campo por sí solo no permite identificar espectros sin asignar. Revisé toda la tabla de candidatos de búsqueda y eliminé los 162.403 espectros con alguna coincidencia registrada, además de otros 227 del panel que no estaban en esa tabla. De los 4.106 espectros del panel, 564 carecían de la coincidencia de alta confianza, cifra que incluye algunos con coincidencia de confianza inferior. Este es un control de cómo interpretar el campo en estos archivos.
* **Referencia independiente del procesado.** Exigí interferencia inferior al 50 % y señal positiva en los 18 canales. Quedaron 233.115 espectros. Usando la mediana de la diferencia logarítmica respecto al canal de referencia, el acuerdo de la semisuma pasó de 0,098 a 0,902 en esas 51 personas. Con la razón de intensidades medias fue 0,875. Los números corresponden a otra submuestra y no se deben comparar directamente con 0,9895. El cociente se conserva por construcción. El contraste medio de la semisuma en estas 51 personas cambia de signo según la referencia y sus intervalos abarcan cero. No hay una estimación fiable de la cantidad absoluta.

La relectura no reproduce por completo la corrección isotópica ni los parámetros del procesado original. En los últimos tres lotes se usó la lectura instrumental para los contrastes RAW, sin asumir la correspondencia de los archivos de búsqueda. La reconstrucción técnica sirve para distinguir la información estable de las señales sensibles al procesado. Quedan por validar el origen celular, la relación con la actividad sináptica y una serie independiente donde la capacidad cognitiva se haya seguido en el tiempo.

[Plan de normalización](R84_CHICAGO_NORMALIZAR.md) · Acuerdo con los RAW (`r84_chsc_lecturas.tsv`) · Censos del control corregido (`r84_chsin_origen.tsv`) · [Referencias y sensibilidades](../../tables/reversion19/res/r84_chsin_acuerdo.tsv) · [Cambios de grupo](../../tables/reversion19/res/r84_chsin_grupos.tsv) · [Código del contraste](../../code/reversion19/r84_chicago.py) · [Control estricto](../../code/reversion19/r84_chicago_sin_candidatos.py).
