[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Qué nos dice VGF frente a CCK sobre la cognición

**Análisis del 20 de diciembre de 2026 · Giro angular de 102 personas de ROSMAP · Autopsias.** 

La diferencia que más me interesa de Chicago se sostiene al volver a los archivos del espectrómetro. Las personas con la cognición conservada tenían **un 22 % más de señal relativa de fragmentos de VGF frente a fragmentos de CCK** que las personas con demencia. Comparé por separado a quienes tenían más lesiones y a quienes tenían menos. Los dos resultados apuntan en la misma dirección.

Hay un límite importante. VGF frente a CCK figura en primer lugar de 83.436 parejas al estudiar la cognición en el conjunto. Si preguntamos si ordena a las personas **dentro de los cuatro grupos clínicos de partida**, baja al puesto 19.793. Tiene interés como indicio de un cambio de estado en el tejido. Sería prematuro usarlo para predecir la memoria de una persona, interpretar fluctuaciones cognitivas o decidir que hay que subir VGF o bajar CCK.

## Tres lecturas de las mismas personas

La [publicación de Quinn y colaboradores](https://pmc.ncbi.nlm.nih.gov/articles/PMC10080684/), [su corrección](https://pmc.ncbi.nlm.nih.gov/articles/PMC10557374/) y el [reanálisis de Morgan y colaboradores](https://doi.org/10.1038/s41598-024-57104-z) llevaron a un único conjunto de 102 personas. En la tabla cortical hay 25 personas con cognición conservada y 25 con demencia en el estrato Braak V–VI, y 26 y 26 en ≤ IV. El segundo estrato puede tener lesiones. La clasificación clínica se hizo por consenso longitudinal. La puntuación continua es la última válida. El muestreo se estructuró en cuatro grupos. Las dos publicaciones, los archivos de procesado y los espectros no suman cohortes.

Calculé, por persona, la media de log₂ de las formas medidas de VGF menos la de CCK. Es el logaritmo de la razón de dos medias geométricas de señales relativas. La diferencia entre grupos se expresa como porcentaje con 100 × (2 elevado a la diferencia menos 1). No se pueden comparar concentraciones molares de los dos precursores con este cálculo.

| Lectura | Formas VGF y CCK disponibles en todas | Diferencia media entre grupos con y sin cognición conservada | Intervalo del 95 % |
|---|---:|---:|---:|
| Tabla de intensidades de los autores, solo formas completas según los modelos de Morgan | 14 y 14 | +23,8 % | +13,4 a +35,2 % |
| Archivos MSF, sujetos a la correspondencia de los lotes 4 a 6 | 13 y 11 | +23,3 % | +13,3 a +34,1 % |
| Relectura de los 36 RAW del depósito | 12 y 11 | +22,1 % | +13,2 a +31,7 % |

Los intervalos HC3 son descriptivos para una pareja ya elegida. No corrigen haberla seleccionado entre miles. El modelo incluye edad, sexo, grupo clínico, estrato, interacción, seis lotes y 17 canales. La media da igual peso a los dos contrastes de cognición. En la tabla de autores, +26,6 % con Braak alto y +21,1 % con Braak más bajo. La diferencia entre esos dos efectos no se distingue de cero (p = 0,633). En los RAW los tres primeros lotes dan +20,2 % y los tres últimos +23,9 %. La diferencia de efectos entre estratos vuelve a ser poco precisa (p = 0,497).

La razón se apoya en dos señales que se mueven en sentidos opuestos. En la tabla, en promedio, VGF sube un 12,5 % y CCK baja un 9,2 %. En los RAW, +14,9 % y −6,0 %. La normalización de cada muestra afecta más a cada componente por separado que a la razón. Hay que conservar los dos valores. En las formas de la tabla, el signo conjunto se mantiene al elegir una de cada familia y al agrupar fragmentos que no se solapan. Esas combinaciones comparten tejido y no son repeticiones independientes.

## Lo que distingue el grupo no basta para ordenar a sus miembros

A partir de los productos cruzados de los modelos publicados reconstruí las correlaciones parciales entre señal, cognición global y carga de lesión. Para cada resultado ajusté por el otro y por las covariables del artículo. Después quité además las medias de las cuatro clases. Se puede hacer con cantidades agregadas, sin reconstruir las puntuaciones privadas de las personas.

| Correlación parcial de VGF/CCK | Entre todas las personas | Retirando las cuatro medias | Puesto por magnitud antes y después |
|---|---:|---:|---:|
| Cognición a igual carga patológica | +0,522 | +0,168 | 1 → 19.793 |
| Patología a igual cognición | −0,476 | −0,341 | 91 → 42 |

Al formar grupos se pierde variación de la propia cognición. Queda el 32,6 % de su suma de cuadrados residual. Si se mantuvieran la pendiente y el ruido del ajuste inicial, solo esa reducción daría como referencia r ≈ 0,330. La pendiente estimada también se reduce, de 0,124 a 0,059 en log₂ por unidad del índice de cognición. Al ajustar además por APP frente a SST, r baja de 0,505 a 0,160. Estas comprobaciones son descriptivas. Condicionar por una categoría definida en parte por el resultado puede atenuar o introducir asociaciones. No separa causas de consecuencias.

Para la asociación con patología también examiné APP frente a SST. Las dos formas completas de APP son fragmentos que abarcan los extremos 1–10 y 35–42 de la secuencia de beta amiloide. Ninguna cuantifica la molécula completa de 42 residuos. Por ese motivo he conservado los nombres de los precursores incluso cuando la asociación con lesiones resulta fuerte.

## Tres controles que cambian la interpretación

**Cuánto influye el procesado.** La matriz de 102 personas y 4.268 formas tiene rango 81. Faltan 21 direcciones independientes. Coinciden con las cinco de lote y las 16 de canal tras apartar las cuatro clases. La coincidencia es numérica y no identifica por sí sola el algoritmo original. En 20.000 simulaciones sin efecto real, eliminar esos términos conservando las clases y después ignorarlos en la prueba elevó al 8,69 % los positivos con p inferior a 0,05. Al incluir lote y canal en el modelo, la cifra fue del 4,91 %. Es una comprobación del método, no una estimación del porcentaje de errores en las publicaciones. [Nygaard y colaboradores](https://doi.org/10.1093/biostatistics/kxv027) describen este problema. Los resultados de la tabla de grupos de este informe ya incluyen los dos ajustes. En el modelo continuo solo tenemos los términos publicados. Sus correlaciones son exploratorias.

**Cuánto influye poder elegir entre miles de parejas.** Para el contraste clínico medio, VGF frente a CCK ocupa el primer puesto entre 409 familias con datos completos. La probabilidad de ver un máximo al menos tan extremo entre las 83.436 parejas fue 0,0171 en 19.999 rotaciones bajo un modelo esférico y ausencia global de asociación. Con la corrección de Holm entre parejas, p = 0,083 con error clásico y 0,549 con HC3. Los supuestos y preguntas son distintos. Ninguna prueba corrige todas las decisiones tomadas en el proyecto. Al ampliar a 641 familias que incluyen datos originalmente incompletos, la pareja pasa al tercer o cuarto puesto de 205.120. Al dejar un lote fuera y escoger sin verlo, es la primera en tres de seis selecciones. La confianza en la magnitud es mayor que la confianza en que sea una pareja única.

**Qué se midió realmente.** Las 21 formas corticales de CCK de Quinn no cubren ni un residuo de CCK‑8 madura, posiciones 96–103 de [UniProt P06307](https://www.uniprot.org/uniprotkb/P06307/entry). Tampoco lo hace el fragmento usado en el [trabajo de ADNI](https://pmc.ncbi.nlm.nih.gov/articles/PMC6425756/). Entre las 37 formas de VGF no aparece TLQP‑62 intacto. Los datos no resuelven si varió la síntesis, el procesamiento, la degradación, la liberación o la mezcla de células. Un [estudio pequeño de CCK cerebral](https://pubmed.ncbi.nlm.nih.gov/8872869/) midió otros productos, entre ellos CCK‑8 sulfatada, sin encontrar una diferencia clara. En el líquido cefalorraquídeo del estudio de Quinn faltan CCK y SST para repetir la razón. El resultado de VGF solo tampoco supera la corrección por 65 comparaciones.

## Qué contrastaría a continuación

La pregunta que merece otra cohorte es si, **a igual estado clínico inicial**, la diferencia anticipa un cambio de memoria, y si aporta más que VGF frente a otros precursores. El diseño tendría que medir las formas activas por separado, incluir lesión, cantidad de tejido y patología adicional, y reservar personas completas y centros para validar. En particular, un cambio del fragmento de CCK sin cambio de CCK‑8 sería compatible con un cambio de procesamiento. Una disminución comparable de muchos fragmentos largos también podría reflejar qué células o sinapsis han quedado.

El [reanálisis de los contrastes de Morgan](MORGAN_CRUCE.md) documenta además una columna duplicada. La regla principal de este informe compara R con D y C con F, de modo que no depende de la columna duplicada. Se incluye un borrador de consulta sin enviar. No se ha modificado ninguna fuente ni se ha comunicado una acusación.

**Cómo comprobarlo.** El paquete pequeño contiene el programa de las tablas de los autores, las decisiones cronológicas, las URL y las huellas. Los resultados prioritarios son `vf_tecnica_ajustes.tsv`, `vf_tecnica_rotacion.tsv`, `vf_dentro_puestos.tsv`, `vf_dentro_detalle.tsv` y `vf_rango_maduro.tsv`. El cotejo de [PXD037367](https://proteomecentral.proteomexchange.org/cgi/GetDataset?ID=PXD037367) se documenta por separado porque requiere leer archivos grandes. Ningún archivo de análisis proporciona una medida validada para decidir el tratamiento de una persona.
