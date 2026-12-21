[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Qué mide un distractor en el circuito de R7

**Aclaración a la tabla del 20 de diciembre.** Escribí «un solo ganador activo» y el equipo lo interpretó como «ganador único». En esa columna conté los ensayos en los que **una sola población registra todos los disparos**. Era necesario decirlo con esa precisión. Un grupo puede ganar aunque otros también disparen.

En la ventana de 200 a 600 ms después de finalizar la pista breve, los ocho grupos se observan en 19 células cada uno. Se cuentan sus disparos enteros. Con la pista correcta gana la población esperada en las 384 pruebas. Los siguientes resultados se refieren a las 384 pruebas con distractor, realizadas por separado en esas mismas redes.

| Condición | Dispara un solo grupo | Disparan varios y gana uno | Máximo único en total | AUC exacta |
|---|---:|---:|---:|---:|
| Referencia | 37 | 27 | 64 | 0,711 |
| Menor ganancia lenta y cambios de excitación y energía | 53 | 11 | 64 | 0,586 |
| Reducción de ambas ganancias | 55 | 9 | 64 | 0,570 |
| Aumento fuerte de la vía rápida | 29 | 35 | 64 | 0,769 |
| Restitución de la ganancia lenta | 58 | 6 | 64 | 0,547 |
| Cambio combinado | 26 | 38 | 64 | 0,797 |

En todas las ventanas y condiciones hay **372** casos con una sola población activa, **1.147** con actividad en varias y un máximo único, y **17** empates en el máximo entre poblaciones activas. Ninguna de las 1.536 presentaciones del distractor deja a los ocho grupos callados en las cuatro ventanas originales. En otras ventanas sí hay silencios. Se conservan en el denominador con fracción cero, y se publica también la versión limitada a los casos con actividad.

El empate que modifica el área bajo la curva ROC (AUC) es otra comparación. Se toma la fracción del grupo objetivo ante la pista válida y se compara con la fracción máxima ante el distractor, emparejando cada pista con cada distractor. Una fracción de 1 empata con otra de 1 aunque un ensayo tenga más actividad. En la referencia de la tabla, con las 64 pistas en el máximo posible, el resultado es (27 + 37/2) / 64 = 0,7109375. Cada empate suma medio punto. En la condición de mayor ganancia rápida hay pistas por debajo del 100 % y el cálculo utiliza los 4.096 cruces. La unidad de remuestreo sigue siendo la red.

La corrección del encabezado conserva las 24 áreas exactas de la auditoría. Los resultados revelan diferencias de actividad y distribución entre grupos. La pregunta de si se puede sustituir una respuesta por otra necesita el ensayo con dos pistas consecutivas, incluidas las versiones donde se retira la primera.

24 comparaciones y desglose de máximos (`r75_distractores.tsv`) · Control secuencial de la versión anterior (`r75_control_secuencia.tsv`) · Cálculo con enteros (`round7_fast_gaba_vs_peptidergic_dcv_circuit.py`) · Lector de contraste (`contraste.py`)
