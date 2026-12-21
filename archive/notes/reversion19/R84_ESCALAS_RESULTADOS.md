[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Qué cambia al pasar de núcleos a personas

21 de diciembre de 2026. **En Seattle, RUNX2 y la accesibilidad de una región del gen VGF varían en sentido contrario entre ciertas muestras de Pvalb. En el interior de cada subtipo de la misma persona, la correlación es muy pequeña.** Algo que afecta a muchos núcleos de una muestra puede producir este patrón. Los datos no permiten afirmar que RUNX2 cierre esa región de VGF en la neurona.

[Plan de escalas](R84_ESCALAS.md) · [Extensión a SCG2 y VGF](R84_SCG2_ESCALAS.md) · [SEA-AD](https://brain-map.org/consortia/sea-ad/our-data) · [Atlas prefrontal](https://doi.org/10.5281/zenodo.20834804).

## RUNX2 en el giro angular

Partimos de un resultado seleccionado al explorar Seattle. Hay 8.022 núcleos de 37 personas con al menos 50 núcleos válidos de Pvalb en el giro angular. Para cada persona calculé la fracción de núcleos en que se ve RUNX2 y la fracción en que se detecta el pico de accesibilidad que contiene el inicio de VGF. El ajuste incluye los logaritmos del número de núcleos y del promedio de moléculas de ARN y de fragmentos por núcleo, además de un indicador de lesiones altas. Las correlaciones y las pruebas con error robusto HC3 aportan información diferente, especialmente si una persona tiene mucho peso.

| Comparación entre personas | r parcial | p de Holm sobre 55.687 pruebas |
|---|---:|---:|
| Fracciones detectadas, sin ajustes | −0,409 | 1,000 |
| Fracciones con ajuste de calidad y lesiones | −0,758 | 0,000270 |
| Con ajuste anterior y tres componentes de mezcla de subtipos | −0,734 | 0,0460 |
| Con ajuste y descontando el perfil de cada subtipo en las otras personas | −0,767 | 0,000685 |
| Logaritmo de moléculas de RUNX2 por millón, sin ajustes | −0,714 | 0,115 |

La última fila recupera el cálculo anterior al ampliar la corrección por el número de pruebas. En la segunda, ninguno de los 50 intervalos externos dio una asociación tan intensa en valor absoluto. La más negativa fue −0,609. La comparación directa del pico frente a la media de otros 50 intervalos da r = −0,748, con p ajustada de 1. No podemos declarar que el efecto sea exclusivo de esa ventana. La selección previa del giro angular sigue importando.

Dividí los núcleos dentro de persona y subtipo para medir el ARN en unos y la accesibilidad en otros. En las 100 comparaciones del ajuste principal el signo se mantuvo negativo y la mediana fue −0,650. Son los mismos 37 participantes. En la colección prefrontal, con una ventana más estrecha y otro diseño, la estimación ajustada de Pvalb fue −0,039 en 307 personas, p = 0,511. Esta diferencia limita la generalización.

### De dónde procede la covariación

Descompuse exactamente varianzas y covarianzas en la misma escala de detección, con el mismo peso por persona. Al dividir cada covarianza por la varianza total de RUNX2, las contribuciones a la pendiente se suman. Las correlaciones de los distintos niveles tienen denominadores propios.

| Nivel sin ajustes | Fracción de la varianza de RUNX2 | r en ese nivel | Contribución a la pendiente total |
|---|---:|---:|---:|
| Diferencias entre personas | 2,54 % | −0,409 | −0,02651 |
| Diferencias de subtipo dentro de persona | 14,78 % | +0,031 | +0,00607 |
| Núcleos del mismo subtipo de una persona | 82,68 % | −0,012 | −0,01641 |
| Total | 100 % | −0,022 | −0,03685 |

Al retirar una tendencia común de profundidad y diversidad de ARN, picos y fragmentos, la correlación entre personas es −0,754 y la interna −0,024. El número de núcleos no compensa la escasez de personas. El resultado motivó [la prueba entre regiones de la misma persona](R84_REGION_PERSONA.md).

Modelos entre personas (`r84_escalas_personas.tsv`) · Descomposición (`r84_escalas_capas_sea_Pvalb.tsv`) · Mitades separadas (`r84_escalas_mitades.tsv`) · Controles externos (`r84_escalas_controles.tsv`) · [Código](../../code/reversion19/r84_escalas.py).

## El cociente entre VGF y SCG2 se repite mejor que su coincidencia en una célula

La matriz de ARN más numerosa de Seattle permite conservar personas con pocos núcleos que expresen VGF. Mantuve al menos 50 núcleos comparables de cada clase, región y persona. La diferencia entre los logaritmos de VGF y SCG2, calculados con 0,5 más la cuenta por millón, comparte una señal importante entre regiones. Para 75 personas con medición en Pvalb de temporal medio y frontal, la correlación de rangos ajustada por calidad fue 0,640. El orden de Pvalb también se parece al de las otras tres clases combinadas en el mismo tejido, con r = 0,688 en temporal medio y 0,721 en frontal. Parte de esa señal puede corresponder a la persona, al estado del tejido o a la preparación. El [exceso de coincidencia en un mismo núcleo](R84_SCG2_MEMORIA_RESULTADOS.md) tuvo mucha menos estabilidad.

**¿Se relaciona con la evolución de la memoria?** Comparé los rangos con la pendiente de memoria previa al fallecimiento. Las 60 personas de temporal medio y las 61 de frontal tienen también los datos para ajustar por edad, sexo, escolaridad, Braak, CERAD, hemisferio, volumen cortical y volumen del temporal inferior. Son conjuntos con solapamiento. La detección se igualó a 4.000 moléculas leídas. Se conservaron los ceros.

| Medida en Pvalb | r parcial en temporal medio | r parcial en frontal |
|---|---:|---:|
| Detección de VGF | +0,087 | +0,049 |
| Detección de SCG2 | +0,081 | −0,054 |
| Diferencia de logaritmos de VGF y SCG2 | +0,066 | −0,006 |
| Semisuma de los logaritmos | +0,141 | −0,007 |

Ninguna de las ocho pruebas supera la corrección. Las ocho aumentaron el error cuadrático al retirar por turno una persona y predecir su pendiente, entre 0,74 % y 5,07 % frente a las variables clínicas y anatómicas solas. Cuando se exigen tres detecciones esperadas de VGF, la primera medida en frontal da r = −0,413 con 46 personas y p nominal 0,036. Al incluir a las 15 restantes resulta +0,049 con p = 0,777. Hay una sensibilidad clara a la selección. Los datos no identifican por sí solos la causa del cambio.

Memoria y abundancias (`r84_niveles_abundancia.tsv`) · Efectos de la selección (`r84_niveles_seleccion.tsv`) · Regiones y clases (`r84_niveles_pares.tsv`) · Contraste con otras neuronas (`r84_niveles_coherencia.tsv`) · [Código](../../code/reversion19/r84_niveles.py) · [Péptidos de Chicago](R84_CHICAGO_RESULTADOS.md).

La tabla de Seattle mide ARN de núcleos clasificados como Pvalb. La de Chicago mide fragmentos peptídicos en tejido mixto del giro angular. Coinciden los nombres de los genes, pero la diferencia de poblaciones, materiales y desenlaces impide presentar el análisis de Chicago como validación directa de esta medida.
