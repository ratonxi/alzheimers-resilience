[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Una respuesta en horas que se puede contrastar en tejido humano

21 de diciembre de 2026 · R90 · [Hipótesis inicial](R90_ACTIVACION.md) · [Plan de comparación](R90_COMPARAR.md) · [Seguimiento del cociente](R90_RAZON.md)

**VGF y SCG2 suben juntos tras la activación en dos estudios de neuronas humanas en cultivo. VGF sube más.** La diferencia se observa dentro de las mismas líneas. Se corresponde con un cambio del ARN que puede ocurrir en horas aunque el inicio del gen VGF ya esté accesible. Esto permite preguntar si una parte de las diferencias entre cerebros guarda relación con el estado de la neurona cuando se recogió el tejido.

La observación no demuestra recuperación de una célula enferma. Activación, estrés de la preparación, estabilización de un ARN y maduración pueden modificar los recuentos. Faltan, entre otras cosas, una medida funcional y una medida tras la retirada del estímulo. Aumentar la actividad de una neurona tampoco equivale a mejorar su función.

## 1. Comparación dentro de línea

La unidad es la línea celular. En las dos líneas con varias réplicas se da el mismo peso final a cada línea. Se calcula cuánto se multiplica el cociente de ARN VGF/SCG2 de cada par y se promedian los logaritmos. Los factores de la tabla son medias geométricas de esos cambios, sin añadir constantes.

| Datos | Primer cambio | Cambio a 4 h | Líneas al alza a 4 h | p bilateral por línea a 4 h |
|---|---:|---:|---:|---:|
| [Boulting, 4G](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE136656), inhibidoras | ×1,93 a 1 h, 3 líneas | ×2,66 | 4/4 | 0,125 |
| [H1 y F2](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE196855), inhibidoras | ×4,03 a 45 min | ×11,50 | 2/2 | 0,50 |
| H1 y F2, excitatorias | ×3,30 a 45 min | ×17,91 | 2/2 | 0,50 |

En 4G a 15 minutos todavía no hay aumento del cociente (×0,974). A dos horas se observa ×2,26 en las cuatro líneas. En la otra serie subió en los cinco pares de réplicas de cada clase a cuatro horas. Esas dos clases proceden de las mismas líneas. Los tres resultados de la tabla no son tres poblaciones independientes. Las p son las mínimas posibles con cuatro y dos líneas en esta prueba bilateral. **El acuerdo de dirección es útil para generar una predicción. El tamaño de la muestra no permite estimar de forma fiable la frecuencia de la respuesta en la población.**

[Valores y sensibilidades](../../tables/reversion19/res/r90_razon_lineas.tsv) · [Comparación con otros 50 genes](../../tables/reversion19/res/r90_razon_otros.tsv) · [Controles por abundancia basal](../../tables/reversion19/res/r90_razon_abundancia.tsv)

## 2. Qué cambia en cada gen

En 4G, los contrastes de los autores frente al inicio dan estos factores con [GRCh38 y cuatro líneas](https://pmc.ncbi.nlm.nih.gov/articles/PMC7933108/). El primer tiempo se apoya en cuatro líneas, el de una hora en tres.

| Tiempo | VGF | SCG2 |
|---|---:|---:|
| 15 min | ×0,93 | ×0,97 |
| 1 h | ×2,83 | ×1,50 |
| 2 h | ×4,12 | ×1,75 |
| 4 h | ×5,70 | ×2,01 |

En [el otro estudio](https://pmc.ncbi.nlm.nih.gov/articles/PMC9219592/) la media aritmética de FPKM de VGF en inhibidoras pasa de 32,29 a 998,66 a cuatro horas (×30,92) y la de SCG2 de 47,47 a 123,18 (×2,59). En excitatorias los factores son ×40,20 y ×2,45. Cambian técnica, tipo de célula, escala y valor de partida. Esos factores de medias, los estimadores de expresión diferencial de 4G y los cocientes emparejados de la primera tabla son medidas distintas. La serie 1G comparte material con 4G. Su segundo ensamblaje comprueba anotación.

Para evitar elegir solo genes de interés se cruzaron **21.039 símbolos**. A cuatro horas, 919 tienen cambio de igual signo en las dos series de inhibidoras y pasan BH al 5 % sobre el mayor valor p de ambos estudios si los signos coinciden. Suben 500 y bajan 419. La correlación de rangos entre cambios es 0,442. VGF alcanza q conjunta de 0,00237 y SCG2 de 0,0108. Al primer tiempo comparable los genes concordantes tras corrección son 21. En la serie de FPKM se usa un contraste t de cinco pares sobre log₂(1 + FPKM), que caracteriza la repetibilidad en esas preparaciones. La q conjunta hereda esa limitación. No sustituye a la prueba por líneas.

A las cuatro horas, entre genes con cuentas positivas en todos los pares y usando cambios dentro de línea, VGF ocupa el puesto 27 de 16.076 en 4G, el 9 de 16.220 en H1/F2 inhibidoras y el 6 de 15.594 en H1/F2 excitatorias. En los tres contrastes supera a los 200 controles más cercanos en abundancia inicial. Estos rangos no comparan eficacia terapéutica.

4G y 1G (`r90_act_boulting.tsv`) · H1 y F2 (`r90_act_inducidas.tsv`) · Cobertura (`r90_act_cobertura.tsv`) · Concordancia global (`r90_act_comparacion.tsv`) · Filas de interés, mejores posiciones y q ≤ 0,10 (`r90_act_conjunta.tsv`)

## 3. La región inicial de VGF ya tiene un pico

Los seis archivos públicos de [GSE196854](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE196854) corresponden a **una sola línea, H1**. AD designa el método de inducción de neuronas GABAérgicas con ASCL1 y DLX2. Los registros de muestras terminan en 45 min para el punto intermedio, aunque la ficha de tiempo, los archivos de picos y el [artículo](https://pmc.ncbi.nlm.nih.gov/articles/PMC9219592/) indican 30 min para ATAC. Se conservan las dos etiquetas.

En ambos tipos, al inicio, en el tiempo intermedio y a 90 minutos, hay picos reproducibles que cubren las **201 bases** examinadas alrededor del inicio de VGF (GRCh38, chr7, intervalo de base cero [101165467, 101165668)). La región de 500 bases con rs2437035 en ATP8B1 también queda cubierta al inicio en ambas clases y en cinco de los seis archivos en total. Las regiones de Chicago con rs2571221 y rs2571244 no se solapan con picos en estos seis archivos. La ausencia de una llamada depende del umbral y la cobertura. No se ha medido el cambio de accesibilidad relativa a partir del tamaño de los picos.

Tiempos de las 18 muestras (`r90_bed_tiempos.tsv`) · 209 regiones en seis archivos (`r90_bed_picos.tsv`) · Controles de cobertura (`r90_bed_cobertura.tsv`)

## 4. La predicción

Una explicación que merece un contraste es que VGF refleje un componente de activación que se superpone a las diferencias en la maquinaria de secreción. Eso explicaría por qué se mueve más que SCG2 aun cuando ambos están presentes. Un tejido puede contener muchas neuronas capaces de expresar estos genes y registrar poco ARN en un momento determinado. Otra explicación es que la mezcla de células y la preservación del ARN produzcan el mismo aspecto. Para separarlo quedan fijadas dos comprobaciones.

1. En cultivos adicionales contrastar el cociente dentro de cada grupo y las variaciones de accesibilidad y de composición celular. Usar grupos completos sin atribuirles identidad de donante.
2. En tejido humano calcular un [índice de 100 genes que suben y 100 que bajan](R90_ACTIVIDAD_ADULTA.md) elegidos en los dos cultivos sin usar VGF, SCG2 ni los otros 49 genes del panel. Comparar su relación con cada gen además del cociente, la edad, el estado del tejido y la función en vida donde existan esas medidas. No se puede extrapolar el cambio de ARN a la cantidad de péptido liberada.

Código de cálculo en Colab · [Comparación](../../code/reversion19/r90_comparar.py) · [Cociente](../../code/reversion19/r90_razon.py) · [Picos](../../code/reversion19/r90_picos.py) · [Construcción del índice](../../code/reversion19/r90_programa.py) · Componentes (`r90_act_modulos.tsv`)
