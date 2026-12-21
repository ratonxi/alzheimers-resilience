[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Comparar las señales de expresión y de resiliencia a lo largo de cada región

21 de diciembre de 2026. **La genética deja dos explicaciones en competencia en el cromosoma 18.** Algunas variantes están muy cerca del comienzo del ARN de ATP8B1 y sus asociaciones con ese gen apuntan en la misma dirección en cuatro fuentes. El dibujo conjunto de las asociaciones se parece más al de NEDD4L si aceptamos efectos de expresión variables entre fuentes. Al exigir el mismo sentido y tamaño de efecto, la coincidencia se debilita mucho. No hay base para elegir una intervención que suba o baje ninguno de los dos.

[Plan](R84_GENETICA_LOCAL.md) · [Control antes del cruce](R84_GENETICA_LOCAL_CONTROL.md) · [Antecedentes](R84_GENETICA_RESULTADOS.md) · [Ubicación en la cromatina de Chicago](R84_LIU_RESULTADOS.md)

## Lo que dice cada variante

Se cruzan los [resultados de expresión de SingleBrain](https://zenodo.org/records/14908182) con las [cuatro tablas públicas de NG00156](https://dss.niagads.org/datasets/ng00156/). En el [estudio original](https://pmc.ncbi.nlm.nih.gov/articles/PMC7447518/), COGRES mide la cognición por encima o debajo de lo esperado por la carga de amiloide. GLOBALRES combina información de resiliencia y educación. El sufijo NC restringe la comparación a los participantes cognitivamente normales. El desenlace primario es COGRES en la población completa. La asociación con GLOBALRES_NC puede depender de la educación o de la selección del subgrupo.

En Ext5, una población de neuronas excitatorias, los valores p de expresión de la tabla son los de efectos aleatorios. Los signos cuentan las estimaciones positivas y negativas para el alelo que figura en la tabla de expresión, sin extender el signo a ninguna de las dos medidas de resiliencia.

| Marcador | ATP8B1 | Signos | NEDD4L | Signos | Combinada NC | Cognitiva total |
|---|---:|---|---:|---|---:|---:|
| rs2571244 | 2,60 × 10⁻⁶ | 4+, 0− | 5,38 × 10⁻⁶ | 2+, 2− | 2,26 × 10⁻⁸ | 0,000416 |
| rs2571221 | 1,17 × 10⁻⁶ | 3+, 0− | 7,61 × 10⁻⁷ | 2+, 1− | 6,01 × 10⁻⁷ | 0,001171 |
| rs2571218 | 2,24 × 10⁻¹⁰ | 4+, 0− | 0,127 | 2+, 2− | 0,0560 | 0,475826 |

El marcador más asociado con el ARN de ATP8B1, rs2571218, está poco correlacionado con el pico de resiliencia en la referencia europea, r² = 0,1495. Existe la posibilidad de que ese gen tenga más de una señal. El z de efectos fijos de NEDD4L para rs2571244 es 2,49, p = 0,0128. En el modelo de efectos aleatorios la p es mucho menor porque ese modelo puede recoger diferencias entre fuentes. De ahí que una tabla de valores p pequeños sin los signos sea insuficiente.

Comparación de componentes y exclusiones (`r84_afinidad_fuentes.tsv`) · Estadísticos de las variantes (`r84_afinidad_variantes.tsv`)

## Comprobación a lo largo de la región

Para cada gen se compararon cinco explicaciones. Puede faltar señal en ambos rasgos, haberla solo en uno u otro, haber dos sitios distintos, o haber un mismo sitio para ambos. La tabla da el **peso relativo de la explicación de sitio compartido** entre las cinco, con la parametrización fijada en el plan. Es una sensibilidad a supuestos, sin una probabilidad calibrada de causalidad.

| Gen | Región y medida | Sitios comunes | Expresión con efectos aleatorios | Expresión con efectos fijos | Con el desenlace cognitivo primario y efectos aleatorios |
|---|---|---:|---:|---:|---:|
| ATP8B1 | 18, combinada NC | 1.958 | 0,0089 | 0,0022 | 0,0047 |
| NEDD4L | 18, combinada NC | 1.958 | 0,6744 | 0,0452 | 0,1996 |
| FMNL3 | 12, cognitiva NC | 987 | 0,5443 | 0,4176 | 0,0208 |
| VGF | 7, cognitiva total | 2.040 | 0,0056 | 0,0017 | 0,0056 |
| RUNX2 | 6, cognitiva total | 1.181 | 0,0008 | 0,0008 | 0,0008 |
| SCG2 | 2, cognitiva total | 1.673 | 0,0037 | 0,0037 | 0,0037 |

Para las estimaciones fijas se dispone de 1.018 sitios en FMNL3 y de 2.041 en VGF. Para ATP8B1, la explicación de dos señales distintas recibe peso 0,9892 con los efectos aleatorios. Para NEDD4L, variar los supuestos de amplitud del efecto y de frecuencia de señales compartidas lleva de 0,152 a 0,954. Al excluir 23 marcadores de alta correlación con rs2571244 queda 0,648 con el ajuste base. Eso hace poco probable que todo dependa solo de una fila, pero persiste el problema de la discordancia entre fuentes.

En la región de FMNL3 el máximo de expresión de IN4 es rs12306481, p = 1,78 × 10⁻⁶, con dos estimaciones negativas y una positiva. Eliminar 39 variantes próximas muy correlacionadas con el pico cognitivo reduce el peso compartido a 0,463. FAIM2, KMT2D y TMBIM6 quedan por debajo de 0,008 en la comparación base con la cognición en NC. Para VGF, RUNX2 y SCG2 se usan posiciones con ambas mediciones. La ausencia de algunos marcadores principales en el GWAS limita la conclusión. Este análisis no pone en duda por sí mismo las relaciones observadas en los núcleos o la proteómica.

[Resultados de todos los genes y modelos](../../tables/reversion19/res/r84_afinidad_pruebas.tsv) · [Supuestos cambiantes](../../tables/reversion19/res/r84_afinidad_prior.tsv) · [Exclusiones](../../tables/reversion19/res/r84_afinidad_omision.tsv)

## Cómo se controlaron las fuentes de error

Se leyeron los intervalos completos de los dos ficheros de [SingleBrain](https://www.nature.com/articles/s41588-026-02541-x), primero por bloques comprimidos y después por posición. En las zonas de 18, 12, 7, 6 y 2 entraron respectivamente 35.539, 102.304, 212.826, 114.345 y 43.898 filas gen por variante. Se contrastaron los máximos con los archivos de resumen. Hubo que comprobar alelos y la conversión de coordenadas entre ensamblajes en ambos sentidos. Dos rótulos del mismo sitio y gen se contabilizan una vez. Los duplicados que pudieron cruzarse tenían p aleatoria igual a uno. Al quitar posiciones duplicadas, exigir tres fuentes y p estrictamente entre cero y uno, los pesos de ATP8B1 y NEDD4L son 0,0090 y 0,6761. Sin palindrómicos son 0,0087 y 0,7051.

El valor z aleatorio no tiene un signo de efecto común interpretable en estos archivos. Para dirección se usan los componentes con error positivo. Se descartan los campos heredados `mismo_signo` y `discordante` del diagnóstico de lectura. Las estimaciones agrupadas quitando una fuente cada vez son descriptivas y no reconstruyen el ajuste por solapamiento de personas. Tampoco se conoce la fase alélica del GWAS de resiliencia a partir de sus p.

La comparación se inspira en la lógica de [Giambartolomei y colaboradores](https://doi.org/10.1371/journal.pgen.1004383). Se usó un modelo simplificado de una señal máxima por rasgo, con prior normal en unidades de error estándar y el mismo parámetro en ambas tablas porque el GWAS suministra solo valores p. Se ensayaron anchuras de 2, 4 y 8, probabilidad inicial por rasgo de 10⁻⁴ y compartida de 10⁻⁷, 10⁻⁶ y 10⁻⁵ por marcador. La referencia usa 4 y 10⁻⁶, con radio de 500 kb. La suma sobre pares de variantes diferentes se contrastó con enumeración directa. El procedimiento no reproduce un análisis completo de colocalización con varias señales ni tiene en cuenta todo el solapamiento entre cohortes.

Inventario 18, 12 y 7 (`r84_local_ext18_in12_in7_origen.tsv`) · Inventario 6 y 2 (`r84_local_in6_in2_origen.tsv`) · [Lectura de intervalos](../../code/reversion19/r84_gen_local.py) · [Cálculos](../../code/reversion19/r84_gen_afinidad.py) · [Protocolo de la segunda señal](R84_SEGUNDA_SENAL.md)
