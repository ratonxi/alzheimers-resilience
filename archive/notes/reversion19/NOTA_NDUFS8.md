[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# ¿Qué diferencias entre personas resisten al cambiar la cantidad de placa de la muestra?

**20 de diciembre de 2026 · Nota exploratoria y comprobación autónoma.** Material para intentar refutar una observación cuantitativa. Ningún resultado de esta nota identifica un tratamiento ni permite inferir el estado de una persona viva.

## Qué se ha medido

Dos estudios publicaron intensidades de proteínas en recortes de tejido humano. Se intersectan las 1.407 accesiones de UniProt con datos completos en los cortes necesarios de los dos contrastes principales. Se prueban las dos direcciones de cada cociente A/B, en total 1.978.242.

* En [Drummond y colaboradores, 2026](https://doi.org/10.1186/s13195-026-02187-1) se compara corteza temporal inferior de 53 personas con alzhéimer (AD) y 36 con deterioro cognitivo leve (MCI). Cada una aporta una medición en placas y otra en tejido vecino. Hay también 62 controles con tejido sin placa para contrastes secundarios.
* En [el segundo estudio, 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC11742868/) se comparan 20 personas con alzhéimer de inicio tardío (LOAD) y 20 controles. El área muestreada incluye formación hipocampal y regiones próximas, entre ellas corteza temporal. Los casos tienen dos mediciones y los controles solo la de tejido sin placa. Se usan también los grupos de inicio temprano y síndrome de Down con demencia para comprobar la dirección de los efectos. Reutilizan los mismos controles.

Los grupos de referencia difieren, las regiones también y los estudios comparten investigadores y métodos. La pregunta se limita a la concordancia de dos contrastes. No se agrupan como una cohorte longitudinal.

## Resultado que merece intentar reproducir

En cada persona con AD se elige el recorte con el cociente **más alto** y en cada persona del grupo de referencia el **más bajo** disponible. Se intenta borrar una disminución en AD dando a cada persona la combinación más adversa para la hipótesis. Dos evaluaciones dan estos resultados.

| Contraste | Pares por debajo de 0,05 en los dos mapas | p de conjunción tras Bonferroni |
|---|---|---:|
| Diferencia de medias en log2, Welch unilateral | NDUFS8/HNRNPR y NDUFS8/GRHPR | 0,01232 y 0,01766 |
| Orden estricto entre personas, cota de U | NDUFS8/GRHPR y NDUFS8/ACOT9 | 0,01739 y 0,02106 |

La única coincidencia es **NDUFS8/GRHPR** (O00217/Q9UBQ7). La caída mínima de su media geométrica en las muestras es del 33,94 % en AD frente a MCI y del 60,61 % en LOAD frente a controles. El orden permanece en 1.673 de 1.908 cruces de personas (87,68 %) y 383 de 400 (95,75 %). Son 89 y 40 personas, respectivamente. Los cruces no son observaciones independientes. Se conserva el orden en 353 de 400 cruces para inicio temprano y 315 de 360 en el subgrupo de síndrome de Down con ambos datos disponibles.

El orden supera el 90 % en ambos contrastes principales solo para PRKCG/PDCD6 y PRKCG/S100B. Ninguno pasa el umbral corregido de U en ambos estudios. Una tercera evaluación cambia la pregunta a qué proteína tiene mayor intensidad dentro del mismo recorte. Ninguna regla de este tipo pasa la corrección con el contraste exacto de Fisher. TMEM163/STMN2 obtiene la mayor de las fracciones mínimas de acierto de los cuatro grupos. La comparación entre intensidades de dos proteínas carece de una escala molar común.

## Alcance matemático

Si el recorte i tiene valores positivos aᵢ y bᵢ, para pesos wᵢ no negativos compartidos por ambas proteínas, con alguno positivo, la razón ∑wᵢaᵢ / ∑wᵢbᵢ es una media de aᵢ/bᵢ con pesos proporcionales a wᵢbᵢ. Por eso está entre los extremos. Se admiten factores de concentración arbitrarios y positivos por recorte, iguales para todas sus proteínas. Los pesos pueden ser distintos en cada persona. Solo se acotan mezclas de las dos intensidades publicadas al volver de log2 a lineal. La proteína puede tener otras distribuciones fuera de esos recortes y el procesado puede alterar su recuperación de forma selectiva.

* La diferencia media de log2 entre máximos de los casos y mínimos de las referencias es el máximo alcanzable en la muestra para esa dirección. Convertir con 100 × (2^d − 1) da el cambio de medias geométricas. No es un intervalo de confianza para la población. La prueba aproximada de Welch evalúa esa diferencia de extremos y usa errores separados.
* El número de veces que un máximo de AD es estrictamente inferior a un mínimo de referencia es cota inferior de U para todo reparto admisible. En particular lo es para la medición sin placa de todos. Bajo intercambiabilidad de esa medición entre grupos e independencia de personas por estudio, la cola superior de la distribución exacta de U da una p conservadora para la cota. Los cruces empatados no se cuentan. Desempatar el recorte sin placa al azar tampoco puede reducir U por debajo de la cota. El cálculo principal usó recurrencia de palabras binarias y esta comprobación usa los coeficientes del polinomio binomial gaussiano.
* Se exige efecto en las dos series mediante la mayor de las dos p unilaterales por orientación, que se multiplica por 1.978.242 y se limita a 1. El ajuste es interno a cada criterio. Los criterios dependen de los mismos datos, se eligieron con resultados previos a la vista y el ajuste no cubre toda la exploración. Son resultados generadores de hipótesis. Las diferencias de selección clínica, composición celular, lote o calidad pueden violar la comparabilidad entre grupos.

## La principal objeción

En el temporal inferior, el cociente está por encima de los controles en MCI incluso en el extremo inferior (+22,39 %) y por debajo en AD incluso en el superior (−19,15 %). La fila `extremo_inferior` da este primer límite en porcentaje y las filas `par` dan los superiores. La proporción de las proteínas completas cuya media de MCI queda fuera del intervalo entre las medias de AD y controles es 1.698/2.121. La desviación típica intramuestra de las 2.121 intensidades log2 sin placa es mayor en MCI que en AD en 1.890 de 1.908 comparaciones y supera a los controles en 2.171 de 2.232. El efecto también aparece en tejido con placa. La señal de grupo es extensa. Hay poco solapamiento para corregir estadísticamente esta diferencia.

Un punto de datos por persona impide concluir que haya un pico de compensación seguido de un colapso. Tampoco basta la disminución de NDUFS8 para establecer una pérdida selectiva de función del complejo I. El [descenso general del contenido mitocondrial](https://pmc.ncbi.nlm.nih.gov/articles/PMC9118667/) y la [relación de NDUFS8 con hipoperfusión en modelos animales](https://pmc.ncbi.nlm.nih.gov/articles/PMC12679367/) ya se han investigado. Una prueba independiente útil mediría función del complejo I, contenido mitocondrial y ambos componentes del cociente en la misma región y en las mismas personas con lotes equilibrados y carga de lesiones solapada. Esta nota propone un análisis de mezclas, sin reivindicar prioridad bibliográfica.

## Repetición

Python 3.10 o posterior, `numpy`, `scipy` y `openpyxl`. Desde la carpeta descomprimida, ejecutar

```text
python auditar_mapas.py fuentes --download --salida comprobacion.tsv
```

El programa descarga exclusivamente los dos libros públicos, comprueba los SHA-256 de `auditar_itg_vgf.py` y escribe resultados agregados. Si los libros ya están en `fuentes` se puede omitir `--download`. Usar `--breve` evita el barrido completo. La segunda implementación comprueba las identidades y los recuentos con aserciones.

* [Tablas 1 y 2 de 2026](https://pmc-oa-opendata.s3.amazonaws.com/PMC13871843.1/13195_2026_2187_MOESM5_ESM.xlsx). [Cuarta hoja sin imputar de 2025](https://pmc-oa-opendata.s3.amazonaws.com/PMC11742868.1/401_2025_2844_MOESM10_ESM.xlsx).
* `resultados.tsv` es un registro de filas de longitud variable sin cabecera. La primera columna identifica el cálculo. En `par` siguen el alias, dos accesiones, dos grupos, tamaños, recuentos con A < B en todos los cortes del primer grupo y A > B en todos los del segundo, cruces ordenados, cruces totales, fracción, cambio geométrico porcentual y p de Welch y U sin ajustar.
* En `dispersion` siguen recorte, referencia, conjunto usado, número de proteínas, tamaños de MCI y referencia, medias de sus desviaciones típicas, cruces favorables y fracción. En `todo` se omiten los valores ausentes al calcular cada desviación.
* `orientaciones` da el total. `orden_minimo` da el mejor par por orden interno y cuatro aciertos. `fisher_min` da la menor p de conjunción sin ajustar. `Welch_Bonf` y `U_Bonf` dan accesiones y p corregida. `U90` da las accesiones y los cruces favorables en 2026 y 2025.
