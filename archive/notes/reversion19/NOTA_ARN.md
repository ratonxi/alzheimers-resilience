[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# El ARN que llega a la sinapsis

**Reanálisis del 20 de diciembre de 2026.** Comprobaciones de los suplementos y datos públicos de [Smukowski y colaboradores, PLOS Genetics 2024](https://doi.org/10.1371/journal.pgen.1011359) y un contraste adicional en [GSE12685](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE12685).

## Qué importa para investigar el alzhéimer

Cuando ARN de un mismo gen cambia más en una fracción enriquecida en sinapsis que en el tejido total, puede haber alteraciones de transporte, estabilidad, composición celular o de extracción. El primer paso es verificar qué señales se midieron. Aquí se detectan dos problemas concretos para reutilizar las listas. Las direcciones de cambio siguen siendo en gran parte reconocibles.

1. En la tabla S16 de ratón, los 548 valores de la columna de probabilidades se reconstruyen como conjunto. Solo dos mantienen la fila correspondiente bajo la regla reconstruida. Los 20 cambios con menor probabilidad tendrían solo tres nombres en común con los 20 primeros al leer la columna tal como está.
2. En los archivos de cuantificación depositados aparece al menos un transcrito asignable a 472 de los 548 genes. No podemos reconstruir los otros 76 con esos archivos. La anotación M29 encaja con los 116.758 identificadores de transcrito depositados. La M31 describe 116.543 de ellos por identificador exacto en la anotación primaria.

No hay constancia aquí de que el problema altere la lista como conjunto, los efectos individuales publicados ni la conclusión completa del artículo. La asignación reconstruida y la versión real empleada deberían contrastarse con el código original. No se ha contactado con los autores.

## Verificación rápida

Con Python 3, NumPy, SciPy y openpyxl, descomprimir y ejecutar en la carpeta del paquete

```text
python auditar_arn.py datos --source plos --out auditoria
```

La opción `--source pmc` permite usar las copias públicas de PubMed Central. Las del editor y del depósito coincidieron en SHA-256 en las nueve hojas utilizadas en esta comprobación. Se contrastan las probabilidades en las hojas S6, S11 y S16 y las diferencias publicadas en S4–5, S9–10 y S14–15. El programa comprueba sus huellas, lee directamente los libros, guarda información por gen y no usa datos individuales. Si los nueve archivos están ya en `datos`, se puede omitir la opción de descarga.

### Cómo se infiere la asignación

Para cada gen se designan los cambios log₂ al comparar alzhéimer con control en el sinaptosoma y el tejido total como s y h, con errores estándar v y u. La columna de cambio es Δ = s − h. El valor absoluto que reconstruye la ordenación es |s/(v+c) − h/(u+c)|. Multiplicándolo por una constante de tabla se obtienen las probabilidades bilaterales de una t de Student. La constante se determina con una sola pareja de rangos centrales. El resto de los valores se puede cotejar uno a uno.

| Tabla | c | Grados de libertad | Escala aproximada | Filas coincidentes | Coincidencias por valor |
|---|---:|---:|---:|---:|---:|
| Frontal humano S6 | 0 | 11 | 2,632277 | 1.195 | 1.195 |
| Temporal medio humano S11 | 1 | 7 | 11,099184 | 573 | 573 |
| Ratón S16 | 1 | 7 | 14,730669 | 2 | 548 |

Es una reconstrucción empírica de tres relaciones matemáticas. Al ordenar por separado, el error relativo máximo queda por debajo de 10⁻⁹. La separación de números consecutivos permite asignación única a esa precisión. Por ejemplo, la cifra más pequeña aparece con Apold1 en la fila 2 y corresponde al cálculo con las cuatro cantidades de Lars2 en la fila 102. En `arn_filas.tsv` se conserva la probabilidad publicada junto a la reconstruida, el rango y la correspondencia inversa. No se modifica la fuente.

## Qué queda en seres humanos

Cuando las dos fracciones proceden de una persona, sus errores pueden correlacionarse. Para preguntar si s y h difieren en su escala original, el error de Δ es √(u² + v² − 2ρuv). Para cualquier correlación entre −1 y 1 está entre |u − v| y u + v. Son límites por gen con los errores marginales publicados, sin estimar ρ ni suponer que un valor extremo se dé en todos los genes a la vez. La pregunta difiere del estadístico de ordenación de la tabla.

| Lista humana seleccionada | Filas | p < 0,05 aun en el peor caso | p < 0,05 si ρ = 0 | No llegan a p < 0,05 ni en el caso más favorable |
|---|---:|---:|---:|---:|
| Frontal | 1.195 | 12 | 130 | 228 |
| Temporal medio | 573 | 43 | 245 | 8 |

Se usa la aproximación normal bilateral. Hay además una sensibilidad t y escenarios para ocho valores de ρ en `arn_rho.tsv`. Ningún gen conserva significación al exigir el peor caso y Bonferroni de 30.000 pruebas. Las dos listas comparten 46 identificadores Ensembl y 25 en la misma dirección. De estos, cuatro pasan el umbral nominal simultáneo con ρ = 0 y ninguno para todo ρ. Los donantes de las dos regiones pueden coincidir. Solo están disponibles los resúmenes de genes seleccionados y no se interpreta la ausencia de una fila como ausencia de cambio.

## Qué permite reconstruir el depósito de ratón

En [GSE237258](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE237258) se publican 28 cuantificaciones de 14 pares. Las etiquetas se contrastaron entre ficheros, metadatos y S1. Se ensayaron 12 correspondencias de versiones de [GENCODE](https://www.gencodegenes.org/mouse/release_M31.html) mediante [UCSC](https://hgdownload.soe.ucsc.edu/goldenPath/mm39/database/). En M29 aparecen los 548 identificadores de genes de S16 con su versión. Entre los 76 sin transcrito registrado en las cuantificaciones, 59 corresponden a ARN largos no codificantes y dos a ARN ribosómicos mitocondriales. No implica que el tejido careciera de esas moléculas.

Se comparó la diferencia entre log₂(TPM + 0,5) de ambas fracciones dentro de cada ratón con las 3.003 asignaciones posibles de ocho frente a seis, recalculando el estadístico de Welch. No se usó la lista S16 para elegir genes de esta prueba. Es un análisis alternativo al modelo original de recuentos. La validez de la permutación supone intercambiabilidad bajo la hipótesis nula. Hay comprobaciones por sexo (630 asignaciones), otros filtros, omisión de cada animal, normalización, longitud y seudorrecuentos.

| Referencia | Genes elegibles | Con señal de S16 | Misma dirección que S16 | p nominal de permutación < 0,05 en todo el conjunto | Sobreviven a BH |
|---|---:|---:|---:|---:|---:|
| M31 | 14.717 | 468 | 467 | 959 | 0 |
| M29 | 14.739 | 472 | 471 | 962 | 0 |

En M31 la probabilidad de ver al menos 959 resultados nominales al redistribuir los grupos es 0,194. La cuenta por debajo de 0,01 y la suma de t² dan 0,151 y 0,227. En M29 se observa el mismo patrón. La gran concordancia de signo muestra consistencia con los cambios descritos en el mismo experimento. No proporciona una segunda replicación. El tamaño muestral limita la potencia, y la ausencia de una señal que supere los controles tampoco excluye alteraciones reales.

## Transferencia a otra colección humana

En las fracciones sinápticas de [seis casos incipientes y ocho controles](https://doi.org/10.1371/journal.pone.0004936) se empleó la escala dChip depositada, compatible con valores logarítmicos. Hay 12.404 genes con sonda unívoca. Las tres firmas de ARN humano no muestran concordancia suficiente en la colección receptora o en la comparación emparejada de ratón. Solo 13 genes de la intersección con signo común tenían correspondencia aceptada en esa plataforma humana. GSE12685 carece de un homogenizado emparejado.

NRN1 y EEF1A2 aumentan +0,807 y +1,115 unidades, pero con Holm de diez ambas dan 0,140. Los seis marcadores presinápticos suben en bloque. Frente a esa referencia los efectos son −0,099 y +0,210, con p de permutación 0,601 y 0,497. La aparente especificidad de NRN1 disminuye. Ninguna de las comparaciones de cantidad de ARN mide una sinapsis funcional.

## Reproducción completa

Con Python 3.12, NumPy, SciPy, pandas, requests y openpyxl

```text
python reproducir_arn.py datos --download --out resultados
```

Se usan 28 archivos de acceso abierto, unos 125 MB de descarga, enumerados junto a sus huellas en `fuentes_ARN.tsv`. Opcionalmente usar las copias locales y omitir `--download`. Los tres archivos de `paneles` son tablas fijas de correspondencia de sondas, panel mitocondrial y comparaciones agregadas de las fracciones de Elmkvist. Se suministran como entradas a la reproducción. El origen de los paneles es GPL96 con HGNC de julio de 2023, [MitoCarta 3.0](https://doi.org/10.1093/nar/gkaa1011) y [Elmkvist y colaboradores](https://doi.org/10.1021/acs.jproteome.5c01160). Las tablas de salida permiten auditar los contrastes sin enviar datos individuales. Puede aparecer un aviso de precisión de SciPy cuando un subgrupo tiene varianza muy pequeña. Las permutaciones de las pruebas principales se comprobaron también por álgebra independiente. Se preservan las decisiones fechadas y sus huellas.

Los archivos de trabajo distinguen `arn_*` (M31) y `arn29_*` (M29). La columna `p_fila` se transcribe del libro, `p_modelo` corresponde a la reconstrucción y `perm` a la prueba alternativa de permutación. En `arn_cotejo` la columna `representados` cuenta genes con transcrito asignable usando M29 como referencia de cobertura en ambas filas. `n` es el número de coincidencias evaluables en la versión de cada fila.
