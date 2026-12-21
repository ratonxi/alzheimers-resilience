[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Reproducir la comparación de 17.181 genes en tres estudios de ovillos

**20 de diciembre de 2026 · Datos humanos públicos · Análisis exploratorio**

La pregunta es si algún ARN cambia casi siempre en la misma dirección al comparar, dentro de la misma persona, una muestra con tau patológica y otra sin esa marca o distante de ella. La respuesta depende de lo que se muestrea. La dirección del cambio en la corteza no permite saber si una proteína protege, si es consecuencia de la lesión, si la célula está desconectada o si se recuperaría.

## Resultado que puede reproducirse desde las descargas

Esta versión independiente de los programas del proyecto prescinde del clasificador de tipos neuronales. En la corteza frontal usa todos los somas que pasan los mismos tres controles de calidad. Las otras dos series mantienen las preparaciones originales.

| Medida | Frontal BA9, 8 pares | Entorrinal II, 10 pares | Temporal superior, 10 pares | Signos conjuntos |
|---|---:|---:|---:|---:|
| RSRP1 | −22,16 % | −34,42 % | −8,80 % | Baja en 27 de 28 |
| LONP1 | +38,84 % | +22,74 % | +7,07 % | Sube en 27 de 28 |
| NRXN3 | +33,54 % | −37,07 % | +10,64 % | Sube en 17 de 28 |

Los porcentajes se calculan como 100 × (2 elevado a la media de diferencias log2 menos 1). Miden abundancias relativas o intensidades en cada experimento. Usar muestras enriquecidas en neuronas de capas 2/3 cambia la primera columna y deja a RSRP1 como único extremo de los 17.181. La tabla que se reproduce aquí evita depender de esas etiquetas.

## Cómo usar los archivos

- `resultados/ovillos_sin_modelo.tsv` contiene el resultado para cada gen. En las columnas de cada región, `pares_informativos` exige alguna lectura y `pares_completos` exige señal a ambos lados. En microarray son diez pares con intensidad positiva. `mas` y `menos` cuentan personas. `pct` expresa el cambio geométrico, excluyendo pares sin lectura en ambos lados.
- `resultados/ovillos_resumen.tsv` resume los conteos de intercambios y `resultados/r6_contraste_aislado.tsv` contrasta los resultados de dos programas. Las 51.543 comparaciones de recuentos de signos (17.181 genes × 3 criterios) coinciden.
- `sensibilidad/` contiene las tablas de 180 variantes del análisis original. Requieren las clasificaciones adicionales del proyecto. La reproducción portátil comprueba directamente las variantes sin etiquetas, no vuelve a entrenar los modelos.
- `r6_17181.tsv` fija la correspondencia de los símbolos comunes con los identificadores versionados de [GSE226901](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE226901). Se tomaron 13.900 símbolos del [material de la publicación](https://pmc.ncbi.nlm.nih.gov/articles/PMC10055287/) y se completaron 3.281 con el [atlas de Seattle](https://brain-map.org/consortia/sea-ad/our-data), uniendo por identificador estable y excluyendo ambigüedades. El programa comprueba las huellas SHA256 de esa tabla y de los seis archivos de entrada. Las tablas de salida son agregados y el paquete no contiene historias clínicas.
- `SHA256.txt` incluye la huella de cada archivo del paquete salvo el propio listado. Las notas en `decisiones/` documentan lo que se sabía al planificar cada control. Son registros locales y no constituyen prerregistro externo.

## Ejecución

Descomprimir en una carpeta nueva. Se requieren Python 3.11 o posterior y los cuatro paquetes de `requirements.txt`. Prueba realizada con Python 3.12 en una carpeta aparte. Las matrices originales son públicas y suman aproximadamente 352 MB. Se leen sin extraer el contenido del archivo TAR al disco.

```text
python -m pip install -r requirements.txt
python auditar_ovillos.py --descargar
```

El segundo comando descarga únicamente las entradas ausentes de los servidores HTTPS del NCBI. Si ya están descargadas, se pueden indicar una o varias carpetas de entrada y omitir la descarga.

```text
python auditar_ovillos.py --entradas datos --salida recalculo
```

Los resultados nuevos se escriben en `recalculo/`. Si cambia un archivo original se detiene el programa con la huella nueva para poder comprobar su versión. Los seis nombres, direcciones y huellas están en `auditar_ovillos.py`. El módulo `signos_exactos.py` se puede ejecutar por separado para verificar la aritmética en 105 problemas pequeños de resultado conocido por enumeración.

## Qué se compara exactamente

1. [GSE129308](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE129308), [Otero-Garcia y colaboradores](https://pmc.ncbi.nlm.nih.gov/articles/PMC9509477/). Solo las 16 bibliotecas de casos con dos marcas, AT8+ y MAP2+ AT8−. Al menos 1.000 moléculas y 500 genes, fracción mitocondrial inferior al 5 %. Quedan 14.756 y 20.148 somas. Se suman dentro de la persona y la marca. Se normaliza por el total de moléculas de todas las características.
2. [GSE4757](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE4757), [Dunckley y colaboradores](https://pubmed.ncbi.nlm.nih.gov/16242812/). Diez pares de capa II entorrinal del depósito. Se emparejan por título y se verifican las etiquetas. Intensidad log2, normalización por cuantiles de las veinte columnas con promedio de empates y mediana de sondas de símbolo único de [GPL570](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL570).
3. [GSE226901](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE226901). Zona de 50 µm del ovillo y tejido distante. La medida incluye el microambiente. De 58 bibliotecas, diez referencias quedan fuera de la normalización por mediana de cocientes de las 48 biológicas. El contraste usa diez pares de personas.

Para los recuentos se añade 0,5 antes de tomar logaritmos. Dos ceros en el mismo par reciben una diferencia de cero independientemente de los tamaños de las bibliotecas. El criterio `empate` aplica esta corrección. `ambos` solo usa los pares con lecturas en ambos lados. `centro` resta a cada cambio la mediana de cambios de los genes informativos de su par. Un empate no se incluye en el denominador de la prueba de signos, que usa tolerancia de 10⁻¹⁰.

## Por qué importa la corrección por búsqueda

Si un gen tiene 27 de 28 signos iguales, el valor bilateral de signos es 58/268.435.456 antes de considerar la búsqueda. Bajo una nulidad global estricta, se pueden intercambiar las dos etiquetas de cada par en bloque para todos los genes. La prueba pregunta en cuántos de esos 268.435.456 escenarios algún gen alcanzaría un resultado igual o más extremo. No supone independencia entre genes. Los genes con menos observaciones se comparan por su probabilidad binomial exacta, tratando como libres los intercambios en los empates. El resultado para la versión sin clasificador es 775.562 escenarios (0,289 %). Esta tasa incluye la búsqueda de los 17.181 genes en esa preparación.

El cálculo supone pares independientes e intercambiabilidad bajo la hipótesis nula. Si una técnica favorece sistemáticamente una etiqueta o una clase de ARN, o cambia la mezcla celular, esa hipótesis puede fallar. En las 180 preparaciones del análisis original, permitir elegir el mejor método eleva la fracción al 7,52 %. Tampoco se corrigen todas las preguntas que han motivado el estudio ni se demuestra una asociación en cada región por separado. Los tres estudios ya se habían inspeccionado. Se necesita replicar el contraste en nuevas personas y con otra técnica antes de atribuirle utilidad biológica o clínica.
