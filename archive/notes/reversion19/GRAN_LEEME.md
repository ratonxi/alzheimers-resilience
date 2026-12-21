[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Revisión de graninas y señales sinápticas · 20 de diciembre de 2026

Empezar por [la síntesis con tablas e interpretación](R6_NOTA_GRANULOS.md). El registro (`REGISTRO_164.md`) permite localizar los controles y las cifras que relativizan los resultados. El paquete se centra en el análisis de las diez series y el contraste con Seattle, tejido humano y terminales sinápticas. Los protocolos fechados tienen huellas locales. Los hallazgos son exploratorios. No es una herramienta para tomar decisiones médicas.

## Dos comprobaciones portátiles

Se probaron con Python 3.12, NumPy, pandas, SciPy y python-calamine. El primer programa no necesita python-calamine. Ambos se ejecutan sin la opción `-O` desde la carpeta extraída. El primer paso solo lee tablas agregadas y contrasta sus SHA-256. Verifica los cálculos de intervalos, tamaños, signos, las doce selecciones por procedencia, permutaciones a partir de sus conteos, ajustes de Holm, descomposición de pendientes y la correspondencia con los resultados de la segunda lectura guardada.

```text
python auditar_graninas.py
```

El segundo lector empieza en dos libros públicos originales con tamaño y huella esperados. Reproduce desde las mediciones de origen cuatro contrastes de péptidos, doce de proteína frontal y cuatro de ARN frontal. Usa asignaciones técnicas distintas de las de los programas del proyecto y no necesita archivos personales ni credenciales. Necesita espacio para unos 232 MB de entrada y memoria para el libro grande. Para no descargar, se pueden indicar varias carpetas de entrada después de `--entradas`. El otro método permite obtener los archivos desde el depósito público. Si se usa `--solo-peptidos`, se necesitan solo 3,6 MB y se verifican cuatro resultados.

```text
python auditar_graninas_fuentes.py --entradas CARPETA_DE_PODVIN CARPETA_DE_JOHNSON
python auditar_graninas.py --fuentes recalculo_fuentes.tsv
```

```text
python auditar_graninas_fuentes.py --descargar
python auditar_graninas.py --fuentes recalculo_fuentes.tsv
```

La primera fuente es [Podvin y colaboradores](https://pmc.ncbi.nlm.nih.gov/articles/PMC9264367/), suplemento 004, señal de espectros de fragmentos endógenos. Se unen las dos mediciones técnicas de cada persona y se conservan solo asignaciones únicas sin señuelos. La segunda es [Johnson y colaboradores](https://pmc.ncbi.nlm.nih.gov/articles/PMC8825285/), suplemento MOESM3, tablas 2 y 19. En la tabla 2, el análisis por banco usa lotes con ambos grupos clínicos, etiquetas originales y marcadores de tipos celulares y sinapsis disponibles. La comparación no iguala a las personas una por una por Braak. La tabla 19 es ARN procesado y usa las muestras con los ocho genes medidos. Los contrastes de ARN se dejan en la escala del libro. Las dos fuentes no tienen la misma comparación clínica.

## Dónde están los datos

- En `resultados` están los resúmenes sin identificadores de participantes. Los separadores son tabuladores y el separador decimal es el punto. Los recuentos se refieren a unidades del contraste. No sumar repetidos entre estudios.
- En `r6_granulos_datos.tsv`, `S` significa clase Sst, `P` clase Pvalb y `E` excitadoras L2/3 IT. La columna `clase` usa `S-E` para la resta entre tipos. En `senal` se usan `gr_ves` para G, `quita_VGF` para la componente S y `VGF_SCG` para V. La letra S de la clase y la componente S son variables diferentes. El valor base usa 0,5 de pseudocuenta. `r` en esta tabla es de rangos ajustados y `b` es la pendiente en escala log₂. Los intervalos de las pendientes se recalculan desde `r6_gran_perm_quita.tsv`. Las columnas `cambio` ya incorporan el intervalo teórico de seis estadios en las dos primeras series.
- En `r6_diez_sea.tsv`, la combinación principal usa área `MTG+DFC` y técnica `10Xv3.1` o el temporal inferior y su diferencia con el superior. Las filas con `holm24` son las pruebas directas de G. `subtipo_fuera` resta la expectativa por mezcla basada en los otros donantes. El volumen y la memoria se modelan como respuestas, la tau como exposición. No se pueden sumar pendientes de modelos con distintas orientaciones.
- `r6_gran_simulados.tsv` contiene comparaciones con paneles similares y `r6_gran_origen_exacta.tsv` la enumeración de las 125.000 ternas por criterio. Las fracciones en estos dos archivos son comparaciones descriptivas de selección.
- `r6_gran_prot.tsv` y `r6_gran_trio_prot.tsv` contienen modelos de tejido. El tratamiento de duplicados proteicos se documenta en el lector. `libre` representa la clasificación clínica comparativamente mejor de las dos del estudio. Los nombres `P2_3_alta` y `P2_alta` señalan el mismo material de Carlyle. `r6_gran_trio_auc_pares.tsv` distingue la validación con dos personas fuera de la validación convencional de una sola persona.
- `r6_gran_pep.tsv` corresponde a la comparación de fragmentos en alzhéimer respecto a controles de Podvin. `r6_gran_chicago.tsv` conserva efectos por transcrito y grupo del archivo público de Broad. `r6_gran_chicago_cotas.tsv` ilustra escalas bajo distintos supuestos estadísticos y no da errores estándar observados de los cocientes.
- `r6_pares_stg.tsv` y `r6_pares_ajuste.tsv` contrastan la especificidad de los tres cocientes con ovillos. El informe de la segunda lectura describe las limitaciones de las preparaciones.

## Alcance de la reproducción

El código de `analisis_proyecto` documenta las operaciones originales. Depende de la infraestructura de las investigaciones anteriores, sus matrices, pesos y bibliotecas. No es un paquete autónomo para descargar, reclasificar y volver a procesar todos los núcleos de los diez estudios o del atlas. Los dos lectores de la raíz sí se ejecutan de manera independiente. El primer ZIP de ovillos citado en el registro es una entrega histórica separada. No se incluyen matrices individuales ni las imágenes de los donantes.
