[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Cuando el nombre de una proteína cambia, puede desaparecer una familia entera del reanálisis

**Auditoría de S19 y PXD040224 · 20 de diciembre de 2026 · Resultado de reproducibilidad para comprobar con los autores.**

## Qué se recupera

En la copia pública de la tabla S19 de [Hurst y colaboradores, 2023](https://pmc.ncbi.nlm.nih.gov/articles/PMC10233303/), 353 de las 7.788 filas con `50% Cutoff` verdadero carecen de las 286 intensidades. Las 353 figuran en las dos tablas de comparaciones de los autores. Al enlazarlas por su accesión exacta a las intensidades normalizadas del depósito [PXD040224](https://proteomecentral.proteomexchange.org/cgi/GetDataset?ID=PXD040224-2), reaparecen **94.739 mediciones**. Cada una tiene origen experimental. No se ha estimado ninguna celda vacía.

| Filas de S19 | Sin intensidades en S19 | Con medidas recuperadas | Valores recuperados | Todavía sin intensidades |
|---|---:|---:|---:|---:|
| Con marca de inclusión | 353 | 353 | 94.739 | 0 |
| Sin marca de inclusión | 342 | 105 | 7.117 | 237 |
| Conjunto de 10.426 accesiones | 695 | 458 | 101.856 | 237 |

Las 10.426 accesiones se enlazan una a una. Las 2.159.501 intensidades que S19 sí contiene coinciden exactamente con las de Proteome Discoverer. Entre las 353 filas incluidas que se recuperan, 247 tienen sus 286 intensidades y 106 conservan parte. Los 286 canales incluyen los controles de referencia y varias regiones. No representan 286 personas.

## Por qué importa

La ausencia se concentra en símbolos que difieren de los del [archivo HGNC de julio de 2020](https://storage.googleapis.com/public-download-files/hgnc/archive/archive/quarterly/tsv/hgnc_complete_set_2020-07-01.txt). Al exigir un enlace exacto y único de la accesión con ese catálogo, entre las filas aceptadas ocurre lo siguiente.

| Correspondencia del símbolo de UniqueID | Filas evaluadas | Totalmente vacías | Porcentaje |
|---|---:|---:|---:|
| Distinto | 303 | 282 | 93,07 % |
| Igual | 5.980 | 4 | 0,067 % |
| Sin enlace único exacto | 1.505 | 67 | 4,45 % |

La asociación persiste en 13 ediciones trimestrales hasta julio de 2023. En 260 de las 282 coincidencias de ausencia y discrepancia de julio de 2020, el nombre de la tabla constaba como símbolo anterior. Una unión por texto podría producir este patrón. Haría falta el historial de construcción del libro para identificar la causa. HGNC es una referencia externa y no se presume qué catálogo empleó el equipo.

El ejemplo que cambia qué se puede preguntar es el **complejo V**, la ATP sintasa. En las filas incluidas que se enlazan por accesión base con la categoría de subunidades de [MitoCarta 3.0](https://www.broadinstitute.org/mitocarta/mitocarta30-inventory-mammalian-mitochondrial-proteins-and-pathways), 15 de 18 filas de esta categoría carecían de valores. Al dejar aparte ATP5IF1 y DMAC2L, aún son 13 de 16 filas. Si se agrupan las isoformas, faltaban todos los valores de 12 de 15 genes en este recorte. Una isoforma de ATP5F1C sí estaba representada. Para reproducir la cuenta hay que conservar la distinción entre filas, genes y equivalencias históricas. Las etiquetas que empiezan por ATP5 dan otro conjunto.

## Contrapruebas

Para las 247 recuperadas completas se comparó la diferencia media de abundancia log₂ entre grupos, con normalización por medianas y canal de referencia, con las estimaciones originales de S1 y S2. La referencia de centrado son 5.707 filas completas, incluidas y con identificador inequívoco en ambos contrastes publicados. Las etiquetas clínicas se enlazan con el tubo previsto en cada canal. La alternativa de leer sin reordenar se mantiene como control.

| Región | Grupo frente a AD | Correlación por tubo | Por fila sin cruce | Con las 106 parciales, por tubo |
|---|---|---:|---:|---:|
| BA6 | Asintomático con lesiones | 0,977 | 0,023 | 0,950 |
| BA6 | Control | 0,980 | 0,004 | 0,977 |
| BA37 | Asintomático con lesiones | 0,980 | 0,422 | 0,958 |
| BA37 | Control | 0,991 | −0,104 | 0,985 |

En cada comparación, las 13 más extremas por magnitud publicada tienen el mismo signo estimado entre las 247 completas. El cruce por tubo se eligió en un análisis anterior de las filas que ya tenían datos. La selección de la correspondencia y la comprobación comparten estudios, canales y diagnóstico. Hay que confirmar la clave con los responsables antes de reutilizar etiquetas personales. Son correlaciones de efectos agrupados, no certificados de identidad individual ni una replicación biológica independiente.

La concordancia y la presencia de las 353 filas en los propios resultados apoyan que el problema afecta a la **reutilización de esta versión del suplemento**. No hay evidencia aquí de que el análisis del artículo omitiera las 353 proteínas ni de que el hallazgo del artículo sobre neuritina sea incorrecto. Este trabajo no demuestra disfunción o recuperación de la síntesis de ATP. No he localizado una corrección pública de esta discrepancia en la consulta del 20 de diciembre. La prioridad queda abierta.

## Verificación independiente

Python 3.10 o posterior, NumPy y openpyxl. Ejecutar sin la opción de optimización `-O` desde la carpeta descomprimida, con unos 2 GB libres. La descarga es opcional, solo consulta los archivos públicos de los estudios y se fija la versión mediante SHA-256. Para descargar desde cero y repetir los recuentos, la tabla HGNC del primer trimestre examinado y los ocho contrastes de las 247 filas completas, ejecutar

```text
python auditar_huecos.py datos --download --output mi_resultado.json
```

El programa lee solo el miembro Proteins.txt del gran ZIP mediante peticiones HTTP por rango. Si cambia el ZIP, se puede extraer el miembro de la versión indicada en el código y pasarlo con `--protein-file`. La referencia HGNC local admite `--hgnc-file`. Con los cuatro archivos presentes se puede omitir `--download`. El segundo programa, `auditar_pxd040224.py`, es una dependencia incluida y permite verificar también el cruce previo con las filas que ya estaban completas.

Para generar una copia local de la matriz de intensidades por canal, añadir `--matrix niveles.tsv.gz`. El nombre de salida debe estar libre. La tabla conserva el orden de S19, su marca de corte y otra que señala las filas recuperadas. Se conservan las ausencias reales como NA. Son intensidades normalizadas antes de la corrección por lotes. Mantener el fichero local y respetar las condiciones de las fuentes. El paquete contiene resultados agregados y por proteína, sin datos de personas ni matrices de canales.

## Qué archivos consultar

- `resultado.json` aporta el patrón de comprobación del verificador. `SHA256.txt` identifica cada archivo del paquete.
- `huecos_proteinas.tsv` permite inspeccionar cada accesión. `huecos_cuantia.tsv` resume inclusión y cobertura. `huecos_valida.tsv`, `huecos_efectos.tsv` y `huecos_valida_parcial.tsv` permiten examinar los contrastes.
- `huecos_hgnc_tasas.tsv` distingue entre accesión exacta y base sin sufijo de isoforma. `huecos_hgnc_ausencias.tsv` contiene las ausencias entre las incluidas. `huecos_funciones.tsv` explora las familias afectadas mediante Fisher y BH descriptivos. Las familias se solapan y hay proteínas correlacionadas.
- `huecos_matriz.tsv` recoge la comprobación adicional con los dos recortes de 72 personas emparejadas por zona usados en el estudio de resiliencia. Con el centrado anterior no cambia ninguna observación previa. Al recalcularlo, los cambios comunes a todas las proteínas de un canal se cancelan en diferencias de medias log₂ entre paneles de ese mismo canal.
- El verificador independiente reproduce el núcleo de la auditoría. Los análisis complementarios de anotaciones, coberturas parciales y modelos propios pertenecen al cuaderno de investigación.

**Fuentes.** [Libro de tablas de Hurst](https://pmc-oa-opendata.s3.amazonaws.com/PMC10233303.1/mmc11.xlsx) · [Depósito PRIDE](https://www.ebi.ac.uk/pride/archive/projects/PXD040224) · [Catálogos HGNC](https://hgnc.genenames.org/download/archive/) · [Artículo sobre MitoCarta 3.0](https://doi.org/10.1093/nar/gkaa1011). Las versiones comprobadas, rutas y huellas están en los programas.
