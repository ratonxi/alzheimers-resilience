[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Qué campo de PXD040224 reproduce los contrastes publicados

**Nota de reproducibilidad · 20 de diciembre de 2026 · Resultado de una auditoría independiente que aún requiere confirmación del depositante.**

Al reutilizar dos libros públicos vinculados al estudio de [Hurst y colaboradores](https://pmc.ncbi.nlm.nih.gov/articles/PMC10233303/), obtuvimos resultados muy diferentes según cómo se enlazara el canal TMT con los metadatos. La lectura por número de tubo esperado reproduce los cuatro vectores de contrastes publicados con correlaciones de **0,945 a 0,987**. Con las etiquetas de la misma fila, las correlaciones se sitúan entre −0,254 y 0,265. Esto afecta a futuras reutilizaciones. La alta concordancia de la primera lectura es evidencia favorable para los resultados publicados.

## Dos libros permiten repetir la comprobación

* Del [suplemento de Hurst](https://pmc-oa-opendata.s3.amazonaws.com/PMC10233303.1/mmc11.xlsx) se usan las tablas 1 y 2 de resultados y la tabla 19 de abundancias previas al ajuste de lote.
* Del [depósito PXD040224](https://proteomecentral.proteomexchange.org/cgi/GetDataset?ID=PXD040224-2) se usa el [libro de asignación de muestras](https://ftp.pride.ebi.ac.uk/pride/data/archive/2023/07/PXD040224/synaptictmt_PX_Traits_12222020_LY_DMD_EBD.xlsx). La hoja se llama `TMT.2region-26batch`. El índice del archivo fecha el libro en febrero de 2025. El artículo se publicó en 2023. El script comprueba las dos huellas SHA-256 antes de proceder. Si el repositorio cambia las versiones hay que inspeccionar qué se ha modificado.

La columna A identifica el canal y el lote. Las columnas B, C y H contienen el código de participante, región y grupo. E identifica el tubo de homogeneizado, M indica el tubo esperado en el diseño original y N figura como número de muestra real. La nomenclatura convierte la lectura directa en una opción natural. Entre los 254 tubos numerados, E coincide con N en 254. M coincide con N en tres. Los conjuntos de números de M y E se solapan en 252 tubos. La comparación usa dos lecturas indicadas por el propio archivo.

1. **Fila.** Asociar al canal A los campos B, C y H de la misma fila.
2. **Tubo.** Para el mismo A, buscar el número de M en la columna E y tomar los campos B, C y H de la fila coincidente. Si falta o no hay coincidencia, no asignar ningún estado clínico. Los canales de referencia comunes permanecen identificados por su etiqueta técnica. No se asignan identidades por correlación de perfiles.

En ambas lecturas se usan exclusivamente los tres grupos AsymAD, AD y Control. Se mantienen los 112 canales etiquetados con diagnóstico en cada región y 111 pares de regiones en 113 personas. El artículo describe 109 muestras en cada zona. Faltan los criterios precisos para reproducir cada exclusión, además del sexo y el intervalo post mortem necesarios para todos los ajustes. Esta auditoría comprueba una correspondencia y la dirección de los efectos. No pretende duplicar la cohorte analítica del artículo.

## Prueba sin utilizar neuritina para elegir el resultado

Se conservan las entradas cuantificadas en los 286 canales que pasan el corte de la tabla 19 y se pueden emparejar sin ambigüedad con las dos tablas de resultados. Se excluyen el identificador de BAX repetido, NRN1, APP, MAPT, APOE y los genes de los paneles sinápticos usados en la investigación. Quedan 5.422 proteínas. Las muestras conservan el orden explícito de los encabezamientos del suplemento. Las comparaciones utilizan la diferencia de medias en log2 entre cada grupo y AD.

Se centra cada proteína y, dentro de cada lote, se sustrae la mediana de los diez canales distintos de la referencia. A continuación se centra cada muestra por su mediana entre proteínas. Se itera hasta alcanzar el umbral del script o 35 pasos. Es una implementación independiente de centrado por medianas inspirada en [TAMPOR de Eric Dammer](https://github.com/edammer/TAMPOR). En cada comparación se estudia también la dirección del 5 % de efectos de mayor magnitud absoluta **en la tabla publicada**. Los contrastes comparten proteínas y personas.

| Región | Grupo frente a AD | r por fila | r por tubo | Signo coincidente por tubo | Signo en el 5 % extremo |
|---|---|---:|---:|---:|---:|
| Temporal BA37 | AsymAD | 0,265 | 0,978 | 93,5 % | 272/272 |
| Temporal BA37 | Control | −0,164 | 0,987 | 94,5 % | 272/272 |
| Frontal BA6 | AsymAD | 0,105 | 0,945 | 88,7 % | 272/272 |
| Frontal BA6 | Control | −0,254 | 0,974 | 92,9 % | 272/272 |

La evidencia sobre el emparejamiento incluye un dato que no utiliza abundancias. Con la lectura por tubo se sitúan en el mismo lote 111 de 111 pares de áreas de una persona y en el mismo número de canal con sufijos de isótopos distintos o etiquetas correspondientes 107 de 111. La lectura por fila sitúa en el mismo lote a dos y en el mismo número de canal a 23. La pertenencia al mismo lote puede elevar la similitud de perfiles. Por eso se separa este dato de los controles moleculares y se emplean comparaciones dentro de los lotes.

## Controles adicionales del estudio ampliado

La comprobación independiente incluida en este paquete utiliza solo los dos libros. Las tablas adicionales proceden de una auditoría más extensa del archivo de espectrometría, preservada en el proyecto principal.

* Entre la tabla 19 y las cantidades normalizadas de Proteome Discoverer coinciden 1.561.846 mediciones de 5.461 proteínas en 286 canales. La muestra auditada en este paso precede a la exclusión de genes para los cuatro vectores de efectos. Los 624 archivos de espectrometría corresponden a los 26 lotes declarados.
* Las mediciones por péptido se centran restando la mediana del lote. La correlación entre regiones con la lectura por tubo alcanza 0,891 para el indicador de apoE2/3 frente a otras señales de apoE, 0,666 para la media de dos señales de APP y 0,626 para un tramo de tau. La lectura por fila arroja −0,018, −0,170 y −0,010 respectivamente. En la lectura por tubo las permutaciones de emparejamientos dentro de lote dan p de Monte Carlo de 0,00002 en los tres indicadores con 49.999 permutaciones y corrección de uno. Son pruebas de consistencia. No clasifican genotipos y las intensidades no equivalen a recuentos de lesiones.
* Como control técnico adicional, las comparaciones de abundancia de apoE2/3 se hacen con categorías de portador ya publicadas, sin deducir genotipos. Véanse la [caracterización de péptidos de apoE](https://pmc.ncbi.nlm.nih.gov/articles/PMC10320014/) y el [uso de esos controles en proteómica cerebral](https://pmc.ncbi.nlm.nih.gov/articles/PMC11667503/).
* Una segunda implementación de la comprobación principal con otra biblioteca de lectura de Excel reproduce las ocho correlaciones y proporciones con discrepancia menor que 0,000000001 después de redondear a nueve decimales. Verifica los cálculos sobre los mismos datos. La revisión de los autores y una repetición externa siguen pendientes.

## Repetición y límites

Instalar `numpy` y `openpyxl` en un entorno de Python 3.10 o posterior. El siguiente comando baja solo los dos libros públicos si faltan, verifica las huellas e imprime las ocho filas agregadas.

```text
python auditar_pxd040224.py fuentes --download
```

El código no altera los originales, no publica identificadores y no solicita datos clínicos de acceso restringido. En caso de que ya estén en la carpeta indicada se puede omitir `--download`. Se puede comparar la salida con `res/hurst_independiente.tsv`. El paquete no redistribuye los libros de participantes.

**Cuestión pendiente para el depositante.** Confirmar si los encabezamientos de la tabla 19 y las columnas de Proteome Discoverer requieren enlazar M con E para reproducir las etiquetas del artículo. Aclarar para qué archivo corresponde la lectura por fila, si la hubiera, y qué exclusiones explican las 109 muestras publicadas por región. Hasta entonces, la estrategia basada en tubos sigue siendo una interpretación reproducible de estas versiones. No se atribuye la discrepancia a una causa concreta. Ningún mensaje se ha enviado al equipo científico.
