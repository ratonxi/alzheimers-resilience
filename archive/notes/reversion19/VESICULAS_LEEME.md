[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Revisión de V-ATPasa · 20 de diciembre de 2026

[Informe](R6_NOTA_VESICULAS.md) · Registro de decisiones y resultados (`REGISTRO_180.md`) · [Artículo original](https://insight.jci.org/articles/view/202983) · [Excel original en PMC](https://pmc-oa-opendata.s3.amazonaws.com/PMC13726408.1/jciinsight-11-202983-s231.xlsx)

## Reproducción autónoma del estudio de actividad

Desde el directorio descomprimido, con Python 3.12 y las dependencias de `requirements.txt`, se puede ejecutar `python cotejar_vesiculas.py --descargar`. La descarga solo accede a la copia pública del Excel. Para trabajar sin red se puede ejecutar `python cotejar_vesiculas.py --entradas "ruta de la carpeta con el Excel"`. Se admite el nombre original `jciinsight-11-202983-s231.xlsx` o el mismo con el prefijo `PMC13726408__`. Se comprueba SHA-256 `2735a0fc8f4cbd28300ebada134a409da4d22bb49fe9ffb47e61812a90145811`. Si cambia la versión se detiene el cálculo. Ejecutar sin la opción de optimización `-O` para conservar todos los controles.

El programa comprueba las huellas distribuidas, calcula 15 tablas en `recalculo` y compara cada una contra `resultados`. No necesita ninguna base de datos del proyecto. Contrasta los 4.669 valores del libro con XML sin depender del motor original, comprueba los resultados sensibles a redondeo y rehace las dos enumeraciones principales de actividad y MMSE con un segundo algoritmo. Las pruebas bilaterales de etiquetas usan el valor absoluto de la diferencia de medias, salvo las correlaciones dentro de grupos centrados, que usan el producto cruzado. Los intervalos de diferencias de medias usan Welch. Las proporciones relativas se distinguen de los porcentajes de diferencia de medias geométricas. Las p de permutación son exactas para los intercambios permitidos bajo el supuesto de intercambiabilidad, que puede incumplirse en material observacional.

## Lectura de las hojas

Los índices de `hoja` empiezan en cero. Las primeras ocho hojas corresponden a figuras 1 y 2, las dos siguientes a la 3, 10 y 11 a la 4, 12 a 16 a la 5, 17 a 19 a la 6 y 20 y 21 a la 7. Las etiquetas internas van retrasadas desde la hoja 10. En la hoja 1 se repite el nombre del primer intermediario, por lo que conservamos el orden de columnas sin asignar identidad adicional. En la 24 dice humano en el encabezado pero los grupos son de ratón. En la 28 hay recuentos sin identificadores de cultivo. Sus errores por observación carecen de validez como resultados entre réplicas biológicas. En la tabla de electricidad, `p_perm` es descriptiva entre células bajo el supuesto de emparejamiento por columna. Las columnas `delta_animal` y `sin_enlace` dan los límites de medias por ratón bajo asignaciones desconocidas. La tabla de curvas muestra por tiempo la media, mediana y error entre columnas.

## Otros datos

Las tablas `bomba_*` contienen contrastes de los otros atlas de proteínas utilizados para la comparación espacial y clínica. Las incluye el archivo porque sirven para leer el informe. El lector autónomo reproduce las 15 tablas `vesiculas_*` del artículo y comprueba la integridad de las otras. En `analisis_proyecto` se conserva el código de los cálculos adicionales con dependencias del laboratorio local. El paquete de placas incluye el lector de las tres series públicas de microdisección humana. Las dos notas previas explican la cuestión de las interneuronas y los ovillos. Solo se distribuyen resultados agregados. No contiene archivos clínicos de la familia ni filas de personas de los estudios.
