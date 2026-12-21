[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Reproducir el análisis de memoria y estímulos

21 de diciembre de 2026. [Resultados](R73_PERSONAS.md) · [Procedencia, créditos, exclusiones y limitaciones](R73_CONTROL.md) · Comprobación de las dos descargas (`R73_REPRODUCCION.tsv`).

Este paquete sirve para rehacer análisis de datos públicos. No contiene archivos NWB, nombres, elementos de prueba individuales, trazas, imágenes. Incluye los programas, 19 tablas de referencia agregadas, decisiones de análisis y sus huellas. Los derechos de los conjuntos de origen siguen bajo CC BY 4.0 según las versiones de DANDI citadas en la nota de control. Si se comparte una derivación, conservar créditos, licencias y cambios descritos en dicha nota. Este trabajo no es una herramienta clínica.

## Ejecución

Extraer en una carpeta nueva. Usar un entorno propio con Python 3.12 de 64 bits. Se probaron Python 3.12.9 en Windows y las versiones que figuran en `requirements.txt`. Desde la carpeta donde se extrajo, en PowerShell o en un terminal equivalente con ese Python activo, las órdenes son las siguientes.

```text
python -m pip install -r requirements.txt
python d73_repetir.py
python d73_repetir.py --accion repetir
```

La primera ejecución del programa, sin argumentos, verifica el manifiesto, los cálculos sintéticos y varios resultados del archivo, sin red. La acción `repetir` descarga los índices de las versiones públicas, lee únicamente los intervalos NWB necesarios, coteja los arrays, regenera las tablas en `res/` y compara el resultado con `esperado/`. Las acciones `descargar`, `local` y `comparar` permiten respectivamente detenerse tras adquirir y verificar, recalcular sin red sobre una caché completa, o verificar las tablas regeneradas. Los datos se mantienen dentro de `cache_local/d73/` salvo que se elija otra carpeta base con la variable de entorno `REV_CACHE`. No usar Python con `-O`. El algoritmo incluye comprobaciones expresadas con `assert`.

Se necesitan varios minutos y conexión que admita solicitudes parciales HTTPS. En la primera caché había unos 286 MB de bloques leídos y 113 MB de matrices locales, con otros archivos de trabajo. Reservar al menos 1 GB como margen práctico. Un error de red se puede reintentar lanzando el mismo comando. Una discrepancia de huellas requiere comprobar la versión antes de reutilizar la caché. Los bloques pueden contener otros campos del contenedor. Tratar la caché como datos de investigación locales y no subirla ni incluirla en entregas.

## Qué se comprueba

* Los índices y las huellas de las matrices (`R73_HUELLAS.tsv`) se agrupan por la versión, orden de activos, tamaño y clave de agrupación relativa. Son resultados de la lectura parcial de tablas, sin calcular un nuevo hash global de los 32,4 GB de ficheros completos. El manifiesto de integridad detecta modificaciones locales accidentales.
* Los programas de historia, sonda y controles se llaman en orden. Los de reconocimiento reconstruyen la etiqueta utilizando correspondencia exacta de imagen dentro de la tarea. Los de agrupamiento y recuento usan los disparos por unidad y los resultados de memoria. El contraste de dispersión permuta la respuesta en cada imagen de forma compartida por todas sus unidades. [Registro previo del contraste](R73_CUENTA.md).
* La columna `datos` corresponde a los códigos de seis dígitos de DANDI. Los programas producen también filas de sensibilidad. Las columnas `media`, `li` y `ls` representan estimación e intervalo de remuestreo por participantes. En las tablas de ráfagas la diferencia está en fracciones y se multiplica por 100 para puntos porcentuales. La sonda usa disparos por segundo. El recuento usa disparos por 800 ms. En la historia, la proyección es adimensional.
* `comparacion_local.tsv` distingue igualdad binaria y redondeos numéricos. El cotejo tolera diferencias de coma flotante relativas de hasta 10⁻¹⁰ y absolutas de 10⁻¹¹. Las dos descargas que acompañaron esta entrega coincidieron sin recurrir a esa tolerancia. Las huellas de las decisiones son archivos locales y no acreditan una fecha de registro externo.

El artículo de [Daume](https://pubmed.ncbi.nlm.nih.gov/39406238/) estudia actividad persistente en memoria. [Otro análisis de tiempos entre disparos en humanos](https://pmc.ncbi.nlm.nih.gov/articles/PMC9677244/) ilustra por qué la variabilidad local, las ráfagas poblacionales, la tasa de disparos y la presencia de un par con separación breve miden aspectos diferentes. Las pruebas, agrupamientos y controles de esta revisión son nuestros. No pretenden reproducir todas las figuras de esos trabajos.
