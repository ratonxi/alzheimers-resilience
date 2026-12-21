[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Reproducir la prueba de asociación con parejas de palabras

**21 de diciembre de 2026 · [Resultados e interpretación](PAL74_NOTA.md) · Cotejo de la segunda descarga (`PAL74_COMPROBACION.tsv`)**

Este paquete analiza conducta. Incluye los programas, 26 tablas de referencia, decisiones de análisis y sus huellas locales. No incluye palabras de participantes, registros individuales, ficheros de voltaje, credenciales. Sirve para evaluar métodos y no da consejo clínico.

## Origen

Haydn G. Herrema y Michael J. Kahana, [OpenNeuro ds005059, versión 1.0.6](https://doi.org/10.18112/openneuro.ds005059.v1.0.6) y [ds005494, versión 1.0.1](https://doi.org/10.18112/openneuro.ds005494.v1.0.1). Se utilizaron los archivos públicos CC0 del depósito de OpenNeuro en S3 con los DOI de sus descripciones, revisados mediante un manifiesto local de 552 archivos (`pal74_fuentes.tsv`). El contenido de un espejo puede cambiar aun cuando informe del mismo DOI. En 111 tablas de eventos de PAL1 con electrofisiología se comprobaron diferencias con la etiqueta GitHub 1.0.6 en las columnas de duración o tiempo de respuesta, sin diferencias en los otros campos. Esas dos columnas no intervienen en el cálculo de las puntuaciones. El control de identidad de toda la fila en dos archivos incluye todas las columnas salvo sesión y lista.

La [descripción de PAL1](https://nemar.org/dataset/on005059) explica la presentación de palabras, el distractor y el recuerdo. La [descripción de PAL2](https://github.com/OpenNeuroDatasets/ds005494/blob/main/README) permite distinguir que se trata de otro diseño. Se analizaron de PAL2 solamente las listas con indicadores suficientes de ausencia de estimulación. Los números de sesión no fijan una fecha real. Los contrastes y controles adicionales de este paquete son propios.

## Ejecución

Extraer el ZIP en una carpeta nueva. Usar un entorno propio con Python de 64 bits, sin la opción `-O`. Las pruebas se hicieron con Python 3.12.9 en Windows y las versiones de `requirements.txt`. Se puede ejecutar lo siguiente desde la carpeta extraída con ese entorno activo.

```text
python -m pip install -r requirements.txt
python pal74_repetir.py
python pal74_repetir.py --accion repetir
```

El primer comando de Python tras la instalación comprueba los archivos y hace pruebas aritméticas y de contenido sin red. La acción `repetir` descarga unos 52 MB de tablas públicas y metadatos vía HTTPS. Comprueba los campos de licencia, versiones, longitud y huellas. Rehace la reconstrucción por tiempo y palabra, la puntuación y los controles, y escribe los resultados en `res/`. Para descargar y detenerse usar `--accion descargar`. Para repetir con la caché completa usar `--accion local`. Para cotejar resultados existentes usar `--accion comparar`. Conviene disponer de varios cientos de MB de espacio de trabajo.

Las entradas se guardan en `cache_local/pal74` o en `pal74` dentro de la base elegida con `REV_CACHE`. Los archivos temporales de trabajo pueden contener datos individuales abiertos y se mantienen en local. No distribuir la caché. Los resultados se comparan con `esperado/` y se documentan en `comparacion_local.tsv`. Las cifras se comprueban por contenido binario y a tolerancias numéricas de 10⁻¹⁰ relativa y 10⁻¹¹ absoluta. Si no concuerdan las huellas de las entradas, revisar la versión antes de interpretar el resultado.

## Cómo leer los ficheros

* Cada prueba sobre una pregunta se calcula con coincidencia literal tras normalizar espacios, mayúsculas y codificación Unicode. Los códigos de omisión y sonidos sin palabra no se convierten en aciertos. [Anotaciones](PAL74_ANOTACIONES.md) · [Orden y correspondencia](PAL74_PARIDAD.md) · [Diseño inicial](PAL74_PAREJAS.md).
* La columna `media` agrega por persona. `li` y `ls` son percentiles 2,5 y 97,5 del remuestreo por participantes. Las tablas de recuento directo no llevan por ello el mismo promedio que el cociente de totales. `p_signos` compara el número de personas por encima y por debajo del centro. `p_orden` compara la diferencia media intercambiando las direcciones dentro de personas. `cola` es unilateral y depende del control circular utilizado. No deben usarse como pruebas equivalentes. Las pruebas de signos son poco informativas cuando hay muchos ceros frente a un valor esperado positivo pequeño.
* En las comparaciones de dos asignaciones, un empate conserva medio punto. En la columna `dos` se exigen dos aciertos completos. El control restringe el intercambio a las 36 permutaciones de las preguntas compatibles con la paridad. [Doble acierto](PAL74_INTERCAMBIO.md). Las tablas iniciales usan todos los registros elegibles. La tabla `sin_repetir` y las que llevan `tratamiento = unica` hacen el recuento conservador. La sensibilidad `sin_dos` retira las dos copias. [Decisión sobre las sesiones duplicadas](PAL74_DUPLICADA.md).
* Se definieron decisiones adicionales después de ver los recuentos iniciales. Están separadas en [cambio de pareja](PAL74_CAMBIO.md) y [controles de errores raros](PAL74_ERRORES.md). Las huellas de las notas no constituyen una inscripción en un registro externo. Los resultados exploratorios deben revisarse en otras personas y diseños.
* Cuando no se alcanza el soporte mínimo se informa de cero participantes y la estimación queda vacía. La ausencia de una estimación no cuantifica un efecto nulo.
