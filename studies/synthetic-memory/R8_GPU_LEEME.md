# Tres pruebas sintéticas sobre el recuerdo de asociaciones

Las redes, estímulos y respuestas son sintéticos. Se busca distinguir que un mecanismo conserve información de que pueda producir una respuesta correcta cuando se la preguntan. El trabajo no representa el cerebro de una persona, un ensayo farmacológico ni el efecto de un dispositivo.

1. [Ocho grupos](R8_GPU_RESULTADOS.md) separa las ventanas de actividad y el sesgo introducido por ofrecer dos alternativas.
2. [Segunda lectura](R82_RESULTADOS.md) comprueba qué sucede si cambia solo el modo de consultar la proyección aprendida y se compara con historias de respuesta opuesta.
3. [Cuándo abstenerse](R83_RESULTADOS.md) cuenta decisiones equivocadas aun si se repiten y las respuestas válidas que se sacrifican al imponer un margen.

## Cómo verificar

La entrega contiene las seis matrices sintéticas de las tres T4 y la comparación local del primer experimento. El [inventario](INVENTARIO.tsv) comprende todos los archivos de origen del paquete menos el propio inventario. No hay que abrir una sesión de Colab ni descargar datos externos.

En una carpeta nueva, extraer el ZIP y ejecutar desde allí con Python 3.12. La primera orden solo necesita la biblioteca estándar. La segunda incluye la repetición de las pruebas locales sobre las muestras de redes y el cotejo de las tablas con la referencia. La carpeta de resultados ha de ser nueva.

```text
python r8_gpu_verificar.py
python r8_gpu_verificar.py --salida prueba
```

El modo `--solo-tablas` omite las simulaciones de control en CPU y sus comparaciones. Las carpetas `datos/gpu`, `datos/otro` y `datos/umbral` contienen las salidas de ajuste y reserva de cada estudio y `res` los resultados de referencia. Los archivos NPZ se abren con la deserialización de objetos desactivada. El lector compara tabla a tabla con tolerancias absoluta 2 × 10⁻¹¹ y relativa 10⁻¹⁰ para resultados numéricos. La última columna de `VERIFICACION.csv` contiene SHA-256. Las pruebas sobre CPU dependen del equipo y de la aritmética de las bibliotecas. El verificador se detiene si encuentra una discordancia.

## Alcance de la reproducción

El entorno de generación de las T4 usó NumPy 2.4.6 y PyTorch 2.14.1+cu130. El de comprobación local usó NumPy 2.5.5, pandas 3.1.2 y PyTorch 2.16.0+cpu. Para volver a calcular por completo la primera simulación en CPU, `python r8_gpu_local.py mi_cpu` crea dos archivos en una carpeta nueva. Puede tardar varias horas. Compararlos con `python r8_gpu_independiente.py datos/gpu cotejo mi_cpu`. Las huellas de los contenedores pueden cambiar al regenerarlos con otras bibliotecas. El análisis compara también las matrices que contienen. Los programas [primero](r8_gpu.py), [segundo](r82_sintetico.py) y [tercero](r83_sintetico.py) de generación en CUDA se conservan exactamente como se ejecutaron y suponen un entorno con `/content` disponible.

Las funciones de lectura comparten un módulo de validación local con otras pruebas. Esta entrega solo usa de él la escritura de tablas. No contiene archivos del laboratorio, datos de donantes, datos clínicos ni claves de acceso.
