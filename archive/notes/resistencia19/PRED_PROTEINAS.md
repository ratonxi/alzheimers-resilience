[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Control de la selección de proteínas en predicción

Ya se conoce el error al omitir lotes de Carlyle et al. para VGF, NPTX2, NRN1, las señales disponibles de SST y los índices externos de Banner y BLSA. El panel externo funcionó peor de lo que sugería su concordancia de signo. NPTX2 parece interesante en la predicción sin ajustes. Los resultados son exploratorios.

Mantener el mismo modelo de una sola variable sin covariables, con constante, estandarización en entrenamiento, penalización 1, reserva de los 10 lotes por turno, error RMSE relativo a la media de entrenamiento. Comparar VGF, NPTX2 y NRN1 con absolutamente todas las filas de proteína completas en las 100 personas de S3 y S5 y en las mismas 50 con lesiones altas. Duplicados y distintas isoformas cuentan en el número de pruebas. Para cada muestra y tabla, permutar 4.999 veces las puntuaciones dentro de lote sin dividir el vector de proteínas de una persona. Calcular p unilateral con corrección por el máximo del panel, el resultado individual y el puesto. No atribuir causalidad a la predicción de un grupo extremo. Para los tres candidatos reestimar el error en 2.499 muestras con reemplazo de personas dentro de lote y calcular el intervalo de la diferencia de mejora de NPTX2 frente a VGF en S3.

Controles de implementación. Verificar los resultados de S3 contra la estimación anterior. Recalcular el ajuste de las tres proteínas por resolución directa, para varias permutaciones también. El modelo solo tiene acceso a la media del entrenamiento y a la proteína correspondiente. No se elige un panel sobre el total y se presenta validación de ese panel con las mismas respuestas.
