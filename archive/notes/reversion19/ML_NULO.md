[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Control negativo de la selección supervisada de proteínas

Ya se conocen los resultados primarios de diez particiones y de transferencia entre cohortes. Fijo 96 permutaciones sin reemplazo de las etiquetas con semilla de origen 30734 y particiones estratificadas 42. En cada permutación, diez pruebas externas con las mismas etiquetas permutadas entre las comparaciones de métodos. Este es un control de falsificación de una práctica estadística. No pretende ser la distribución nula de una prueba de hipótesis del artículo.

1. Congelar la matriz de 258 proteínas, permutar después y comparar RFE de 43 características antes de separar, RFE de 43 dentro de cada entrenamiento y las 43 reales como lista fijada, que no puede beneficiarse de las etiquetas aleatorias. Imputación y escalado correspondientes a cada recorte.
2. Partir de los 7.858 símbolos y repetir con las etiquetas permutadas el contraste diferencial por célula y BH. Registrar cuántas de las 836 superan el filtro natural. Separadamente fijar artificialmente 258 por orden de p entre las 836, comparar RFE de 43 antes o después de separar cada grupo y la misma selección de 258 sin RFE. No mezclar los resultados del filtro forzado con los de aplicar BH.
3. Guardar la media de AUC de los diez grupos, recuento de clases y genes, y resumir mediana, percentiles 2,5 y 97,5, media y rango entre las 96 permutaciones. Usar escalado en el modelo final salvo sensibilidad. Confirmar con varias permutaciones el efecto de permitir que RFECV elija el tamaño en vez de fijar 43. Los valores nulos no estiman el sesgo multiplicando o restando proporciones.
