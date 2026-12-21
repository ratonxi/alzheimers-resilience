[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Tejido mixto y firma de ARN en otros bancos

La señal de la fracción de Sst y la de SST por célula ya son conocidas en Seattle, así como las proporciones de ROSMAP. En este proyecto se habían examinado genes individuales y comunidades en varias de estas colecciones. Esta ampliación se fija antes de procesar estas tres matrices para el contraste siguiente. Es exploratoria, posterior a la selección de los marcadores y sin registro público previo.

## Tres comparaciones principales

Se pregunta si el grupo clínicamente más conservado tiene más ARN de SST una vez descontada la media de GAD1 y GAD2 como señal general de la población inhibidora. Un resultado positivo también es compatible con cambios de actividad y composición. GAD1 y GAD2 pueden variar con la enfermedad. No equivalen a recuentos. Analizar una vez por persona en cada región.

1. GSE118553 de Londres. Comparar AsymAD probable frente a AD en la corteza temporal. Ajustar edad y sexo. Promediar las sondas por gen, después los perfiles por persona y región. Usar los valores normalizados de GEO. La etiqueta de AsymAD podría indicar una fase anterior. Sin ajuste posible por Braak con la matriz de GEO.
2. GSE261817 de Países Bajos. En frontal superior comparar resilientes frente a AD con ajuste por sexo y lote. Usar log2 de recuentos por millón con 0,5 añadido al recuento y códigos Ensembl. Las bandas de lesiones de ambos grupos se solapan parcialmente. No hay temporal ni datos individuales de edad en esta matriz.
3. Envejecimiento, demencia y traumatismo, Allen ACT. Temporal gris, ausencia de demencia frente a demencia, con ajuste por edad (92 y 97 para bandas superiores, 100 para 100+), sexo, Braak y CERAD lineales. Usar log2 de FPKM normalizado más 0,5. Puede compartir personas con SEA-AD. La ausencia de demencia no asegura cognición normal.

Pruebas bilaterales, regresión con intercepto y error HC3, intervalo t, efecto por cambio de grupo en desviaciones típicas del gen dentro de la muestra de comparación. Correlación parcial como medida complementaria. Corregir por Holm entre las tres pruebas. No reunir los tamaños ni interpretar estas pruebas como reproducción de la pendiente de memoria. Excluir perfiles con covariables ausentes. No usar controles sanos en la comparación.

## Secundarios y sensibilidad

* Repetir con LAMP5, VGF, NPTX2, NRN1 y una media estandarizada de los 160 genes de las cuatro poblaciones de referencia de ROSMAP (los que estén presentes y varíen, sin SST, GAD1 ni GAD2), además de SST. Mostrar con y sin GAD, en las cuatro regiones de Londres, las tres de sustancia gris de Allen y la de Países Bajos. Probar también el contraste estandarizado de SST menos LAMP5 y la media de GAD1 y GAD2 sin condicionarla en sí misma. Esta diferencia de ARN estandarizado no mide la razón de tipos celulares. Corregir por Benjamini y Hochberg en el conjunto ampliado incluyendo las pruebas principales. Especificar cobertura de la firma. Los marcadores de los subtipos tampoco son específicos del tipo en tejido mixto.
* En las tres pruebas principales verificar la influencia de cada persona retirándola y repetir con los rangos del marcador y los GAD. En Londres excluir combinaciones de donante y región repetidas. En Países Bajos normalizar por mediana de razones en genes positivos en todos los perfiles. En ACT repetir con los pesos publicados, añadir inmunotinción log local de tau AT8 y amiloide, RIN, antecedente de traumatismo de la ficha del donante y una selección Braak ≥IV y CERAD ≥2 si hay al menos cinco por grupo. Comunicar el tamaño efectivo ponderado. Incluir intervalos incluso si son amplios.
* Toda la inferencia es interna a estas colecciones y el condicionamiento puede retirar una parte biológica real. Las sensibilidades sirven para diagnosticar dependencia de la medida elegida. No promoverlas a principales.
