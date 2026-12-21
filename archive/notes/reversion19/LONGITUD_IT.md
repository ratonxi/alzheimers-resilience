[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Efecto global de la longitud del gen

Las tres direcciones de las interneuronas no se sostienen de forma concluyente en ITG menos STG, y PLCL2/UBA1 tampoco en MTG menos DFC. En la anotación hg38 ya disponible, los genes ATP8A1, MYH10 y PLCL2 abarcan 249, 157 y 206 kb, mientras que SARM1 y UBA1 abarcan 32 y 21 kb aproximadamente. El contraste con longitud ya estaba en el plan previo. Antes de calcularlo añado una prueba por persona. Se usará la distancia genómica entre inicio y fin del transcrito anotado en la base hg38 disponible. Esta distancia incluye intrones.

Por persona y subclase, excluir los cinco genes anteriores, calcular CPM por gen, pasar a log2(CPM + 0,5), centrar por gen dentro de la preparación y área, y estimar una pendiente respecto a log2(longitud). Ajustar la contribución del nivel medio de expresión usando deciles. El panel principal requiere mediana de 5 cuentas por gen como mínimo. Se compararán escala robusta, paneles de mayor cobertura, cromosomas separados y medidas de calidad (lecturas intrónicas y exónicas, cobertura y fracción de lecturas en núcleos). La selección de genes a partir de Banner y de ITG sesga el panel hacia proteínas detectables. En caso de señal se incluirán genes fuera del panel principal. Explorar si la señal es común a subclases muy distintas y si se asocia a pérdida de células.

Los contrastes para verificar especificidad vuelven a condicionar por calidad, tau en áreas distintas y en la misma persona. El efecto de longitud puede ser de origen biológico o técnico. Ajustarlo no identifica una causa. Con una única autopsia por persona no se observa una reversión.
