[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Hito 2 · Tejido neuronal y evolución de la cognición

12 de diciembre de 2026. Abre Hito_2_neuronas.html en un navegador para consultar el informe y explorar las parejas sin conexión. El análisis se refiere a donantes de investigación. No contiene datos personales de la familia ni estima el efecto de un tratamiento.

## Pregunta y respuesta

El hito buscaba saber si la preservación de la memoria era explicable por la cantidad de neuronas conservadas. La tabla de una serie independiente ilustra por qué la densidad puede divergir del número regional de neuronas. En Seattle solo hay indicadores de tejido al fallecimiento. No se conoce el recuento individual anterior ni se estima la pérdida acumulada.

Se evaluaron dos indicadores en la misma muestra de 64 donantes. El volumen hipocampal y la densidad conjunta de señal NeuN no mejoraron la predicción de la pendiente de memoria una vez considerados los demás datos del modelo principal. La tinción AT8 frontal dorsolateral es un hallazgo exploratorio posterior. Es necesario probarlo en nuevos participantes antes de atribuirle valor predictivo generalizable. No identifica una causa de resiliencia.

## Reproducción

Se usó Python 3.12 y las versiones de requirements.txt. Para instalar las dependencias en un entorno virtual con internet se puede usar la orden siguiente.

    python -m pip install -r requirements.txt

Las entradas reducidas del ZIP bastan para repetir los análisis y generar la página sin conexión. Desde la carpeta descomprimida, ejecuta la siguiente orden.

    python -B reproducir.py

El script escribe resultados/ y Hito_2_neuronas.html. La plantilla contiene algunas cifras interpretativas redondeadas de esta versión del análisis. No debe aplicarse sin revisar a otros datos. Las tablas de salida usan UTF‑8 con marca de orden de bytes, punto y coma de separación y coma decimal. Los CSV de entrada usan coma de separación y punto decimal. sha256.txt registra las huellas del paquete original. Los detalles numéricos de los ajustes pueden cambiar con bibliotecas o plataformas distintas.

## Cómo navegar por los resultados

- principal.csv, predicciones.csv y pliegues.csv contienen la prueba fijada en plan.md. La penalización es 0,1 por el tamaño de entrenamiento. La reducción del error es uno menos el cociente de sumas de errores al cuadrado. Valores negativos indican que añadir la medida empeora el pronóstico retrospectivo. Las mejoras no son porcentajes de memoria recuperada. La unidad de evaluación es la persona, no la visita, la célula o el corte.
- sensibilidad.csv y solo_histologia.csv recogen ajustes alternativos y la disponibilidad de histología en los 69 donantes. concordancia.csv informa correlaciones de Spearman con 3.000 remuestreos por persona. recuento_externo.csv y por_cdr.csv describen otra serie de 20 personas. Sus campos de número y volumen se usaron para calcular la densidad en millones por cm³. La columna de densidad publicada se conserva en su escala original, sin asumir que ambas escalas tengan las mismas unidades. Ningún participante es una observación longitudinal de pérdida de neuronas.
- previas.csv utiliza las parejas ya fijadas en el hito 1. emparejamientos.csv y umbrales.csv contienen nuevas soluciones dentro de los 45 casos de patología intermedia o alta con imagen. Se maximiza el número de parejas y, entre soluciones admisibles, se minimizan diferencias de edad, educación, sexo, lateralidad, patología regional y anatomía. Los resultados cognitivos se consultan después de emparejar. Los dos últimos capítulos del informe describen los márgenes elegidos. El filtro de mismo hemisferio y el filtro de otras lesiones son dos alternativas a partir del mismo conjunto de candidatos. Los códigos de pareja se asignan de nuevo en cada solución.
- detalle.csv almacena datos de evolución y lesiones por miembro. La primera y última medida resumida son promedios de dos visitas, no las pendientes oficiales. En la cohorte ACT las 551 visitas incluían 545 con memoria armonizada. En las comparaciones de pendiente principal se usan los valores publicados, sin recalcular el modelo de medida de SEA‑AD.
- senales.csv examina 15 medidas por dos desenlaces y aplica Benjamini y Hochberg a los 30 contrastes parciales. dos_senales.csv y escala.csv comprueban sensibilidad de los dos resultados destacados. otros.csv contrasta las señales con ausencia de demencia (AUC) y cambio simple de memoria por visita en una muestra pequeña de UWADRC, en el mismo proyecto y sin los ajustes de ACT.
- regionales.csv, signos_regionales.csv, frontal.csv y frontal_otros.csv son exploratorios. El panel regional emplea a los 69 con histología. Su referencia parte de edad, sexo, educación, Braak, Thal, CERAD y otras cinco patologías. No se usa el lado de la resonancia, que falta en cinco casos. La fila con_RM de frontal.csv restringe a 64 e incluye el lado. La fila con_anatomia añade NeuN y volumen en los mismos 64. Los porcentajes de área se transformaron con logaritmo natural de uno más el porcentaje. La densidad de AT8 por núcleo es una razón entre medidas de tejido y no un porcentaje celular validado.
- anidada.csv y anidada_regiones.csv evalúan decisiones de selección de variable con dos niveles de validación. Cada predicción se obtiene tras excluir al participante de toda la selección. Los resultados individuales figuran en seleccion.csv y seleccion_regiones.csv. Una selección frecuente en rondas muy solapadas no equivale a ese número de réplicas independientes.
- permutacion_regional.csv compara la mejor mejora de cada resultado con las mejores mejoras obtenidas en 9.999 permutaciones de residuos, manteniendo el mismo orden de permutación para ambos desenlaces. El ajuste cubre este panel concreto de 16 asociaciones, no la investigación completa ni la decisión de examinar regiones. retirar_uno.csv repite todo el ajuste con un donante excluido cada vez. Las comparaciones siguen siendo exploratorias.

## Origen

Los datos de Seattle proceden de SEA‑AD y del Allen Institute y sus colaboradores. Se usaron donantes, puntuaciones cognitivas armonizadas, neuropatología multirregional de 2026 y volumetría de resonancia post mortem. El campo sa es la clasificación de donante severamente afectado del proyecto, no una indicación de excluir automáticamente esos casos. No se presupone que los volúmenes y los cortes analizados sean del mismo hemisferio. Los datos de imagen se mantienen en la escala del archivo original.

El archivo entorhinal.csv transcribe las columnas numéricas y el sexo de las tablas 1 y 3 de Gómez-Isla y colaboradores. La numeración se repite en los dos grupos. Los archivos de origen conservan las condiciones de sus repositorios. No intentes reidentificar donantes.

Para reconstruir opcionalmente las entradas de Seattle se requieren la carpeta de trabajo del hito 1 con sus originales y los libros de imagen detallados en fuentes.csv. Los scripts de preparación se incluyen como registro. No se necesitan para el análisis a partir de las tablas reducidas.

    python preparar.py CARPETA_HITO_1 CARPETA_CON_MRI
    python otros_datos.py CARPETA_HITO_1 CARPETA_CON_MRI
    python -B reproducir.py
