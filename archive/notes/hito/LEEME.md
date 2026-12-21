[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Hito 1 · Resiliencia cognitiva

Investigación exploratoria con datos humanos de acceso público. 12 de diciembre de 2026. Abre Hito_1_resiliencia.html en un navegador para consultar el análisis sin conexión. El informe y el paquete no emplean expedientes de particulares.

## Qué se ha podido comprobar

Se observaron diferencias cognitivas entre personas en estadios convencionales parecidos. Al exigir cercanía en otras mediciones, las comparaciones de Seattle se hicieron escasas. No se ha identificado una causa protectora ni validado una puntuación genética o terapéutica. El ARN analizado mide expresión en núcleos del tejido cerebral al fallecimiento. No es un marcador genético heredado.

La unidad de análisis es la persona. Seattle incluye 84 donantes y la parte longitudinal utiliza 69 de ACT, con una sola pendiente global publicada por donante. Los 49 con patología intermedia o alta forman el conjunto elegible para emparejar. Los 58 casos de giro temporal medio de Mount Sinai forman parte de los 107 con datos clínicos en la plataforma analizada. El análisis de hipocampo en GSE1297 usa otras 31 personas. No deben sumarse estudios, regiones y visitas como observaciones independientes.

## Reproducción desde las entradas incluidas

Se probó con Python 3.12 y las versiones de requirements.txt. Si faltan dependencias se pueden instalar en un entorno virtual con la orden siguiente, que requiere conexión.

    python -m pip install -r requirements.txt

Desde la carpeta del ZIP descomprimido, este comando reconstruye resultados/ y el HTML sin conexión.

    python -B reproducir.py

No hace falta Colab. Las estimaciones y el gráfico interactivo utilizan los resultados de esta versión del análisis. La plantilla contiene texto interpretativo y cifras redondeadas específicas de estas fuentes. No debe aplicarse automáticamente a una cohorte actualizada. Las diferencias entre versiones de bibliotecas o plataformas pueden afectar a las cifras de punto flotante o al desempate de parejas de igual coste.

El archivo plan.md recoge las comparaciones definidas antes de calcular los resultados. Es un plan local, no un registro externo. Se conocían los tamaños y algunas distribuciones de los datos. Comparar umbrales, examinar subgrupos, formar parejas adicionales de Mount Sinai, volver a estimar la memoria y calcular el efecto de omitir personas son controles posteriores. Los resultados secundarios no deben presentarse como confirmatorios.

## Guía de archivos

- entrada/ contiene tablas reducidas con códigos locales e intensidades de expresión en arn.npz. La tabla de visitas usa tiempos relativos y memoria armonizada. Seis visitas carecían de esa medida. Hay 545 observaciones de memoria para la pendiente lineal adicional. Los modelos principales usan las pendientes ya publicadas, cuya estimación no se repite en cada pliegue. Si se obtuvo información conjunta al construir esas pendientes, la validación interna no la elimina.
- datos.py aplica transformaciones fijas. Los archivos en resultados/ tienen separador de punto y coma, coma decimal y UTF‑8 con marca de orden de bytes. La expresión usa una selección local de núcleos por donante y no todo el conjunto público. En los 69 donantes hubo 5.478 núcleos de L2/3 IT. La correspondencia entre plataformas utiliza símbolos inequívocos de la anotación GPL96. No representa todos los genes del cerebro.
- parejas.py produce parejas.csv y parejas_resumen.csv. Los sufijos a y b indican evolución global más y menos favorable, establecidos después de emparejar. La distancia usa medias de diferencias absolutas entre log(1 + porcentaje de área) en cuatro regiones y dos tinciones. El campo microinfartos de seattle.csv usa log(1 + recuento). Los recuentos originales se encuentran en entrada/intervalos.csv. Los niveles numéricos de ADNC 0, 1, 2 y 3 corresponden a ausente, bajo, intermedio y alto. En LATE, 0 significa sin identificar y una entrada no clasificable queda ausente fuera de ACT.
- comparabilidad.py y contraste.py generan limites, limites_pares, umbrales, parejas_mount y mount_sensibilidad. Se resuelve un emparejamiento máximo nuevo para cada umbral. El orden inicial de las filas no condiciona la selección posterior. El límite de 0,4 es una convención de exploración. El criterio vascular inicial distingue presencia o ausencia de microinfartos y una diferencia máxima de un nivel en arterioloesclerosis y angiopatía amiloide cerebral. La condición adicional admite hasta un microinfarto de diferencia. Ningún filtro es una definición clínica de resiliencia.
- modelos.py calcula las predicciones fuera de muestra de Seattle, errores, comparaciones por permutación y pesos de expresión fijos. En cada ronda se escala con datos de entrenamiento. La matriz de expresión se ajusta por las covariables dentro de cada ronda y se aplica una regresión de cresta sobre los residuos, con penalización igual a la media de la diagonal del núcleo lineal. La selección técnica de genes fue de 7.616 a 7.641 según la ronda. Las permutaciones de residuos presuponen intercambiabilidad aproximada. No constituyen una prueba de causalidad.
- externa.py usa los pesos finales sin entrenar con las medidas clínicas externas. Se estandarizan genes dentro de la plataforma receptora. El giro temporal medio de GSE84422 se estudia con el signo de CDR invertido y el hipocampo de GSE1297 con MMSE. Solo se evalúa asociación ajustada, no calibración de una prueba pronóstica. Las diferencias de tejido, técnica y resultado limitan la generalización.
- explorar.py incluye hallazgos negativos por gen y las medidas adicionales por lesión. sensibilidad.py comprueba el resultado al reservar ambos miembros de una pareja, repetir el ajuste excluyendo cada persona por turno y modificar población y regularización. En reparto_error se descompone la reducción total de error usando las predicciones originales. En sensibilidad se vuelve a entrenar al excluir los casos LATE 3. Diferentes denominadores explican por qué los resultados son distintos. Los campos gan_min y gan_max en contrastes.csv se calculan retirando una contribución al error sin volver a entrenar.
- azar.py reasigna las puntuaciones de los integrantes de las parejas sin modificar las parejas ni el número de componentes de cada estrato. Es una comparación descriptiva y no permite inferir el efecto causal de las lesiones.

## Procedencia y extracción opcional

fuentes.csv enumera versiones, direcciones y huellas SHA-256. Se utilizaron los datos del Seattle Alzheimer’s Disease Brain Cell Atlas (SEA‑AD), Allen Institute y sus colaboradores, y las series depositadas en NCBI GEO por Mount Sinai y el grupo de Blalock. Los archivos originales conservan las condiciones de sus repositorios. No intentes reidentificar a los donantes.

Para rehacer las entradas se necesitarían las versiones originales de los libros y matrices indicados y la selección local previa de núcleos. No se incluyen los archivos originales grandes ni las hojas clínicas completas. Las huellas del subconjunto local permiten identificarlo. Los archivos de origen de cada donante se alojan en la ruta pública indicada en el manifiesto. Para el análisis distribuido basta con entrada/.

    python preparar.py CARPETA_DE_ORIGINALES CARPETA_SEAAD_LOCAL
    python visitas.py CARPETA_DE_ORIGINALES
    python intervalos.py CARPETA_DE_ORIGINALES
    python -B reproducir.py

Las entradas reducidas no mantienen los identificadores públicos originales. Los códigos de Mount Sinai en msbb_clinica.csv y mount.csv siguen órdenes distintos. No deben cruzarse por posición. La huella sha256.txt registra el paquete tal como se generó.
