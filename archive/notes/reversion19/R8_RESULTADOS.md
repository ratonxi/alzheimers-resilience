[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# R8 · Qué cambiaría en la selección de moléculas

Informe independiente del 21 de diciembre de 2026. **Mantendría separadas las predicciones, las observaciones y las dudas de identidad. Retiraría los vetos automáticos de paso al cerebro.** El criterio informático sirve para auditar lo que se perdió al seleccionar. No hay un resultado terapéutico en estas tablas. Ninguna etiqueta de una base de datos establece que el compuesto sea adecuado para un paciente.

## El error que cambia qué se conserva

Al entrenar, para cada una de las cinco particiones, se sustituyeron los valores ausentes por medianas del entrenamiento y se acotó cada descriptor entre los cuantiles 0,001 y 0,999. Después se descartaron las columnas constantes y se tipificaron las demás para las redes. En la predicción se omitió el recorte por cuantiles. El recorte general en ±1.000.000 no hace esa operación. He reconstruido los límites con las cuatro particiones de ajuste que corresponden a cada modelo, sin incorporar la partición de evaluación. Comprobé medianas, columnas retenidas, medias y escalas. Con los siete conjuntos, las predicciones de conjunto de cada partición vuelven a coincidir con las registradas al entrenar dentro de 0,000001.

| Objetivo | Filas | Antes diferían en más de 0,0001 | Diferencia máxima antes | Después por encima de 0,000001 |
|---|---:|---:|---:|---:|
| Probabilidad BBB+ | 7.972 | 402 | 0,20021 | 0 |
| LogBB total | 1.058 | 150 | 0,12969 | 0 |
| Inhibición de ABCB1 | 1.212 | 92 | 0,09399 | 0 |
| Log de exposición libre, modelo anterior | 460 | 87 | 0,10474 | 0 |
| Log de exposición libre, R8 | 456 | 97 | 0,07009 | 0 |
| Sustrato de ABCB1, R8 | 607 | 72 | 0,09361 | 0 |
| Sustrato de ABCG2, R8 | 507 | 68 | 0,05094 | 0 |

La diferencia máxima está en unidades del modelo, logaritmo decimal para las tres regresiones. No se deben sumar las filas como si fueran compuestos únicos. La reproducción 7.5 conserva su sentido como fotografía de la inferencia anterior. Reproducirla permite verificar qué hizo. Corregir el preprocesamiento es otra prueba. Véanse el [cálculo de los límites](../../code/reversion19/r8_modelos.py) y el [criterio de coherencia de scikit-learn](https://scikit-learn.org/stable/common_pitfalls.html).

## Cuántos vuelven a pasar si se conserva el filtro histórico como prueba

| Serie que revisó el equipo | Filas químicas | R8 reproducida | Con los límites restablecidos | Sustituyendo por el modelo que dejó fuera esa estructura cuando existe |
|---|---:|---:|---:|---:|
| R2, selección | 205 | 195 | 194 | 191 |
| R3 | 240 | 233 | 233 | 230 |
| R4 | 23 | 20 | 21 | 21 |
| R5 | 7 | 5 | 5 | 5 |
| R7, panel | 21 | 11 | 11 | 11 |
| R7, censo SSTR2 y SSTR4 | 24 | 23 | 23 | 23 |
| Total | 520 | **487** | **487** | **481** |

Las 523 filas de origen contienen tres anotaciones. Una de ellas, la bibliográfica sobre NEAT, tiene incluso valores de cribado. A efectos químicos cuentan 520 filas y 507 claves completas distintas. En los dos 487 se conservan 475 claves distintas y cambia la composición. Sale una fila de eliglustat de R2 al bajar de 0,20788 a 0,19051 frente al corte de 0,20. Entra CHEMBL1922682 de R4 al pasar de 0,24578 a 0,25065 frente a 0,25. De las 24 del censo pasa una de SSTR2 y 22 de SSTR4. R6 carece de bloque propio en esta selección. Son filas de una muestra preseleccionada, con umbrales distintos según la ronda. Tabla de reglas (`r8_reglas_por_ronda.tsv`) y filas públicas (`r8_reglas_publicas.tsv`).

**En R2 completo** el punto inicial es 885 de 3.754. Quitar solo el veto de inhibición añade 194 y deja 1.079. Las otras reglas bajan la cuenta a 1.077. Recalcular las predicciones de R8 añade 21 y retira 19, de nuevo 1.079. Al rehacer los límites entran siete y salen dos, con un resultado de **1.084** filas y 1.081 claves distintas. De las 194 reabiertas al retirar el veto, siguen pasando 191 en este último escenario. Las 205 que aparecen arriba incluyen otras once recuperaciones por lectura de estructuras. La cuenta de claves de todas las versiones emplea la misma identidad química revisada.

Cuando se usa el modelo que dejó fuera cada conectividad conocida, quedan 1.224 de 3.745 comparables, con 180 incorporaciones y 38 pérdidas frente a las 1.082 de esas mismas filas. Nueve cruzan particiones, dos de ellas pasaban con la media y quedan sin estimación retenida inequívoca. Desglose de R2 (`r8_R2_completo.tsv`) y alertas de identificación (`r8_R2_identidad.tsv`).

## Una clave abreviada puede llevar a otra medida

Al usar los 14 primeros caracteres de InChIKey se agrupan conectividades relacionadas. La clave completa conserva información adicional. Tampoco resuelve una fuente que no haya precisado la forma molecular, ni todos los estados químicos. Conviene conservar intactos la estructura declarada, el identificador original, la forma parental, la especie, el ensayo y el denominador. [InChI Trust](https://www.inchi-trust.org/technical-faq/).

* En la tabla de 456 filas de exposición hay 446 conectividades. Invertir el orden de la tabla cambia cuatro asignaciones de las 520. De 25 asignaciones de exposición en animales de tipo silvestre, coinciden 24 por clave completa, 21 claves distintas. En 22 concuerda el número. Dos filas para la clave MXDSJQHFFDGFDK-CYBMUJFWSA-N recibieron 1,60 cuando les corresponde **1,30** en ese catálogo. El 1,60 está registrado bajo MXDSJQHFFDGFDK-ZDUSSCGKSA-N. En la entrada de doxepina no asignaría 3,11 por mera conexión. Las siete asignaciones de animales con una inactivación genética concuerdan y se almacenan aparte. Es esencial mantener esas dos poblaciones distintas. Comprobación de orden (`r8_orden_WT.tsv`) y correspondencias (`r8_concordancia.tsv`).
* En **cuatro de diez pares** el vector de huellas, la matriz de descriptores y el grafo suministrados a los predictores son idénticos elemento por elemento. Los cinco predictores de exposición dan exactamente la misma salida a ambas formas de cada uno de esos cuatro pares. Tres presentan inversión de sus centros tetraédricos identificados. El cuarto tiene otra diferencia estereoquímica. Dos pares atraviesan el corte de 0,25 con valores registrados de 0,23 y 0,63, o de 0,15 y 0,27. Las diferencias entre estudios, formulaciones y especies siguen siendo explicaciones posibles de diferencias entre las medidas. El cálculo muestra un límite de representación.
* En el conjunto de clasificación BBB hay 135 comparaciones en 79 conectividades donde todas las entradas son idénticas y las etiquetas discrepan. Son 215 claves, con pares que pueden compartir un miembro. Al activar quiralidad en una huella de control se distinguen los cuatro pares de exposición. Es una propuesta para comprobar en futuros entrenamientos, sin prueba de mejor predicción. Cambiar esa opción en un modelo ya entrenado invalidaría la correspondencia con los pesos. Comparación numérica (`r8_estructura.tsv`), pares de exposición (`r8_estructura_kpuu.tsv`) y [documentación de RDKit](https://www.rdkit.org/docs/source/rdkit.Chem.rdFingerprintGenerator.html).
* De 28 etiquetas anteriores de sustrato de ABCB1 solo 21 cuentan con una coincidencia completa en las tablas concretas consultadas. En 20 coincide el valor y en una hay que conservar la discrepancia. De 12 de ABCG2 cuentan con ella nueve. Una cita por nombre o por conectividad puede ser informativa aun si la cadena no especifica la estereoquímica. Guardarla como indicio con la fuente evita declararla falsa o convertirla en dato exacto. Mediciones por separado (`r8_mediciones_separadas.tsv`) y [datos de sustratos](https://doi.org/10.1021/acs.molpharmaceut.5c01065.s002).

## Cómo separar aprender la etiqueta de generalizar

Apartar el conjunto de moléculas de ajuste es una pregunta sobre la generalización. Si la etiqueta está disponible, se debe conservar la fuente y resolver su validez. Elegir automáticamente la probabilidad retenida frente a un dato observado mezcla ambos usos.

* El clasificador BBB usa 7.972 filas. El AUC de las predicciones retenidas es 0,929. Baja a 0,889 al ponderar igual cada conectividad y a 0,854 al mirar solo las 2.602 filas sin otra de la misma conectividad. En los 1.024 registros con logBB numérico de B3DB es 0,830. Las familias químicas no se repiten entre particiones según el campo usado para entrenar. Hay 79 filas cuya conectividad se reparte entre particiones. Retirarlas apenas mueve el AUC global, que pasa a 0,928.
* Comparando únicamente los positivos y negativos de una misma familia química se ordenan bien un 76,1 % de los 43.105 pares, contando medio punto en empates. Si se exige además la misma conectividad en lugar de la familia, queda un 60,3 % de 384 pares. Se mide discriminación en una tarea más difícil. Las observaciones de un mismo compuesto y los pares que comparten un miembro no son independientes.
* Al cambiar solo el argumento BBB en R2, 1.709 filas comparten conectividad con una única partición. Elegir un solo modelo entrenado con ella cambia en promedio 13,75 decisiones frente a la media de cinco. Elegir el que la dejó fuera cambia 209. En 186 de esos 209 cambios hay coincidencia de clave completa, 185 se apartan de la etiqueta de clasificación y uno se acerca. Solo **13 de esas 186 filas** tienen logBB numérico en la tabla. Para la mayoría se estaría validando una etiqueta de catálogo. Los 23 cambios restantes no admiten esta comparación por identidad.
* El supuesto panel externo E de B3DB tiene 175 filas, 171 positivas y ninguna medida cuantitativa. De ellas 19 comparten clave completa y 95 comparten conectividad con el clasificador combinado. Sin la conectividad ya vista quedan 79 positivos y un negativo. El modelo reconoce 66 positivos y ese único negativo. Esto no mide de manera defendible la especificidad del modelo. La conclusión sobre solapamiento se refiere al modelo local combinado, no necesariamente a modelos de otras publicaciones.

Tabla de cobertura (`r8_modelos_cobertura.tsv`) · Número de modelos (`r8_efecto_numero_modelos.tsv`) · Cambio de etiqueta (`r8_B3_R2.tsv`) · Ponderaciones (`r8_B3_entrenamiento.tsv`) · Comparaciones entre vecinos (`r8_B3_comparaciones_internas.tsv`) · Panel E (`r8_B3_externo_E.tsv`). Los grupos de la **clasificación** original se definen en [Meng y colaboradores](https://pmc.ncbi.nlm.nih.gov/articles/PMC8556334/). El conjunto E está en el [repositorio B3DB](https://github.com/theochem/B3DB). A utiliza una medida numérica y umbral −1. B usa esa frontera y fuentes concordantes. En C faltan umbrales comunicados y D conserva la etiqueta mayoritaria ante discrepancias.

## Dos comprobaciones físicas independientes

### Distribución libre en animales

Hay 174 actividades de 162 identificadores ChEMBL, 37 documentos y 47 ensayos. Los dos modelos de exposición no comparten las conectividades de este panel. Con la forma parental hay 161 claves y 159 conectividades. A 0,25 el modelo de exposición libre corregido da este resultado por identificador.

| Medición agregada | El modelo dejaría pasar | El modelo descartaría |
|---|---:|---:|
| Al menos 0,25 | 51 | **50** |
| Menor que 0,25 | 24 | 37 |

AUC 0,556, intervalo de remuestreo por 36 bloques de documentos conectados de 0,429 a 0,669. El error mediano equivale a un factor de 2,33 y el 42,0 % está dentro de un factor dos. R² en logaritmos −0,375. Agrupar por conectividad deja el AUC en 0,555. Mantener el isótopo da 0,555 y usar la forma de origen 0,559. Son pequeñas diferencias. Un caso individual sí cruza por conservar el hidrato. Para comparar dentro de estudio solo 14 documentos incluyen las dos clases. El AUC agrupado por pares internos es 0,458 con intervalo de 0,343 a 0,630. Tampoco hay prueba sólida de que sirva invertir la decisión.

Medidas (`r8_externo_medidas.tsv`) · Intervalos (`r8_externo_intervalos.tsv`) · Pares internos (`r8_externo_estudio.tsv`) · Sensibilidad al compuesto de origen (`r8_original_y_parental.tsv`) · Panel de origen (`r72_panel_publico.tsv`). Los cocientes libres y totales responden a preguntas distintas, como explican [Loryan y colaboradores](https://pmc.ncbi.nlm.nih.gov/articles/PMC9246790/).

### Transporte por ABCB1

En la tabla de 50 moléculas de Watanabe, ocho cambian de etiqueta entre los ensayos con transportador humano y de rata, cuatro en cada dirección. De las 27 conectividades ausentes del entrenamiento del modelo de sustratos ABCB1, 18 son positivas en el ensayo humano y nueve negativas. La predicción acierta 20, con seis falsos negativos y un falso positivo. AUC 0,877, intervalo aproximado de 0,707 a 0,994. La correlación de rangos entre la predicción y la magnitud de transporte humano es 0,565. Para el cambio de exposición al comparar animales con y sin la inactivación genética es 0,228 en 25 compuestos, con intervalo −0,235 a 0,595. Muestras pequeñas. Es un ensayo con un transportador humano, no una prueba clínica de paso al cerebro humano.

[Artículo original](https://pubmed.ncbi.nlm.nih.gov/33619967/) · [Suplemento](https://doi.org/10.1021/acs.jmedchem.0c02011.s002) · Clasificación (`r8_Watanabe_AUC.tsv`) · Rangos (`r8_Watanabe_rangos.tsv`) · Especies (`r8_Watanabe_especie.tsv`). No se ha acreditado la misma validación externa para ABCG2.

## Qué trasladar a la plataforma

Guardar y verificar los límites junto a los pesos. Conservar todas las formas de una conectividad y bloquear asignaciones automáticas que dependan del orden de entrada. Separar observaciones de inhibición, transporte, exposición libre y total, e identificar especie, tejido, fuente y denominador. Registrar por separado la predicción que usa toda la información y la que se obtuvo sin la estructura en el entrenamiento. Marcar los casos en que no existe una predicción retenida válida. Respetar los conflictos de evidencia. Para la revisión científica, dejar los cortes como simulación histórica y utilizar los datos experimentales cuando la identidad, el protocolo y la pregunta coincidan.

En especial, evitar que una etiqueta de «viabilidad» local se convierta en una propuesta de uso. La selección no evalúa el tratamiento concomitante, la función del órgano, el estado cognitivo ni el riesgo clínico individual. Los ingredientes de un modelo simulado y los fármacos que entran a revisión no son intercambiables.
