[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Qué proteínas siguen apareciendo cuando la selección se hace sin ver las personas de prueba

**20 de diciembre de 2026 · Reanálisis retrospectivo.** Material de cerebro humano de autopsia, 382 muestras. Este ejercicio mide discriminación entre grupos ya definidos. Su rendimiento no se traslada directamente al diagnóstico, la predicción del curso ni la elección de tratamiento.

## El hallazgo que orienta la siguiente pregunta

En 20 repeticiones nuevas rehice el cribado de todo el proteoma, la imputación y la selección antes de cada prueba. Las divisiones aleatorias y por lote se hicieron por separado. De los 58 nombres añadidos al cruzar el panel por accesión con MitoCarta, **uno solo** aparece en más del 90 % de las selecciones posibles del panel ampliado. Es **CCRN4L, hoy NOCT, Q9UK39**. Aparece en 196 de 200 selecciones aleatorias y en 193 de 200 separando lotes, 389 de 400 en total. El siguiente nombre recuperado, FDX1L, aparece en 214 de 400. La asociación de NOCT con la etiqueta del estudio está presente en la tabla del proteoma global. Lo que cambia es su pertenencia al conjunto mitocondrial y la evaluación de su estabilidad. El código de la vía original reproduce los 836 genes por cruce literal. La ampliación añade 58 y llega a 894.

Un conjunto de 400 particiones de las mismas personas **no son 400 replicaciones**. El resultado depende del uso de eliminación recursiva de variables (RFE), los datos de partida y la normalización. En el modelo conjunto, NOCT se midió en 376 de 382, con coeficiente +0,07280 en escala log₂ para AsymAD frente a AD. El enlace por accesión y el ajuste están en el paquete `Puente_mitocondrial_58_20261220.zip`. Al ajustar por lesión, composición y referencia presináptica en los dos grupos de origen, los cambios frente a otras proteínas mitocondriales se reducen y admiten cero. El perfil no permite decidir si la enzima es protectora.

[NOCT puede convertir NADP⁺ y NADPH en NAD⁺ y NADH](https://doi.org/10.1038/s41467-019-10125-z). [La pérdida de NOCT favoreció la viabilidad en un modelo de estrés de neuronas dopaminérgicas](https://doi.org/10.3389/fnins.2025.1632251). [La oxidación puede inhibir la enzima](https://pmc.ncbi.nlm.nih.gov/articles/PMC13241770/). Abundancia, localización, actividad y estado redox son mediciones diferentes. La investigación posterior exige medirlas por separado.

## Qué se pudo reproducir

[Mandal y colaboradores, 2026](https://doi.org/10.1038/s42003-026-10474-8) comunicaron AUC de entrenamiento 0,92 y de validación 0,88, con 81 % de aciertos para 43 proteínas. El [cuaderno depositado](https://doi.org/10.5281/zenodo.19633113) se leyó como texto, sin ejecución. Con los datos de [Johnson y colaboradores](https://doi.org/10.1038/s41593-021-00999-y), los 382 canales tienen el mismo orden, aparecen las mismas 258 proteínas, los mismos 753 valores ausentes y las 43 seleccionadas coinciden con la hoja SD6.

| Comparación en la semilla 42 | AUC de prueba | Proporción de aciertos |
|---|---:|---:|
| Selección anterior a la evaluación, escala global, compatible con la salida 26 | 0,8851 | 0,8140 |
| Selección anterior, sin escalado final, reproduce los 40 números de la salida 69 dentro del redondeo | 0,8812 | 0,8113 |
| Selección en cada entrenamiento y escala aprendida solo allí | 0,7822 | 0,7226 |
| Selección en cada entrenamiento y sin escalado final | 0,7949 | 0,7614 |

El cuaderno muestra dos salidas guardadas en ejecuciones diferentes. No conocemos todos los estados intermedios que las produjeron. El código visible ajusta la selección supervisada al conjunto completo antes de hacer la validación. Así, las etiquetas de prueba pueden influir en qué variables se evalúan. El resultado es una limitación metodológica del uso de la cifra como estimación de rendimiento en nuevas personas. No atribuye intención ni invalida los datos biológicos.

## Sensibilidad a la partición

En cada una de las veinte semillas 43 a 62, cada muestra pasó por el grupo de prueba exactamente una vez por partición. Se comprobó que los 200 pliegues agrupados, con 34–43 muestras cada uno, mantienen separados todos los lotes. La tabla da medias de AUC de los diez grupos, promediadas entre esas veinte semillas.

| Regla sobre el panel histórico | Aleatoria | Lotes completos | Acierto por lotes |
|---|---:|---:|---:|
| Todas las proteínas tras el cribado | 0,757 | 0,757 | 68,6 % |
| RFE con número elegido dentro, con escala | 0,789 | 0,782 | 70,9 % |
| RFE con número elegido dentro, sin escala | 0,804 | 0,796 | 72,9 % |
| RFE de 43 | 0,795 | 0,788 | 71,3 % |
| Primeras 43 por p en entrenamiento | 0,808 | 0,812 | 74,0 % |

La última regla se comparó con varias alternativas en los mismos datos. La selección de la mejor regla a posteriori también puede ser optimista. Ampliar el panel no dio una mejora clara. Para RFE sin escala con lotes separados, la media es 0,796 en el conjunto ampliado y 0,796 en el original. Al excluir sucesivamente cohortes completas en la semilla 42, los resultados sin escala son 0,830 en Banner (134) y 0,743 en ROSMAP (248). Las diferencias entre semillas miden sensibilidad y no intervalos de confianza poblacionales.

Las cinco proteínas estables que se señalaron en la primera división superan el 90 % en cada combinación de panel y partición de las nuevas semillas. DBT, FASN, MRPL47 y MACROD1 se eligen 800 de 800 veces, BDH1 799 y BCKDHB 774. MACROD1 no cumplía el criterio inicial de las cinco, porque faltaba en una de las dos exclusiones de cohorte. La regla de nuevo análisis no incluye aquella partición. Ocho nombres llegan al 90 % en el promedio de los cuatro grupos y seis en todos ellos.

La comparación exploratoria de la media logarítmica de DBT, BCKDHB, BDH1 y MRPL47 frente a FASN en personas con lesión alta y mejor estado clínico da +6,22 % en BA37, +2,75 % en BA6 y +4,67 % en el temporal de Washington. Las dos primeras regiones comparten personas y en la tercera el intervalo va de −21,22 a +39,07 %. No hay confirmación externa convincente. En la fracción del giro angular con patología alta falta la cobertura completa de MRPL47. La versión de cuatro proteínas da +10,05 % con p 0,171. Se incluyen estas tablas agregadas como referencia secundaria.

## Etiquetas aleatorias

En 96 reordenamientos, la matriz de 258 proteínas se dejó fija y se eligieron 43 por RFE con las etiquetas permutadas. Elegirlas antes de evaluar produce una AUC media de 0,729. Seleccionar solo con las de entrenamiento da 0,501. Forzar además una primera selección de las 258 mejor clasificadas por p vuelve a producir 0,818 y 0,497. En el cribado sin forzar no quedó ninguna mitocondrial bajo el umbral BH global en las 96 permutaciones de muestra completa. Se incluyen ocho ejecuciones con número variable de proteínas como sensibilidad.

El control forzado ilustra cuánto puede aprender la selección de etiquetas sin información biológica. No imita el umbral real del artículo bajo el nulo. No permite estimar el sesgo restando un valor de otro. Se preserva la matriz y se barajan las etiquetas marginales, sin rehacer la producción de la matriz a partir de espectros.

## Métodos y límites

- Sobre los datos de entrenamiento se vuelve a ajustar el contraste diferencial para los 7.858 grupos del universo de partida con suficiente información, aplicando el filtro de cobertura solo en entrenamiento, moderación empírica y BH. Se repite la restricción a MitoCarta. Se ajusta KNN con cinco vecinos y solo se transforma la prueba con lo aprendido en entrenamiento. En cada pliegue externo RFE determina el tamaño mediante validación interna con partición 42, compartiendo el preprocesado del entrenamiento exterior. Esa validación interior no se comunica como resultado.
- La matriz pública de partida ya fue normalizada, modelando de forma explícita el diagnóstico en la regresión de [Johnson y colaboradores](https://pmc.ncbi.nlm.nih.gov/articles/PMC8825285/). La evaluación queda condicionada a esa matriz. No reproduce un laboratorio que desconoce el diagnóstico y procesa una persona nueva desde el espectro bruto.
- `compartidas` cuenta proteínas comunes con la lista publicada de 43. El script de comprobación evalúa aparte el solapamiento de lotes, que fue nulo en las particiones agrupadas. Los datos no permiten inferir de la clasificación ni la causa de la resiliencia ni la reversibilidad del déficit.

## Reproducción

Python 3.12.9, NumPy 2.5.5, SciPy 1.18.1, pandas 3.1.2, python-calamine 0.11.0, scikit-learn 1.10.0 y threadpoolctl. Usar una carpeta limpia. El cuaderno es opcional, solo se consulta el texto para verificar el orden y las salidas. Se puede obtener desde el [archivo de Zenodo](https://zenodo.org/records/19633113/files/Machine_Learning.ipynb?download=1). Sin él se omite `--notebook Machine_Learning.ipynb`. Los programas cotejan las huellas SHA-256. El cálculo de las repeticiones completas es costoso y actualiza puntos de control agregados por semilla. El número de procesos por defecto es uno.

```text
python auditar_ml.py datos --download --out resultados --notebook Machine_Learning.ipynb
python auditar_nulo.py datos --out resultados
python auditar_repeticiones.py datos --out repeticiones --jobs 4
python auditar_selecciones.py datos repeticiones
```

El código reproduce las tablas de clasificación, las permutaciones y las repeticiones de las semillas nuevas. `ml_cinco*` y la tabla auxiliar `ml_estabilidad.tsv` de la semilla 42 proceden del análisis comparativo del proyecto y requieren las matrices clínicas externas para reconstruirse. En `ml_rep_estabilidad.tsv`, una proteína que nunca se elige no tiene fila. Las columnas `extra` y `antes5` indican pertenencia al conjunto añadido y a la primera hipótesis. Las tablas no contienen identificadores personales, predicciones individuales ni modelos clínicos.
