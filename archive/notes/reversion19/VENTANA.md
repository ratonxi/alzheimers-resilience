[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Qué permiten inferir tres minutos de registro

En cada ratón se consideran dos datos. El primero es el número medio m de transitorios de calcio por célula en una ventana de tres minutos, tres veces la frecuencia publicada por minuto. El segundo es la fracción s de células con cero transitorios en esa ventana. La probabilidad activa es a = 1 − s. El modelo siguiente estudia posibilidades lógicas de los momentos poblacionales. Las medias muestrales son estimaciones ruidosas y se usan como si fueran esos momentos solo a efectos de sensibilidad. Los supuestos no se han validado con trazas por célula.

## Primera pregunta · ¿cuántas tienen tasa exactamente nula?

Se supone que, dada su intensidad integrada Λ en esa ventana, el número de eventos de una neurona sigue una distribución Poisson. Se permite que Λ varíe entre neuronas, incluso que sea cero. Se requiere m = E[Λ] y s = E[exp(−Λ)]. Por convexidad, s ≥ exp(−m).

Si exp(−m) < s < 1, se obtiene un modelo de dos puntos poniendo tasa cero con probabilidad 1 − w y tasa b con probabilidad w. Se elige b > m para satisfacer

```text
(1 − exp(−b)) / b = (1 − s) / m
w = m / b
```

La primera función es estrictamente decreciente. **La masa 1 − w es la mayor posible en cero**. Si p es la probabilidad de Λ positiva, por concavidad la fracción con algún evento no puede superar p × (1 − exp(−m/p)). Esta función crece con p, por lo que p ≥ w. La distribución propuesta consigue la igualdad.

**La menor masa posible en cero es cero**. Si se reemplaza la tasa cero por un valor pequeño h estrictamente positivo y menor que −log s, se puede escoger una segunda intensidad mayor que m. Cuando esta segunda intensidad vale m, la probabilidad de cero es exp(−m). Cuando se hace arbitrariamente grande, la probabilidad tiende a exp(−h) > s. Por continuidad se consigue el valor observado sin tasas nulas. Las dos construcciones se ajustan por separado en cada momento. Pueden acoplarse aleatoriamente sin necesidad de crear o perder células.

Aplicado al promedio de ratones con doble tratamiento, la masa no identificada de tasa exactamente cero puede estar entre 0 y 76,0 % al principio y entre 0 y 40,8 % al final. **Son rangos de compatibilidad para el modelo**, no intervalos estadísticos ni pruebas de recuperación de una fracción concreta.

## Segunda pregunta · ¿basta una ganancia idéntica en cada célula?

Si cada tasa se multiplica por c > 0 manteniendo la misma mezcla, el silencio final pasa a E[exp(−cΛ)]. Para c mayor de uno, uno de los extremos es s elevado a c por la convexidad de x elevado a c para x = exp(−Λ). Es un ínfimo alcanzable en el límite al colocar una masa cada vez menor a intensidad cada vez mayor y ajustar las dos intensidades para mantener los momentos. El otro extremo es el valor en el modelo anterior con masa en cero. Para c entre cero y uno se intercambian mínimo y máximo.

Para comprobar el segundo extremo, se puede dar a cada intensidad un peso proporcional a Λ/m. Con esa distribución, sea Fₜ(λ) = (1 − exp(−tλ))/λ. La esperanza ponderada de F₁ es (1 − s)/m y la de F꜀ es (1 − s final)/m. La derivada de F꜀ respecto a F₁ es el cociente

```text
∫ desde 0 hasta c de u exp(−λu) du  /  ∫ desde 0 hasta 1 de u exp(−λu) du
```

Si c > 1, al aumentar λ, la parte del intervalo superior a 1 pierde peso relativo respecto a la parte inferior. Esta derivada disminuye con λ y, como F₁ también disminuye, F꜀ es convexa como función de F₁. La desigualdad de Jensen da el extremo de la única intensidad positiva b. Para c < 1 se invierte el argumento. En conjunto los dos extremos, ordenados según el caso, son

```text
s elevado a c
1 − (m/b) × (1 − exp(−cb))
```

Con una ganancia de 2,883, cociente entre las tasas medias posteriores e iniciales de la doble intervención, la fracción de células con detección podría estar entre 0,2403 y 0,5472. Se observa 0,5915. Esta discrepancia es pequeña para cuatro animales y sensible a retirarlos. El ensayo matemático presupone una misma exposición temporal, idéntica composición y tasas individuales simplemente multiplicadas por un factor común.

Si se permite una fracción d de excepciones al aumento por c > 1, en el resto queda al menos s − d de la probabilidad de silencio inicial. Por Jensen, el silencio final está acotado inferiormente por (1 − d) × ((s − d)/(1 − d)) elevado en su segundo factor a c, mientras 0 ≤ d ≤ s. Se invierte esta expresión para `exceso_min`. El 5,16 % resultante en los datos agregados es una exigencia de este modelo y estos valores exactos. Una variación muestral puede llevarla a cero. No se asigna a una fracción estimada de células reparadas.

Se ha comparado la fórmula con 158 problemas de programación lineal sobre mallas que incluyen los puntos de soporte relevantes y una intensidad grande. Ocho usan promedios experimentales en ambos sentidos y 150 son simulaciones. El error máximo es 4,8 × 10⁻⁷. Se verifican también distribuciones sintéticas con soporte heterogéneo y los dos ejemplos de intensidades positivas.

## Tercera pregunta · ¿qué ocurre si solo suponemos que se retienen eventos?

Si a partir del registro de mayor frecuencia se obtuviera el menor conservando cada evento con probabilidad independiente p, igual para toda célula, la probabilidad de conservar al menos uno de j eventos es 1 − (1 − p) elevado a j, con la potencia aplicada únicamente al segundo término. Para j ≥ 1 va desde p hasta 1. Es cóncava, por lo que el límite superior medio condicionado a que haya algún evento se obtiene interpolando entre los enteros vecinos del recuento medio condicionado. Así se obtienen las columnas `lim_reten` y `max_reten` para la proporción con alguna detección en la ventana de menor tasa. En los promedios de grupo el contraste de la doble intervención sí entra en estos límites. En las comparaciones de ratones individuales hay al menos una excepción a este modelo en cualquier enlace de las hojas.

Las proyecciones a duraciones distintas en `ca_duracion.tsv` suponen que la intensidad media es estable dentro de cada neurona durante todo el intervalo hipotético. En los cerebros puede haber ráfagas, cambios de estado o alteraciones del umbral de detección. La prueba decisiva para esta interpretación es contar con series temporales reales de las mismas células, las duraciones efectivas por campo y el brazo enfermo seguido sin tratar. No se deduce un tiempo de registro óptimo para una persona.
