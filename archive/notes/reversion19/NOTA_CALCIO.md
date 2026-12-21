[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Cuando un circuito recupera señal, ¿qué ha vuelto a funcionar?

**Reanálisis exploratorio, 20 de diciembre de 2026.** [Art. de Ellingford y colaboradores en Neuron](https://doi.org/10.1016/j.neuron.2026.02.027) · [Depósito original, único registro de la serie en la fecha de consulta](https://doi.org/10.5281/zenodo.18623500) · [Texto accesible en UCL](https://discovery.ucl.ac.uk/id/eprint/10223544/1/PIIS0896627326001327.pdf).

## La pista y su límite

Los autores ya informaron de que al reducir conjuntamente amiloide y tau en un modelo de ratón aumentó la actividad, disminuyó la proporción de células sin señal y mejoraron algunas medidas de conducta. También describieron la recuperación de la densidad de colocalizados GluN1 y Homer1 sin recuperación similar de la densidad de Homer1. En CA1 humana, con carga amiloide avanzada, detectaron una menor proporción de marcas de Shank2 con GluN1 cuando la patología de tau era más intensa.

**Nuestra pregunta adicional** es cuánto del cambio procede de que se observe actividad en más neuronas, y si hay indicios de compensación por sitio restante. Al hacer las cuentas, destaca el primer factor. La comprobación de densidades revela además un problema de coherencia que impide confirmar el mecanismo.

| Medida en modelo de ratón | Antes | Tras seis semanas | Aportación adicional del reanálisis |
|---|---:|---:|---|
| Transitorios de calcio por minuto y neurona registrada | 0,743 | 2,143 | Los cuatro animales aumentan |
| Fracción con al menos un transitorio en tres minutos | 24,0 % | 59,2 % | Aumenta en los cuatro |
| Componente de la subida logarítmica asociado a esa fracción | | | **82,1 %** en cualquier emparejamiento de tablas |

Son medias de cuatro ratones, sin ponderar por el número de células. La imagen es de la capa 2/3 de la corteza visual asociativa VISam bajo anestesia ligera. El antes incluye 903 células, el después 756. El registro no permite identificar qué neuronas concretas pasaron de una categoría a otra. Este resultado no es un porcentaje de neuronas recuperadas, de sinapsis restauradas ni de memoria.

## Cómo separar los componentes

Si todas las neuronas se observan durante el mismo intervalo, con idéntica ponderación para ambos cálculos, la tasa por neurona f es la fracción con detección a multiplicada por la tasa media r de las que tuvieron alguna detección. La identidad log f = log a + log r permite separar las contribuciones. Para las medias geométricas por animal, los factores respectivos son **3,272 = 2,647 × 1,236**, hasta el redondeo. La proporción de cambios logarítmicos es 0,821. La media del logaritmo de un cociente queda identificada incluso si las hojas de tasa y detección se emparejan en cualquier orden.

* Con las 24 correspondencias posibles y al dejar fuera uno de los cuatro animales, la contribución oscila entre 54,9 % y 164,8 %. Puede exceder el 100 % cuando el otro componente baja. Con la descomposición aditiva simétrica, sin quitar animales, el intervalo es 72,5–115,8 %. Con el orden de las tablas es 89,0 %. Ninguna conclusión depende de asumir un orden para dar la cifra logarítmica del 82,1 %.
* Usando el orden de las tablas, la diferencia entre las dos aportaciones logarítmicas tiene p = 0,130 según t y 0,25 al permutar signos. En las 24 correspondencias, esta última oscila entre 0,25 y 0,50. Con cuatro animales, la p bilateral mínima por signos es 0,125. La magnitud descriptiva es más informativa que afirmar una diferencia poblacional con este tamaño.
* En las figuras 1, 5 y S6 se repiten numéricamente las nueve parejas de valores de partida de la figura 1 dentro de los otros experimentos, con el redondeo utilizado. Se cuentan como solapamientos, sin asumir réplicas independientes.
* Se intentó reconstruir cada frecuencia a partir de un número entero de transitorios, una sola duración de tres minutos y los recuentos de células de las leyendas. A la precisión publicada, ese modelo simple no lo permite en varias hojas, incluidas las dos de la combinación. Con más holgura sí aparecen soluciones. Podrían intervenir promedios por campo o fuentes distintas de redondeo. Hasta aclararlo, r se interpreta como tasa condicional **implícita** bajo ponderaciones coincidentes.

## La ventana de observación cambia la interpretación

Una célula con actividad ocasional puede pasar tres minutos sin señal. Con un modelo de eventos de Poisson con tasas heterogéneas se puede hacer coincidir exactamente cada media y la fracción de ceros sin poner a ninguna célula a tasa cero. También hay soluciones con tasas verdaderamente nulas. No se puede deducir cuántas estaban desconectadas.

Hay una prueba más restrictiva. Si todas las tasas aumentaran por el mismo factor de 2,883 y no cambiara la distribución de partida salvo ese factor, el máximo de detecciones modelado a partir del 24,0 % sería 54,7 %. Se observa 59,2 %. Esta brecha de 4,4 puntos desaparece en parte de las omisiones de un animal. El supuesto exige que las tasas, el muestreo, la duración, la mezcla de células y el modelo de recuento sean comparables. Al relajar el supuesto de Poisson, un modelo de retención independiente de eventos sí admite los dos promedios globales. **La brecha permite proponer una respuesta heterogénea, con incertidumbre.** Los detalles y los ensayos numéricos están en `VENTANA.md`.

## ¿Más que la suma de dos tratamientos?

El grupo de combinación mejora de forma más marcada. Las comparaciones directas de cambios de tasa y detección frente a cada monoterapia y frente a sanos tratados dan p bilaterales de 0,0286 a 0,0571 al enumerar los 70 repartos por contraste. Con Holm de seis, todas dan 0,171. El resultado depende del modelo. Con Welch pasan cuatro de seis y al ajustar por el nivel inicial con HC3 no pasa ninguna. La interpretación de las permutaciones requiere intercambiabilidad, especialmente dudosa entre genotipos.

En la escala original, las medias finales de tasa son 2,143 en combinación frente a 0,639 y 0,440 por separado. Sin una rama enferma seguida sin tratamiento, la interacción aditiva sería **2,143 − 0,639 − 0,440 + la media sin tratamiento**. Al ser esta última no negativa, el límite inferior puntual es +1,064. Su intervalo nominal aproximado de Welch al 95 % es −0,314 a +2,443. En la fracción activa la cota es +5,65 puntos, con intervalo −14,40 a +25,69. No se confirma sinergia. Además, una ley multiplicativa da otra predicción. Ningún cálculo reemplaza al brazo ausente.

## ¿Más señal de receptor por cada marca postsináptica?

La figura 7B cuantifica marcas de receptor GluN1 colocalizadas con Homer1 en corteza de ratón. S7L da la densidad total de Homer1. En el grupo de combinación, 5 animales, el cociente geométrico de las dos densidades es 0,543. En los 6 controles WT de esta comparación, 0,332. Son razones de densidades. El método de máscara no permite llamarlas porcentajes de contactos ocupados.

* **El contraste es +63,54 %**. Con cualquier enlace entre las dos hojas dentro de cada grupo, las medias aritméticas de los cocientes dan entre +59,51 y +66,34 %. Al retirar una observación, en los extremos del contraste geométrico sigue habiendo +50,89 a +77,12 %.
* Se enumeraron 120 × 720 = 86.400 correspondencias de las hojas y 462 asignaciones de grupo por correspondencia. La mayor p bilateral del contraste logarítmico es 0,01082. Con Holm para las dos preguntas elegidas tras ver los resúmenes de los datos, 0,02165. Si se incluyen las 21 comparaciones de esta tabla, 0,20563. El resultado está sujeto a selección exploratoria. En comparación con los enfermos sin tratar se estima +25,25 %, p máxima 0,103. La comparación con sanos por sí sola no acredita un efecto del tratamiento.
* En los **controles** de 7B y S7M coinciden exactamente, en el mismo orden, los seis valores de dos mediciones distintas. En el grupo **tratado** la media de colocalizados de 7B excede la de GluN1 total de S7M en un 9,52 %. Si los primeros fueran un subconjunto de los segundos en idénticos campos, áreas y umbrales, ninguno de los 120 emparejamientos posibles sería compatible. En todos quedarían al menos dos excepciones. Enmascarar antes de segmentar podría cambiar cuántas marcas se detectan. Hay que aclarar también unidades y versiones. No se atribuye una causa a los autores. S7M no entra en el +63,54 %, pero esta discordancia obliga a ser cautos con la interpretación.
* En **CA1 humana**, cuatro casos de tau severa frente a cinco de tau moderada, todos con Thal 5, la proporción de Shank2 con GluN1 es menor en el grupo severo. Si se multiplica por la densidad de Shank2 para aproximar una densidad absoluta, el efecto geométrico implícito es −38,09 %, p máxima 0,571 con 2.880 enlaces. El producto requiere que las ponderaciones coincidan. Las muestras humanas no recibieron la intervención. Es otra región, otra especie y otro marcador de referencia.

La [separación bioquímica de fracciones de corteza humana](https://doi.org/10.1002/alz.14125) ya ha mostrado menos GluN1 sináptica y más extrasináptica en alzhéimer. No basta medir GRIN1 total para determinar dónde están los receptores ni cómo funcionan.

## Qué cambió en la prueba de memoria

Los autores midieron inmovilidad al volver a un contexto condicionado y a otro neutro. Es una conducta de miedo condicionado con posibles influencias de movilidad y ansiedad. Se reproducen el ANOVA de raíz cuadrada de 6F y 6G y la razón de verosimilitudes con penalización de Jeffreys de 6H.

- Alguna respuesta en la condición aprendida, 9/9 tratados, 6/11 enfermos sin tratar, 9/9 sanos. Para el primer contraste la comparación publicada da p = 0,0225 tras Bonferroni de dos, el contraste exacto de Fisher da 0,0759 tras el mismo ajuste.
- El tiempo medio en inmovilidad es 29,0 % con combinación y 6,2 % sin tratar. Las medianas son 8,57 % y 1,37 %. Los tres valores más altos aportan el 88,4 % de la suma **en cada uno de los dos grupos enfermos**. En los sanos, media 18,3 %, mediana 21,0 % y aportación del 56,7 %. En la comparación de enfermos, las permutaciones de la media dan p = 0,0439 sobre la raíz cuadrada y 0,0726 sobre el porcentaje original. Por rangos, 0,0654.
- Para separar miedo general de respuesta al contexto, la diferencia de diferencias entre contextos y grupos es +20,54 puntos porcentuales en escala original. Su error estándar puede estar entre 10,30 y 14,41 puntos según cómo se enlacen las filas de ambos contextos. La p de Welch queda entre 0,0615 y 0,1921 como cotas conservadoras. En la escala de raíz y usando el orden de las tablas es 0,0315, con cotas 0,0113 y 0,2587 si ese enlace se desconoce.
- Las medidas de actividad y las de conducta no están vinculadas por animal. No se puede atribuir a los animales con mayor actividad observada la mayor recuperación de conducta. La tarea de aprendizaje se realizó tras la intervención. No se prueba que reaparezca un recuerdo formado y perdido antes de tratar.

## Cómo verificar

Probado con Python 3.12, NumPy, pandas y SciPy. Las tablas de salida son agregadas. Los datos originales se obtienen directamente del repositorio de los autores, revisando su SHA-256. Para ejecutar sin conexión, usar los seis ficheros de Prism de las figuras 1, 5, S6, 6, 7 y S7 en `datos`, llamados por ejemplo `18623500__Figure_5.prism`, y omitir `--download`. El archivo opcional `18623500__AnalyseShockBehaviour.txt` sirve solo para cotejar los datos del contexto. Nunca se ejecuta.

```text
python auditar_calcio.py datos --download --out salida
python calcio_aditivo.py datos --out salida
python calcio_ventana.py datos --out salida
python auditar_glun.py datos --download --out salida
python auditar_contexto.py datos --download --out salida
python -I -S calcio_control.py datos --out salida/ca_segunda.json
```

El último programa hace una segunda lectura independiente de los archivos CSV internos y comprueba los resultados centrales solo con la biblioteca estándar de Python. El resto de los verificadores comparten un lector. Se probaron en un directorio aislado y se cotejaron las 23 tablas. La comparación de etiquetas por enumeración supone intercambiabilidad bajo la hipótesis nula. El barrido de enlaces explora lo que se puede deducir sin conocer el orden. No convierte cada enlace en un experimento.

En las tablas de calcio A_T indica la doble intervención en el modelo, T la dirigida al transgén de tau, A la dirigida a BACE y WT_AT los sanos con doble intervención. En las de receptores, sano identifica el grupo WT y doble el grupo tratado del modelo. Los experimentos de intervención se limitan a un modelo transgénico. Los mecanismos de reducción del transgén y de BACE no constituyen una propuesta de medicación para personas. Las diferencias de valores en la autopsia humana no justifican subir ni bajar la señal NMDA.
