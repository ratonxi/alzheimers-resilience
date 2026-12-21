[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# ¿Qué se puede probar sobre dos proteínas cuando solo se publican sus regresiones individuales?

**Auditoría de dos tablas y una aplicación a la trayectoria cognitiva. 20 de diciembre de 2026.**

Los [autores de este estudio de seguimiento](https://pmc.ncbi.nlm.nih.gov/articles/PMC6453881/) publicaron las asociaciones de cada proteína de autopsia con la trayectoria cognitiva medida en vida, antes y después de ajustar por placas y ovillos. Analizaron dos grupos, Banner y Baltimore Longitudinal Study of Aging (BLSA). Esta nota aporta una comprobación del recuento en BLSA y un modo de acotar lo que estas tablas permiten decir de una diferencia entre dos señales. El método usa propiedades elementales de regresión lineal. La prioridad de este uso concreto queda abierta.

## Qué habría que verificar en el suplemento

En la hoja 2 de los [datos suplementarios 2](https://pmc-oa-opendata.s3.amazonaws.com/PMC6453881.1/41467_2019_9613_MOESM4_ESM.xlsx) y la hoja 2 de los [datos suplementarios 5](https://pmc-oa-opendata.s3.amazonaws.com/PMC6453881.1/41467_2019_9613_MOESM7_ESM.xlsx) hay 3.933 proteínas de BLSA. Se enlazan por el identificador completo de proteína, nunca por posición en la tabla. Cambia N en 1.437 filas. En 296 la primera tabla indica 39 y la segunda una cifra inferior. Ocurre lo contrario en 295 filas. La discrepancia máxima es 20 personas. Hay 750 filas de la segunda tabla con menos de 36 observaciones, cifra a conciliar con la referencia a una cobertura del 90 % en el artículo.

Con una regresión ordinaria de la pendiente cognitiva sobre la abundancia log2 normalizada y un intercepto, la p bilateral se obtiene como dos veces la cola superior de una t de N−2 grados de libertad evaluada en |β/SE|. Al añadir dos covariables de lesión se usan N−4. Los otros ajustes se aplicaron antes según los métodos publicados.

| Cifras que se quieren reproducir | Columna N usada | Filas con error absoluto en p superior a 0,00001 |
|---|---|---:|
| BLSA, datos 2, sin ajuste de lesiones | Datos 2 | 1.415 |
| BLSA, datos 2, sin ajuste de lesiones | Datos 5 | 0 |
| BLSA, datos 5, con ajuste de lesiones | Datos 5 | 0 |
| Banner, ambos modelos | Su propia columna | 0 |

Al examinar cada N entero de 5 a 39 con las dos regresiones y tolerar el redondeo de β, SE y p, **las 3.933 proteínas tienen una única N simultáneamente compatible y coincide con la de los datos 5**. En Banner se admite 104 en los 3.710 registros. Es único en 3.709. Se admiten tres cifras significativas por debajo de 0,001, un error de 10⁻¹⁰ por el máximo entre 1 y el valor absoluto para los demás valores y un margen numérico adicional de 10⁻¹³ en p. Se contrastó comprobando intervalos de p y, por separado, invirtiendo el cuantil de t. La discrepancia aparece también en 809 de las 2.752 filas de BLSA con proteína compartida por nombre con Banner.

**Consecuencia limitada.** En la primera tabla, al recalcular la p con su propia N, solo FYCO1|Q9BQS8-3 cambia de lado del umbral nominal de 0,05. Está en la fila 774 con N = 26 y p = 0,049316. La fila 743 de la otra tabla indica 33, cifra que reproduce la p del primer modelo usando β y SE del primero. El problema afecta sobre todo a qué registros se pueden tratar como completos y a los análisis que usen N. Las p publicadas se reproducen con los recuentos de la segunda tabla. No se ha establecido el origen de la diferencia ni se ha revisado el registro privado de participantes. No se atribuye un error a las conclusiones de los autores.

## De una tabla de coeficientes a un límite verificable

Hay una pregunta que sigue teniendo respuesta sin la covarianza entre proteínas. Si ambas se midieron en la misma muestra completa, **¿qué asociación mínima con la trayectoria conservaría su diferencia incluso con la covarianza que menos la favorezca?**

Se requiere una regresión ordinaria, errores típicos convencionales, las mismas personas, las mismas covariables, la misma respuesta y una escala compatible de predictores. Se emplean las filas con N igual al total de cada cohorte según la segunda tabla, señalando que solo los autores pueden confirmar todos esos supuestos. El predictor es la variable log2 procesada publicada. Su diferencia representa un log cociente en esa escala de trabajo. No es una razón de concentraciones absolutas. No se trasladan estas ecuaciones a errores robustos, muestras disjuntas, modelos mixtos de segunda etapa o correlaciones robustas.

Se quita de la respuesta y de cada proteína la proyección sobre las covariables comunes, incluido el intercepto. Llamamos y a la respuesta residual, con longitud fijada a 1 al reescalar todas las variables por la misma constante. Para cada proteína x, β es el coeficiente al predecir y y e su error estándar convencional con ν grados de libertad. Por la identidad del error estándar se obtiene

```text
v = ||x||² = 1 / (β² + ν e²)
c = x · y = β v
d = e v
x = c y + u                    donde u · y = 0 y ||u|| = √ν d
```

Al cambiar el predictor a x₁−x₂ y mantener la misma respuesta y covariables, la proyección es c₁−c₂. Como la longitud de u₁−u₂ no puede exceder la suma de las longitudes, se deduce

```text
signo del coeficiente = signo de (c₁−c₂)
|t| ≥ |c₁−c₂| / (d₁+d₂) = t mínimo
|r parcial| ≥ t mínimo / √(ν + t mínimo²)
```

La igualdad es posible cuando los residuos ortogonales a la respuesta son opuestos y colineales. Para una combinación fija de varias proteínas se usa la proyección de la suma ponderada y la suma de las longitudes con los valores absolutos de los pesos. Los intervalos de redondeo se propagan hacia fuera antes de calcular las cotas. Si el signo pudiera cambiar se asigna cero al límite de magnitud. La prueba conservadora mantiene los supuestos de la t convencional y del modelo publicado. Es un límite algebraico muestral, no un intervalo de confianza ni una predicción de respuesta a terapia.

## Qué pasó al aplicarlo

Se fijaron los componentes de siete pares candidatos tras estudiar dos series espaciales y antes de comparar sus cocientes con las trayectorias por este procedimiento. Muchas señales individuales ya se conocían. Los resultados son exploratorios. Se exige que la dirección coincida en las dos cohortes. Se presenta la mayor de las dos p para exigir evidencia por separado y otra combinación de los dos estudios con Z de Stouffer, ponderando por raíz de ν. La segunda asume independencia de cohortes y contrasta el nulo conjunto de ausencia de efecto. Una combinación pequeña puede estar impulsada por una sola cohorte.

| Cociente, modelo con lesiones | r mínimo en Banner | r mínimo en BLSA | Mayor p conservadora | p combinada con Holm en siete |
|---|---:|---:|---:|---:|
| NDUFS8/GRHPR | 0,091 | 0,335 | 0,365 | 0,350 |
| NDUFS8/HNRNPR | 0,119 | 0,390 | 0,232 | 0,149 |
| NDUFS8/ACOT9 | 0,068 | 0,116 | 0,498 | 1 |
| NDUFS8/NDUFS4 | 0,022 | 0,002 | 0,991 | 1 |
| PRKCG/PDCD6 | 0,114 | 0,208 | 0,254 | 0,430 |
| PRKCG/S100B | 0,237 | 0,252 | 0,133 | 0,032 |
| TMEM163/STMN2 | Sin par | Sin par | 1 imputada | 1 imputada |

Una correlación positiva indica mayor señal relativa con una trayectoria cognitiva más estable. Se midió tejido al fallecer. La unidad de análisis es la persona. Aun en PRKCG/S100B es plausible que cambie la mezcla de neuronas y glía. No queda demostrada una causa, un mecanismo reversible o un valor diagnóstico. Las familias adicionales de pruebas y la selección anterior de proteínas impiden tratar el ajuste local como confirmación de toda la búsqueda.

También se calcularon cotas sobre la fracción residual s de la suma de cuadrados de la trayectoria al incluir placas y ovillos. Si los modelos son anidados, con la misma proteína normalizada antes de ambos ajustes, v₀ y c₀ corresponden al ajuste básico y v₁ y c₁ al segundo. Cauchy–Schwarz en el espacio de las lesiones centradas obliga a que

```text
0 ≤ s ≤ 1
s v₁ ≤ v₀
(c₀ − s c₁)² ≤ (1 − s) (v₀ − s v₁)
```

La intersección permite s como máximo 0,61825 en Banner y 0,90158 en BLSA. El ajuste por las dos covariables tendría que explicar por lo menos el 38,17 % y el 9,84 % de la variabilidad muestral de las trayectorias de cada grupo respectivamente. Es un límite inferior, que permite valores mayores. No permite concluir que los grupos sean diferentes ni estimar cuánto daño es reversible.

## Cómo repetir los cálculos

Con Python 3.10 o posterior, `numpy`, `scipy` y `openpyxl`, desde la carpeta descomprimida se ejecuta

```text
python auditar_blsa.py fuentes --download --salida conteos_locales.tsv
python auditar_razones.py fuentes --salida razones_locales.tsv
python razon_prueba.py
```

El primer programa solo descarga los dos libros públicos y verifica sus huellas. Se puede omitir `--download` si ya se tienen en `fuentes`. El segundo conserva los candidatos, un grupo secundario de ocho referencias y los dos modelos. `GRIA2_canon` usa P42262 y `GRIA2` en la tabla auxiliar usa P42262-2. `modelo` usa el número de la tabla suplementaria. `t` es el límite con los valores centrales y `t_con_redondeo` el más conservador. Las p de cada par se repiten en las filas de sus dos cohortes. Cuando solo existe una cohorte se presenta esa fila y se asigna 1 al par conjunto. En ausencia total el campo de serie indica NA. Los archivos `conteos.tsv` y `razones.tsv` son las salidas de referencia. El tercer programa contrasta la formulación con 140.199 diferencias simuladas, incluyendo configuraciones de igualdad. En el proyecto ampliado se comprobaron también 159.200 comparaciones en matrices de otros ocho tejidos. Ninguna vulneró el límite.
