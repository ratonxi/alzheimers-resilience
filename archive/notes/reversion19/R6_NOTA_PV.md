[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# VGF y la diferencia entre formar contactos y regular una neurona

**20 de diciembre de 2026 · Reanálisis exploratorio de datos públicos**

La pregunta para el alzhéimer es si una neurona que aún conserva su identidad puede recuperar una respuesta útil. En las interneuronas de parvalbúmina (Pvalb o PV) hay una distinción importante. El número de contactos que recibe una célula puede cambiar sin que se haya demostrado la misma respuesta eléctrica.

[Selten y colaboradores, Nature 2025](https://www.nature.com/articles/s41586-025-08933-z) ya demostraron en corteza de ratón que aumentar VGF favorecía la formación o conservación de contactos entre PV. No detectaron un aumento estadísticamente claro de las corrientes espontáneas correspondientes y plantearon que la función requería otros factores dependientes de la actividad. El trabajo no probaba un tratamiento contra el alzhéimer.

**Lo que he calculado aquí** es en qué dirección cambia la relación entre las frecuencias de las señales que llegan a esas células, incluso si se han perdido los enlaces entre los registros y los ratones. También he vuelto a contrastar los contactos con los controles de cada experimento y el perfil de actividad con datos humanos. No he encontrado un análisis publicado idéntico en las búsquedas realizadas, lo cual no garantiza prioridad científica.

## 1. Dos cambios con direcciones distintas

Se mide la frecuencia con que una interneurona recibe pequeños eventos excitadores (E) e inhibidores (I). Para cada célula se toma log(frecuencia E) menos log(frecuencia I). Se promedian los valores dentro de cada ratón y después entre ratones. La diferencia entre grupos vuelve a expresarse como porcentaje mediante la exponencial. Una bajada significa que los sucesos inhibidores ganan peso relativo. La medida se refiere a **las entradas en una PV**. No indica cuánto inhibe la PV a sus vecinas ni si el cerebro está hiperactivo.

| Experimento en corteza somatosensorial del ratón | Registros por grupo | Cerebros por grupo | Cambio del cociente de frecuencias frente a su propio control |
|---|---:|---:|---:|
| Aumentar la actividad de las PV, figura 1 | 13 y 18 | 5 y 8 | −50,4 % |
| Reducir la actividad, datos ampliados 2 | 15 y 16 | 7 y 7 | +26,3 % |
| Control del sistema de activación, datos ampliados 1 | 9 y 10 | 3 y 3 | −18,5 % |
| Aumentar VGF, datos ampliados 9 | 9 y 7 | 4 y 4 | +27,0 % a +117,4 % |

**Supuesto para la tabla.** Cada cerebro aportó registros en un solo día y cada uno contribuyó con alguna de las células analizadas. Los números de cerebros proceden de la [tabla suplementaria 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC12222018.1/41586_2025_8933_MOESM1_ESM.pdf). Las fechas proceden de los nombres de los ficheros de registro. Se asume que las filas de medidas excitadoras e inhibidoras mantienen su correspondencia. Los autores indican que se registraron en las mismas células. Los nombres de los archivos eléctricos no contienen un vínculo inequívoco al animal.

En los tres primeros experimentos, bajo ese supuesto, hay tantas fechas distintas como cerebros en cada grupo. En el último hay dos fechas para el control y tres para VGF. Las filas del control se pueden agrupar de 136 formas, las de VGF de seis. En **816 de 816 combinaciones** el cociente de frecuencias aumenta al elevar VGF. Estas combinaciones posibles no son repeticiones independientes. Los intervalos de la tabla son extremos de las estimaciones puntuales, no intervalos de confianza.

### Un control más exigente

He repetido el cálculo con un lector independiente que extrae directamente el XML de los archivos de Excel. He permitido cualquier emparejamiento de las filas dentro de cada fecha, manteniendo el mismo número de registros excitadores e inhibidores por animal. El rango pasa a **+3,72 % a +202,96 %** para VGF. Al ignorar también las fechas, el logaritmo cambia entre −0,083 y +0,958, de modo que ya puede invertirse. Una parte relevante de la conclusión depende de la información de registro.

El resultado se puede verificar sin elegir un emparejamiento. Para una fecha dada, si un animal aporta k células y el grupo tiene B cerebros, cada uno de sus registros pesa 1/(B × k). Para minimizar la media conjunta se asignan las frecuencias excitadoras más bajas a los pesos altos y las inhibidoras más altas a esos mismos pesos. Se invierte el orden para maximizarla. Se enumeran las particiones del número de registros en cada fecha y se conservan las que suman los cerebros documentados. Se comprobó el resultado de la ordenación enumerando todas las permutaciones de las filas en cada fecha.

### Incertidumbre experimental

En las 816 asignaciones según filas, la comparación de VGF con su control da p bilateral entre 0,0085 y 0,519. La diferencia entre esa respuesta y la del experimento de activación, descontando el control de cada uno, da p de Welch entre 0,00018 y 0,04551 antes de corrección. La menos favorable tras Holm de tres llega a 0,137. Las fechas y preparaciones difieren y los dos experimentos se realizaron en años distintos. **La dirección de los números bajo esos supuestos es más estable que la conclusión estadística.** Una coincidencia de fecha no demuestra que los registros procedan de un mismo animal.

Separar los componentes es importante. El cociente entre las corrientes por segundo también incluye la carga eléctrica media por evento. En logaritmos, el cambio de ese cociente es la suma del cambio de frecuencia y el de carga. Para VGF, esta segunda parte admite ambos signos y el cociente de corrientes también. Las hojas denominan E/I a la fracción E/(E+I). El texto del método describe E/I. Hemos calculado ambas formas y el logaritmo del cociente. No hay una demostración de que VGF empeore la inhibición, ni de que baste para recuperarla.

## 2. Qué resiste en las imágenes de sinapsis

En la figura 4f, la densidad de contactos marcados en células con VGF es un 36,94 % mayor que en sus vecinas. En la condición de control la media es −10,08 %. La diferencia entre los cambios es **47,02 puntos porcentuales**, intervalo de Welch del 95 % de 21,50 a 72,54. En los datos originales del control aparecen cinco filas con cuatro etiquetas distintas. Podría tratarse de una errata de identificación. Al promediar las dos etiquetas iguales o retirar cualquiera de las dos filas, la diferencia se mantiene de 47,32 a 52,55 puntos.

La figura 4c pregunta qué ocurre al reducir VGF o SCG2 durante el aumento de actividad. La densidad relativa sube un 24,46 % en el control, un 12,35 % con menos SCG2 y cambia −1,88 % con menos VGF. **Hay una discrepancia documental.** En la tabla estadística complementaria, SCG2 figura con −12,4 %. Los cocientes de las nueve parejas de la figura 4c, la columna de porcentajes y la hoja ED8f concuerdan en el signo positivo. La diferencia entre el cambio de SCG2 y el del control sí es negativa. El texto general del artículo habla de atenuación.

| Prueba | Menos SCG2 | Menos VGF |
|---|---:|---:|
| p de una muestra frente al cambio medio del control tratado como valor fijo | 0,0491 | 0,00309 |
| p de Welch considerando la variabilidad de ambos grupos activados | 0,161 | 0,00831 |
| p de la diferencia de diferencias, incluyendo ambos grupos con vehículo | 0,159 | 0,124 |
| Última comparación tras Holm de dos | 0,249 | 0,249 |

Los primeros valores reproducen el redondeo del pie de la figura 4c. La incertidumbre del grupo de referencia modifica especialmente la lectura de SCG2. Respecto a VGF se mantiene evidencia para una diferencia estructural entre grupos activados. El contraste con vehículo es menos preciso. Los intervalos y las omisiones por ratón están en `r6_pv_interaccion.tsv`.

## 3. Qué observamos en el alzhéimer humano

El [conjunto GSE223038](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE223038) mide ARN unido a ribosomas en PV de ratón. Del cuadro de 51 genes del estudio seleccioné los que aumentaban, retiré Vgf y Scg2 y exigí cobertura en Pvalb humanas. Quedaron 14 símbolos de referencia. Se trata de correspondencias de nombres y una equivalencia de [FAM150B con ALKAL2](https://www.ncbi.nlm.nih.gov/gene/285016). La coincidencia del símbolo no demuestra equivalencia funcional entre especies. En la comparación del signo de los cambios publicados con el de la diferencia de TPM medios coinciden 50 de 51. La discrepancia afecta a Psmc3ip, fuera del panel principal. Una prueba independiente de Welch sobre recuentos transformados con cuatro muestras por grupo no encuentra genes con q < 0,05. Esa prueba y el modelo de recuentos del artículo son métodos distintos.

En [GSE263468](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE263468), con 44 donantes de Pvalb, la media de los 14 genes tiene correlación parcial de −0,119 con el estadio de Braak en los recuentos totales y −0,136 en la capa procesada. En 9.999 conjuntos de genes comparables son habituales asociaciones de esa magnitud. En [Seattle](https://brain-map.org/consortia/sea-ad/our-data), ninguno de cuatro contrastes por región frente a la carga local de tau pasa la corrección predefinida.

En otras cuatro series humanas, la señal de VGF respecto al promedio de ese panel baja en Pvalb y Sst. Se emplean 13 o 14 genes según cobertura. Este contraste es exploratorio. También baja VGF respecto a SCG2 en neuronas excitadoras de las capas 2 y 3. Es prematuro atribuir una caída de VGF al apagado completo de una clase neuronal. Una posible alteración de la capacidad de ajustar las entradas merece estudiarse por separado de la cantidad de contactos y del estado de activación. En humanos faltan mediciones de esas tres cosas en las mismas células antes y después.

## 4. Cómo comprobar el paquete

* Desde el directorio descomprimido, `python -S r6_pv_independiente.py --download` usa solo la biblioteca estándar para obtener los originales públicos de los estudios de ratón, verificar nueve huellas y rehacer los límites de las frecuencias. El modo sin `--download` verifica los ficheros ya descargados.
* `python r6_pv_repite.py --download` vuelve a calcular las once tablas de ratón y las compara con las distribuidas. Entorno de referencia con Python 3.12.9, NumPy 2.5.5, pandas 3.1.2, SciPy 1.18.1 y python-calamine 0.11.0. Las salidas quedan en `replica/`.
* `comparacion_humana/` contiene las tablas agregadas del contraste adicional con tejido humano y el código específico usado en el proyecto. Ese módulo requiere las matrices humanas y las demás dependencias del proyecto. El lector autónomo del ratón no reproduce la parte humana. Las notas de decisiones distinguen contrastes definidos antes del cálculo de comprobaciones motivadas por resultados ya vistos. Son registros locales, sin certificación externa.

Ninguna de estas cifras permite escoger medicación o estimar un beneficio individual.
