# Cuando el circuito acierta con la pista y se apaga al retirarla

**Resultado.** En 2.048 redes reservadas el estímulo evocó una asociación en nueve de cada diez consultas sin dar opciones. Pasados 128 ms sin estímulo, ninguna consulta produjo un pulso en los siete grupos puntuables. El apagado tiene una explicación matemática en la arquitectura. Los pesos aprendidos quedan intactos durante ambas lecturas. El silencio después de retirar la clave, por sí solo, es una mala prueba de olvido en este modelo.

Modelo sintético aparte de la simulación del equipo. Las unidades no se corresponden con neuronas de una persona. La competición y la recuperación se han programado. La prueba no mide el efecto de ningún tratamiento, la salud de un axón o la evolución clínica.

## Decisión fijada antes de leer la segunda tanda

[Plan](R8_GPU_OCHO.md) · [Código congelado](r8_gpu.py) · [Selección](res/r8_gpu_seleccion.tsv) · [Huellas](res/r8_gpu_huellas.tsv)

Se expone cada red a 16 historias por separado. Cada historia asocia cuatro parejas de ocho grupos. Hay 128 consultas por red, 64 parejas evaluadas en ambos sentidos. Cada consulta comienza en el mismo estado inicial. En la fase de estudio, para cada par dirigido de unidades conectadas se guarda una covariación temporal de las activaciones, con decaimiento de 900 ms, centrada sobre la probabilidad media y con suelo cero. Tras los 1.024 ms de estudio se mantienen los pesos. Durante los 600 ms nominales de espera no hay pasos de integración, pérdida, interferencia ni aprendizaje. Es un supuesto favorable. La consulta tiene 192 ms y se descartan los siguientes 128 ms antes de acumular los pulsos de los 256 ms finales.

En 512 redes de exploración se elige una intensidad por método para maximizar el margen tardío, definido como acierto menos error único, tras descontar el margen de un diseño equilibrado emparejado. Los silencios y empates valen cero. El control comparte 16 pasos con cada una de seis alternativas posibles, la séptima siempre se activa en contrafase. La puntuación descontada puede superar uno si el control comete muchos errores y nunca equivale a una probabilidad. El control emparejado conserva estructura temporal, así que también se facilitan los recuentos sin descontar.

Se seleccionó 0,28 al indicar dos alternativas. Los otros cuatro procedimientos empataron a cero con la ausencia de ayuda. La regla de desempate eligió intensidad cero. El registro con la huella de la primera descarga y las cinco decisiones se imprimió antes de calcular las 2.048 redes reservadas. En ellas las cuatro modalidades con intensidad cero son idénticas. Solo la primera realmente compara dos intervenciones distintas. Es incorrecto deducir del empate que todas las intensidades de los demás métodos hayan fracasado en la reserva.

## Aciertos, elecciones incorrectas y consultas sin respuesta

Cada fila incluye 262.144 consultas y 131.072 parejas. Un doble exige aciertos en ambos sentidos en la misma historia. La unidad de incertidumbre es la red.

| Ventana y estudio | Apoyo | Aciertos | Errores | Empates con pulsos | Silencios | Dobles |
|---|---|---:|---:|---:|---:|---:|
| Durante, asociación | Ninguno | 238.313 | 20.364 | 3.421 | 46 | 108.802 |
| Durante, control | Ninguno | 40.077 | 198.468 | 21.785 | 1.814 | 3.909 |
| Durante, asociación | Dos opciones | 262.088 | 52 | 4 | 0 | 131.016 |
| Durante, control | Dos opciones | 131.292 | 129.606 | 1.246 | 0 | 38.686 |
| Tardía, asociación | Ninguno | 0 | 0 | 0 | 262.144 | 0 |
| Tardía, control | Ninguno | 0 | 0 | 0 | 262.144 | 0 |
| Tardía, asociación | Dos opciones | 8 | 0 | 0 | 262.136 | 0 |
| Tardía, control | Dos opciones | 0 | 0 | 0 | 262.144 | 0 |

Los ocho aciertos tardíos proceden de una sola red. Las diez pruebas de signo de la ventana principal dan p ajustada de 1. La sensibilidad que mantiene una cola del 10 % del apoyo obtiene 275 aciertos y cero respuestas dobles. La ventaja cuando aún está presente la clave es descriptiva. El 99,98 % con opciones aprovecha que alguien conoce de antemano el conjunto de dos. Esto se aprecia en el control durante la pista, que pasa del 15,3 % al 50,1 %. Un lector que compara las proyecciones analógicas antes del umbral ya encuentra el objetivo en primer lugar en el 99,22 % de consultas con asociación. No se debe equiparar esa información ideal a responder espontáneamente.

Quitando la entrada que pregunta pero indicando dos opciones se registran 130.272 aciertos y otros tantos errores. Con la entrada y pesos promediados entre las 16 historias, indicando dos opciones, se cuentan 129.960 de cada clase. La modalidad experimental que selecciona dos grupos por su señal interna consulta la proyección **antes** de apagar la entrada en el control `no_query`. Conserva información de la pregunta por esa vía indirecta. Su control de la primera tanda no se puede interpretar como ausencia completa de información. En la reserva tuvo intensidad cero.

[Todos los recuentos](res/r8_gpu_resumen.tsv) · [Contrastes primarios](res/r8_gpu_contrastes.tsv) · [Otros desenlaces](res/r8_gpu_desglose.tsv) · [Información de entrada](res/r8_gpu_senales.tsv)

## Por qué acabará apagándose si se retiran las entradas

Se obtiene la siguiente cota leyendo las ecuaciones después de la simulación. Es una propiedad del sistema sin ruido ni ayuda residual, independiente del aprendizaje.

1. Cada 16 ms, la tasa de un grupo `r` se suaviza con su valor previo al 45 % y con la media de la salida de sus unidades al 55 %. Las salidas son `clip(5·(v − θ), 0, 0,92)`, con umbrales θ iguales o mayores que 0,08. Así, todas las tasas están entre 0 y 0,92.
2. Una vez retirada la clave, la entrada recurrente es `0,36·r − 0,90·media(r)`. La media incluye al propio grupo y las ocho tasas son no negativas. En consecuencia la entrada es como máximo `(0,36 − 0,90/8)·r = 0,2475·r`. Cada potencial `v` promedia su valor previo con esa entrada, con pesos 0,65 y 0,35.
3. Sea `R` el límite superior de la tasa de ese grupo cuando el número de pasos crece. El promedio exponencial impone `limsup v ≤ 0,2475·R`. Aplicando la misma propiedad al segundo promedio, `R ≤ max(0, 5·(0,2475·R − 0,08))`. Si R fuese positivo, exigiría `R ≥ 0,40/0,2375 ≈ 1,684`, incompatible con el techo de 0,92. Por tanto las tasas tienden a cero. No basta con aumentar la intensidad de la primera pista para alterar ese límite.
4. Este argumento admite oscilaciones y transitorios. No fija cuándo cesan los pulsos. El ruido gaussiano de la simulación puede generar pulsos aislados y la cola de apoyo añade otra entrada. Los recuentos en una ventana finita proceden de las ejecuciones, no de la cota.

Las pruebas que faltan para separar mecanismos deben volver a consultar la red, exigir que distinga dos historias opuestas y contabilizar qué respuestas inventa al no haber pregunta. Sostener cualquier actividad indefinidamente tampoco equivaldría a conservar el recuerdo correcto.

## Comprobaciones

* El verificador independiente empaqueta cada tren de 64 pasos en un entero y cuenta los bits comunes, reconstruye las respuestas desde los solapamientos, comprueba los centros temporales y compara las distribuciones de todos los grupos condicionadas por la pareja interrogada. Superaron las comprobaciones 81.920 exposiciones, 655.360 trenes y 4.587.520 pares dirigidos. [Entradas](res/r8_gpu_entradas.tsv)
* En seis circuitos con 21 condiciones intercambié físicamente los ocho índices y sus parámetros, probabilidades, estímulos y números aleatorios. Un segundo algoritmo de recuento en NumPy coincidió con los recuentos de PyTorch en los originales y las copias. Al permutar hubo un cambio de un pulso y un valor entero modificado de 9.072. La proyección se reprodujo exactamente. Hay sensibilidad al orden de las operaciones posteriores. [Permutaciones](res/r8_gpu_permutaciones.tsv)
* El cotejo inicial en CPU para 20 redes detectó cinco diferencias de una unidad entre 58.400 entradas enteras, todas en el conjunto exploratorio. No es una reproducción bit a bit. [Muestra CPU](res/r8_gpu_CPU.tsv)
* La T4 de Colab solo recibió el script sintético. Se verificaron las dos descargas por SHA-256, se cerró la instancia y se comprobó que la tasa activa era cero. No se realizó ninguna transferencia de grabaciones, moléculas del laboratorio ni información clínica. Entorno remoto con NumPy 2.4.6 y PyTorch 2.14.1+cu130.

[Verificador](r8_gpu_independiente.py) · [Análisis](r8_gpu_analisis.py) · [Repetición local](r8_gpu_local.py)


## Repetición local completa del mismo algoritmo

Se terminó de ejecutar el primer experimento en CPU con las mismas semillas de las 512 redes de selección y las 2.048 de prueba. En el ordenador local se usaron NumPy 2.5.5 y PyTorch 2.16.0+cpu. El dispositivo, las bibliotecas y la ejecución en lotes pueden producir pequeñas diferencias.

Al comparar los [4.986.880 valores enteros agregados](res/r8_gpu_completa.tsv) aparecen 154 diferencias. Todas afectan al periodo durante la consulta. En la selección hubo 89, cinco de ellas en las cuatro primeras columnas de clasificación. En las 2.048 redes de prueba hubo 65 diferencias, todas en los recuentos de pulsos. Coinciden la selección de condiciones y todos los totales guardados de aciertos, errores, empates, silencios y dobles decisiones de la parte reservada. En las dos ventanas después del estímulo no hubo diferencias en las dos tandas. Se comprueban los resúmenes guardados por red y condición. Dos decisiones individuales opuestas podrían compensarse y conservar el mismo total.
