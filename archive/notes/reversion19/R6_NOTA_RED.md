[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Cuando el ganador se conserva y el test da cero

**Auditoría del circuito de la Ronda 6 · 20 de diciembre de 2026**

Al quitar el refuerzo programado de las conexiones que forman los patrones, el criterio del simulador cae de 249 aciertos a cero. En las mismas 256 redes, el patrón estimulado sigue ganando a los otros siete las 256 veces. Al cambiar únicamente la escala de la lectura de salida, se recuperan 250 aciertos y aparecen 27 falsas alarmas. No ha cambiado el disparo de ninguna neurona entre estas dos últimas lecturas.

**Consecuencia práctica.** En esta tarea hay que medir por separado quién gana, si el ganador supera una intensidad mínima, si la red confunde pistas ambiguas y cuánto tiempo permanece la información. Los datos no permiten localizar un umbral biológico del 35 % ni asignar un tratamiento a una persona.

## Qué medimos

El programa crea ocho patrones en 400 neuronas excitadoras, con 100 interneuronas Sst y 100 Pvalb. Reciben corriente 20 excitadoras durante 250 ms, después de 150 ms de reposo. Se observan 400 ms adicionales. Una pista parcial activa 16 integrantes del mismo patrón y otras cuatro células. El señuelo activa ocho de cada uno de otros dos patrones y cuatro fuera de ellos. El código excluye las células directamente estimuladas del promedio de cada patrón. Las dos tareas tienen reglas distintas.

* Un acierto exige que la tasa del grupo esperado alcance 10 Hz, supere 1,35 veces la del competidor más fuerte y exceda en más de 4 Hz el promedio de toda la población excitadora.
* Se contabiliza una falsa alarma si cualquier grupo alcanza 10 Hz o el fondo llega a 12 Hz, incluso si hay dos grupos igual de activos.
* El aprobado requiere una discriminación d′ de al menos 2 y un máximo del 15 % de falsas alarmas. Para la d′ se resta el cuantil normal de la tasa de alarmas al de aciertos, con corrección de 0,5 en los recuentos y 1 en el denominador.

La tabla original tiene 496 filas por semilla, incluidas 16 de referencia y 480 combinaciones de red y parámetros. Solo utiliza 16 arquitecturas. Hay cinco niveles de eliminación, 0, 10, 18,3, 35 y 50 %. Con 100 Sst, el 18,3 % implica retirar 18. No se midió atrofia del temporal inferior en el modelo. Las etiquetas de las intervenciones nombran grupos de parámetros. No se ha estimado la respuesta a ningún medicamento.

## Qué se mantiene al repetir la simulación

Se replicaron 160 de 160 decisiones binarias de cinco condiciones con el ruido original. Al comparar intervenciones se utilizó el mismo ruido entre configuraciones. Se reservaron 16 redes para elegir reglas y 256 arquitecturas nuevas para evaluarlas. El código de la Ronda 6 define el azar de cada lote de 16. Los intervalos binomiales suponen réplicas independientes en la simulación. No cuantifican incertidumbre sobre un cerebro humano.

| Pérdida impuesta | Configuración | Corte | Aciertos / 256 | Alarmas / 256 | d′ | Veredicto del programa |
|---:|---|---:|---:|---:|---:|---|
| 35 % | Doble | 10 | 256 | 95 | 3,21 | Falla |
| 35 % | Doble | 11 | 254 | 41 | 3,33 | Falla |
| 35 % | Doble | 12 | 253 | 13 | 3,83 | Pasa |
| 35 % | Triple | 10 | 249 | 2 | 4,23 | Pasa |
| 50 % | Doble | 10 | 256 | 179 | 2,37 | Falla |
| 50 % | Doble | 13,244¹ | 256 | 29 | 4,09 | Pasa |
| 50 % | Triple | 10 | 255 | 19 | 3,96 | Pasa |

¹ Aprendido solo en las 16 primeras redes. La tasa de 29/256 tiene un intervalo exacto bilateral de 7,7 a 15,9 %. En las primeras 16 redes originales bastaba 11 Hz al 35 %. En la serie nueva 41 alarmas exceden el máximo de 38. El criterio de 12 se fijó también antes de leer la serie nueva. El corte específico aprendido al 35 % fue 11,131 Hz y da 39 alarmas. Ninguna regla de lectura se propone como modelo de diagnóstico.

## Lo que aporta cada parámetro al 35 %

| Qué se modifica | Aciertos | Alarmas |
|---|---:|---:|
| Base de la simulación | 102 | 3 |
| Solo retirar el estado supuesto de Sst inactiva | 3 | 0 |
| Solo reforzar las conexiones que codifican los patrones | 256 | 255 |
| Doble | 256 | 95 |
| Triple | 249 | 2 |
| Triple sin retirar el estado de Sst inactiva | 256 | 81 |
| Triple sin cambiar el parámetro de recuperación energética | 256 | 108 |
| Triple sin cambiar el refuerzo de los patrones | 0 | 0 |

El parámetro llamado AMPA de los patrones multiplica tanto la contribución AMPA como la NMDA en las conexiones que el algoritmo ya ha asignado a los ocho patrones. Pasa de 0,70 a 1,05, un aumento del 50 %. La fracción supuestamente inactiva modifica a la vez la entrada, la salida y la corriente de las Sst. El parámetro energético cambia una corriente, su suelo y su evolución. La diferencia entre «doble» y «triple» es el parámetro de liberación excitadora de 0,38 a 0,32. Los resultados no identifican receptores ni una intervención que pueda realizar tales cambios en tejido humano.

Entre 20 configuraciones, tres superan el criterio de la ventana original. Con una ganancia de salida común elegida en 16 redes lo superan 11, y con una ganancia específica para cada configuración, 16. En la base, la ganancia 1,327 da 243 aciertos y 38 alarmas, justo dentro del límite. El intervalo de la fracción de alarmas va del 10,7 al 19,8 %. Se trata de un análisis exploratorio posterior a la inspección de las tasas. En los 400 ms posteriores a la retirada del estímulo ninguna de las 20 pasa con estas reglas. Esto incluye configuraciones en las que hay información útil sobre la identidad de la pista.

## Qué se recuerda después de retirar la pista

El marcador original empieza cuando aún quedan 150 ms de estímulo. Para descartar que el método conozca el objetivo por la manera de excluir las células estimuladas, se generaron **128 arquitecturas adicionales**. Cada red recibe dos objetivos diferentes elegidos al azar, una prueba por objetivo, con el mismo ruido. Se evalúan 19 células privadas de cada patrón que nunca reciben directamente ninguna pista. El éxito de una red en esta tabla exige que en las dos pruebas gane el patrón correspondiente, entre ocho posibles y sin empates.

| Configuración | Antes | De 0 a 200 ms después | De 200 a 400 ms después | De 0 a 400 ms después |
|---|---:|---:|---:|---:|
| Referencia sin eliminación | 0 | 128 | 14 | 127 |
| Base, 35 % | 0 | 128 | 74 | 127 |
| Solo cambio Sst, 35 % | 0 | 128 | 12 | 126 |
| Doble, 35 % | 0 | 128 | 69 | 128 |
| Triple, 35 % | 0 | 128 | 5 | 127 |

La columna inicial es compatible con una respuesta persistente breve. La baja retención tardía en la referencia indica que esta tarea no está calibrada como prueba de memoria sana. En el régimen doble, en la ventana tardía, el máximo del patrón ante la pista concentrada es menor que ante el señuelo repartido. La AUC de ordenación en el sentido esperado es 0,018. Un valor próximo a cero indica una inversión, y un valor próximo a 0,5 ausencia de separación por ese estadístico. En una segunda lectura se normalizó por actividad total de las ocho poblaciones. La fracción del ganador ordena las pistas con AUC entre 0,994 y 0,999 en los primeros 200 ms tras retirarlas. Antes de presentar las pistas, la AUC es 0,5 en todas las condiciones. La separación temprana ya existía en la base.

## Error numérico y qué conclusiones sobreviven

La adaptación se actualiza con el voltaje al final del paso antes de restablecerlo en un disparo. En el paso original de 0,5 ms, la exponencial produce valores intermedios que sobrepasan mucho el pico. Frente a limitar ese valor al pico en la actualización de la adaptación, la contribución extra media por disparo en la condición triple es de 14,88 pA en excitadoras y 13,90 en Sst vivas, además de incrementos fijos de 18 y 12 pA. Con pasos de 0,125 ms cae a 1,10 y 1,02 pA. Ese término transitorio y la corriente constante supuesta para la Sst tienen funciones distintas.

Manteniendo la corriente de ruido constante dentro de cada intervalo original de 0,5 ms, en 64 redes, al reducir el paso a 0,125 ms los aciertos de referencia pasan de 52 a 36. Los del régimen triple pasan de 64 a 59, con 1 y 2 alarmas. La separación entre «doble» y «triple» al aplicar el umbral original al 35 % se conserva en las seis variantes numéricas probadas en esas 64 redes. El problema numérico por sí solo no explica el veredicto. Su dependencia de la escala y del tiempo de observación sigue siendo decisiva. Las 16 redes con ocho subpasos son un subconjunto de las 64.

El [análisis del modelo exponencial adaptativo de NEST](https://nest-simulator.readthedocs.io/en/v3.9/model_details/aeif_models_implementation.html) describe el problema de la divergencia del voltaje al producirse un disparo. La [documentación del modelo](https://nest-simulator.readthedocs.io/en/main/models/aeif_cond_exp.html) explica sus decisiones numéricas. Aquí se han comparado algoritmos a modo de sensibilidad, sin suponer que el de menor paso sea exacto.

## Reproducción local

El archivo contiene únicamente redes sintéticas, constantes, ecuaciones, programas y resultados agregados.

1. Descomprimir conservando carpetas. Con Python 3.12, NumPy, pandas, pyarrow y SciPy, ejecutar `python auditar_red_r6.py --rapido`. Verifica las huellas SHA-256, las decisiones a cinco umbrales, el resultado al quitar el refuerzo y la elección de las dos pistas sin utilizar el lector principal.
2. `python auditar_red_r6.py` también recalcula los resultados de las tablas desde los archivos de la carpeta `sim`. Guarda la repetición en `replica`. La curva de umbrales aprendidos se vuelve a calcular y compara dentro de r6_red. Las 29 tablas incluyen la comprobación frente al diagrama original y tablas de control que se contrastan por separado.
3. Para recalcular los disparos hace falta PyTorch en CPU. Se empleó 2.16.0+cpu, con cinco hilos. `python r6_simula.py audit` realiza la comparación con las trazas originales. Para una repetición desde cero, establecer la variable de entorno `REGENERAR_RED` en `1` y ejecutar, por este orden, `python r6_simula.py original`, `python r6_simula.py same 17`, `python r6_simula.py ablate 17`, `python r6_pista.py 9`, `python r6_pista_nueva.py` y `python r6_paso.py`. Las trazas nuevas quedan en `nuevas`, sin tocar las originales de `sim`. La generación de todas las trayectorias puede llevar varias horas. Un cambio de librería o de operaciones en coma flotante puede afectar a trayectorias de disparo.
4. La carpeta `modelo` incluye los fragmentos matemáticos revisados de `round6_itg_spatial_and_reversibility_circuit.py`, líneas 35–94 y 475–799. El SHA-256 del archivo local completo de partida es `61737876e42493ffc21ffcf4aa87aee074dbeb69b6c16c291b03181f1b15284e`. Las decisiones en la carpeta correspondiente se fecharon localmente por orden de análisis. Algunas se formularon después de ver resultados anteriores. No equivalen a un registro prospectivo externo.

Los nombres de las tablas distinguen la calibración, los resultados originales, el ruido común, la retirada de parámetros, la pista aleatoria y la sensibilidad al tamaño de paso. En las tablas con el criterio de la Ronda 6, «alarmas» se refiere a superar el corte del programa ante una pista repartida. Traducir esa variable a falsos recuerdos en una persona exigiría validación independiente.
