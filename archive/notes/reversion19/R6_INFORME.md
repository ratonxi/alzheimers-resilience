[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Qué sigue en pie de la Ronda 6

**20 de diciembre de 2026 · Reanálisis de datos públicos y del simulador local**

La señal más convincente está en el ARN de interneuronas humanas clasificadas como Sst. En cinco series, las muestras con más patología o con diagnóstico de alzhéimer tienen menos SST y menos VGF en ese grupo celular. Podemos investigar qué parte de la comunicación de esas neuronas sigue disponible. El tejido se obtuvo una vez por persona. Se desconoce si una neurona concreta funcionaba antes, si está inactiva ahora o si puede recuperar su función.

Se analizan resultados de un proyecto local que utiliza [CellGemma de Google](https://huggingface.co/google/cellgemma-e4b). No he encontrado una validación clínica de Google de ese informe. Sus cuatro revisiones internas comparten datos, código e hipótesis.

## La pista humana

He reproducido la p combinada de SST de 5,32 × 10⁻⁸. Corregir los grados de libertad del ajuste la lleva a 2,06 × 10⁻⁷. Las cifras del titular cuentan los 925.024 registros de entrada y 105 donantes de las cinco series. El cálculo de expresión utiliza 16.674 núcleos clasificados como Sst y 97 donantes sumando las series. La suma presupone que los registros de distintas series corresponden a personas distintas. No se han cotejado identidades entre estudios.

He extraído VGF de las matrices originales, comprobando la alineación con diez genes y la profundidad. Las tablas externas empleadas por la Ronda 6 carecían de VGF. Los siete clasificadores locales no usaron directamente ninguno de los seis marcadores principales de este contraste.

| Datos | Donantes de expresión | Núcleos Sst | Diferencia en detección de SST | Diferencia en detección de VGF |
|---|---:|---:|---:|---:|
| [GSE263468](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE263468) | 44 | 11.499 | −15,9 puntos | −3,5 puntos |
| [GSE147528](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE147528), entorrinal | 7 | 382 | −32,2 | −52,7 |
| [GSE129308](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE129308) | 16 | 1.108 | −18,1 | −8,7 |
| [GSE157827](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE157827) | 19 | 2.323 | −16,7 | −8,0 |
| [GSE188545](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE188545) | 11 | 1.362 | −31,9 | −13,7 |

Diferencias brutas de porcentajes, promediando primero por persona. Los contrastes de extremos excluyen los estadios intermedios que sí contribuyen a la prueba de tendencia. En entorrinal hay solo tres personas frente a dos en los extremos. Braak V–VI frente a 0–II en la primera, VI frente a 0 en la segunda, diagnóstico en las restantes. Cambian regiones, técnicas y definiciones. Esta tabla no se puede traducir a porcentajes de neuronas perdidas.

### Qué añade mirar más genes

Al sumar las lecturas dentro de cada donante, normalizar por profundidad, ajustar y combinar los resultados de las series, cinco de los 96 genes comparables pasan el control de falsos descubrimientos del 5 % en ese análisis. Todos bajan en las cinco series.

| Gen | q de Benjamini y Hochberg | Por qué interesa |
|---|---:|---|
| SST | 0,000020 | Somatostatina, un neuropéptido que producen estas interneuronas |
| VGF | 0,00144 | Precursor de péptidos secretados |
| NPTXR | 0,00817 | Receptor de pentraxinas neuronales, relacionado con la organización de sinapsis |
| GAD2 | 0,00817 | Una de las dos enzimas que forman GABA |
| SCG3 | 0,0272 | Proteína de gránulos de secreción |

El panel se eligió por interés biológico. Estos resultados no constituyen una búsqueda sin selección en todo el genoma. La disminución de SST por célula ya tenía [antecedentes en 1994](https://pubmed.ncbi.nlm.nih.gov/7838375/). Hay [evidencia previa de cambios en la proporción de interneuronas](https://www.frontiersin.org/journals/molecular-neuroscience/articles/10.3389/fnmol.2022.903175/full). El aporte de este análisis es contrastar el patrón conjunto y poner límites a las explicaciones. No puedo asegurar prioridad mundial.

En un contraste más exigente en [SEA-AD](https://brain-map.org/consortia/sea-ad/our-data), ninguno de los cinco genes o el cociente GAD2/GAD1 supera el ajuste por seis pruebas en el temporal inferior frente a tau local, en la diferencia inferior menos superior o para la memoria en temporal medio controlando anatomía y lesiones. Son desenlaces y personas diferentes de las cinco series. Ese límite impide usar la firma como prueba de resiliencia.

## La cromatina y los supuestos estados

En el archivo multioma de Seattle, ARN y accesibilidad se miden en el mismo núcleo. Para comparar un núcleo sin lecturas de SST ni de VGF con otro que tiene ambas hay que emparejar **dos núcleos distintos**. De las 378 parejas reproducidas, 276 cruzaban regiones y 330 cruzaban subtipos. Solo 18 coincidían en las dos cosas. Esta colección de siete regiones carece del temporal inferior.

Tras volver a emparejar por persona, región y subtipo, con límites de profundidad de ARN y fragmentos, quedan 238 parejas de 20 personas con patología intermedia o alta. El número de lecturas de ARN sigue siendo de media un 6,9 % inferior en el grupo sin detección. Al añadir el número de genes detectados en el emparejamiento, quedan 209 parejas y la diferencia se reduce al 2,9 %.

| Medida en el grupo sin lecturas respecto del grupo con ambas | Emparejamiento inicial | Nueva comparación |
|---|---:|---:|
| ARN de FOS | 16,5 % | 74,6 % |
| ARN de EGR1 | 16,1 % | 51,5 % |
| Región de cromatina de SST | 77,9 % | 77,8 % |
| Región de cromatina de VGF | 59,0 % | 77,3 % |

Las columnas son razones entre promedios, con igual peso por persona. El valor cero de SST y VGF está impuesto por la selección. Los cuatro genes de actividad FOS, EGR1, NPAS4 y ARC no superan la corrección por los ocho contrastes de ARN tras rehacer las parejas. El ARN de NTRK2 conserva una señal parecida. El de SLC32A1, implicado en cargar GABA en vesículas, queda en el 32,5 %. En ocho personas con patología baja o ausente también queda en el 33,9 %. Esta similitud descriptiva invita a controlar los estados normales de la célula.

La medida que la Ronda 6 denomina cuerpo del gen suma picos con centro hasta 50.000 bases a cada lado, por 10.000 picos observados. El pico próximo al inicio de VGF abarca unas 12.500 bases. En la nueva comparación, el 70,2 % frente al 85,6 % muestra señal en ese pico al promediar por persona. Esto es compatible con accesibilidad parcial. Nada en esa prueba mide recuperación futura.

## El temporal inferior

En 43 personas, la correlación original entre tau y la expresión resumida de SST es −0,401. En temporal superior es −0,326. Comparada en las mismas personas, la diferencia es −0,075 con intervalo de remuestreo del 95 % de −0,327 a +0,191. El resultado previo «43 de 43» se refería a elegir un volumen para predecir memoria en 43 entrenamientos casi idénticos.

En temporal inferior, la fracción media sin SST ni VGF aumenta 18,65 puntos entre patología baja o ausente y alta. La fracción sin SST sola aumenta 18,73 puntos. Al igualar matemáticamente la captura a 4.000 moléculas, la diferencia doble se reduce a 9,90 puntos. En las cinco series externas, la fracción con VGF detectable y SST indetectable también cae. Su asociación se atenúa con controles de calidad adicionales. VGF puede informar sobre la población y aportar muy poco a un criterio binario en una región concreta.

El estudio espacial de [Países Bajos](https://pmc.ncbi.nlm.nih.gov/articles/PMC12644730/) empleó secuenciación in situ CARTANA. El indicador local de sustancia gris es una aproximación calculada con marcadores de células vecinas. El contraste con ovillos a 75 µm tiene cinco personas y q de 0,297 para células excitadoras y SLC17A7. Mide fracciones o marcadores por célula. La p de 0,596 cerca de placas corresponde a un indicador inhibidor compuesto. Al usar solo positividad de GAD1, p es 0,079. Ninguna permite descartar un efecto. En MERFISH de Seattle, las dos capas destacadas quedan en q de 0,145.

## Qué aporta la prueba eléctrica

La [serie de Patch-seq](https://pubmed.ncbi.nlm.nih.gov/37824669/) tiene 704 registros quirúrgicos, 156 etiquetados Sst y 145 Sst con reobase medida. La reobase es la corriente mínima para producir un disparo. Las medianas de 20 y 36 pA corresponden a 18 células en tejido agudo y 127 en cultivo. Solo cuatro donantes aportan ambas condiciones. En todos ellos el promedio aumenta en cultivo, con p bilateral de 0,125.

La correlación por donante que cita la Ronda 6 se reproduce, ρ de −0,280 y p de 0,044. Al exigir el mismo conjunto de células para ARN y reobase, ρ es −0,349 y p de 0,011. Al comparar dentro de persona, subtipo y condición quedan 48 células de 14 personas, r parcial de +0,155 y p de 0,428. Solo 3 de las 145 Sst cumplen el criterio doble de ausencia. Es insuficiente para asignar el cambio de 16 pA al supuesto apagado en alzhéimer.

## Qué decide el simulador

Se reproducen exactamente las 160 decisiones escogidas para auditarlo. El 35 % es uno de cinco valores de eliminación celular impuestos en el código. Los 16 modelos de red se reutilizan con cambios de parámetros. En una comparación se modifican simultáneamente la fracción inactiva, la ganancia de excitación y la energía. El término SV2A es una etiqueta para un cambio de liberación entre neuronas excitadoras. Ningún paciente fue tratado.

| Configuración, con pérdida impuesta del 35 % salvo en referencia | Aciertos y falsas alarmas en la ventana original | Aciertos y falsas alarmas en los 400 ms posteriores a la pista |
|---|---:|---:|
| Referencia sana, sin eliminación | 13 y 0 | 2 y 6 |
| Doble | 16 y 3 | 13 y 16 |
| Triple | 15 y 0 | 7 y 7 |

Cada recuento tiene denominador 16. La ventana inicial incluye 150 ms de estímulo. Aumentar el criterio de 10 a 11 Hz ya convierte el resultado doble al 35 % en aprobado, sin tocar una neurona. Incluso con 0 alarmas entre 16, el límite superior binomial bilateral del 95 % es 20,6 %, superior al objetivo de 15 %. Se necesita comprobar la generalización con otras semillas. La comparación posterior falla también en la referencia sana. Mide la dependencia de la prueba con el tiempo elegido.

## Qué hizo CellGemma

Nueve núcleos de ocho donantes, cada uno con 24 consultas. En cada contexto, 4 controles por 3 núcleos originan 12 puntuaciones de referencia. La p mínima de la fórmula utilizada es 1/13, mayor que 0,05. El mejor valor corregido fue 0,369. En las 126 consultas farmacológicas, la variación de SST guardada es idéntica en todas, 0,00001. Los compuestos se evaluaron individualmente. No se probó la combinación como tal.


No emplearía el corte del 35 % para clasificar a una persona ni modificaría ningún tratamiento por estos resultados. La [ficha de la EMA sobre brivaracetam](https://www.ema.europa.eu/en/medicines/human/EPAR/briviact-italy-nubriveo) recoge su uso en epilepsia y la somnolencia y el mareo entre sus efectos más frecuentes. Los datos no permiten inferir que vaya a recuperar memoria en esta situación.

**Pregunta que merece seguir abierta.** Cuando las interneuronas conservan parte de su identidad y cae la producción de neuropéptidos, ¿se mantiene su capacidad de señalizar con GABA y de coordinar otra neurona? Lo decisivo sería detectar función perdida y después recuperada en las mismas células, junto a una mejor respuesta de la neurona que recibe la señal. Los archivos actuales no contienen esa secuencia en humanos.
