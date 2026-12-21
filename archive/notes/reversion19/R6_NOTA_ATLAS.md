[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Qué nos cuentan las proteínas junto a una placa

**Hay un grupo de nueve proteínas que identifica con mucha consistencia el recorte de placa en tejido humano.** Lo obtuve a partir de un estudio de ratones. Al exigir que las tres series de autopsias usen los mismos nueve marcadores y las mismas 733 proteínas de referencia, el valor es mayor junto a la placa en 89 de 89, 59 de 60 y 10 de 10 comparaciones. Cada una enfrenta dos muestras de la misma persona. La señal persiste sin los cuatro marcadores individuales más contundentes.

Mi lectura es que merece la pena estudiar **qué llega al lugar de la lesión, qué se queda allí y qué sigue disponible en los terminales activos**. Hay precedentes sólidos sobre el transporte de membranas y los abultamientos de axones cerca de placas. Lo que añade este análisis es una selección reproducible entre especies y una manera de separar la lesión local, sus correlaciones clínicas y los efectos de una intervención temprana en animales. No puedo asegurar que esta combinación sea inédita.

## Cómo llegamos a los nueve

1. Partimos de [capturas de neuronas de dos modelos de alzhéimer](https://pmc.ncbi.nlm.nih.gov/articles/PMC13778478/). En 17 ratones había una zona próxima y otra alejada. Revisé todas las 3.855 proteínas que se pueden leer en los 34 recortes.
2. En cada comparación desconté el cambio mediano del animal. Probé las 131.072 posibilidades de intercambiar las dos etiquetas de zona dentro de ratón. El criterio fue superar lo que podría dar la proteína más extrema de todo el barrido. Lo pasan 50 y todas aumentan en la zona próxima. Con otras tres formas de normalizar las capturas, entre 33 y 47 de esas mismas 50 pasan el filtro. Las 50 conservan el sentido.
3. Tras exigir correspondencia única [entre especies](https://www.informatics.jax.org/downloads/reports/index.html), se pudieron revisar 21 de las 50 en la serie humana principal y 14 en cada una de las otras dos. Se miden nueve en las tres. Las 50 se eligieron con la información del ratón, sin exigir que subieran en personas. La restricción a nueve es posterior y depende de cobertura. Ya conocíamos numerosos resultados de estos bancos.

Los nueve son **ARL8A, ATP9A, CLU, CPE, PLD3, STX12, STX7, TOLLIP y VPS16**. El cálculo es el cociente entre las medias geométricas de los marcadores y las referencias en cada recorte. Después se compara el recorte de placa con el vecino. Los porcentajes son cambios relativos de proteína. No cuentan neuronas ni vesículas.

| Serie humana de autopsias | Pares con aumento | Cambio relativo, IC del 95 % | Si quitamos ATP9A, CLU, PLD3 y STX12 |
|---|---:|---:|---:|
| [Temporal inferior de 2026](https://doi.org/10.1186/s13195-026-02187-1) | 89/89 | +57,5 % (+49,1 a +66,4) | 88/89 y +48,0 % |
| [Inicio precoz, tardío y síndrome de Down de 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC11742868/) | 59/60 | +62,4 % (+51,3 a +74,2) | 54/60 y +41,6 % |
| [Piloto de 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC9008934/) | 10/10 | +86,4 % (+62,7 a +113,5) | 10/10 y +58,2 % |

Las dos series menores podrían compartir material. Los grupos clínicos son diferentes. El tejido humano incluye glía, neuritas, proteínas extracelulares y el propio contenido de la placa. Las capturas del ratón también pueden arrastrar estructuras vecinas.

**Comprobación de especificidad.** Hice 19.999 selecciones alternativas por serie respetando exactamente cuántas proteínas hay de endosomas, lisosomas, ambas etiquetas o ninguna. Las nueve originales podían entrar también. Ninguna igualó el cambio medio. Sí hay combinaciones que igualan el recuento de signos o el efecto dividido por su variabilidad. La comparación ayuda a juzgar el tamaño y depende del conjunto de proteínas y de las anotaciones. No estima la probabilidad de éxito de un tratamiento.

## Qué se puede decir sobre cognición

En las 89 personas de temporal inferior había 36 con deterioro cognitivo leve y 53 con demencia por alzhéimer. En el tejido vecino de esas personas, los nueve marcadores dan una correlación parcial de +0,244 con el diagnóstico de demencia. Después de igualar la distribución general de las intensidades, +0,026. Compartían muy poco estadio de tau. Solo dos personas con deterioro leve y 46 con demencia coincidían en Braak V. Las diferencias estimadas entre personas son mucho más sensibles a las decisiones de análisis que las observadas dentro de cada una.

Conservé además el perfil completo de diferencias del ratón. Cada proteína común aporta según la dirección y magnitud de su cambio local, incluidas las que disminuyen. El signo negativo de la tabla indica que el tejido de quienes mantienen mejor cognición **se parece menos al tejido de la zona dañada** tras descontar los controles disponibles en cada serie.

| Tejido | Personas | Correlación parcial con el perfil local | Sin las 50 seleccionadas |
|---|---:|---:|---:|
| [Banner frontal](https://pmc.ncbi.nlm.nih.gov/articles/PMC8825285/) | 130 | −0,481 | −0,476 |
| [ROSMAP frontal, Chicago](https://pmc.ncbi.nlm.nih.gov/articles/PMC8825285/) | 228 | −0,344 | −0,318 |
| [Temporal BA37](https://pmc.ncbi.nlm.nih.gov/articles/PMC10233303/) | 72 | −0,417 | −0,394 |
| [Temporal de Washington](https://doi.org/10.1038/s41467-023-38376-x) | 29 | −0,346 | −0,444 |
| [Fracción sináptica P2 parietal](https://pmc.ncbi.nlm.nih.gov/articles/PMC8338777/) | 50 | −0,291 | −0,285 |

Solo los dos frontales pasan la corrección por diez en la prueba principal. El perfil completo conserva mucha señal al retirar las 50. En Banner y Chicago se ajustó por lote, una medida relacionada con APP, marcadores de tipos celulares y referencias presinápticas. Faltan, entre otras cosas, el ajuste individual completo por tau y las lesiones vasculares. Los grupos de los distintos estudios no garantizan la misma gravedad de lesiones. No se han sumado como si representaran personas distintas ni se ha probado pronóstico individual.

**Un aviso importante en P2.** Al pasar de 50 a 42 personas que permiten considerar otras lesiones, la correlación cae a −0,165. En esas mismas 42, al añadir cuerpos de Lewy, TDP-43 e infartos macro y microscópicos queda en −0,002. Probé los 24 órdenes de introducirlas. La que más cambia la estimación es la información sobre infartos macroscópicos. Estos resultados no permiten atribuir el cambio a una única lesión.

## Lo que distingue una intervención de un marcador

El [estudio del subículo de 5×FAD](https://pmc.ncbi.nlm.nih.gov/articles/PMC12602357/) redujo tempranamente la hiperactividad de interneuronas Pvalb y observó beneficios en memoria espacial. El artículo identifica 45 proteínas que cambian en dirección contraria. La columna de enfermedad de esas 45 coincide con la de los tres meses. A los seis meses, edad aproximada de la evaluación final, 32 de esas 45 pasan todavía el criterio de direcciones contrarias. Son grupos de ratones distintos.

En todas las 4.018 proteínas comunes, la relación entre el efecto en el modelo a seis meses y la intervención es −0,461. Son tres muestras por condición y, manteniendo el perfil de enfermedad fijo, solo hay 20 maneras de repartir las seis muestras de la intervención. El cambio de GAD1, GAD2 y SLC32A1 tras la intervención es +35,3 %. Las cinco referencias presinápticas suben +32,3 %. Respecto a las referencias queda +2,3 % y p = 0,80. La cantidad de esas proteínas dice poco sobre cuánto GABA llegó a la neurona siguiente.

En las 17 parejas del segundo estudio de ratón el perfil de intervención se opone a la lesión en 16. Un perfil de menor enfermedad calculado sin usar la intervención lo hace en 17. Tras descontar la relación entre ambas puntuaciones en las parejas solo quedan nueve en la dirección esperada. En Chicago, añadir la puntuación de la intervención a la de menor enfermedad tampoco mejora el error al omitir personas. Por tanto, este contraste carece de especificidad suficiente para deducir que estimular o frenar Pvalb sea la solución en humanos.

## Dos pistas que merecen otro tipo de medida

**Compartimentos que se fusionan.** Cinco de las 50 proteínas de ratón pertenecen al [complejo HOPS](https://pmc.ncbi.nlm.nih.gov/articles/PMC12520108/). El cociente entre sus componentes específicos VPS39 y VPS41 y los específicos de [CORVET](https://pmc.ncbi.nlm.nih.gov/articles/PMC4683254/) es un 36,5 % mayor cerca de la placa en los 17 ratones. En 85/89 personas se observan aumentadas las cuatro piezas que ambos comparten. Faltan las piezas diferenciales en la comparación completa de personas. El cambio podría proceder de cualquiera de los dos complejos o de proteínas sin ensamblar. Ya se ha demostrado una [alteración de la conducción en axones con abultamientos junto a la placa](https://pmc.ncbi.nlm.nih.gov/articles/PMC9729106/) en ratón y [cambios de esas estructuras en modelos celulares humanos](https://pmc.ncbi.nlm.nih.gov/articles/PMC11922768/).

**Función de las vesículas.** En tejido humano las dos enzimas lisosomales CTSD y TPP1 se concentran mucho más junto a la placa que las ocho piezas comunes de la bomba V1. Ese mismo conjunto de V1 es más abundante respecto a cinco proteínas presinápticas en las dos series principales. En cambio, [al medir la actividad en vesículas aisladas de otras personas](R6_NOTA_VESICULAS.md) hay menos actividad media en alzhéimer y menos V1D. Estos resultados obligan a distinguir presencia de la proteína, montaje de la bomba y actividad. Las referencias usadas para corregir mezcla celular aciertan poco en proteínas apartadas del ajuste. La contribución concreta de la glía sigue abierta.

Para avanzar buscaría datos de los mismos terminales donde coincidan el desplazamiento de material, la capacidad de recargar vesículas y la respuesta a varios impulsos. Si se recupera la transmisión aun persistiendo material junto a la placa, la intervención funcional merecería prioridad. Si solo disminuye el material acumulado, se habrá medido un cambio de estructura. Ninguno de estos análisis demuestra recuperación en personas ni respalda una decisión farmacológica.
