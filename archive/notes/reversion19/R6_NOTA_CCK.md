[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# CCK, aprendizaje nuevo y plasticidad en el alzhéimer

**20 de diciembre de 2026 · Reanálisis de datos públicos**

La pregunta científica es si, una vez aparecidas dificultades de memoria, alguna función de las neuronas que quedan puede mejorar. **La pista experimental más interesante de esta revisión es que ratones con déficits previos consiguieron reconocer mejor un objeto nuevo.** El compuesto se administró antes de enseñarles los objetos. El estudio no prueba recuperación de recuerdos perdidos.

He detectado un problema de interpretación de los registros eléctricos. Algunas curvas se repiten con etiquetas distintas, incluso entre un control de hipocampo y una preparación tratada de corteza. **Hasta conocer su origen, no usaría la parte eléctrica de este artículo para afirmar que se recupera una conexión.** Los resultados de reconocimiento se pueden estudiar por separado.

## Cómo pasamos de Chicago al receptor de CCK

En los datos de giro angular de [Quinn](https://pmc.ncbi.nlm.nih.gov/articles/PMC10080684/) y [Morgan](https://pmc.ncbi.nlm.nih.gov/articles/PMC10966065/) aparece una diferencia llamativa entre fragmentos de VGF y de colecistoquinina, CCK. Con mejor cognición había más VGF respecto de CCK. Una lectura precipitada sugeriría bajar CCK. La cantidad que queda en el tejido depende de qué células sobreviven, de qué se sintetiza, de qué se libera y de cómo se degrada. Además, el mismo precursor puede generar señales distintas.

En [ADNI](https://pubmed.ncbi.nlm.nih.gov/30739077/) una mayor señal de CCK en líquido cefalorraquídeo se asoció con mejor cognición y también con más tau. En modelos animales se investiga la activación del receptor CCK-B, llamado CCKBR. El estudio de [Wang et al. en Cell](https://pubmed.ncbi.nlm.nih.gov/41270732/) describe diferencias según la vía que activa el receptor y mejoría en ratones 5×FAD con un agonista experimental que favorece la señal Gq. No procede trasladar la dirección del cambio en la autopsia a una recomendación sobre el receptor.

## Lo que dicen las pruebas de memoria

Recalculé los datos de [Sui et al., 2026](https://doi.org/10.1007/s10571-026-01689-8). El índice mide qué porcentaje del tiempo de exploración se dedica al objeto nuevo, una hora después de ver los iniciales. El 50 % equivale a explorar ambos por igual. Se analizan 10 ratones por brazo a cada edad. Los intervalos son individuales de Welch.

| Edad | Vehículo | CCK-4 | Ventaja en puntos | IC del 95 % | p de Holm en las 6 preguntas de la figura |
|---|---:|---:|---:|---:|---:|
| 7 meses | 60,91 | 68,06 | +7,15 | +2,17 a +12,13 | 0,0407 |
| 12 meses | 53,40 | 60,39 | +6,99 | +2,05 a +11,93 | 0,0407 |
| 18 meses | 50,85 | 58,08 | +7,23 | +3,50 a +10,96 | 0,0041 |

Las probabilidades se calcularon enumerando 184.756 repartos posibles entre brazos en cada edad. Restringir los repartos por sexo conserva la dirección. El ajuste incluye las tres pruebas de preferencia por localización, que no dieron diferencias claras. Si incluyo 52 resultados de comportamiento de varias figuras, solo el reconocimiento a 18 meses y la diferencia de cambios del estudio preventivo superan Holm al 5 %. Las elecciones de análisis se hicieron con acceso al artículo.

A los 18 meses, el grupo tratado llegó a 58,08 frente a 69,15 en ratones de referencia genética de la otra serie. Es una comparación orientativa entre series. No demuestra normalización. La actividad, la ansiedad y la exploración pueden afectar al resultado. Los tiempos de exploración del suplemento S6E y S6F llevan edades que no coinciden con las de los grupos de la figura 5D. No los he utilizado para descartar este problema.

**El segundo experimento empezó antes del deterioro manifiesto.** En 20 ratones de seis meses seguidos durante 90 días, la asignación fue aleatoria. El índice pasó de 60,54 a 53,32 con vehículo y de 57,66 a 61,04 con HT-267. La diferencia de cambios es **+10,60 puntos**. De ellos, 7,22 corresponden al descenso del primer grupo y 3,38 a la subida del segundo. Usando el orden de las columnas como seguimiento de cada ratón se reproduce el estadístico de interacción publicado. La p bilateral es 140/184.756. Sin emparejar el antes y el después, la diferencia al final es +7,72 puntos. El análisis ajustado por el nivel inicial da +8,81. El resultado respalda una diferencia experimental de rendimiento. No establece reversión de demencia.

## Las celdas que hay que aclarar

El [archivo de Springer](https://static-content.springer.com/esm/art%3A10.1007%2Fs10571-026-01689-8/MediaObjects/10571_2026_1689_MOESM3_ESM.xlsx) y la [copia de PubMed Central](https://pmc-oa-opendata.s3.amazonaws.com/PMC12960918.1/10571_2026_1689_MOESM3_ESM.xlsx) tienen la misma huella. Comprobé los valores numéricos de las 224 columnas de las figuras principales 6 y 7 por dos lectores, uno de ellos directamente sobre el XML interno. En todos los casos se comparan los mismos minutos después de la estimulación. No se incluyen los seis huecos previos y durante el estímulo ni se cuentan de nuevo los gráficos suplementarios.

| Primer rango | Segundo rango | Relación durante los 60 minutos |
|---|---|---|
| Fig.6 F24:F83 | Fig.6 F194:F253 | Los 60 valores son iguales en corteza, vehículo, 7 y 18 meses |
| Fig.6 AL109:AL168 | Fig.7 CI24:CI83 | Los 60 son iguales en hipocampo con vehículo a 12 meses y corteza tras HT-267 |
| Fig.6 AP24:AP83 | Fig.6 AP109:AP168 | Los 60 valores de la segunda columna son los de la primera menos 5 en hipocampo con CCK-4 a 7 y 12 meses |
| Fig.6 H109:H168 | Fig.6 L109:L168 | Hay una fórmula de Excel que multiplica la primera por 1,002472 |
| Fig.6 AH24:AH83 | Fig.7 CH24:CH83 | Segunda ≈ primera × 0,982932 |
| Fig.7 BH24:BH83 | Fig.7 BI24:BI83 | Segunda ≈ primera × 1,02452 |

Se examinaron las 24.976 parejas de columnas. Para una relación por cambio de escala y desplazamiento exigí que el residuo máximo fuera inferior a 0,000001 puntos. En los seis pares de la tabla el mayor residuo es inferior a 0,000000052. En los últimos diez minutos, la ventana que se usa como resultado, aparecen 52 pares de este tipo que implican a 77 de las 224 columnas. En 46 pares cambia al menos una etiqueta de grupo.

No sé si son cálculos previstos, transformaciones de una misma señal, problemas al montar el Excel u otra explicación. No he inferido una conducta de los autores. Tampoco he encontrado una relación comparable en los vectores de diez resultados de reconocimiento y exploración que revisé. Ese control no autentica los datos.

## Qué queda si se apartan las curvas relacionadas

Se apartaron **ambas** columnas de cada pareja que compartía una relación lineal de diez minutos consecutivos en cualquier momento de la hora. Quedan 118 de las 224. Para cada región y edad, la media de la señal en los últimos diez minutos sigue siendo más alta con el agente. En hipocampo a 12 meses la diferencia pasa de +28,08 a +23,50 puntos. Si se excluyen solo las implicadas en el tramo final, queda en +16,70. Bajo otra hipótesis, conservar una sola columna de cada grupo conectado, el intervalo de diferencias posibles a esa edad es de +16,70 a +32,90 puntos. Son análisis de sensibilidad, sin prueba válida de independencia. La tabla completa está en `ck_afin_sensibilidad.tsv`.

Hay un segundo problema incluso si se aclarasen las coincidencias. En el experimento agudo hay tres cortes por animal y cuatro animales por brazo. En el prolongado hay 20 cortes de seis animales por brazo. El archivo no proporciona la clave entre corte y animal. Se conservan los análisis condicionales de agrupación en el paquete, con su advertencia. Las coincidencias entre edades y brazos invalidan su uso como evidencia confirmatoria.

## La pregunta experimental que conservaría

Estudiaría si una neurona con su conexión estructural todavía presente conserva la capacidad de **aprender una asociación nueva** cuando recupera una respuesta a señales moduladoras. Habría que separar la cantidad del precursor de CCK, el péptido maduro que realmente sale de la terminal y la respuesta del receptor en su célula de destino. Una prueba de campo excitadora tras inducir plasticidad no mide la inhibición GABAérgica de una interneurona SST sobre su pareja. Tampoco demuestra la cadena propuesta entre tau, RSRP1, GAD2 y la pérdida de inhibición.

La [publicación de 2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC11094875/), la de *Cell* y la de 2026 comparten investigadores. Les doy valor como línea de investigación. Para elevar la confianza buscaría registros originales que resuelvan las coincidencias y una reproducción independiente en células humanas con medición funcional. **Estos resultados no justifican usar CCK-4, HT-267 o 3r1 en pacientes ni modificar tratamientos.**

[Verificación breve sin paquetes externos](../../code/reversion19/verificar_curvas.py) · Consulta a los autores, sin enviar (`CCK_Consulta.md`) · Métodos y resultados adicionales (`REGISTRO_194.md`)
