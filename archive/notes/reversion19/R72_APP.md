[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Qué sobrevive al volver a examinar los descartes

**Plataforma 7.2 · 21 de diciembre de 2026 · Investigación computacional en alzhéimer**

La corrección principal es cambiar el criterio de decisión. Una predicción de entrada cerebral sirve para formular una pregunta. Antes de descartar o priorizar hay que saber qué especie química se ha estudiado, qué llegó al cerebro y qué efecto funcional produjo. Un compuesto puede llegar bien y resultar tóxico o carecer de efecto. Puede unirse a un receptor sin activarlo. El inventario sigue sin acreditar un tratamiento para una persona.

La 7.2 añade un inventario de mediciones a las tres correcciones de [7.1](R71_APLICACION.md). El proyecto original sigue intacto. Los cambios se pueden aplicar como módulo independiente. Cómo reproducirlo (`R72_INSTRUCCIONES.md`).

## Primero, qué estamos puntuando

* La auditoría de identidad (`R72_IDENTIDAD.md`) identifica la molécula 1d de Fan entre las propuestas de R5, corrige una fila de PDE4B que yo había clasificado mal y comprueba la estructura que realmente se evaluó en R2. Una sola fila agrupaba pamoatos de tres fármacos y puntuaba el ácido pamoico. Esto cambia los candidatos que se creía haber estudiado.
* [La auditoría de Watanabe](R71_CONDICIONES.md) identifica una discrepancia entre la condición experimental descrita y la columna que coincide con los resultados, en 28 observaciones. [La de Fridén](R72_FRIDEN.md) identifica 56 valores de distribución entre interior celular e intersticio registrados bajo una descripción de cerebro frente a plasma. Ambos ensayos quedan señalados. Los borradores de consulta se mantienen sin enviar.
* Al repetir la comprobación en otros tres suplementos se pudieron cotejar 83 códigos con 79 coincidencias por clave completa. El [archivo de 2015](https://doi.org/10.1021/acs.jmedchem.5b01073.s002) contiene **la misma estructura escrita para 1i y 1j**. Los valores correspondientes en ChEMBL son 0,51 y 0,74. El conjunto de entrenamiento contiene esos dos valores con la misma conectividad pero dos estereoquímicas definidas distintas. Por eso no trataría las dos filas como mediciones repetidas de una misma molécula ni asignaría las configuraciones a partir del parecido de los valores.
* En el [suplemento de LRRK2](https://doi.org/10.1021/acs.jmedchem.1c01968.s001), tres claves difieren del registro de ChEMBL. En la 24 difiere hasta la conectividad. Los números de 22 y 24 aparecen en el conjunto local bajo las claves de la base. En el [suplemento de EGFR de 2025](https://doi.org/10.1021/acs.jmedchem.4c02811.s002), no encontré el código 26 en los registros de ese artículo. Los 28 registros de ese artículo en la validación principal sí concuerdan por estructura. Cotejo (`r72_identidad_fuentes.tsv`) · Cruce con el entrenamiento (`r72_identidad_entrenamiento.tsv`). Falta confirmar con los autores qué representación corresponde al material real.

## La predicción de exposición pierde precisión fuera de la serie conocida

**Kp,uu cerebral** aproxima la razón entre la exposición libre en cerebro y la libre en plasma. El valor real depende del compartimento y del método. La [revisión metodológica de Loryan y colaboradores](https://pmc.ncbi.nlm.nih.gov/articles/PMC9246790/) explica varios supuestos. El umbral 0,25 era una regla interna. No equivale a un umbral de eficacia, de seguridad o de tratamiento en humanos.

La validación de la plataforma, con 460 estructuras y sus predicciones fuera del pliegue, dio una AUC de 0,829 al corte de 0,25. Se buscó después en la [versión 37 de ChEMBL](https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/releases/chembl_37/). De 1.194 registros explícitos de K(p,uu,brain), se seleccionaron por descripción, especie, calidad, dominio y ausencia de la conectividad en el entrenamiento las 174 observaciones del panel comprobable (`r72_panel_publico.tsv`). Se mantuvo una observación por estructura para calcular los resultados, usando la mediana en escala logarítmica. La prueba es externa a las estructuras de esa tarea. El registro no garantiza independencia por artículo, familia química o fuente.

| Prueba con medidas de rata | Resultado |
|---|---:|
| Estructuras y documentos de procedencia | 162 de 37 documentos |
| AUC al distinguir las que alcanzan 0,25 | 0,565 |
| Valor observado ≥0,25 y estimación inferior | 48 de 101 |
| Valor observado <0,25 y estimación superior o igual | 23 de 61 |
| Dentro de un factor dos del valor observado | 42,0 % |
| Factor de error absoluto mediano del modelo | 2,33 |
| Factor de error si siempre se usa la mediana del entrenamiento | 1,97 |
| Orden correcto de pares con valores distintos dentro del mismo documento | 48,6 % de 753 pares |

Con 161 estructuras atribuibles a un único documento, remuestreando por documento, la AUC es 0,566, intervalo del 95 % de 0,451 a 0,688. La razón de error respecto a la constante es 1,17, intervalo 0,997–1,615. La diferencia no es concluyente. En los pares que cruzan el umbral dentro del mismo documento la concordancia baja al 47,2 %. Hay 14 documentos con comparaciones de ese tipo. Con 134 estructuras desde 2024 la AUC es 0,536. La variación de protocolos limita la comparación.

Hay otro conjunto de 161 que resulta de retirar coincidencias con las demás tareas del motor. El criterio de exclusión es distinto. Quedan 101 valores por encima o en el límite. La regla de BBB 0,55 seguida del corte de Kp,uu 0,25 conserva 38 de esos 101 y acepta también 20 de los 60 inferiores. La proporción que alcanza el límite cambia del 62,7 % al 65,5 %. Usar solo la predicción de Kp,uu conserva 53 y acepta 22 inferiores. Se está midiendo la capacidad de anticipar ese valor en rata. El clasificador general de BBB se entrenó para otra tarea.

[Plan anterior al cruce](R71_EXTERNA.md) · Filtros (`r71_fuera_filtros.tsv`) · Errores (`r71_fuera_error.tsv`) · Intervalos (`r71_fuera_intervalos.tsv`) · Pares en el mismo estudio (`r71_fuera_pares.tsv`) · Otras tareas (`r72_cuatro_entradas.tsv`) · Filtros combinados (`r72_cuatro_secuencia.tsv`)

En una búsqueda ampliada a otros nombres del mismo resultado, tras excluir el ensayo de Fridén, se obtuvieron 90 estructuras adicionales de 32 documentos, AUC 0,635. En las 88 asociadas a un solo documento el intervalo es 0,466–0,828. Es una sensibilidad exploratoria con mayor riesgo de clasificación incorrecta. Análisis depurado (`r72_friden_prueba.tsv`) · Intervalos (`r72_friden_intervalos.tsv`).

### Transporte por P‑gp

La inhibición, ser sustrato y la magnitud de lo que expulsa la bomba son propiedades distintas. En 46 sustancias de [Watanabe](https://doi.org/10.1021/acs.jmedchem.0c02011.s002), la correlación de Spearman con el cambio al faltar la bomba en rata fue 0,601 para el cociente de eflujo del sistema celular con P‑gp humana y 0,283 para la predicción de inhibición. La diferencia es 0,318, intervalo −0,023 a 0,665. Incluye cero y hay solapamiento con el entrenamiento. Tabla (`r71_ner_bomba.tsv`). Un cociente de eflujo depende de las células, controles, permeabilidad y otros transportadores. El alcance de los ensayos y los controles se explica en [ICH M12](https://database.ich.org/sites/default/files/ICH_M12_Step4_Guideline_2024_0521.pdf#page=17). Un ensayo en una línea celular no prueba el paso de la barrera humana.

## Cuántas decisiones cambian

Son filas históricas para comparar reglas. R5 y R7 solo conservan subconjuntos, con diseños incluidos en esta tabla para reconstruir los números. R6 carece de una tabla equivalente. Los paneles se solapan y no se suman como moléculas independientes. «Sin predicciones» mantiene el dominio y los otros filtros fisicoquímicos y de catálogo de cada ronda.

| Grupo | Original | Sin veto por inhibición | Sin las dos excepciones | También sin veto por Kp,uu | Sin predicciones de entrada |
|---|---:|---:|---:|---:|---:|
| R2 | 885 | 1.079 | 1.077 | 1.502 | 3.081 |
| R2 con filtro geriátrico anterior | 213 | 243 | 241 | 347 | 903 |
| R3 | 212 | 452 | 452 | 770 | 1.358 |
| R4 | 32 | 55 | 55 | 130 | 551 |
| R5 | 183 | 184 | 184 | 185 | 185 |
| R7 | 8 | 11 | 11 | 11 | 11 |

De R2 en adelante, sin los diseños, el primer cambio abre 461 filas y 452 claves completas. El cambio siguiente, una vez apartadas dos excepciones de R2, añade 818 filas y 812 claves. En R2 con filtro geriátrico son 30 y 106, con ocho y veinte advertencias destacadas anteriores. Entre las 30 hay una identidad agrupada que requiere revisión y en las 106 hay diez identidades por revisar o sin identificador. Retener una ficha puede ayudar a encontrar evidencia negativa. Las alertas anteriores no son un dictamen médico, y la ausencia de aviso no indica seguridad.

Desglose con y sin diseños (`r72_final_escenarios.tsv`) · Cobertura por panel (`r72_final_resumen.tsv`) · Alertas del filtro anterior (`r72_final_filtro.tsv`)

## Qué podemos medir entre los descartes

El cruce utiliza clave completa. El fichero de 1.231 actividades contiene 162 fichas relativas al cerebro, 84 de líquido cefalorraquídeo, 47 de partición celular y 938 seleccionadas por texto que mencionan un posible cociente de transporte. La última categoría incluye controles, coadministraciones y otros parámetros que requieren lectura individual. Los 162 registros del inventario son distintos de las 162 estructuras de la prueba del modelo. Solo 47 de los 56 registros de Fridén y 23 de los 28 de Watanabe tienen una identidad exacta aquí.

| R3 y R4 | Primera revisión | Al retirar además el veto por Kp,uu |
|---|---:|---:|
| Filas adicionales | 263 | 393 |
| Estructuras distintas | 259 | 392 |
| Estructuras con alguna medida etiquetada de cerebro o recuperada por descripción | 13 | 6 |
| Al menos una cifra ≥0,25 en esas fichas, sin resolver todas las condiciones | 11 | 3 |
| Cerebro libre frente a plasma libre, rata o ratón y control del método por descripción | 6 | 2 |
| Al menos una cifra ≥0,25 con esas restricciones | 4 | 1 |
| Sensibilidad más estricta, definida tras leer las fichas | 4 | 1 |
| Al menos una cifra ≥0,25 en la última sensibilidad | 2 | 1 |

La sensibilidad final aparta sales que exigen revisión y, en los registros afectados, una descripción ambigua de diálisis y la inconsistencia de las áreas totales que se describe debajo. Es una forma de acotar el resultado. No hay un denominador de ensayos uniformes ni se puede inferir una tasa general de éxito. Los 25 registros individuales se conservan con su actividad, DOI y razón de exclusión (`r72_final_cerebro.tsv`). Entre las primeras 30 filas de R2 no aparecen fichas del cociente cerebral en esta búsqueda. Entre las 106 siguientes hay dos estructuras con datos y todas sus cifras quedan por debajo de 0,25. No hay valores humanos de exposición cerebral libre verificados aquí.

**Dos ejemplos que obligan a consultar el método.** En el [estudio de Tsang](https://pmc.ncbi.nlm.nih.gov/articles/PMC7549123/) la tabla 5 distingue razones de concentración libre frente a plasma de 1,30 y 1,03 en ratón para las moléculas 5 y 6. ChEMBL las etiqueta como Kp. En la fila 6, los dos valores del área total impresos, 1,676 y 0,752, dan 2,23 al dividirlos y la tabla informa 1,676 de razón total. Podría haber diferencias de cálculo o transcripción. No altero la cifra libre. En la figura S4 del [suplemento](https://doi.org/10.1021/acsmedchemlett.9b00599.s001) se reproduce 1,30 para 5 al dividir las áreas libres, aunque difieren las condiciones de la figura y la tabla. El método de la página S59 incluye ensayos con y sin verapamilo. Sin identificar qué condición produjo el cociente en la tabla, no se puede clasificar un sustrato por esas dos cifras.

En el [estudio de AZD3759](https://doi.org/10.1021/acs.jmedchem.5b01073.s001), página S10, el denominador es **sangre**, confirmado en la fórmula del suplemento. Dos estereoisómeros, 1f y 1g, recibieron una predicción de 0,245 en ambos casos y dieron 0,27 y 0,15 en rata. Ambos tienen representación en entrenamiento por conectividad. Mantengo el nombre de la matriz y evito convertir ese par en una validación de plasma.

## La pista SSTR4

El censo complementario abarca 241 entradas de SSTR2 y 536 de SSTR4, con 768 estructuras distintas entre las dos listas, a partir de pChEMBL ≥7 y masa ≤600. En el archivo ampliado se examinaron 10.841 registros. El censo utiliza reglas reconstruidas. La prueba de exigir la letra F fue una sensibilidad de esta auditoría.

| Receptor | Reglas antiguas | Retirando inhibición | Retirando también Kp,uu | Retirando también la predicción BBB |
|---|---:|---:|---:|---:|
| SSTR2 | 0 | 1 | 1 | 2 |
| SSTR4 | 228 | 251 | 308 | 334 |

En SSTR2 se recupera [CHEMBL4863622](https://www.ebi.ac.uk/chembl/api/data/assay/CHEMBL4841582.json), con EC₅₀ de 42 nM en un sistema celular. En SSTR4, de las 57 adicionales al retirar Kp,uu, **56 tienen una EC₅₀ de hasta 100 nM en AMPc pese a carecer de la etiqueta F en el censo**. Proceden de patentes. En 45 el texto menciona el receptor humano. La restante entra por afinidad de unión y su EC₅₀ es mayor de 100 nM.

Entre las 308 hay datos de EC₅₀ en 13 estructuras con publicación, y en 295 solo encuentro estos datos en patentes. Para 27 hay constantes de unión frente a los cinco subtipos. En ninguna de las 308 encontré una EC₅₀ para otro subtipo bajo la misma definición del archivo ni una razón de eflujo o Kp,uu cerebral registrada con los campos buscados. La ausencia de una segunda prueba no establece selectividad. Receptores (`r72_receptores.tsv`) · Tipo de ensayo frente a descripción (`r72_dianas.tsv`) · Cobertura de los subtipos (`r72_sstr_subtipos.tsv`) · Ensayos (`r72_ensayos_sstr.tsv`).

**Control positivo que el filtro dejaría fuera.** El compuesto 208, CHEMBL5172814, tiene Ki de 0,7 nM, EC₅₀ de 2,5 nM y una razón de eflujo de 2,5. Los autores comunicaron una mejor retención tras administración oral en ratones SAMP8, sin mejora de adquisición por esa vía. [Artículo y figura 8](https://pmc.ncbi.nlm.nih.gov/articles/PMC8372316/). En el motor da CNS‑MPO 2,57 y sigue fuera aun retirando las predicciones. Es útil como prueba del programa. La conducta animal no establece que actuase directamente sobre SSTR4 del cerebro ni demuestra eficacia clínica.

**Qué intentaría resolver ahora.** Comparar, en una misma entidad química, señalización y selectividad funcional, exposición libre suficiente, efecto en una tarea que distinga adquisición de retención y tolerabilidad. Comparar después con alternativas de mecanismo distinto. La actividad sobre SSTR4 es una hipótesis separada de restablecer la liberación de péptidos o normalizar la dinámica de una red humana. En esta revisión ninguno acredita toda la cadena.
