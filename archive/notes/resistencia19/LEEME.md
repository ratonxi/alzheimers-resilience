[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Resistencia celular y sesgo de observación

Trabajo local de análisis humano retrospectivo. El objeto del estudio es distinguir abundancia, estado molecular y función en neuronas de personas con cambios neuropatológicos de alzhéimer. No se estiman efectos de tratamiento ni se cargan expedientes de particulares.

## Para abrir el estudio sin instalar programas

Tras extraer el ZIP completo, abrir `ABRIR.html`. La síntesis imprimible de dos páginas está en `informes/Sintesis_resiliencia_20261219.pdf`. Contiene los enlaces a los ocho informes portátiles de `informes/` y un buscador de las 355 tablas de `res/` por nombre y columna. Si se trabaja en la carpeta original, los informes ensamblados están en `../../outputs/`. Los HTML de primer nivel con nombres como `memoria.html` y `tejido.html` son las plantillas. Para consultar resultados se usan las versiones ensambladas con fecha.

La portada resume el estudio. La comparación con resonancia, con otras personas de Chicago y con tres bancos de tejido mixto está en `Contrastes_resistencia_20261219.html`. Las preguntas sobre recuentos, densidades, expresión de SST y composición del tejido se tratan en `Tejido_Sst_20261219.html`. El contraste con la corteza prefrontal de Chicago está en `Memoria_regiones_20261219.html`. Los resultados son retrospectivos y proceden de otras personas. El porcentaje de reducción de error es una métrica estadística.

## Ficheros de referencia

[Protocolo inicial](ANTES.md) · [Contraste en muestras externas](AMPLIACION.md) · [Prueba de 46 donantes](EXTENSION_46.md) · Decisiones (`REGISTRO.md`) · Tablas

Se requieren los datos locales de datos16, neuronas17 y plataforma19, además de data/resiliencia_20261216/regiones/SEAAD_MTG_RNAseq_final-nuclei.2026-06-22.h5ad. Los datos voluminosos y las predicciones por núcleo se guardan en data/resistencia_20261219. Se preservan las fuentes originales. Para reubicar el estudio, revisar recursos.py y cohortes.py. Los datos humanos originales pertenecen a los repositorios y conservan sus condiciones de acceso.

## Ejecución

Desde esta carpeta y con el intérprete local de source/.venv/Scripts/python.exe. Los módulos adicionales están aislados en el subdirectorio vendor de la nueva caché y en datos16/vendor. Las matrices por donante y las predicciones intermedias se reutilizan. Para regenerarlas desde cero, seleccionar otra carpeta vacía de caché y recrear allí el entorno. En los pasos siguientes se indican los argumentos de Python en orden.

1. Adquisición con bajar.py MER atac_csv rna_csv ATAC. La clave RNA está en el catálogo para el control de cabeceras con inspeccionar.py RNA ATAC y no se necesita descargar la copia de ARN «all».
2. Usar mapa.py, cohortes.py y tejido.py. Luego anatomia.py y filtros.py. Las máscaras de referencia provienen de plataforma19/res/secciones_comprobadas.tsv. Los grupos de prueba son siete de doce personas, cuatro con multioma en cada grupo.
3. Ejecutar coord.py, extraer.py, modelo_rna.py, identidad.py y descomposicion.py. Las columnas de genes se eligen con los otros donantes. El banco de genes de unión permite extraerlos una sola vez. Cada red ve exclusivamente su selección de entrenamiento.
4. En ATAC ejecutar auditar_picos.py tras disponer de atac_deep.parquet, que crea picos.py. La primera pasada de picos.py obtiene perfiles de accesibilidad y la segunda proyecta cada núcleo en paneles fuera de muestra. Luego modelo_atac.py, identidad.py --atac, descomposicion.py --atac y ocultos.py. El aprendizaje del modelo, el descubrimiento de picos, la calibración y la prueba separan a los participantes.
5. Programas y genes con respuesta.py, barrido.py, descomponer.py, externa.py, local.py, prediccion.py, sim_ia.py y circuito.py. Los datos completos del barrido se conservan en la caché como barrido.parquet, con las 200 primeras filas por contraste conjunto en res/barrido_top.tsv. No usar la posición en esta tabla como indicación clínica.
6. Ejecutar cohortes_abiertas.py, adquirir.py 188545 220442 147528 157827 129308, extraer_geo.py 188545 147528 220442 129308 157827, transferir.py 188545 147528 129308 157827 resumen, replicar.py y visium.py. Para GSE263468 se incluye res/geo_extra.tsv con la URL oficial. Usar bajar_l4.py, extraer46.py y contraste46.py.
7. Las fichas de artículos se obtuvieron con literatura.py y buscar_refs.py. Los resultados se encuentran en res/articulos.tsv, res/referencias.tsv y literatura/. Las fichas y textos sirven para contextualizar los resultados. El análisis numérico no necesita descargar de nuevo sus textos.

Los ficheros .log son registros auxiliares de ejecución. Las tablas de salida usan UTF-8, tabulador y punto decimal. No se habilita ningún servicio, tarea recurrente ni publicación remota. Los valores ausentes se dejan en blanco, incluidas las medidas no evaluables.


## Ampliaciones del análisis

Esta relación indica las entradas de cada bloque. Varios scripts también sirven para inspeccionar las fuentes. Se pueden consultar sus controles de integridad sin volver a bajar las matrices. Las rutas de trabajo apuntan al proyecto local. Algunas extensiones necesitan los archivos de los estudios anteriores y las tablas de trabajo que el ZIP omite.

| Bloque | Secuencia utilizada en la carpeta de trabajo |
| --- | --- |
| Regiones y multioma | `regiones.py STG DFC`, `multi_extraer.py HIP STG DFC`, `multi_contraste.py MTG HIP STG DFC juntar`, `comun_zonas.py` |
| Lectura dirigida de accesibilidad | `accesibilidad_extraer.py`, `accesibilidad.py ATAC multi unir`, `accesibilidad_interna.py nuevo` |
| Sst en diez áreas | `diez_bajar.py Sst_RNA Sst_ATAC`, `diez.py RNA ATAC`, `diez_extraer.py`, `diez_atac.py`, `diez_resumen.py`, `diez_pares.py` y `diez_receptores.py` |
| Contrastes espaciales | `pmc_abierto.py`, `mapa_externo.py 13024_2025_892_MOESM2 41467_2025_65350_MOESM4`, `chicago_castanho.py`, `castanho_s17.py`, `mapa_crudo.py`, `mapa_celulas.py`, `mapa_auditar.py`, `mapa_fuente.py`, `mapa_total.py`, `mapa_local.py` y `mapa_bloques.py` |
| Memoria, controles y cruce de fuentes | `tiempo.py`, `fragilidad.py`, `mezcla.py`, `especificidad.py`, `proxy.py`, `reservas.py`, `segunda_lectura.py`, `discordancia.py`, `enlazar.py` y `descomponer.py` |
| Células humanas con electrofisiología | `patch_adquirir.py`, `patch_matriz.py`, `patch_perfiles.py`, `patch_electrica.py`, `patch_predecir.py`, `patch_fondo.py`, `patch_fondo25.py` y `canales.py` |
| Firma molecular y péptidos | `firma.py`, `vgf_nucleos.py`, `vgf_estado.py`, `vgf_fina.py`, `vgf_gwas.py`, `vgf_electrica.py`, `vgf_fuentes.py`, `vgf_mirar.py`, `vgf_crudo.py`, `vgf_humano.py`, `vgf_validar.py`, `vgf_lotes.py`, `vgf_fuentes2.py`, `vgf_ucsd.py`, `verificar_quinn.py` y `secrecion.py` |
| Etiquetas y sesgo de captura | `etiquetas_extraer.py MTG DFC STG HIP 188545 157827 147528 129308 46`, `etiquetas.py`, `cotas.py` y `riesgo.py` |
| Cognición en la serie de péptidos de Chicago | `clinica_chicago.py`, `balance.py`, `chicago_predecir.py`, `chicago_control.py`, `tac1.py`, `traslado.py`, `verificar_chicago.py`, `clinica_seleccion.py` y `solapamiento.py` |
| Fracción sináptica y seguimiento | `sinapsis_fuentes.py`, `fraccion_sinaptica.py`, `sinaptica_contraste.py`, `verificar_sinapsis.py`, `trayectoria_proteica.py`, `trayectoria_modelo.py`, `cribado_prediccion.py`, `pareja_proteinas.py` y `sinaptica_influencia.py` |
| Vuelta a Seattle | `pareja_seattle.py`, `memoria_nptx2.py`, `seleccion_sst.py`, `precision_modalidades.py` y `precision_pareada.py` |
| Memoria en Chicago | `cohortes_memo.py`, `memoria_externa.py`, `rosmap_sst.py`, `rosmap_control.py` y `subsst_rosmap.py`. Los dos primeros obtienen las fuentes. |
| Regiones y subtipos | `rosmap_puente.py`, `regional_memoria.py`, `subsst_extraer.py`, `subsst_asignar.py`, `control_subsst.py`, `control_cinco.py` y `capas_memoria.py` |
| Sst, Lamp5 e imagen | `lamp5_modelo.py`, `lamp5_validar.py`, `imagen_razon.py`, `calibrar.py`, `marcador_tejido.py` y `seleccion_imagen.py` |
| Posiciones y cortes recuperados | `control_xy.py`, `xy_geometria.py`, `xy_contrastes.py` y `xy_repeticion.py`. Se preserva la selección de 48 cortes. Se escriben dos cachés nuevas en el directorio de datos externo. Las uniones de celdas y las claves de persona quedan fuera del ZIP. |

### Controles posteriores y anatomía

* `python control_metadatos.py` coteja las claves con la [lista publicada por Allen](https://brain-map.org/consortia/sea-ad/our-data). El lector comprueba la huella del PDF `fuentes_aux/registro_allen.pdf` y, si falta, intenta leer el documento público de la URL indicada en el script. Requiere pypdf. Tras los pasos multirregionales ejecutar `python repetir_sage.py` para las tres versiones de los cálculos sensibles a V1C. La estimación predeterminada excluye siete bibliotecas dudosas. El script comprueba que las otras estimaciones se conservan.
* `python externos_tejido.py` procesa GSE118553, GSE261817 y la serie de Allen. Precisa la estructura de `datos16/replica` y sus archivos según el manifiesto, el diccionario de genes y el panel extraído de Green. La variable `DATOS16` permite cambiar esa ubicación. Los enlaces a las matrices y sus huellas están en `res/tejido_externo_fuentes.tsv`.
* `python descargar_mathys.py` obtiene en `fuentes_aux/` las tablas públicas de Mathys y las anotaciones compartidas por UCSC. Las huellas están comprobadas en la descarga. Ejecutar `python mathys_asignar.py` con los nueve agregados inhibitorios del inventario de Seattle y después `python mathys_clinica.py`. El primer script determina las correspondencias sin consultar las categorías diagnósticas del estudio de Chicago. Las tablas de cobertura y edad solo exponen los grupos con patología AD. El control de grupos muestra la incertidumbre al comparar edades comunes.
* `python volumen.py`, `python mri_seleccion.py` y `python conjunto_grupos.py` usan los resultados de la calibración, las dos etiquetas de la auditoría espacial y la resonancia post mortem. El ajuste inicial usa tres medidas. En la selección interna hay 34 regiones. En los grupos reservados hay 33 porque se retira la región con un valor cero. Se puede fijar `OPENBLAS_NUM_THREADS=1` para evitar sobrecarga en las matrices pequeñas.
* Los contrastes se especifican en `CONTRASTE_METADATOS.md`, `CONTRASTE_TEJIDO_EXTERNO.md`, `CONTRASTE_MATHYS_MT.md`, `CONTRASTE_MRI.md`, `CONTRASTE_MRI_ELECCION.md` y `CONTRASTE_CONJUNTO.md`. Cada documento declara los resultados ya conocidos. Las ampliaciones no convierten un hallazgo elegido en las mismas personas en una confirmación independiente.

### Repetir el contraste clínico de Chicago desde su fuente

Los suplementos proceden de [Green y colaboradores en Nature](https://www.nature.com/articles/s41586-024-07871-6). Tras extraer el ZIP, desde el directorio raíz, basta con Python 3.10 o posterior. Se puede usar `python -I -S -X utf8 reproducir_rosmap.py --descargar` para obtener los dos suplementos públicos necesarios si faltan. Se guardan en `literatura/`. El modo sin red es `python -I -S -X utf8 reproducir_rosmap.py --carpeta RUTA`, donde RUTA es el directorio que contiene `41586_2024_7871_MOESM3_ESM.xlsx` y `41586_2024_7871_MOESM5_ESM.xlsx`, tablas suplementarias 1 y 3. Se comprueban las huellas SHA-256 de ambas hojas y se reconstruyen cuatro modelos leyendo el XML y aplicando ortogonalización de Gram-Schmidt. El programa comprueba 32 valores con `res/rosmap_modelos.tsv`. Imprime estadísticas agregadas. Si los autores reemplazan un suplemento hay que revisar las diferencias antes de modificar las huellas.

Las dos muestras son distintas, pero el método indirecto se entrena con datos del mismo programa de investigación. El desenlace es la pendiente de cognición global. Las estimaciones de Seattle con seguimiento de memoria y los datos de Chicago no deben combinarse en un único tamaño muestral.

### Repetir el contraste temporal sin el entorno del proyecto

Desde la carpeta del ZIP extraído, ejecutar `python -I -S -X utf8 reproducir_temporal.py --descargar` para obtener, si faltan, las dos tablas públicas de [Mathys y colaboradores](https://compbio.mit.edu/ad_multiregion/). Se verifican sus huellas antes de escribir en `fuentes_aux/`. Se puede ejecutar sin red con `python -I -S -X utf8 reproducir_temporal.py --carpeta RUTA` si RUTA contiene `Mathys_T1.tsv` y `Mathys_UCSC.tsv` según `res/mathys_fuentes.tsv`. Con Python estándar se reconstruyen los cuatro grupos predefinidos y se comprueban 26 valores del temporal y del contraste entre regiones. Los dos verificadores clínicos usan las claves anonimizadas únicamente dentro de la publicación de origen y solo imprimen resultados agregados.

### Entrega y comprobación

La síntesis en PDF se crea con `python sintesis.py` en un entorno con ReportLab 4.4.9 y pypdf 6.21.4 y las fuentes de Windows Segoe UI y Georgia. Este generador usa las tablas agregadas. Para la entrega se han inspeccionado las dos páginas renderizadas con Poppler. El empaquetado requiere el PDF ya generado.

Con las cachés del estudio, `python indice_genes.py` crea el índice de búsqueda y `python construir.py` reconstruye las ocho páginas en la carpeta `outputs` del proyecto. Cada una funciona localmente, sin enviar la consulta a un servidor. El buscador de ARN necesita un navegador moderno que incluya `DecompressionStream`. Los enlaces a las publicaciones solo se abren cuando se eligen. Las páginas ensambladas se entregan aparte de las plantillas.

Las pruebas de navegador utilizan Node 22.13.1, Puppeteer 24.4.0 y Chromium en modo sin interfaz. Se puede definir `CHROMIUM_HEADLESS` con la ruta del ejecutable. Ejecutar `node test_portada.cjs --final`, `node test_genes.cjs`, `node test_atlas.cjs --final`, `node test_proteinas.cjs`, `node test_memoria.cjs`, `node test_tejido.cjs`, `node test_contrastes.cjs` y `node test_enlaces.cjs --final` desde la carpeta de trabajo. El último comprueba también que el ZIP esté disponible. La prueba del buscador de tablas de la copia extraída es `node test_portatil.cjs RUTA`. Para los enlaces de esa copia, `INFORMES_PORTATILES` debe apuntar al directorio absoluto de sus ocho informes. Las pruebas verifican cifras, opciones de los controles, enlaces, carga sin red y anchos de pantalla. Generan capturas locales.

En la carpeta del proyecto, `python exportar.py` convierte tres tablas de la caché a TSV. `python paquete.py` revisa el conjunto permitido, crea un ZIP provisional, comprueba los resultados y lo deja en `outputs` solo si todo coincide. Se puede cambiar la raíz de la caché de exportación con `ESTUDIO_CACHE`. La variable no modifica las rutas locales de los scripts de investigación anteriores. Las versiones del entorno científico se indican en entorno.txt.

## Qué se puede comprobar solo con el ZIP

Extraerlo en una carpeta nueva. Desde esa carpeta ejecutar `python verificar_tablas.py` con Python 3.10 o posterior. El verificador usa la biblioteca estándar y se ejecuta sin red. También admite como argumento la ruta de un ZIP sin extraer. El fichero `INVENTARIO.tsv` contiene las huellas SHA-256 de los archivos empaquetados y sus tamaños. El inventario local externo, en `manifiesto.tsv` de la carpeta de trabajo, incluye la huella del propio ZIP y los ocho informes.

- La verificación comprueba tamaños, huellas, la descomposición de proporción y marcador, los filtros, el número de selecciones, los errores relativos y la incertidumbre entre técnicas. Se vuelven a formar las 412.237 conjunciones a partir de sus dos probabilidades. También se vuelven a combinar 2.752 estimaciones de dos cohortes mediante varianza inversa.
- El ZIP contiene una copia autónoma de los ocho informes de consulta y los resultados agregados en `res/`, código de cálculo, plantillas, pruebas, definiciones, protocolos y parámetros numéricos de los modelos en `modelos/`. Los archivos NPZ se leen con `numpy.load(..., allow_pickle=False)`. Cada una de las siete redes de ARN necesita su selección de columnas y las representaciones originales. Las 21 redes de ATAC necesitan los paneles de picos y proyecciones correspondientes. Ninguna de las dos familias es un modelo clínico listo para usar.
- Se omiten datos por persona, matrices de origen, uniones privadas de muestras, historiales clínicos individuales, predicciones por núcleo, copias de artículos, dependencias, perfiles y hojas crudas. El archivo de influencia que identifica a la persona omitida tampoco se distribuye. El verificador numérico no sustituye al entrenamiento ni puede confirmar el enlace de datos de cada donante. Para reconstruirlos hacen falta los archivos originales, sus versiones y los módulos de los proyectos previos citados arriba.
- Una huella local registra el contenido de un fichero. No acredita su fecha de creación ni equivale a un registro previo público. No se debe cambiar la versión de las matrices o las anotaciones y suponer que los índices de genes y las etiquetas conservarán sus significados.

### Orientación en las tablas

| Pregunta | Dónde mirar primero |
| --- | --- |
| ¿Qué cambio se asocia a tau en el temporal medio? | `partes_ARN`, grupo RNA_pred, tipo Sst, ajuste tau y medida detection. Las tres filas contienen proporción, detección y producto. El cambio está expresado en porcentaje relativo. |
| ¿Qué se queda fuera del filtro? | `filtro_resumen`, `filtro_estratos`, `cotas`, `segunda_lectura` y `ocultos`. Hay que distinguir la etiqueta ausente del resultado negativo. |
| ¿Qué clase selecciona el modelo sin conocer cada puntuación? | `memoria_seleccion`. La fila `tipo=elegida` evalúa el procedimiento completo. El resto de filas evalúan cada clase impuesta y cuentan cuántas veces habría sido elegida. `memoria_estabilidad` y `precision_*` muestran otras formas de reservar o muestrear. |
| ¿Qué señales pasan los dos criterios de compensación? | `compensacion`, filas de la variante principal con `fijado=True`. `barrido_unido` contiene los 412.237 contrastes, la corrección por clase y global y sus cruces con otros datos. `todos_chicago` son las 245.066 estimaciones de ARN del origen procesado. Pueden corresponder varias a la misma prueba de Seattle. Hay 144.886 coincidencias en las filas de Seattle. |
| ¿Qué se conserva entre regiones? | `firma_completa` contiene 269.352 filas de distintas combinaciones y ajustes. El número de genes únicos es menor. `diez_*` y `zona_*` describen las personas, regiones y medidas que se pueden contrastar. |
| ¿Cómo se compara el ARN con proteínas o péptidos? | `peptidos*`, `vgf_*`, `secrecion_*`, `clinica_*`, `solapamiento` y `sinaptica_*`. Los dos últimos estudios de Chicago pueden compartir donantes. |
| ¿Qué ocurrió con VGF y NPTX2 fuera de la búsqueda inicial? | `trayectoria_*`, `pareja_*`, `sinaptica_pred_panel` y `memoria_barrido`. Conservar el desenlace, versión, grupo y ajuste al comparar resultados. |
| ¿Qué se sostiene en el prefrontal de Chicago? | `rosmap_cobertura`, `rosmap_modelos`, `rosmap_original`, `rosmap_concordancia`, `rosmap_conjuncion` y `rosmap_interna_dos`. En `memoria_externa_fuentes` y `memoria_fuentes` se registran las fuentes. |
| ¿Qué cambia en función de la región y el subtipo? | `rosmap_pares`, `regional_sst`, `regional_tipos`, `regional_trio` y `subsst_*`. Para exclusiones mirar `subsst_excluir`, `subsst_trios` y `subsst_complemento`. |
| ¿Se observa el cociente Sst/Lamp5 en imagen? | `lamp5_seleccion`, `lamp5_ajustes`, `lamp5_diferencia`, `capas_*`, `imagen_acuerdo`, `imagen_suma`, `imagen_repite` e `imagen_recuento`. La proporción de cada clase y su densidad por superficie responden a preguntas distintas. |
| ¿Qué queda a densidad parecida? | `marcador_imagen`, `marcador_comparacion`, `contraste_*` y `xy_tau`. Usar `rango=comun` para comparar en la escala de 82 personas. En `rango=propio` se recalcula la escala en cada grupo. |
| ¿Cómo se estimó la densidad? | `calibrar_pesos`, `calibrar_tejido`, `calibrar_memoria`, `calibrar_rango`, `marcador_memoria` y `xy_validacion`. La variable `dens_s` corresponde a la densidad por capas en escala logarítmica. |
| ¿Cómo se pasó de 48 a 54 cortes? | `xy_perfiles`, `xy_cobertura`, `xy_etiquetas`, `xy_pares` y `xy_cuartiles`. La revisión de ambas etiquetas se presenta en `xy_acuerdo`, `xy_memoria` y `xy_tau`. El grupo ampliado incluye al original. |
| ¿Qué cambió en la corteza visual? | `metadatos_comprobados`, `diez_pares`, `diez_cromatina` y `vgf_cromatina`. Los sufijos `_previo` y `_aviso` permiten repetir las comparaciones de asignaciones. |
| ¿Qué ocurre al comparar con la resonancia? | `mri_principal`, `mri_bloques`, `mri_regiones`, `mri_eleccion` y `mri_histologia`. `conjunto_grupos` resume los 200 repartos. `conjunto_opciones` cuenta las elecciones. Los repartos conservan las mismas personas. |
| ¿Hay tejido temporal en otras cohortes? | `mathys_clinica`, `mathys_exacta` y `mathys_seis` comparan subtipos entre grupos. `tejido_externo` estudia la expresión en tejido mixto y `tejido_externo_control` los análisis de sensibilidad. |

Para todas las tablas, `n` se interpreta según la unidad de cada análisis. `li` y `ls` son los extremos de intervalos cuya construcción se explica en el método. `r` es una correlación, generalmente parcial. `q` solo tiene sentido dentro de su familia de pruebas. Un porcentaje de reducción de RMSE positivo significa menor error de reconstrucción retrospectiva. No es un porcentaje de mejora clínica.
