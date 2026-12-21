[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Atlas de proteínas, comparación clínica y vesículas

[Lectura de resultados](R6_NOTA_ATLAS.md) · Registro cuantitativo (`REGISTRO_185.md`) · [Actividad de la bomba en vesículas](R6_NOTA_VESICULAS.md)

## Repetir el cálculo principal

Python 3.12 y las cuatro dependencias indicadas en `requirements.txt`. Desde la carpeta donde se extrae el ZIP, se puede ejecutar `python auditar_atlas.py --descargar`. Se descargan diez Excel públicos de PMC y PRIDE, 270.157.790 bytes en total. El mayor es el de Banner y ROSMAP. Si se desea omitir solo ese fichero y los 14 contrastes de diagnóstico de sus dos colecciones se puede añadir `--sin-clinica`. Sin red, la opción `--entradas "carpeta A" "carpeta B"` admite una o varias carpetas de fuentes ya descargadas. Admite los nombres originales o los registrados en `resultados/pv_sub_fuentes.tsv`. No usar la opción de optimización `-O`, pues se perderían comprobaciones.

El lector verifica el manifiesto y las diez huellas de origen, recalcula las cifras y compara con las tablas históricas. Escribe las salidas agregadas en `recalculo`. El subdirectorio `lector` contiene copias de trabajo de seis ficheros de ratón. El programa no sube ni envía datos. La descarga está limitada a las dos fuentes públicas indicadas en el manifiesto y se detiene si cambia el contenido.

## Alcance de la reproducción autónoma

- En ratones del subículo verifica los dos libros, el momento de referencia de las 45 proteínas, 102 comparaciones de escalas, filtros y edades y los cambios relativos de la maquinaria de GABA y las referencias presinápticas.
- Del [atlas de microdisección](https://www.ebi.ac.uk/pride/archive/projects/PXD081647) se vuelven a cruzar muestras y metadatos. Se calcula todo el barrido de 3.855 proteínas con 131.072 cambios de signo, una segunda enumeración aprovechando la simetría y las alternativas de centrado. Se comprueban también los cuatro grupos de diferencias pareadas entre lugares, los perfiles conjuntos y los 36 resultados de las pruebas contra los animales silvestres de la misma edad.
- Se reconstruyen 42 comparaciones en las tres series de autopsias a partir de las intensidades de los recortes de las mismas personas. En el piloto de 2022 se utiliza la hoja sin imputación. La única entrada sin nombre de 2026 y el código textual `NA` de 2022 se conservan como tales para reproducir los nombres de origen. Ninguna de las dos entra en las correspondencias MGI de los marcadores.
- En la hoja 2 del [suplemento de Johnson y colaboradores](https://pmc.ncbi.nlm.nih.gov/articles/PMC8825285/) reconstruye 14 efectos de estado cognitivo, con lotes y los mismos marcadores de tejido, errores HC3 y comparación con las estimaciones originales. Las 130 personas de Banner y las 228 de ROSMAP cumplen el requisito de estar en un lote con ambos diagnósticos. Las muestras normales se excluyen de este contraste. No se convierte cada proteína en un sujeto estadístico.

## Qué está congelado

El mapa de accesiones a genes de las series humanas `pv_sub_humanas.tsv` incluye solo claves de proteína y anotaciones. Los nombres se fijaron con las reglas de las investigaciones previas, dando prioridad a la accesión canónica para genes de MitoCarta y promediando en log₂ las entradas asignadas a un gen. Las correspondencias de las especies en `pv_sub_mgi.tsv` son las 4.730 necesarias para los perfiles de ratón. Proceden del informe [HOM_MouseHumanSequence.rpt](https://www.informatics.jax.org/downloads/reports/HOM_MouseHumanSequence.rpt) con huella `6682da058a9459a6236a65dd0c99d1f7ac02fa04d1ea0f68f6b2875f6e34457b`. Se exige una única entrada de cada especie por clase y símbolos sin ambigüedad. El lector autónomo toma estas anotaciones y vuelve a calcular los resultados a partir de las intensidades originales. No actualiza los nombres desde una versión posterior de las bases de datos.

Las tablas adicionales incorporan los emparejamientos de grupos de proteínas, variaciones metodológicas, controles clínicos alternativos, referencias de tipos celulares, datos de otras regiones, HOPS y la sensibilidad de los modelos de mezcla celular. El manifiesto comprueba su integridad. Repetir esas extensiones requiere las demás fuentes y dependencias locales del proyecto. Se conserva el código en `analisis_proyecto`. Los datos de actividad del estudio de [JCI Insight](https://insight.jci.org/articles/view/202983) tienen un paquete de reproducción separado. Los documentos de `decisiones` reflejan qué se había observado y qué se decidió antes de cada nuevo cálculo. No son un prerregistro público ni constituyen corrección global por todo el proyecto.
