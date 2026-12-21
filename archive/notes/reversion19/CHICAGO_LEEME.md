[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Contrastes clínicos del giro angular con los datos públicos

El punto de partida es [la nota de Chicago](R6_NOTA_CHICAGO.md). La [auditoría de la tabla de grupos](MORGAN_CRUCE.md) y el registro (`REGISTRO_198.md`) distinguen comprobaciones directas, modelos condicionales y extensiones externas. Los modelos sin ambos términos técnicos se dejan por trazabilidad. Para los efectos de clase se priorizan los archivos `vf_tecnica_*`.

## Comprobar la reconstrucción

En una carpeta nueva con Python 3.12 y las versiones de `requirements.txt`, sin la opción de optimización `-O`, ejecutar

```text
python -m pip install -r requirements.txt
python cotejar_chicago.py --descargar
```

El programa comprueba las huellas SHA256 del paquete y obtiene por HTTPS únicamente las 18 entradas enumeradas en `entradas.tsv`, unos 19,4 MB, salvo las que ya estén en `originales`. Verifica sus tamaños y huellas. Se puede usar una carpeta existente con `python cotejar_chicago.py --entradas CARPETA` sin descargar. Si una web cambia, se precisa la versión indicada. No se envían datos de la investigación. Solo se guardan resultados agregados del análisis. Respétese el régimen de cada fuente, especialmente para los datos de personas.

Las salidas nuevas se encuentran en `recalculo`. Se comparan con los 69 TSV de `resultados`, con tolerancias absoluta 2 × 10⁻⁹ y relativa 3 × 10⁻⁷. En equipos que usen otra biblioteca matemática pueden variar los últimos decimales. Las semillas están fijadas en el código. Los contrastes por pareja y los barridos de 19.999 réplicas son la parte más lenta. Los archivos `ct_vectores.tsv` y `vf_ref.json` fijan proyecciones y referencias de otros análisis. No son historia clínica.

## Guía de lectura

* `verificar_morgan.py` comprueba el cruce directo de los dos CSV sin bibliotecas externas. `vf_tablas.py`, `vf_proyeccion.py` y `vf_comprobar.py` reconstruyen los estadísticos bajo los supuestos explicitados en la nota de cruce. Las estimaciones de errores de estas tablas son para el modelo publicado. No incorporan de forma retroactiva la corrección por canal y lote.
* `vf_tecnica.py` presenta el rango, la comparación media ajustada entre clases, los contrastes por estrato, la interacción, las rotaciones y la validación interna por lote. En el barrido alfabético `CCK` menos `VGF` lleva el signo opuesto al panel `VGF_CCK`. Un efecto log₂ positivo del segundo implica una razón mayor en el grupo de mejor estado clínico. Las filas de barrido conservan puestos y correcciones calculados con el universo completo y solo se muestran los primeros y los controles seleccionados.
* `vf_dentro.py` separa la variación entre clases de la variación dentro de clase mediante productos cruzados de grupo. El control `ninguno` conserva el ajuste publicado por el otro índice clínico y las covariables. Suprime ajustes moleculares adicionales.
* `vf_localizar.py` contrasta las posiciones de los fragmentos. `vf_lcr.py` analiza un conjunto distinto de líquido cefalorraquídeo. Las mediciones no son intercambiables.
* Los archivos de `decisiones` conservan su fecha relativa en los textos, incluidas las vías descartadas. Las sumas SHA256 verifican la integridad y no certifican prioridad científica.

El paquete reproduce las tablas de Chicago y las posiciones en los precursores. Las comparaciones externas en tejido descritas en el apartado 201, las cifras MSF y la relectura de RAW pertenecen a análisis separados del mismo proyecto. [Depósito de masas](https://proteomecentral.proteomexchange.org/cgi/GetDataset?ID=PXD037367) · [Estudio peptidómico](https://doi.org/10.1038/s41598-024-57104-z).
