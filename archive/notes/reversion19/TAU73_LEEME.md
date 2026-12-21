[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Repetir el análisis de tau, frecuencia y patrón de respuesta

**21 de diciembre de 2026.** [Lectura conjunta](TAU73_CONTEXTOS_NOTA.md) · [Harris](TAU73_HARRIS.md) · [Meftah](TAU73_MEF.md) · [Ellingford](TAU73_ELLINGFORD.md) · [Frecuencia y región](TAU73_TASAS.md).

El paquete reúne 24 programas y módulos, 119 tablas de resultados de referencia, tres índices de origen y las notas de decisiones y comprobación. La comparación entre ratones no sustituye la replicación en personas. No contiene recomendaciones de tratamiento, archivos clínicos, hojas de cálculo originales, programas de terceros ni macros de libros de datos.

## Verificación

Extraer el ZIP en una carpeta nueva. Desde esa carpeta, en un entorno de Python 3.12 de 64 bits, se puede verificar el contenido con la biblioteca estándar.

```
python tau73_repetir.py
```

Para el cálculo hacen falta las bibliotecas de la lista de versiones probadas (`TAU73_requisitos.txt`), acceso a los depósitos de origen y una carpeta de salida **que todavía no exista**. Se probó Python 3.12.9 sobre Windows. Si las versiones no existieran para otra plataforma, revisar manualmente el resultado al cambiar la versión. En un entorno virtual dedicado, con Python activo, las órdenes son las siguientes.

```
python -m pip install -r TAU73_requisitos.txt
python tau73_repetir.py --salida ../repeticion_tau
```

La descarga original numérica suma 3.441.966 bytes en 46 archivos. Si ya están descargados con sus nombres de trabajo, se puede añadir `--fuentes ../repeticion_tau/fuentes` a una orden con otro destino nuevo. Se comprobarán los archivos y se descargarán solo los que falten. Las comparaciones usan aserciones. No desactivarlas con la opción de optimización. Las rutinas nunca ejecutan el código de los depósitos.

El programa crea un directorio con las copias de trabajo, los registros `logs`, las tablas `res` y la comparación `reproduccion.tsv`. Compara los nombres, dimensiones y encabezados, exige igualdad de campos de texto y permite diferencias numéricas de hasta 10⁻⁹ absolutas o 10⁻⁷ relativas para contemplar bibliotecas distintas. Informa aparte de las diferencias de bytes y de cada huella SHA‑256. En nuestra repetición (`TAU73_REPRODUCCION.tsv`) las 119 tablas, 106.808 celdas de datos, coincidieron byte por byte. La igualdad reproduce el cálculo, sin probar sus supuestos. Los archivos `.sha256` asociados a las notas de decisiones corresponden a su versión escrita en cada etapa. No constituyen un prerregistro público.

## Procedencia y alcance

* Harris y colaboradores, [Cell 2025](https://doi.org/10.1016/j.cell.2025.04.006). Se recuperan 38 libros de [Zenodo 15044305](https://zenodo.org/records/15044305). Inventario y huellas (`tau73_xls_origen.tsv`). La lectura documental del [código de autores](https://zenodo.org/records/15044381) informa la especificación del modelo. La implementación de contraste se incluye aquí por separado. Índice de ese depósito (`tau73_indice_15044381.tsv`).
* Meftah y colaboradores, [Communications Biology 2026](https://www.nature.com/articles/s42003-026-09918-y). Un libro de [Mendeley Data, versión 1](https://data.mendeley.com/datasets/dpy4jt7d7v/1) y una [tabla estadística de la publicación](https://pmc-oa-opendata.s3.amazonaws.com/PMC13195132.1/42003_2026_9918_MOESM3_ESM.xlsx). Las condiciones de uso del depósito se aplican al material de origen. Se incluyen estadísticas calculadas y lectores, sin redistribuir el conjunto CC BY-NC-ND.
* Ellingford y colaboradores, [Neuron 2026](https://doi.org/10.1016/j.neuron.2026.02.027). Figuras 1, 2, 6, 7, S2 y S7 del [depósito de Prism](https://doi.org/10.5281/zenodo.18623500). Se comprueba por SHA‑256 cada archivo de trabajo.
* Dougalis y colaboradores, [prepublicación](https://doi.org/10.1101/2025.01.07.630516). Lectura contextual, sin reproducción de datos originales. Los tres borradores de consulta se quedaron en local.

Para interpretar una fila, identificar la zona, grupo, etapa, unidad de análisis, estado, ventana y escala de la nota correspondiente. Los índices expresados en raíz y los físicos de Ellingford no se mezclan. Las formas de tau y los distintos umbrales de una misma serie tampoco se suman como observaciones independientes. Una prueba exploratoria seleccionada tras leer una figura no adquiere carácter confirmatorio al repetir sus cálculos.
