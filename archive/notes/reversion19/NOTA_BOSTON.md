[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# Dos comprobaciones del depósito de expresión neuronal de Massachusetts

**20 de diciembre de 2026 · Nota técnica de reproducibilidad · Resultados agregados**

[Lin, Chancellor y colaboradores, Cell Reports, 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC12312735/) estudiaron la relación entre tau y vulnerabilidad neuronal en cinco regiones. Al intentar trasladar un resultado del temporal inferior de Seattle encontré dos discrepancias verificables en los datos públicos. Su origen y el alcance en el análisis publicado están sin aclarar. Esta nota no atribuye la causa, no propone una reasignación de muestras ni identifica a nadie.

El contraste se hizo con la matriz de [Zenodo 13222113](https://doi.org/10.5281/zenodo.13222113) y su libro `Table_S1.xlsx`. La matriz contiene 1.111.850 núcleos, 36.601 registros de genes, 20 etiquetas de clase, 30 códigos de donante y 125 muestras. Se pudieron unir exactamente las 125 combinaciones de donante y región con las de la segunda hoja del libro, usando BA20 como ITG y BA46 como PFC. Los recuentos de moléculas por núcleo suman 8.576.655.040 y concuerdan para cada núcleo con `total_counts`.

## 1. El reparto por clase

En la sección de resultados del manuscrito depositado en PMC se atribuyen 662.834 núcleos a 12 clases excitadoras y 449.016 a ocho inhibitorias. Se cuentan todas las filas del objeto antes de ningún filtro adicional.

| Recuento | Manuscrito | Campo celltype |
|---|---:|---:|
| Ocho clases inhibitorias | 449.016 | 411.320 |
| Otras doce clases | 662.834 | 700.530 |
| Total | 1.111.850 | 1.111.850 |

Se cuentan como inhibitorias Lamp5, Lamp5 Lhx6, Pax6, Pvalb, Chandelier, Sncg, Sst y Vip. Ninguna de las 125.970 selecciones posibles de ocho etiquetas completas da 449.016. Se comprueba tanto por enumeración como por suma dinámica de subconjuntos. Al ampliar a diez, existe una sola combinación que sí lo consigue. Son las ocho citadas más ITG/PFC L4 RMST (19.712) y V2/1 L4 LINC02055 (17.984). Hay otra suma exacta de once grupos ajenos a esa división. Que cuadren las cantidades no demuestra qué hizo el código original.

Como comprobación auxiliar, la transferencia de etiquetas a partir de la referencia de Seattle asigna al 99,56 % y al 96,66 % de los dos grupos de capa 4 a subtipos excitadores. En las 67 y 30 combinaciones de persona y región, respectivamente, con al menos 50 núcleos de cada clase, el promedio de logaritmos de SLC17A7 y CAMK2A supera al de GAD1 y GAD2 en 67 de 67 y 30 de 30. Esta es una comprobación de marcadores y no una prueba fisiológica independiente.

Reclasificar hipotéticamente esos dos grupos movería la fracción inhibidora de 36,99 % a 40,38 % global, de 42,51 % a 45,10 % en temporal inferior, y de 22,49 % a 28,58 % en V1. La diferencia no tiene por qué afectar a análisis que usen las 20 etiquetas directamente. La proporción de L2/3 IT entre todos los núcleos neuronales, por ejemplo, es idéntica en ambos recuentos.

## 2. Coherencia entre los dos ficheros

Como control habitual de alineación entre tablas de expresión y metadatos se compararon patrones agregados de XIST y de cinco genes del cromosoma Y con el campo `Sex` de la hoja de donantes. El [uso en control de calidad de estudios transcriptómicos](https://f1000research.com/articles/5-2103/v2) tiene limitaciones biológicas y técnicas. Es una señal de control de archivos. No constituye una inferencia sobre la identidad, el fenotipo o el historial de una persona.

* Se sumaron las moléculas en todos los núcleos por muestra. Se comparó XIST con la suma de RPS4Y1, DDX3Y, KDM5D, UTY y EIF1AY. El signo de la diferencia es constante en todas las regiones disponibles de los 30 grupos de donante. Coincide con la codificación esperada en 99 de 125 muestras y difiere en 26, pertenecientes a seis grupos completos.
* En un cálculo aparte, se dividieron los niveles de XIST y los de la suma de marcadores Y por separado en dos grupos sin usar la etiqueta del libro. Los dos criterios moleculares concuerdan en 124 de 125 muestras. Ambos difieren del campo en 26. Con umbrales de lectura sencillos se obtienen las mismas seis discrepancias persistentes. No se usaron señales de tau ni el resultado de MPC2 para formar estas agrupaciones.
* Dos lectores independientes del Excel, Calamine y openpyxl, coinciden en los 4.270 valores con contenido, incluidas las dos columnas que vinculan las hojas. Al comparar las columnas técnicas de la segunda hoja con la matriz, las correlaciones de rangos son de 0,918 para número de núcleos, 0,943 para la mediana de UMI y 0,936 para la de genes. Es razonable que los recuentos previos y posteriores a los filtros difieran. Estas comprobaciones respaldan la correspondencia técnica de la segunda hoja con la matriz. No aseguran la alineación de los rasgos clínicos de la primera hoja.

## 3. Qué cambia en este estudio

La comprobación externa prevista en interneuronas LAMP5 del temporal inferior conserva la unión por los campos del depósito y no alcanza el criterio. El r parcial de MPC2 frente a tau AT180 es +0,340 en 24 personas y +0,285 en las 20 que quedan al retirar los casos discordantes con ambas firmas. En Seattle era −0,629 con AT8 en 42 personas. Se trata de tinciones distintas. El sentido del control positivo de la proporción de L2/3 IT sobre todas las neuronas frente al logaritmo de pT231/tau total también se mantiene al excluir los perfiles discordantes. Ni la retirada ni la concordancia de un marcador permiten certificar la ausencia de otras incidencias.

Estas cifras no permiten saber si hay una diferencia de versiones, un error en una sola columna, una desalineación de las dos hojas, una variación biológica, una discrepancia de etiquetas moleculares u otra explicación. Su resolución requiere una aclaración del depósito o un contraste por sus responsables con la tabla original. Hasta entonces conviene tratar las asociaciones que dependen de la unión entre tablas como provisionales. Tampoco se sabe si los análisis publicados utilizaron la misma versión. La lista consultada en Zenodo incluye cuatro archivos, sin un programa de recuento separado que permita aclararlo. No se ha contactado a terceros.

## Reproducción mínima

Descargar de [Zenodo](https://zenodo.org/records/13222113) el libro y `manuscript.h5ad.gz` y descomprimir este último. La matriz ocupa 40.046.231.122 bytes. Con Python 3.12 y las bibliotecas numpy, h5py y openpyxl, ejecutar en una carpeta con las tres piezas el siguiente comando. No necesita datos de pacientes propios, red durante el cálculo ni archivos del resto de este proyecto.

```text
python auditar_boston.py manuscript.h5ad Table_S1.xlsx --verify-h5
```

El código solo emite resultados agregados. Comprueba los grupos de etiquetas, la suma de todas las cuentas por núcleo y la consistencia molecular con varios criterios. Las tablas de sensibilidad adicionales proceden del análisis extendido. Las huellas de la descarga se calcularon durante la lectura y la descompresión. La comprobación de la huella de la matriz se puede repetir con la opción mostrada.

| Archivo | SHA-256 |
|---|---|
| Table_S1.xlsx | `f0958852e74591cb33c0177d33358e2876cd02e92e83da803f3b79eca8221592` |
| manuscript.h5ad.gz | `fd3550003a394908e4be347b802b8c7d47deeb94036d41ef11d454be8d25b1a8` |
| manuscript.h5ad | `12fc25df3f20fb3aefafd0c1597f554b4d83dba329b560cd55fb697780a9f175` |

### Aclaraciones que resolverían las dudas

1. ¿Se calcularon las cifras globales de excitadoras e inhibitorias con la misma columna de 20 etiquetas de clase que hay en el archivo depositado? ¿Qué agrupación se empleó para las comparaciones de vías entre tipos?
2. ¿Se pueden unir directamente DonorID de la matriz, Donor_ID de la segunda hoja y Donor ID de la primera? ¿Coinciden las tres versiones de los códigos?
3. ¿Hay una tabla de metadatos revisada, una versión de los archivos o un programa de análisis que permita repetir los recuentos y aclarar la diferencia sin divulgar otros datos individuales?
