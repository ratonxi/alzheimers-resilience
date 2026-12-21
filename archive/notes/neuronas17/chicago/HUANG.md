[Archivo de investigación](../../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# ¿Permite S19 comprobar la vía de triglicéridos?

**No se dispone de una puntuación específica de la vía en ROS/MAP S19.** La hoja Figure 4a del libro de Huang (`41467_2023_38376_MOESM3_ESM.xlsx`) define nueve agrupaciones. S19 aporta las puntuaciones de los módulos por muestra. Los [métodos](https://pmc.ncbi.nlm.nih.gov/articles/PMC10182086/) indican que, en las cohortes externas, se descartaban las proteínas ausentes en todos los individuos y se imputaban valores parciales. La correspondencia calculada se refiere a la definición inicial. La hoja no documenta los miembros efectivos de cada puntuación externa.

Se contrastaron los 26 símbolos de Seattle (`huang_26.tsv`) de REACTOME_TRIGLYCERIDE_METABOLISM con los nombres cortos de UniProt de la figura. De 3.964 entradas se reconocieron 3.852 nombres y 3.845 contenían al menos un gen primario. Al retener únicamente las correspondencias uno a uno quedaron 3.826 genes. Se usó la lista humana revisada de UniProt 2026_04, posterior a la de Huang (2022_01). Los nombres sin correspondencia pueden reflejar cambios entre versiones.

De los 26 se pudieron asignar 14. ME1 incluye 10, ME5 incluye 2 y ME3 y ME4 incluyen uno cada uno. ME1 tiene 1.512 genes inequívocos, de los que esos 10 representan el 0,66 %. En el fondo completo la cola superior hipergeométrica es 0,0158 para ME1 y q = 0,142 tras aplicar Benjamini–Hochberg en las nueve agrupaciones. Al exigir que el fondo también esté medido en Seattle, p = 0,0252 y q = 0,227. Resultados completos (`huang_enriquecimiento.tsv`).

La cobertura parcial, la amplitud del módulo y la falta de enriquecimiento tras el ajuste impiden interpretar ME1 como una prueba de esta vía. No se contrastaron las puntuaciones de S19 con el grupo clínico. Se necesitarían abundancias por persona para los genes de interés y un modelo de lesiones y covariables. El cruce se reproduce con `python -B huang.py` y la instantánea de UniProt (`uniprot_humano.tsv`) cuyo origen se detalla en huang_fuentes.tsv.

## Miembros de las nueve agrupaciones

Todos los mnemónicos (`huang_mnemonicos.tsv`) provienen de Figure 4a, filas 11–3974, columnas A–C. Se busca la igualdad exacta del nombre con la entrada humana de UniProt sin el sufijo _HUMAN. Se mantiene la etiqueta primaria original junto con el símbolo normalizado a mayúsculas. La tabla para comparar genes (`huang_modulos.tsv`) retiene únicamente símbolos que aparecen como gen primario individual de una sola entrada entre las 3.964. Se excluyeron 112 mnemónicos sin entrada, siete sin gen primario, once con múltiples genes y ocho que repetían símbolo en la definición. Estas últimas incluyen tres pares dentro del mismo módulo (SIRPB1, NRXN2 y NRXN3) y un par entre módulos (NRXN1, con NRX1A en ME1 y NRX1B en ME0). No se eligió una isoforma en función del resultado.

| Grupo | Entradas del libro | Genes unívocos | También en Seattle |
|---|---:|---:|---:|
| ME0 | 1.491 | 1.458 | 1.308 |
| ME1 | 1.549 | 1.512 | 1.413 |
| ME3 | 319 | 311 | 275 |
| ME4 | 185 | 183 | 159 |
| ME5 | 181 | 175 | 140 |
| ME6 | 80 | 80 | 55 |
| ME7 | 62 | 57 | 8 |
| ME8 | 51 | 5 | 2 |
| ME9 | 46 | 45 | 4 |

El [artículo de Huang y cols.](https://pmc.ncbi.nlm.nih.gov/articles/PMC10182086/) indica que M0 reúne proteínas sin asignación y M2 se integró en M1. Para M1 se describen términos de sinapsis, energía, transporte y procesos celulares vinculados a respiración y mitocondrias (figura S12). Para M5 se destacan organización del citoesqueleto de actina, reparación de heridas y detoxificación celular (figura 4e). No se localizaron etiquetas funcionales equivalentes en el texto para los demás grupos. La escasa cobertura de M7–M9 en Seattle impide representar bien la composición de origen. En ME8, 46 de las 51 etiquetas carecen de coincidencia directa en esta versión de UniProt.

Los índices ME de S19 son puntuaciones proteicas calculadas con las proteínas disponibles en la cohorte externa. Una puntuación de ARN construida a partir de símbolos en Seattle no reproduce los pesos del componente de proteínas. Esta tabla documenta la correspondencia de miembros y no presupone equivalencia de las puntuaciones.
