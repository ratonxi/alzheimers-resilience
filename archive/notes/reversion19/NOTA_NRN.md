[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# ¿Se reconoce la respuesta a la neuritina en los cerebros que conservan mejor función?

**Reanálisis del 20 de diciembre de 2026.** La neuritina sigue siendo un candidato biológico para estudiar plasticidad. La señal experimental en este conjunto no aporta una prueba de recuperación de funciones perdidas.

## De dónde sale la lista de 216 proteínas

En el [artículo de Hurst y colaboradores](https://doi.org/10.1016/j.mcpro.2023.100542), la neuritina administrada junto con amiloide protegió las espinas en un modelo de rata. En otro experimento se comparó el proteoma tras la exposición a neuritina frente al vehículo. Se trata de tres y cuatro réplicas **técnicas**. La exposición del experimento proteómico no mide la recuperación de una lesión ya establecida.

Reconstruí los 8.238 cambios y los 8.238 resultados de Student de S15 a partir de las intensidades S14. Hay 996 p nominales inferiores a 0,05, con 507 cambios positivos y 489 negativos. La implementación adjunta de la selección de robustez [ROTS 1.18](https://bioconductor.org/packages/3.12/bioc/src/contrib/ROTS_1.18.0.tar.gz), con la [secuencia pseudoaleatoria de R](https://stat.ethz.ch/R-manual/R-devel/library/base/html/Random.html), reproduce la columna de FDR con error máximo de 5 × 10⁻¹⁰. El ajuste óptimo usa a₁ = 0,08 y k = 875.

El texto describe 216 por debajo del 10 %. En S15, al aplicar literalmente q < 0,10, aparece **una, Zfp423**. Las 215 siguientes están empatadas en 0,101851852. El valor se reconstruye como 22/216 y vuelve a aparecer al cubrir los 35 repartos de las siete columnas. Entre las 216 primeras de ROTS, 202 están en la lista nominal de 996. Redondear el umbral cambia la lectura de la lista. Esta discrepancia es comprobable y su explicación editorial queda abierta. Por sí sola no invalida los otros experimentos de los autores.

## Cruce de las dos direcciones

Usé la respuesta continua de todas las proteínas enlazables, sin NRN1 ni genes usados como referencias de ajuste. Cada vector se limita a sus percentiles 1 y 99, se centra y se normaliza para que los pesos positivos sumen 1 y los negativos −1. Se comprueba cada dirección en las proteínas compartidas. Un cambio porcentual en la proyección equivale al cambio de un cociente ponderado de medias geométricas. No expresa un cambio en función.

| Datos humanos | Genes | Correlación entre cambios | Repartos al menos tan extremos en la proyección directa | En sentido inverso | p inversa con Holm |
|---|---:|---:|---:|---:|---:|
| [Placa frente a vecindad, temporal inferior 2026](https://doi.org/10.1186/s13195-026-02187-1) | 1.777 | −0,209 | 11/35 | 4/35 | 0,343 |
| [Placa frente a vecindad, estudio 2025](https://doi.org/10.1007/s00401-025-02844-z) | 1.050 | −0,266 | 10/35 | 6/35 | 0,343 |
| [Placa frente a vecindad, estudio 2022](https://doi.org/10.1186/s40478-022-01356-1) | 1.049 | −0,181 | 8/35 | 2/35 | 0,229 |
| [ARN de sinapsis de casos incipientes frente a controles](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE12685) | 5.613 | +0,073 | 17/35 | 12/35 | 0,343 |

La proyección directa recalcula el perfil de rata para cada reparto de columnas y compara la magnitud absoluta del cambio humano. La inversa congela cada perfil humano, lo mide sobre las siete columnas de rata y contrasta el valor absoluto de t de Student. Cada recuento incluye el reparto observado. Los 35 repartos suponen intercambiabilidad de las columnas. La prueba comprueba especificidad dentro del experimento técnico y carece de información sobre variación entre animales. Las series de 2025 y 2022 pueden compartir muestras.

En el temporal inferior la proyección directa baja en 85 de 89 pares, media −7,90 %. En las otras series baja en 56 de 60 y en 9 de 10, medias −13,23 % y −9,35 %. Los perfiles de placa y de rata se oponen incluso al ajustar intensidad, número de péptidos y características de las proteínas. Pero también se oponen con varias asignaciones alternativas. Las proteínas mitocondriales contribuyen entre el 19 % y el 35 % del producto inverso total. Eliminar las 996 nominales mantiene correlaciones de −0,139 a −0,182. Esto es compatible con cambios de muchos componentes del tejido.

En los 14 individuos con ARN sináptico se obtiene +0,052 unidades, p de permutación 0,00433 para ese vector elegido. Al comparar las probabilidades, 12 de 35 repartos del experimento de rata dan una p igual o menor. El contraste anterior de 17/35 compara magnitudes. Son preguntas diferentes.

## ¿Distingue quién conserva mejor estado clínico?

Con una firma común de 2.296 proteínas y ajuste por lesión local, composición celular y marcadores sinápticos hay una asociación negativa en ROSMAP frontal (r parcial −0,270, n = 228, Holm 0,0109) y resultados heterogéneos en Banner (−0,027, n = 130), BA37 (−0,212, n = 72) y temporal de Washington (+0,496, n = 29). En este último, la dirección se invierte al ajustar solo por lesión local. La diferencia de BA37 y BA6 en 72 personas no separa los grupos (p = 0,503). En la fracción del giro angular de [Carlyle y colaboradores](https://doi.org/10.1016/j.neurobiolaging.2021.04.012) tampoco lo hace el perfil principal con su cobertura disponible (p = 0,774). Las áreas no representan todas personas distintas. El número de núcleos o de proteínas no multiplica el número de donantes.

## Reproducción

Descargar [mmc11.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC10233303.1/mmc11.xlsx). El programa comprueba su SHA-256. Se necesitan Python 3.12, python-calamine, SciPy, NumPy y pandas.

```text
python auditar_nerve.py mmc11.xlsx --out resultados
python auditar_oposicion.py mmc11.xlsx --out resultados/oposicion.tsv
```

El primer programa vuelve a calcular `nrn_auditoria.json`, `nrn_respuesta.tsv`, `nrn_orden.tsv` y `nrn_ajustes.tsv`. El segundo parte de los cambios agregados en `referencia_humana.tsv` y las siete columnas originales de rata. Recalcula la tabla anterior por otra vía. El resto de los archivos son tablas agregadas del proyecto con sus controles de sensibilidad. Recalcular desde cero las tablas clínicas adicionales requiere las matrices humanas y el código del proyecto. Ningún programa de este paquete trata a canales técnicos como si fueran individuos.
