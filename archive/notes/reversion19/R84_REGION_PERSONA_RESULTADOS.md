[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# ¿Es específica la relación de RUNX2 con la accesibilidad de VGF?

21 de diciembre de 2026. **La asociación más llamativa ocurre en el giro angular. Pierde magnitud al descontar la variación compartida con controles moleculares y no se mantiene con la misma claridad en la corteza prefrontal de la otra colección.** Con los datos actuales no elegiría a RUNX2 como intervención para restaurar VGF.

[Plan de regiones](R84_REGION_PERSONA.md) · [Plan de profundidad de ARN](R84_PROFUNDIDAD_ATAC.md) · [Plan de controles](R84_CONTROL_ATAC.md) · [Análisis de escalas](R84_ESCALAS_RESULTADOS.md)

## 1. Qué se está correlacionando

Se estudian núcleos con ARN y accesibilidad de cromatina medidos conjuntamente. Por cada persona, tipo celular y región se calcula la proporción con ARN de RUNX2 detectable y la proporción con señal de accesibilidad en la zona de VGF. Esta señal indica que se pudo recuperar al menos un fragmento en la ventana examinada. No equivale a producción o liberación de péptido. La relación entre dos proporciones puede aparecer por fenómenos que afecten a todas las células de una muestra. Para la correlación dentro de un subtipo de la misma persona véase [el análisis a escala de núcleo](R84_ESCALAS_RESULTADOS.md).

En [SEA-AD](https://brain-map.org/consortia/sea-ad/our-data), el giro angular se escogió **tras conocer** el resultado del barrido. En Pvalb contribuyen 37 personas y 8.022 núcleos. Si se usa directamente el ARN detectado, r = −0,409 y p robusta = 0,168. Entre las 16 combinaciones posibles de cuatro ajustes, el decisivo es el número de moléculas leídas por núcleo. Solo con él, r = −0,734. Añadiendo número de núcleos, fragmentos de cromatina y patología alta, r = −0,758. Con los mismos ajustes pero usando rangos, r = −0,352 y p = 0,0405 antes de corregir. Ajustes por separado (`r84_geo_ajustes.tsv`).

## 2. Equiparar la lectura sin descartar moléculas al azar

Se calculó la probabilidad exacta de detectar el ARN de cada gen si se leyeran 4.000 moléculas de cada núcleo sin reemplazo. Se usaron solo núcleos con al menos esa cantidad. Esta operación equipara la profundidad de ARN. Siguen existiendo diferencias en fragmentos de cromatina, tipos celulares y composición del tejido. Se analizaron aparte la medida observada y otras profundidades.

En Pvalb del giro angular la media personal de detección de RUNX2 pasa del 91,0 % al 71,8 %. La de VGF pasa del 1,32 % al 0,45 %. En la [colección prefrontal](https://doi.org/10.1016/j.celrep.2026.117110), con 299 personas y 49.523 núcleos en esta comparación, son respectivamente 88,0 % a 62,2 % y 19,5 % a 8,25 %. La disparidad de VGF aconseja prudencia al comparar regiones, protocolos y bancos. Cobertura (`r84_prof_atac_soporte.tsv`).

| Comparación de RUNX2 con la señal de VGF | r a 4.000 moléculas | p robusta | p de Holm en el análisis de profundidad |
|---|---:|---:|---:|
| Giro angular sin otros ajustes | −0,757 | 5,83 × 10⁻¹³ | 3,73 × 10⁻⁸ |
| Giro angular con ajustes | −0,793 | 1,26 × 10⁻⁷ | 0,0079 |
| Prefrontal sin otros ajustes | −0,318 | 7,30 × 10⁻⁹ | 0,00046 |
| Prefrontal con ajustes | −0,107 | 0,0706 | 1 |

La corrección se aplica dentro de la tabla de 65.208 comparaciones regionales. La p contrasta la pendiente mediante errores HC3. El ajuste prefrontal incluye edad, banco y tiempo post mortem, junto con las medidas técnicas. No se dispone de las mismas variables en ambos atlas. Con rangos y sin ajustes, en giro angular r = −0,461 y p nominal = 0,00682, con p ajustada de 1. Tabla completa (`r84_prof_atac_region.tsv`) · Estimaciones agrupadas (`r84_prof_atac_conjunto.tsv`).

## 3. Repetir con otras zonas del mismo cerebro

Al exigir 50 núcleos por muestra quedan 182 observaciones de Pvalb en 48 personas. De ellas, 38 aportan al menos dos regiones, con 172 observaciones en total. Cada persona recibe el mismo peso. Se repitieron los ajustes retirando todas las regiones de un cerebro a la vez. Ninguna de las siete regiones es el temporal inferior. Su volumen se ha estudiado [en la comparación con la cognición](R84_MEMORIA_RESULTADOS.md) y [en el análisis entre cohortes](R84_TEJIDO_RESULTADOS.md).

Con el ARN directamente observado, al separar por efectos fijos lo propio de cada persona y región, r = −0,387 y p nominal = 0,00360. Al quitar el giro angular, quedan 34 personas, r = −0,289 y p = 0,104. Usar RUNX2 de una región para intentar explicar el valor de otra del mismo cerebro da una asociación cruzada de −0,132 y p = 0,116. Al excluir a todas las personas presentes en giro angular solo quedan dos con varias regiones. No hay un grupo suficiente para una réplica independiente.

Ningún coeficiente de la ventana objetivo en esa comparación de 19.200 filas pasa la corrección completa. La columna de diez pruebas más próximas a la pregunta fue añadida como resumen posterior y no es una corrección confirmatoria. Personas disponibles (`r84_geo_censo.tsv`) · Descomposición (`r84_geo_conjunto.tsv`) · Controles por clase (`r84_geo_clases.tsv`).

## 4. ¿Qué pasa con otros 100 genes y 50 regiones de ADN?

Se recuperaron listas previas de genes de longitud, abundancia y frecuencia de detección parecidas a las del indicador, y ventanas de cromatina de referencia. Se verificó la alineación con la matriz de expresión, el participante y los recuentos de RUNX2 y VGF. La lista principal de Seattle se fijó en temporal medio y la de la comparación prefrontal en corteza frontal de Seattle. En prefrontal se recuperaron los 100 controles de RUNX2 en Pvalb. Inventario (`r84_comp_atac_pfc_n.tsv`).

| Prueba con ajuste completo a 4.000 moléculas | r directa | Genes de control que la igualan o superan en valor absoluto | Ventanas que la igualan o superan |
|---|---:|---:|---:|
| Giro angular, valores de detección | −0,793 | 0 de 100 | 0 de 50 |
| Giro angular, rangos | −0,472 | 3 de 100 | 5 de 50 |
| Prefrontal, valores de detección | −0,107 | 35 de 100 | 4 de 50 |
| Prefrontal, rangos | −0,112 | 35 de 100 | 3 de 50 |

En giro angular, para valores naturales ajustados tampoco hay ninguno de los 5.000 cruces de referencia con mayor magnitud. HECW2 queda cerca, con r = −0,773. Esos cruces se solapan y no representan 5.000 pruebas independientes ni una población de 5.000 personas. Posiciones de Seattle (`r84_comp_atac_sea_rango.tsv`) · Prefrontal (`r84_comp_atac_pfc_rango.tsv`).

En el mismo modelo del giro angular, restar la media de cada familia de controles da r = −0,764. Al incluir en cambio el primer componente de cada familia, calculado sin los indicadores principales, baja a −0,357 y p nominal de 0,076. Los componentes pueden retirar también variación biológica real. En los otros seis territorios agrupados, tras igualar a 4.000 y ajustar con efectos fijos, **21 de 100** genes igualan o superan en magnitud la relación de RUNX2. La r de −0,360 pasa a −0,265 con los componentes. Esos contrastes no superan la corrección del conjunto de 12.752 comparaciones de este seguimiento. Las eliminaciones por persona en el ajuste de una sola región mantienen los rangos y componentes fijos. En los ajustes agrupados se recalculan los componentes.

Controles por región (`r84_comp_atac_region.tsv`) · Varias regiones (`r84_comp_atac_conjunto.tsv`) · Comparaciones con 5.000 pares (`r84_comp_atac_sea_rango_multi.tsv`).

## Qué movería la conclusión

Podría haber una relación biológica en giro angular. Para atribuirle un papel propio necesitaríamos repetir en otra colección de esa región una asociación que sobreviva a controles de estado de muestra y subtipo. Para hablar de reversibilidad haría falta registrar una recuperación de la función en el tiempo. Estas autopsias no la miden.

Código de [efectos por persona y región](../../code/reversion19/r84_regiones.py), [profundidad fija](../../code/reversion19/r84_profundidad_atac.py) y [genes y ventanas de referencia](../../code/reversion19/r84_control_atac.py).
