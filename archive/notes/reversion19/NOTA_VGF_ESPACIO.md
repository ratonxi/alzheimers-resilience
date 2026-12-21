[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# ¿Cuánto del contraste de VGF podría proceder de medir más placa?

**Nota reproducible. 20 de diciembre de 2026.** Análisis exploratorio de dos suplementos públicos. El resultado nuevo que se propone para revisión es un límite cuantitativo sobre mezclas de los recortes disponibles. La posible función de VGF en el alzhéimer ya se conocía. No se asigna prioridad científica a este trabajo ni se propone usar VGF como tratamiento.

## Pregunta y respuesta

En el [estudio de corteza temporal inferior](https://doi.org/10.1186/s13195-026-02187-1) se obtuvieron recortes de zonas con placas y de tejido vecino sin placas visibles de las mismas personas. La intensidad de VGF es mayor en la zona con placa en 52 de 53 personas del grupo con alzhéimer (AD) y en 33 de 36 con deterioro cognitivo leve (MCI). Los cambios de las medias geométricas son +49,5 % y +32,5 %.

**¿Y si el resultado global dependiera simplemente de qué cantidad de placa entra en la muestra?** Se ha buscado la combinación que más favorece esa posibilidad. Para cada donante de AD se permite utilizar el recorte más alto y para cada donante de MCI el más bajo. Esto incluye todas las mezclas intermedias de esos dos recortes de cada persona en una escala de intensidades positivas comparables.

| Medida en los 89 donantes | Mayor cambio posible de AD frente a MCI |
|---|---:|
| Media geométrica de la intensidad relativa de VGF | −40,16 % |
| Media aritmética de la intensidad relativa de VGF | −31,17 % |
| Media geométrica de VGF frente a cualquier suma común de CHGB, SCG2 y SCG5 | −33,10 % |
| Media aritmética de la misma razón | −29,59 % |
| Media geométrica de la razón añadiendo también CHGA y SCG3 | −33,10 % |

Las dos primeras filas asumen la escala normalizada publicada. Las tres últimas toleran multiplicar todas las intensidades de cada recorte por un factor positivo distinto. Para las razones, los pesos de las referencias pueden ser cualesquiera no negativos, comunes a todas las personas y con al menos uno positivo. El peso de la placa puede variar libremente por persona. Estas cifras son máximos de la muestra. **No son límites de confianza para otras personas.** Tampoco miden número de neuronas, recuperación electrofisiológica, concentración absoluta ni cantidad de una forma biológicamente activa de VGF.

La diferencia en el cociente podría obedecer a cambios del tipo de célula, pérdida selectiva de terminales, diferente procesamiento de las proteínas, gravedad de las lesiones o efectos de procesamiento del tejido. Medir un material en la vecindad de una placa no significa que se libere correctamente. En esta cohorte se eligieron grupos con neuropatología distinta. Comparten únicamente el estadio de Braak V, con dos participantes de MCI y 46 de AD. Las imágenes no siguen una misma zona al avanzar la enfermedad. No es posible aislar reversibilidad, protección ni una causa de demencia.

## Cuánto depende de la elección de medida

* Se exigió enriquecimiento de la señal en placa dentro de MCI y de AD y una diferencia negativa de los extremos personales. En 2.691 entradas con al menos el 80 % de pares completos por grupo, VGF es la única que supera Bonferroni con esa definición y escala log2 (p ajustada 0,01877). Se emplea la mayor p direccional de la conjunción, duplicada y limitada a 1. Para las zonas se usa t apareada y para extremos de grupos el error HC3 de dos medias con referencia t y n₁ + n₀ − 2 grados de libertad. El contraste de extremos de VGF aislado por Welch da p bilateral 0,00000573. Las pruebas por rango dan p = 0,00001834. Estas pruebas alternativas no constituyen réplicas.
* En intensidad lineal la magnitud sigue siendo negativa pero la corrección por el proteoma no se supera. Si se amplía la corrección a los análisis de paneles y escalas ensayados en el proyecto, la señal tampoco supera esa penalización. En el conjunto completo de trabajo se han explorado más hipótesis de las que corrige este barrido.
* Un panel de referencia distinto cambia la pregunta. Con referencias de liberación de neurotransmisores como RPH3A y STX1A existen combinaciones que eliminan la desigualdad. El resultado sostiene una desproporción frente a las graninas elegidas. No distingue menor suministro de VGF de la pérdida de estructuras que la almacenan.
* La [serie de 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC11742868/) contiene otras regiones, grupos de distinta edad e intervalos post mortem, y compara con controles, no con MCI. En el conjunto de 60 casos frente a 20 controles, la combinación más favorable de las tres graninas reduce la diferencia geométrica hasta cerca del −4,77 % en el cálculo por subdivisión. Entre los 20 de inicio tardío, la referencia CHGB por sí sola alcanza +15,34 %. Es una limitación clara de la generalización. La tabla de cinco graninas pierde algunas personas por falta de mediciones.

## Por qué el límite de las razones cubre todas las mezclas

Sea T la intensidad de VGF y Rₖ la de cada referencia. Mezclar dos recortes es promediar sus señales lineales con el mismo peso para todas las proteínas del recorte. Para una referencia individual, T/Rₖ en una mezcla es una media de los dos cocientes con pesos proporcionales a las aportaciones de Rₖ. Por ello queda entre los dos extremos. La normalización global de un recorte afecta al peso efectivo, que ya se deja libre.

Para un caso i se define xᵢₖ como el mayor de los dos T/Rₖ. Para un comparador j se define yⱼₖ como el menor de los dos T/Rₖ. Cuando hay un solo recorte del control se usa el valor disponible. Escribamos G y A para las medias geométrica y aritmética entre personas y wₖ para el peso común de cada referencia. Para todo w admisible se cumple

```text
caso i          T/Σ wₖ Rₖ  ≤  1/Σ(wₖ/xᵢₖ)
comparador j    T/Σ wₖ Rₖ  ≥  1/Σ(wₖ/yⱼₖ)
```

El primer lado permite una cota para la media geométrica de los casos de 1/Σ(wₖ/G(xₖ)), por convexidad de la función log-suma-exp. Para la media aritmética se reemplaza G por A usando la concavidad de la media armónica ponderada. En el segundo, se introduce una referencia a. Se factoriza yⱼₐ antes de aplicar la desigualdad entre las medias geométrica y aritmética. Entonces

```text
razón de medias geométricas AD/MCI
    ≤ máximoₖ [ G(xₖ) / G(yₐ) × A(yₐ/yₖ) ]

razón de medias aritméticas AD/MCI
    ≤ máximoₖ [ A(xₖ) × A(yₐ²/yₖ) / A(yₐ)² ]
```

La segunda desigualdad para el comparador se deduce de Cauchy–Schwarz aplicada a la suma de yⱼₐ y los denominadores Σ(wₖ/yⱼₖ). En ambos casos se usa que el cociente de sumas positivas con pesos comunes no supera el mayor cociente entre términos correspondientes.

Al concentrar todos los pesos en una referencia se alcanza su razón de extremos. Si el mayor valor alcanzado entre estas elecciones coincide con el límite superior obtenido con alguna a, se tiene el máximo global, sin discretizar los pesos. Ocurre en los tres resultados con referencias de la tabla anterior usando a = SCG2. En cualquier otro conjunto se publican ambos límites aun cuando sean distintos. No se debe llamar máximo al superior si no se ha comprobado que es alcanzable.

## Repetición

Python 3.10 o posterior, `numpy`, `scipy` y `openpyxl`. El script descarga únicamente los dos libros públicos cuando se le pide, verifica su SHA-256 y no envía datos. Para repetirlo desde la carpeta descomprimida se usa

```text
python auditar_itg_vgf.py fuentes --download --salida comprobacion.tsv
```

Para trabajar sin red se pueden colocar en `fuentes` los dos libros intactos y omitir `--download`. El archivo `resultados.tsv` contiene las 292 estimaciones de referencia y ninguna etiqueta de donante. Las dos series se tratan por separado. En las comparaciones de grupos con un control sin placa solo hay una medición de ese control. Las columnas de cantidades de placa en controles no se inventan. El segundo programa para este paquete usa un lector de Excel distinto del del análisis principal, operaciones directas sobre matrices y pruebas independientes de las fórmulas. Los valores p para toda la familia de variantes y las optimizaciones por subdivisión pertenecen al estudio ampliado.

- [Suplemento de 2026 en PMC](https://pmc-oa-opendata.s3.amazonaws.com/PMC13871843.1/13195_2026_2187_MOESM5_ESM.xlsx), tablas 1 y 2, SHA-256 `df70f5b9aad406ad5a320a3cc0f9ada4bcf5eb630624c0c9f759e4caa91731eb`.
- [Suplemento de 2025 en PMC](https://pmc-oa-opendata.s3.amazonaws.com/PMC11742868.1/401_2025_2844_MOESM10_ESM.xlsx), cuarta hoja con datos sin imputación, SHA-256 `da46728a666766b66fc05ba1e7bc3aded5bcbb6e17683bf7856df4f61762385d`.
- Contexto conocido en [la compilación del proteoma cerebral](https://pmc.ncbi.nlm.nih.gov/articles/PMC10368642/), [la investigación preclínica de VGF](https://pmc.ncbi.nlm.nih.gov/articles/PMC7414858/) y [el estudio de formas de las graninas](https://pmc.ncbi.nlm.nih.gov/articles/PMC10080684/).
