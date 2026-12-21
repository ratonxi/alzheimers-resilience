[Archivo de investigación](../../README.md) · Material histórico y exploratorio. Las referencias sin enlace requieren archivos externos.

# De la exposición a tau a la memoria en Seattle

Ampliación exploratoria tras ver el resultado en tejido sináptico de Chicago. No hay señal convincente de los motores ni del perfil temporal en la cognición de Chicago. El material de Edimburgo apunta a diferencias de medición. La pregunta pasa a ser si la respuesta celular local y la partición bioquímica de tau aportan algo al conocer el daño del temporal inferior. Ya se conoce de la fase anterior del proyecto la relación entre volumen inferior temporal, Sst y cognición. Se han visto la disponibilidad, los tamaños y los intervalos de las mediciones, sin contrastar todavía las preguntas de aquí. El documento limita búsquedas futuras y no constituye una prerregistración independiente.

## Adaptación a la calidad de las medidas

Una fila por persona. Para la pregunta de memoria, usar los donantes de ACT con patología AD intermedia o alta, memoria medida y al menos 1.000 neuronas en MTG, igual que en el trabajo de volumen previo. No rellenar resonancias ausentes. Volumen ITG logarítmico de un hemisferio junto a log del volumen cortical total y el lado medido. Clínica básica edad, sexo, Braak y CERAD. Los ajustes por volumen no establecen que preceda al cambio molecular. La atrofia puede ser mediadora. Separar el efecto total con solo clínica del incremento tras la resonancia, y añadir otras lesiones como control. Usar edad, sexo, educación, calidad de ARN y fracción de lecturas procedentes de multioma como comprobaciones cuando corresponda.

En ARN usar los pseudobulks publicados por subclase neuronal de Seattle. En el temporal medio la representación principal será la clase de proyección L2/3 IT por su interés en plasticidad excitadora y su abundancia. Se usarán las bibliotecas 10Xv3.1 correctas de esa modalidad, sin componentes fallidos. Prever mínimo de 50 núcleos. Si se cubren menos de 35 personas con resonancia para memoria, mantener la estimación y mostrar el mismo análisis con el total de métodos. Log2 CPM con pseudocuenta de 0,5 CPM y tipificación por gen dentro de región y clase. Usar MYO5A y MYH10 a partes iguales y los dos conjuntos SynGO ponderados del documento MOTORES, sin optimizar pesos en Seattle. Es ARN nuclear, que no puede revelar la localización postsináptica de los motores. Comparar fracción celular Sst y puntuación de funciones sinápticas como controles secundarios. El resto de clases y regiones son de contraste, corrigiendo por multiplicidad.

## Seis preguntas sobre memoria

1. Perfil de motores en L2/3 IT del temporal medio.
2. Perfil postsináptico de una hora, con signo contrario a la exposición a tau.
3. Perfil de 24 horas con el mismo criterio.
4. Log de pTau RIPA en MTG, con ajuste adicional por el log de tau total RIPA y log de pTau extraída con GuHCl.
5. Log de pTau GuHCl ajustado por log de tau total GuHCl y log de pTau RIPA.
6. Contraste de las dos fracciones como bloque. Los dos log de pTau juntos, ajustando por ambos log de tau total. Prueba conjunta con referencia F de Wald y permutación de residuos reducidos.

Para todas, referencia clínica más anatomía previa. Pruebas a dos caras, Holm en la familia de seis, con HC3 y t o F, y permutación de residuos cuando se pueda. Publicar también el error al omitir individuos y la estabilidad. El modelo con bloque se evaluará respecto al modelo con controles idénticos sin las dos pTau. No asumir extracción total de tau soluble o fibrilar. No llamar fosforilación fraccional a dividir señales de inmunoensayos de calibración distinta. Verificar el origen de cada columna. Explorar controles de carga de lesión local de MTG (AT8), RIN, pH, intervalo post mortem, Aβ42 en las dos extracciones, LATE, cuerpos de Lewy y daño vascular. Otros resultados como cognición global, lenguaje o función ejecutiva no son repeticiones independientes.

## Contraste espacial

En las mismas personas comparar temporal inferior, superior y visual primaria por 10xV3.1_HT, exigiendo cobertura y asignación comprobadas para el método. Contrastar la variación de transcritos con la carga local de AT8 y con la cantidad de neuronas, descontando lo fijo de cada región y cada persona. Como análisis complementario en MTG, comprobar la forma bioquímica de pTau y AT8 frente a las señales de ARN de cada subclase, controlando por calidad, edad y sexo. Las regiones no son observaciones independientes. No atribuir una función a la célula a partir de su clase asignada. No asumir que una firma de un modelo agudo se traslada en la misma dirección al ARN de un núcleo humano al final de la vida.
