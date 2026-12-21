from pathlib import Path
def edit(path,*subs):
 p=Path(path);s=p.read_text(encoding="utf-8-sig")
 for a,b in subs:
  assert s.count(a)==1,a[:60]
  s=s.replace(a,b)
 p.write_text(s,encoding="utf-8")
edits=""" collect('cli','clinica_ajustes',"respuesta in ['cogn_global_lv','cts_mmse30_lv'] and ajuste in ['original','completos','otras','sinapsis','graninas','ambas','todo','global','rangos','sin_patologia','tmt']")
 collect('pares','clinica_parejas',"variable in ['promedio','amyloid','nft']")
 collect('nuevas','parejas_nuevas',"variable in ['promedio','amyloid','nft']")
 collect('pesos','solapamiento')
 collect('predic','control_pred',"division in ['lote','estudio']")
 collect('boot','chicago_reajuste')
 collect('trans','traslado',"poblacion=='neuronas' and forma=='cond' and ajuste=='original' and senal=='promedio' and region!='MTGsolo'")
"""
edit('atlas_datos.py',(' z=pd.read_parquet',edits+' z=pd.read_parquet'))
edit('atlas.html',('VGF y SST suelen detectarse juntos en neuronas de Seattle.', 'En las neuronas Sst de Seattle, cuando se detecta VGF es más probable encontrar también SST.'),('<a href="#grupos">Cognición</a>', '<a href="#grupos">Grupos</a><a href="#cognicion">Cognición</a>'),('06 / Función','07 / Función'),('07 / Decisión','08 / Decisión'),('<section class="block" id="electrica">',Path("clinica_html.inc").read_text(encoding="utf-8-sig")+'<section class="block" id="electrica">'))
edit('portada.html',('El segundo informe muestra las pruebas que apoyan y limitan esta hipótesis.', 'En Chicago, la señal conjunta es mayor entre quienes conservaban la cognición al equilibrar las medias de amiloide y ovillos. La asociación se debilita al tener en cuenta otros indicadores sinápticos.</p><p><a href="Atlas_SST_VGF_20261219.html#cognicion">Comparar las 50 personas con lesiones altas y las 102 del estudio completo ↗</a>'))
edit('metodos.html',('<a href="#funcion">13','<a href="#clinica_chicago">12b · Cognición en Chicago</a>\n<a href="#funcion">13'))
