"""Verificación local de tablas de resiliencia. Solo usa la biblioteca estándar de Python 3.10+."""
import csv, io, math, sys, zipfile, hashlib
from collections import Counter
from pathlib import Path
from contextlib import contextmanager
if not __debug__:
 raise SystemExit("Ejecutar Python sin la opción -O para habilitar las pruebas")
def comprobar(path):
 path=Path(path).resolve()
 z=zipfile.ZipFile(path,'r') if path.is_file() else None
 @contextmanager
 def stream(file):
  if z is None:
   a=(path/file).resolve()
   assert a.is_relative_to(path)
  with (z.open(file) if z else a.open('rb')) as f:yield f
 def read(file):
  with stream(file) as h,io.TextIOWrapper(h,encoding='utf-8-sig',newline='') as f:
   yield from csv.DictReader(f,delimiter='\t')
 def doc(name):return read('res/'+name+'.tsv')
 def take(name,**keys):
  return (v for v in doc(name) if all(v[k]==str(a) for k,a in keys.items()))
 def one(name,**keys):
  a=list(take(name,**keys))
  assert len(a)==1,(name,keys,len(a))
  return a[0]
 def equal(a,b,tol=1.e-6):assert math.isclose(float(a),float(b),rel_tol=tol,abs_tol=tol),(a,b)
 try:
  entries=list(read('INVENTARIO.tsv'))
  expected={e['ruta'] for e in entries}|{'INVENTARIO.tsv'}
  assert len(expected)==len(entries)+1
  if z:
   assert set(z.namelist())==expected and len(z.namelist())==len(expected)
   assert z.testzip() is None
  for e in entries:
   name=e['ruta']
   assert not name.startswith('/') and '\\' not in name and '..' not in name.split('/') and ':' not in name
   h=hashlib.sha256();size=0
   with stream(name) as f:
    for s in iter(lambda:f.read(1024*1024),b''):
     h.update(s);size+=len(s)
   assert h.hexdigest()==e['sha256'] and size==int(e['bytes']),(name,'huella o tamaño')
  print('Huella SHA-256 y tamaño correctos para',len(entries),'archivos',flush=True)
  assert len([p for p in expected if p.endswith('.npz')])==28
  assert 'ABRIR.html' in expected and 'informes/Sintesis_resiliencia_20261219.pdf' in expected
  with stream('informes/Sintesis_resiliencia_20261219.pdf') as pdf:assert pdf.read(4)==b'%PDF'
  assert len([p for p in expected if p.startswith('informes/') and p.endswith('.html')])==8
  assert len([p for p in expected if p.startswith('res/') and p.endswith('.tsv')])==355
  with stream('ABRIR.html') as f:
   html=f.read().decode('utf-8-sig')
   assert html.count('class="datafile"')==355
   for name in expected:
    if name.startswith(('res/','informes/')):assert 'href="'+name+'"' in html
  a={r['parte']:r for r in take('partes_ARN',grupo='RNA_pred',tipo='Sst',ajuste='tau',medida='detection')}
  assert set(a)=={'fraccion','marcador','producto'}
  for k,v in zip(['fraccion','marcador','producto'],[-18.33741837,-50.39379748,-59.49029437]):
   assert int(a[k]['n'])==82
   equal(a[k]['cambio'],v);equal(100*math.expm1(float(a[k]['log_cambio'])),v)
  equal((1+float(a['fraccion']['cambio'])/100)*(1+float(a['marcador']['cambio'])/100),1+float(a['producto']['cambio'])/100)
  f=one('cero_marcador',metodo='31',tipo='Sst')
  assert (int(f['llamadas']),int(f['ceros']))==(39125,28286)
  f=one('filtro_resumen',tipo='Sst',base='N')
  equal(f['fraccion_fuera'],1371/6598)
  assert int(f['mayor'])==int(f['personas'])==27
  assert int(one('ocultos',grupo='sin_etiqueta',regla='voto')['n'])==121398
  for k,v in [('lector_A',599),('ambos90',235),('ambos90_filtro',35)]:
   assert int(one('segunda_lectura',grupo='ninguna',regla=k)['n'])==v
  print('Identidad, señal, recuperación y filtros correctos',flush=True)
  for source,m,count in [('red',14.08798579,47),('atlas',13.92,47),('atac',-3.85491,2)]:
   a=list(take('memoria_seleccion',fuente=source,variable='memoria',ajuste='base'))
   assert len(a)==19
   assert sum(int(x['veces']) for x in a if x['tipo']!='elegida')==47
   chosen=next(x for x in a if x['tipo']=='elegida')
   assert int(next(x for x in a if x['tipo']=='Sst')['veces'])==count
   equal(100*(1-float(chosen['rmse'])/float(chosen['rmse_base'])),chosen['mejora'])
   assert abs(float(chosen['mejora'])-m)<.005
   if source=='red':
    equal(chosen['q_seleccion'],.0035)
    assert int(chosen['favorables'])==29
  assert sum(1 for _ in take('memoria_seleccion',tipo='elegida'))==14
  assert int(one('precision_recuento',fuente='RNA')['comunes'])==int(one('precision_recuento',fuente='ATAC')['comunes'])==298815
  a=one('tiempo_contrastes',contraste='ARN_ATAC')
  equal(float(a['r1'])-float(a['r2']),a['dif'])
  assert float(a['li'])<0<float(a['ls'])
  a=one('precision_pares_dif',casos='todas',profundidad='equiparada')
  assert int(a['personas'])==15 and float(a['dif_li'])<0<float(a['dif_ls'])
  print('Selección anidada, memoria y comparación pareada correctas',flush=True)
  a=list(take('compensacion',variante='principal',fijado='True'))
  assert len(a)==48 and min(float(x['q']) for x in a)>.05
  assert sum(float(x['r_escasez'])>0 and float(x['r_cognicion'])>0 for x in a)==10
  agg=Counter();genes=set();corrMin=1.
  for x in doc('barrido_unido'):
   agg[x['tipo']]+=1;genes.add(x['ensembl'])
   equal(x['p'],max(float(x['p1']),float(x['p2'])))
   corrMin=min(corrMin,float(x['q']))
  assert (sum(agg.values()),len(agg),len(genes))==(412237,23,28580) and corrMin>.05
  assert agg==Counter({x['tipo']:int(x['genes']) for x in doc('barrido_totales')})
  assert sum(1 for _ in doc('firma_completa'))==269352
  assert sum(1 for _ in doc('todos_chicago'))==245066
  assert int(one('barrido_cobertura',fuente='ARN_Chicago')['filas'])==144886
  print('Compensación y coberturas correctas. Comprobados los 412.237 contrastes de conjunción',flush=True)
  for variable in ['amyloid','nft']:
   equal(one('solapamiento',ajuste='lesiones',variable=variable)['diferencia'],0)
  equal(one('solapamiento',ajuste='lesiones',variable='promedio')['diferencia'],.6648379594)
  assert max(float(x['error_abs']) for x in doc('sinaptica_verificacion'))<5.e-11
  assert sum(int(x['disponible']) for x in doc('sinaptica_ausentes') if x['grupo']!='todas')==83
  for pop,flag in [('todas','True'),('alta','False')]:
   a=one('sinaptica_limites',muestra=pop,contraste='pareja_cog',escenario='observado')
   assert a['incluye_cero']==flag
  for version,n in [('S3',4954),('S5',3389)]:
   a=list(take('sinaptica_panel',fuente=version,muestra='alta'))
   assert len(a)==n and min(float(x['q']) for x in a)>.05
   for pop in ['todas','alta']:
    b=list(take('sinaptica_pred_panel',fuente=version,muestra=pop))
    assert len(b)==n
    for v in b:equal(100*(1-float(v['rmse'])/float(v['rmse_media'])),v['mejora'],1.e-5)
    b.sort(key=lambda t:float(t['mejora']),reverse=True)
    if version=='S3':
     for g,j,p in ([('NPTX2',1,.0004),('VGF',5,.0104)] if pop=='todas' else [('NPTX2',4,.1188),('VGF',54,.9976)]):
      assert b[j-1]['GeneName']==g and int(b[j-1]['puesto'])==j
      equal(b[j-1]['p_max'],p)
  assert float(one('pareja_pred',grupo='alta',base='ambos',referencia='base',modelo='NPTX2')['mejora'])<0
  b=list(take('trayectoria_externa',ajuste='lesiones'))
  assert len(b)==2752
  for w in b:
   x=[(float(w['beta_'+s]),float(w['se_'+s])**-2) for s in ['Banner','BLSA']]
   tot=sum(v for _,v in x)
   assert abs(sum(u*v for u,v in x)/tot-float(w['beta_meta']))<.000051
   assert abs(tot**-.5-float(w['se_meta']))<.000051
  assert int(next(x for x in b if x['proteina']=='VGF|O15240')['puesto_meta'])==2
  for version,n in [('S3',2088),('S5',1817)]:
   a=list(take('trayectoria_cruce',fuente=version,muestra='alta'))
   assert len(a)==n and min(float(x['q_dos']) for x in a)>.05
  a=one('trayectoria_patron',fuente='S3',grupo='alta',ajuste='principal',contraste='acuerdo')
  equal(a['valor'],139/188);equal(a['p'],.2286)
  x=list(take('memoria_barrido',fuente='ambos',ajuste='fraccion'))
  assert len(x)==18171 and min(float(r['q']) for r in x)>.05
  print('Chicago, giro angular, Banner, Baltimore y comparación de ARN correctos')
  for source,coverage,outcome,n,r in [('nucleos',437,417,414,.0420121238),('inferida',673,628,622,.053318718)]:
   a=one('rosmap_cobertura',fuente=source)
   assert [int(a[k]) for k in ('originales','pendiente','completos')]==[coverage,outcome,n]
   a=one('rosmap_modelos',fuente=source,modelo='lesiones')
   assert int(a['n'])==n and float(a['r_li'])<0<float(a['r_ls']) and float(a['mejora'])<0
   equal(a['r'],r);equal(100*(1-float(a['rmse'])/float(a['rmse0'])),a['mejora'])
  rows=list(doc('rosmap_original'))
  assert len(rows)==48 and max(abs(float(a['beta'])-float(a['beta_tabla'])) for a in rows)<2e-8
  assert [sum(a['fuente']==m for a in rows) for m in ['nucleos','inferida']]==[32,16]
  for name,n in [('rosmap_conjuncion',33),('rosmap_interna_dos',60)]:
   q=list(doc(name))
   assert len(q)==n and min(float(a['q_ambas']) for a in q)>.05
   for a in q:
    if a['p_nucleos'] and a['p_inferida']:
     p=max(float(a['p_nucleos']),float(a['p_inferida'])) if float(a['r_nucleos'])*float(a['r_inferida'])>0 else 1
     equal(a['p_ambas'],p)
  equal(one('rosmap_concordancia',senal='SST4')['r'],.25981946)
  print('ROSMAP, comparación publicada y comprobaciones de subtipos correctas')
  x=one('rosmap_pares',casos='pareadas',contraste='region',par='dentro_memoria')
  equal(x['dif'],.382954884);assert int(x['n'])==44 and float(x['li'])>0
  for table,n in [('regional_sst',20),('regional_tipos',304),('regional_trio',6),('lamp5_diferencia',90)]:
   assert len(list(doc(table)))==n
  a=one('regional_sst',region='MTG',variable='memoria')
  b=one('regional_tipos',region='MTG',variable='memoria',tipo='Sst')
  equal(a['r'],b['r']);equal(b['r'],.53313131)
  for t,n in [(a,20),(b,304)]:
   assert int(t['puesto'])==1 and int(t['n'])==47
   equal(t['p_holm'],n*float(t['p']))
  assert float(a['p_holm'])<.05<float(b['p_holm'])
  t=one('regional_trio',region_a='MTG',region_b='DFC',variable='memoria')
  assert int(t['n'])==40 and float(t['li'])<0<float(t['ls'])
  c=one('regional_excluir4',variable='memoria',medida='diferencia')
  assert int(c['combinaciones'])==math.comb(44,4) and float(c['min'])>0
  assert [sum(int(v[k]) for v in doc('capas_referencia')) for k in ['Sst','I']]==[4930,24953]
  equal(one('capas_pareado',fuente='ARN',variable='estandar')['r'],.8501411791)
  assert len(list(doc('subsst_panel')))==160
  c=one('subsst_excluir',region='MTG',variable='memoria',exclusion='Inh.6')
  equal(c['r'],.5406357861);equal(c['r'],one('subsst_trios',region='MTG',variable='memoria',grupo='todas')['r_sin6'])
  for rule,k,n in [('estricta',3,203),('completa',5,837)]:
   c=one('subsst_complemento',region='MTG',variable='memoria',regla=rule,medida='subgrupo',modo='similar')
   assert int(c['total'])==math.comb(16,k) and int(c['cumplen'])==n
   equal(c['r'],one('subsst_asociacion',region='MTG',regla=rule,tipo='Inh.6',comparacion='inh',variable='memoria')['r'])
   if k==5:equal(c['mayores'],403/837)
  print('Áreas, capas, composición de Sst y exclusiones correctas')
  for source in ['ARN','ATAC']:
   for var in ['memoria','casi']:
    g=list(take('lamp5_seleccion',metodo=source,dominio=var))
    assert len(g)==46 and sum(int(a['veces']) for a in g if a['variable']!='elegida')==47
    for a in g:
     equal(100*(1-float(a['rmse'])/float(a['rmse0'])),a['mejora'])
    a=next(a for a in g if a['variable']=='Sst/Lamp5')
    b=next(a for a in g if a['variable']=='elegida')
    assert int(a['veces'])==(47 if source=='ARN' else 0)
    if source=='ARN':
     equal(a['mejora'],b['mejora']);equal(b['p_holm'],.01 if var=='memoria' else .057)
    if var=='memoria':equal(a['mejora'],16.75359367 if source=='ARN' else -4.06577342)
  a=one('lamp5_diferencia',variable='Sst/Lamp5',dominio='memoria')
  equal(float(a['r_ARN'])-float(a['r_ATAC']),a['dif']);equal(a['pmax'],.13435)
  for t,f in [('Sst',5227/6598),('Lamp5',3625/3914)]:
   a=one('lamp5_multi',tipo=t)
   equal(a['tasa'],f);equal(float(a['ambas'])/float(a['leidas']),f)
  print('Selección anidada entre 45 medidas y contraste de captura correctos')

  for table,n in [('xy_validacion',36),('xy_tau',58),('calibrar_tejido',48),('calibrar_memoria',288),('marcador_imagen',60),('marcador_memoria',32),('contraste_ajustes',56)]:
   assert len(list(doc(table)))==n,(table,n)
  a=one('xy_cobertura',estado='original')
  b=one('xy_cobertura',estado='nuevas')
  c=one('xy_cobertura',estado='total')
  assert [int(a[k])+int(b[k]) for k in ['cortes','con_capa','Sst_a','Sst_b']]==[54,262258,5465,5593]
  assert int(a['pares'])==0 and float(b['error_area'])<.00012
  assert [int(c[k]) for k in ['personas','cortes','posiciones','pares','pares_capa']]==[27,69,1652992,234737,38012]
  assert int(c['posiciones'])+int(c['pares'])==1887729
  for k,n in [('Cell ID',234737),('Specimen Barcode',234737),('X_180',0),('Subclass',210375)]:
   assert int(one('xy_perfiles',variable=k)['iguales'])==n
  a=one('xy_etiquetas',grupo='exactas',tipo='Sst')
  assert [int(a[k]) for k in ('a','b','ambas','union')]==[535,663,474,724]
  equal(a['jaccard'],474/724)
  for t in doc('xy_etiquetas'):
   assert int(t['a'])+int(t['b'])-int(t['ambas'])==int(t['union'])
   if t['tipo'] in ('Sst','Lamp5'):
    g=list(take('xy_parejas',grupo=t['grupo'],tipo=t['tipo']))
    for k,j in [('a','a_b'),('b','b_a')]:assert sum(int(m[j]) for m in g)==int(t[k])
  f=list(doc('xy_cuartiles'))
  assert [sum(int(a[k]) for a in f) for k in ['total','original','extendida','n_sin_imagen']]==[82,24,27,55]
  assert [int(a['extendida']) for a in f]==[10,10,4,3]
  for a in doc('imagen_suma'):equal(float(a['parte_sst'])+float(a['parte_lamp5']),a['r'])
  for a in doc('imagen_delta'):equal(float(a['r_a'])-float(a['r_b']),a['dif'])
  for k,e in [('ARN',.61893023),('ATAC',.45921933)]:equal(one('imagen_acuerdo',medida='capas',muestra='todas',lectura=k+'_razon',imagen='razon')['r'],e)
  for k in ['Sst','Lamp5','razon']:
   a=one('xy_acuerdo',cortes='antigua',etiqueta='actual',imagen_tipo='capas',lectura='ARN_'+k,imagen=k)
   b=one('imagen_acuerdo',medida='capas',muestra='todas',lectura='ARN_'+k,imagen=k)
   equal(a['r'],b['r'])
  print('Geometría, coordenadas, posiciones repetidas, etiquetas y fracciones correctas')
  t=one('marcador_imagen',tipo='Sst',medida='marcador',ajuste='dens')
  a=one('xy_tau',cortes='antigua',etiqueta='actual',rango='propio',medida='marcador',ajuste='dens')
  for k in ('n','cambio','li','ls','r'):equal(t[k],a[k])
  for lab,v in [('actual',-14.9954),('otra',-19.6651)]:
   t=one('xy_tau',cortes='exacta',etiqueta=lab,rango='comun',medida='marcador',ajuste='dens')
   assert int(t['n'])==27 and float(t['li'])<0<float(t['ls'])
   assert abs(float(t['cambio'])-v)<.001
   t=one('xy_memoria',cortes='exacta',etiqueta=lab,imagen_tipo='capas',senal='dens_s',variable='memoria')
   assert int(t['n'])==12
  for k in ('marcador','fraccion'):
   a=one('contraste_interaccion',variable=k)
   equal(float(a['b_con'])-float(a['b_sin']),a['diferencia']);equal(math.exp(float(a['diferencia'])),a['cociente'])
   for f,col_b in [('con_imagen','b_con'),('sin_imagen','b_sin')]:
    b=one('contraste_ajustes',muestra=f,rango='comun',medida=k,ajuste='base',controles='simple')
    equal(100*math.expm1(float(a[col_b])),b['cambio'])
  for name in ('calibrar_tejido','calibrar_memoria','xy_validacion','marcador_memoria'):
   for x in doc(name):equal(100*(1-float(x['rmse'])/float(x['rmse0'])),x['mejora'])
  t=one('calibrar_tejido',objetivo='dens_s',modelo='dual',muestra='diez')
  assert int(t['n'])==10 and int(t['favor'])==8
  equal(t['mejora'],43.96122046)
  t=one('xy_validacion',objetivo='dens_s',etiqueta='actual',pesos='original',muestra='ampliado')
  equal(t['r'],.6984668);equal(t['mejora'],39.7111055);assert int(t['n'])==13
  a=one('calibrar_memoria',objetivo='dens_s',modelo='dual',muestra='todas',variable='memoria',medida='indice')
  b=one('marcador_memoria',muestra='todas',variable='memoria',ajuste='indice',medida='marcador')
  equal(a['rmse'],b['rmse0'])
  equal(a['r'],.45942541);equal(b['r'],.079,1.e-4)
  assert float(a['mejora'])>9 and float(b['mejora'])<0 and int(a['n'])==int(b['n'])==47
  assert sum(bool(t['p_holm']) for t in doc('calibrar_memoria'))==6
  print('Medición de SST, cobertura por tau y modelo de densidad correctos')

  # Corrección de bibliotecas en el área visual y controles sin esa área.
  meta=one('metadatos_comprobados',fuente='Total_claves_distintas')
  assert int(meta['referencias_encontradas'])==16 and int(meta['combinaciones_origen'])==42
  visual=one('metadatos_comprobados',area='V1C')
  assert int(visual['version_anterior'])==7 and int(visual['donante_corregido'])==0
  for suf,exp,cant in [('_previo',.34974,128),('_aviso',.40241,128),('',.44869,122)]:
   t=one('diez_pares'+suf,origen='ATAC_solo',control='base',x='deteccion',y='atac')
   equal(t['r_dentro'],exp,1.e-5);assert int(t['observaciones'])==cant
   for name in ['diez_pares','vgf_cromatina','diez_cromatina']:
    def fixed(fr):
     return [[value for key,value in a.items() if not key.startswith('q')] for a in doc(fr) if (a['origen']!='ATAC_solo' if name=='diez_pares' else a['region']!='V1C')]
    assert fixed(name+suf)==fixed(name+'_previo')
  print('Tres versiones de las bibliotecas de V1C comprobadas')
  # Contrastes de ARN y temporal de Chicago.
  bulk=list(doc('tejido_externo'))
  assert len(bulk)==120 and sum(float(t['q_120'])<.05 for t in bulk)==11
  primary=sorted([t for t in bulk if t['principal']=='1'],key=lambda t:float(t['p']))
  assert len(primary)==3
  mx=0.
  for i,t in enumerate(primary):
   mx=min(1.,max(mx,(3-i)*float(t['p'])))
   equal(mx,t['p_holm_3'])
  for b,n,ef in [('Londres',73,.64836),('Paises_Bajos',23,-.09217),('Allen_ACT',99,.22396)]:
   t=one('tejido_externo',principal=1,banco=b);assert int(t['n'])==n
   equal(t['diferencia'],ef,1.e-5);equal(t['diferencia'],one('tejido_externo_control',banco=b,modo='referencia')['diferencia'])
  assert len(list(doc('mathys_panel')))==920 and len(list(doc('mathys_cruce')))==23
  assert sum(t['coincide']=='Sst' and t['estable']=='1' for t in doc('mathys_cruce'))==4
  assert all(t['patologia']=='1' and int(t['n'])>=10 for t in doc('mathys_cobertura'))
  q=list(doc('mathys_seis'))
  assert len(q)==180 and all(float(t['q_180'])>.05 for t in q)
  for t in doc('mathys_clinica'):
   for x,y in [('coef','cambio'),('li','cambio_li'),('ls','cambio_ls')]:
    equal(100*math.expm1(float(t[x])),t[y])
   assert int(t['n'])==int(t['uno'])+int(t['cero'])
  t=one('mathys_clinica',principal=1,contraste='MT')
  equal(t['cambio'],8.14401)
  assert int(t['uno'])==11 and int(t['cero'])==15
  t=one('mathys_exacta',contraste='MT',bloques='edad')
  assert int(t['asignaciones'])==math.comb(3,1)*math.comb(9,2)*math.comb(9,3)==9072 and int(t['n'])==21
  equal(t['p'],.358686)
  print('Contrastes de tejido mixto y temporal de Chicago correctos')
  for name in ('mri_principal','mri_eleccion','mri_regiones','mri_bloques','mri_ajustes','conjunto_grupos'):
   for t in doc(name):equal(100*(1-float(t['rmse'])/float(t['rmse0'])),t['mejora'])
  t=one('mri_principal',objetivo='memoria')
  equal(t['mejora'],12.40079);assert int(t['fav'])==23
  equal(t['r'],.4875835);assert int(t['validas'])==9999
  for item in ['memoria','puntuacion']:
   t=one('mri_regiones',resultado=item,orden=1)
   assert t['region']=='Inferior Temporal Cortex Volume' and float(t['q'])<.01
  t=one('mri_eleccion',objetivo='memoria',medida='puntuacion',familia='todas',eleccion='comun',ajuste='estandar')
  equal(t['mejora'],2.2018867);assert int(t['ITG0'])==43 and int(t['fav'])==17 and float(t['mae'])>float(t['mae0'])
  assert float(t['min_omite'])<0<float(t['max_omite'])
  def subkey(t):return tuple(t[k] for k in ['objetivo','fuente','modelo'])
  nsel=Counter()
  for t in doc('conjunto_opciones'):nsel[subkey(t)]+=int(t['rondas'])
  assert len(nsel)==28 and set(nsel.values())=={1000}
  repart={}
  for t in doc('conjunto_repartos'):
   equal(100*(1-float(t['rmse'])/float(t['rmse0'])),t['mejora'])
   k=subkey(t)+(t['referencia'],)
   repart.setdefault(k,[]).append(t)
  for t in doc('conjunto_grupos'):
   k=subkey(t)+(t['referencia'],)
   u=repart.pop(k);assert len(u)==int(t['repartos'])==200 and len(set(a['reparto'] for a in u))==200
   assert int(t['n'])==43 and sum(float(a['mejora'])>0 for a in u)==int(t['repartos_mejores'])
   for tag in ['rmse','rmse0']:
    equal(math.sqrt(math.fsum(float(a[tag])**2 for a in u)/200),t[tag],1.e-8)
  assert not repart
  t=one('conjunto_grupos',objetivo='memoria',fuente='ARN',modelo='libre',referencia='volumen')
  equal(t['mejora'],-13.04582)
  assert int(t['fav'])==12 and int(t['repartos_mejores'])==21
  print('Volumetría, selección interna y errores por reparto comprobados')
  print('Verificación agregada completada. No se repite el entrenamiento con los registros individuales.')
 finally:
  if z:z.close()
if __name__=='__main__':
 comprobar(sys.argv[1] if len(sys.argv)>1 else Path(__file__).parent)
