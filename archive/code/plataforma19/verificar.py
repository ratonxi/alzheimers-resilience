from base import *
import hashlib,json,os
D=Path(__file__).parent.resolve()
dest=D.parents[1]/'outputs'
def sha(f):
 with f.open('rb') as handle:return hashlib.file_digest(handle,'sha256').hexdigest()
assert sha(D/'ANTES.md')==(D/'antes.sha256').read_text(encoding='utf-8-sig').strip().lower()
gold=(D/'metodo.sha256').read_text(encoding='utf-8-sig').strip().lower()
doc=(D/'METODO.md').read_bytes()
assert any(hashlib.sha256(doc[:k]).hexdigest()==gold for k in range(1,len(doc)+1) if doc[k-1:k]==b'\n')
j=read(O/'seleccion_atlas.tsv')
assert j.n.sum()==8641342 and j[j['Used in analysis']].n.sum()==6013346 and j[j.identidad=='sin_clase'].n.sum()==2475088
d=read(O/'seleccion_regiones.tsv')
assert d.n.sum()+292==j.n.sum()
for r,g in d[d['Used in analysis']].groupby('Brain Region'):
 l=L[L['Brain Region']==r]
 assert l.n.sum()==g.n.sum()
 assert g[g.identidad=='Sst'].n.sum()==l[l.Subclass=='Sst'].n.sum()
q=d[d['Brain Region']=='MTG']
assert q.n.sum()==1861334 and q[q.identidad=='sin_clase'].n.sum()==670514 and q[~q['Used in analysis']].n.sum()==682640
h=read(O/'combinaciones.tsv')
assert h.shape==(4096,11) and h.n[[0,1,8,1023,1024,2048]].tolist()==[49,49,20,14,12,10]
assert h.lewy[[0,1,8,1023,1024,2048]].tolist()==[14,14,0,0,5,5]
assert (P.loc[S,'Highest Lewy Body Disease'].isin(['Limbic (Transitional)','Neocortical (Diffuse)'])==P.loc[S,'lewy']).all()
assert P.loc[S.intersection(T['HIP'].index),'Highest Lewy Body Disease'].eq('Amygdala-predominant').sum()==4
assert (C.id.nunique(),C.Section.nunique(),C.n.sum())==(27,69,1887729)
assert C[C.Class.str.startswith('Neuronal:')].n.sum()==684807 and C[C.Subclass=='Sst'].n.sum()==27974
genes=(O/'panel_espacial.txt').read_text(encoding='utf8').splitlines()
assert len(genes)==180 and 'SST' not in genes and {'VIP','PVALB'}<=set(genes) and sum(k.startswith('Blank') for k in genes)==40
gg=read(O/'secciones_comprobadas.tsv')
assert gg.Section.nunique()==gg.poligono.nunique()==len(gg)==48 and gg['Donor ID'].nunique()==24 and gg.anotadas.sum()==227042
assert (gg.aciertos==gg.anotadas).all() and (gg.aciertos==gg.dentro).all()
assert abs(gg.area0/gg.area1-1).max()<.0006
w=read(O/'ordenacion.tsv')
for t,g in w.groupby('tipo'):
 assert np.isclose(1-6*((g.orden_corte-g.orden_nucleos)**2).sum()/27/(27**2-1),{'Sst':.80708,'Pvalb':.14652,'Vip':.35653}[t],atol=.00001)
a=read(O/'estimaciones.tsv')
m=read(O/'modelos.tsv')
for (b,model),y in a.groupby(['base','modelo']):
 assert y.id.nunique()==len(y)==47
 rmse=np.sqrt(np.mean((y.objetivo-y.estimacion)**2))
 assert np.isclose(rmse,m[(m.base==b)&(m.modelo==model)].RMSE.iloc[0],rtol=1.e-7)
assert set(a.id)==set(ids)
assert len(read(O/'estabilidad_repeticiones.tsv'))==61*len(read(O/'estabilidad.tsv'))
assert len(read(O/'permutaciones_extendido.tsv'))==100000
assert np.allclose((read(O/'permutaciones_extendido.tsv').iloc[1:]>=read(O/'permutaciones_extendido.tsv').iloc[0]).sum().values+1,read(O/'nulo_arn_extendido.tsv').p_aumento*1e5)
assert read(O/'comparacion_paneles.tsv').menor_igual.to_list()==[472,10]
h0=read(O/'doble.tsv').set_index('tipo')
assert len(h0)==18 and h0.p54_sin_objetivo.min()==.1278
assert set(h0[h0.p54_cresta<.05].index)=={'Sst','Pvalb'} and h0.loc['Sst','p54_lineal']==.0077
assert np.allclose(h0.loc['Sst',['mae_media_cruda','mae_lineal','mae_sin_objetivo']].to_numpy(float),[1.19487,.75957,1.0365],atol=.00005)
assert np.isclose(prt(odds(mtg),ids),.4553,atol=.0001)
assert np.isclose(read(O/'tercios.tsv').razon.iloc[0]/read(O/'tercios.tsv').razon.iloc[2],.396,atol=.0005)
for f in read('fuente_espacial.tsv').itertuples(index=False):
 piece=D/'rangos'/f.url.split('/')[-1]/str(int(f.rango_inicio//1048576))
 assert f.bytes==piece.stat().st_size and f.sha256_rango==sha(piece)
for row in read(D/'referencia/origen.tsv').itertuples(index=False):assert sha(D/'referencia'/row.url.split('/')[-1])==row.sha256
for row in read(D/'referencia/origen_figura.tsv').itertuples(index=False):assert sha(D/'referencia'/row.archivo)==row.sha256
old=read(D/'manifiesto17_previo.tsv')
new=read(D.parent/'neuronas17/manifiesto.tsv')
diff=new[old.SHA256!=new.SHA256]
assert len(diff)==2
for path,size,h0 in diff.values:
 assert sha(D.parent/'neuronas17'/path)==h0
files=[dest/(p+'_20261219.html') for p in ['Plataforma_resiliencia','Metodo_plataforma']]
for p in files:
 raw=p.read_text(encoding='utf8')
 assert '@@' not in raw and not any(u in raw for u in P['Donor ID'])
for f in D.rglob('*'):
 if f.is_file() and f.suffix.lower() in ['.py','.gz','.md','.tsv','.txt','.sha256','.html','.css','.cjs','.js','.xlsx'] and f.name!='manifiesto.tsv':files.append(f)
table=pd.DataFrame([(os.path.relpath(f,D).replace('\\','/'),f.stat().st_size,sha(f)) for f in sorted(files)],columns=['ruta_desde_plataforma19','bytes','SHA256'])
table.to_csv(D/'manifiesto.tsv',index=False,sep='\t')
print('OK · Datos de origen, cobertura, máscaras, 47 personas, controles y trazabilidad.',len(files),'archivos.')
