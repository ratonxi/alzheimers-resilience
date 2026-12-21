from hurst_huecos import lect,original_nombres
from hurst_prueba import pairs,mix,HNR
from hurst_espejo import keymap
from tau_global import common
from comparar_pares import frames
from membrana_placa import *
from gvd_cognicion import accessions
from functools import lru_cache
ROMA=['I','II','III','IV','V']
@lru_cache(None)
def path_mito():
 m=mito().copy()
 # Renombrar por identificador estable cuando UniProt ha actualizado el símbolo.
 a=m.UniProt.map(accessions())
 ok=a.notna()&~a.duplicated(keep=False)&a.str.fullmatch('[a-zA-Z0-9._-]+',na=False)
 m['simbolo']=a.where(ok,m.index.to_series())
 assert not m.simbolo.duplicated().any(),m[m.simbolo.duplicated(False)].simbolo.to_list()
 m=m.set_index('simbolo')
 return m
def pathnames():
 m=path_mito()
 terms=m['MitoCarta3.0_MitoPathways'].fillna('')
 t={}
 for k,s in terms.items():
  if not isinstance(s,str) or not s.strip():continue
  parts=set()
  for a in s.split(' | '):
   vs=[v.strip() for v in a.split(' > ')]
   for j in range(len(vs)):parts.add(' > '.join(vs[:j+1]))
  for nm in parts:t.setdefault(nm,[]).append(k)
 return {n:sorted(t[n]) for n in sorted(t.keys()) if n}
@lru_cache(None)
def complexes():
 pathways=pathnames()
 return {key:pathways['OXPHOS > Complex '+key+' > C'+key+' subunits'] for key in ROMA}
def loc_path(k,kind='original'):return C/('hurst_nueva_'+k+'_'+kind+'.parquet')
def arch_data():
 d,x,y,r,p=lect()
 z=common('Chicago')
 assert d.index.equals(z.index) and (z.libre==keymap(d,'tubo').libre).all()
 a,b,h=pairs(z)
 yy=np.log2(y)
 core=r.index[r.elegida&x.loc[d.uso].notna().all(axis=0)]
 core2=r.index[r.elegida&y.loc[d.uso].notna().all(axis=0)]
 audits=[];self={}
 for label,q in [('original',core),('ampliada',core2)]:
  med=yy[q].median(axis=1)
  mm=yy.sub(med,axis=0)
  refs=mm.loc[z.ref].copy();refs.index=z[z.ref].lote
  assert refs.index.is_unique
  ref=refs.loc[z.lote].copy();ref.index=mm.index
  G=mm-ref
  areas={}
  for k,subj in [('BA37',a),('BA6',b)]:
   frame=mix(subj)
   f=G.loc[z.alta&z.zona.eq(k)].copy()
   f.index=z.loc[f.index,'persona']
   f=f.loc[frame.index].reset_index(drop=True)
   dd,base=frames(k)
   assert f.columns.equals(base.columns) and np.allclose(f[HNR],frame.NRN1,atol=.4)
   assert np.array_equal(dd.libre.values,frame.libre.values) and np.array_equal(dd.lote.values,frame.lote.values)
   val=base.notna().values
   assert np.isfinite(f.values[val]).all()
   delta=f-base
   assert delta.std(axis=1).max()<2.e-12
   if label=='original':assert np.array_equal(base.values[val],f.values[val])
   areas[k]=f
   audits.append(dict(area=k,norma=label,n=len(f),previas=int(val.sum()),iguales=int((base.values[val]==f.values[val]).sum()),recuperadas=f.notna().sum().sum()-val.sum(),n_antes=base.dropna(axis=1).shape[1],n_ahora=f.dropna(axis=1).shape[1],cambio_medio=delta.mean(axis=1).abs().mean(),cambio_max=delta.abs().max().max(),dispersion=delta.std(axis=1).max()))
   f.to_parquet(loc_path(k,label),index=False)
  if label=='original':
   self=areas
  else:
   for k in areas:
    assert (areas[k]-self[k]).std(axis=1).max()<2.e-12
  (areas['BA37']-areas['BA6']).to_parquet(loc_path('BA37-BA6',label),index=False)
 save(audits,'huecos_matriz')
 print(report(pd.DataFrame(audits),'area norma previas iguales recuperadas n_antes n_ahora cambio_medio cambio_max',6),flush=True)
ADDED=['P25705','P06576','P36542','P30049','P56381']
def enrichment():
 q=tab('huecos_proteinas');q=q[q.elegida].set_index('ac')
 m=path_mito();name=q.index.str.replace(r'-\d+$','',regex=True).map(m.reset_index().set_index('UniProt').loc[lambda t:~t.index.duplicated(keep=False),'simbolo'])
 q['nombre']=name
 out=[]
 def add(nm,scope,t,z):
  a=(t.recupera&z).sum();b=(~t.recupera&z).sum();c=(t.recupera&~z).sum();d=(~t.recupera&~z).sum()
  if a+b<3 or c+d<3:return
  val=stats.fisher_exact([[a,b],[c,d]])
  out.append(dict(conjunto=nm,universo=scope,n=len(t),faltan=a,mantenidas=b,n_ref_falta=c,n_ref_mant=d,p=val.pvalue,odds=val.statistic))
 add('MitoCarta','todas',q,q.nombre.notna())
 add('Antigua_ATP5','todas',q,q.ATP5)
 pathways=pathnames();f=q[q.nombre.notna()]
 for nm,g in pathways.items():add(nm,'mitocondria',f,f.nombre.isin(g))
 a=pd.DataFrame(out);a['q']=bh(a.p);save(a,'huecos_funciones')
 print(report(a.nsmallest(6,'p'),'conjunto universo n faltan mantenidas p q',7),flush=True)
 f=f[f.nombre.isin(complexes()['V'])]
 print('V',len(f),f.recupera.sum(),f.nombre.nunique(),f.nombre.to_list(),flush=True)
if __name__=='__main__':arch_data();enrichment()
