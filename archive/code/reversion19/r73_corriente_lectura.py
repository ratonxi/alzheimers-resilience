"""Mecanismo de lectura en red sintética. Contrastes en Hz por grupo y tarea de dos historias."""
from r72_local_lectura import *
from r71_analizar_historia import one,sign
from scipy import stats
def computed(folder):
 groups={}
 for f in sorted(folder.glob('*.parquet')):
  d,s,i=f.stem.rsplit('_',2);s=int(s);i=int(i)
  assert s in (80000,81000) and i in ([0,1]if s==80000 else [40,41])
  g,m,u=d.split('-')
  assert m=='normal' and g in ('sana','cambio','dcv')
  groups.setdefault((s,g,u),[]).append(f)
 t={}
 for k,ps in groups.items():
  if len(ps)!=2:continue
  s,g,u=k
  a=pd.concat([pd.read_parquet(p)for p in ps],ignore_index=True)
  assert np.array_equal(np.arange(s,s+64),np.sort(a.red.unique()))
  assert not a.duplicated(['red','historia','ventana']).any() and len(a)==384
  assert set(a.historia)=={0,4}and set(a.ventana)==set(W[-3:])
  assert a.grupo.eq(g).all()and a.copia.eq(u).all()
  assert a.select_dtypes('number').notna().all().all()
  t[k]=a
 return t
def extra(d,w):
 q=block(d,w)
 z=d[d.ventana==w]
 _,a=one(z,0,4);_,b=one(z,4,0)
 # d = e0-e4. d(hist 0) = bias - suppression, d(hist 4) = bias + suppression.
 bias=(a.dif-b.dif)/2
 assert np.allclose(bias-q.supresion,a.dif)and np.allclose(bias+q.supresion,-b.dif)
 assert np.allclose(.5*(sign(q.supresion-bias)+sign(q.supresion+bias)),q.acierto)
 q['sesgo']=bias
 q['sesgo_absoluto']=bias.abs()
 q['ambos']=(a.contra&b.contra).astype(float)
 q['ambos_silencio']=(~a.activa_dos&~b.activa_dos).astype(float)
 q['sin_dos_por_ensayo']=1-0.5*(a.activa_dos.astype(float)+b.activa_dos.astype(float))
 q['tasa_media']=(q.antigua+q.alternativa)/2
 q['ventaja']=q.supresion-q.sesgo_absoluto
 assert np.array_equal(q.ambos,(q.ventaja>1.e-10).astype(float))
 return q
def tables(path,dest):
 q=completed(path)
 b=computed(path/'corriente')
 groups=sorted(set((s,g)for s,g,u in b))
 for s,g in groups:
  v=q[s,g,'normal','ninguna']
  b[s,g,'original']=v
  # The control may be in the local state series, which has the identical reloaded probe.
  if (s,g,'control')not in b:
   ff=path/'local'
   all0=sorted(ff.glob(f'{g}-normal-control_{s}_*.parquet'))
   if len(all0)==2:b[s,g,'control_local']=pd.concat([pd.read_parquet(i)for i in all0])
 obs=[];delta=[];fact=[];flip=[];verify=[]
 for s,g in groups:
  for w in W[-3:]:
   z={u:extra(v,w)for (seed,gr,u),v in b.items() if seed==s and gr==g}
   a=z['original']
   for u,d in sorted(z.items()):
    m=dict(semilla=s,grupo=g,estado=u,ventana=w,redes=len(d))
    assert d.index.equals(a.index)and np.isfinite(d).all().all()
    if u in ('control','control_local'):
     pd.testing.assert_frame_equal(a,d,check_exact=True)
     e=[f'e{i}'for i in range(8)]
     def key(k):return k.loc[k.ventana.eq(w)].set_index(['red','historia']).sort_index()[e]
     pd.testing.assert_frame_equal(key(b[s,g,'original']),key(b[s,g,u]),check_exact=True)
     verify.append(dict(**m,observaciones=len(d)*2*8))
    obs.append(dict(**m,**measure(d)))
    if u=='original':continue
    for v in ['original']+({'inter8050':['inter80'],'inter20550':['inter205'],'mediaS50':['mediaS'],'media205':['sin205']}.get(u,[])):
     if v not in z:continue
     diff=d-z[v]
     delta.append(dict(**m,referencia=v,**measure(diff)))
     su=d.supresion;sv=z[v].supresion
     flip.append(dict(**m,referencia=v,comparados=len(d),inversion=sum(su*sv<0),igual=sum(su*sv>0),
       empate=sum(su*sv==0),acierto_subio=sum(diff.acierto>0),acierto_bajo=sum(diff.acierto<0),acierto_igual=sum(diff.acierto==0)))
   if not set(['suelo','sin80','sin205'])<=set(z):continue
   n=z['suelo'];f=z['sin80'];h=z['sin205']
   # n = D in both terms fixed, f = D free in -205, h = D free in 80.
   for name,t in [('d_205_solo',f-n),('d_80_solo',h-n),('d_205_condicionado',a-h),('d_80_condicionado',a-f),
                  ('interaccion',a-f-h+n),('d_205_promedio',.5*(f-n+a-h)),('d_80_promedio',.5*(h-n+a-f))]:
    fact.append(dict(semilla=s,grupo=g,ventana=w,contraste=name,**measure(t)))
   assert np.allclose(.5*(f-n+a-h+h-n+a-f),a-n)
 for key,r in [('resultados',obs),('contrastes',delta),('cambios',flip),('factorial',fact),('cotejo',verify)]:
  if not r:continue
  dest0=dest/f'r73_corriente_{key}.tsv';tmp=dest0.with_suffix('.nuevo.tsv')
  pd.DataFrame(r).to_csv(tmp,index=False,sep='\t',lineterminator='\n');tmp.replace(dest0)
 df=pd.DataFrame(obs)
 print('Condiciones',len(obs)//3,'Controles',len(verify)//3,flush=True)
 if len(df):
  print(df.query("ventana=='lectura_tarde'")[['semilla','grupo','estado','supresion','acierto','sesgo_absoluto','tasa_media','sin_dos_por_ensayo','positivo_supresion']].round(4).to_string(index=False))
if __name__=='__main__':tables(*map(Path,sys.argv[1:]))
