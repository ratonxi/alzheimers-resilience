"""Evaluation of the unobserved-seed tests. One unit of resampling per simulated architecture."""
from pathlib import Path
import numpy as np,pandas as pd,sys
def boot(values):
 q=np.asarray(values,dtype=float);assert q.shape[0]==64 and np.isfinite(q).all()
 rng=np.random.default_rng(216336)
 v=rng.integers(0,64,(5000,64),dtype=np.int16)
 return np.quantile(q[v].mean(axis=1),[.025,.975],axis=0)
def stats0(q):
 lower,upper=boot(q)
 r={}
 for i,(k,z) in enumerate(q.items()):
  r[k]=z.mean();r['li_'+k]=lower[i];r['ls_'+k]=upper[i]
  r['n_pos_'+k]=sum(z>1.e-10);r['n_neg_'+k]=sum(z< -1.e-10)
 return r
def completed(path):
 out={};runs={}
 for f in sorted(path.glob('*.parquet')):
  spec,seed,i=f.stem.rsplit('_',2);seed=int(seed);i=int(i)
  a,b,c=spec.split('-')
  assert seed in (82000,83000,84000,85000)
  runs.setdefault((seed,a,b,c),{})[i]=f
 for spec,files in runs.items():
  seed,a,b,c=spec
  multi=b in ('cuatro','cuatro8');n=4 if multi else 2
  first=80+(seed-82000)//100
  assert set(files)<=set(range(first,first+n))
  if len(files)<n:continue
  t=pd.concat([pd.read_parquet(f)for f in files.values()],ignore_index=True)
  assert t.grupo.eq(a).all()and t.condicion.eq(c).all()and t.opciones.eq(n).all()and t.tarea.eq(b).all()
  assert np.array_equal(np.arange(seed,seed+64),np.sort(t.red.unique()))
  x=t[t.ventana.isin(('lectura','lectura_breve','lectura_tarde'))].copy()
  assert len(x)==64*n*3 and x.groupby('red').historia.nunique().eq(n).all()and set(x.historia)==set(range(n))
  assert not x.duplicated(['red','serie','ventana']).any()and not x.duplicated(['red','historia','ventana']).any()
  assert x.groupby('red').etiqueta.nunique().eq(n).all()
  assert np.array_equal(x.ruido,first+2*(x.serie//2)+((x.red-seed)//32))
  out[spec]=x
 return out
def metrics(q):
 n=int(q.opciones.iloc[0]);assert n in (2,4)
 assert q.ventana.nunique()==q.inicio_ms.nunique()==q.fin_ms.nunique()==1
 scale=(q.fin_ms.iloc[0]-q.inicio_ms.iloc[0])*.011
 x=q.sort_values(['red','historia'])
 first=x.red.unique()
 assert len(q)==len(x)==n*64
 assert np.array_equal(np.tile(np.arange(n),64),x.historia)
 all0=x[['n'+str(j)for j in range(8)]].to_numpy(dtype=int).reshape(64,n,8)
 z=all0[:,:,:n];i=np.arange(n);v=z[:,i,i]
 a=z.min(axis=2);b=z.max(axis=2)
 other=(z.sum(axis=2)-v)/(n-1)
 wm=(z==a[:,:,None]).sum(axis=2)
 wh=(z==b[:,:,None]).sum(axis=2)
 score=(v==a)/wm
 win=(v==a)&(wm==1);tie=(v==a)&(wm>1);lost=v>a
 assert np.all(win.astype(int)+tie+lost==1)
 mean_own=v.mean(axis=1)/scale;mean_alt=other.mean(axis=1)/scale
 suppress=mean_alt-mean_own
 effect=((z.sum(axis=1)-v)/(n-1)-v)/scale
 assert np.allclose(effect.mean(axis=1),suppress)
 base=z.mean(axis=1)
 spread=(base.max(axis=1)-base.min(axis=1))/scale
 silent=z.sum(axis=2)==0
 unit=lambda y:y.mean(axis=1)
 t=pd.DataFrame(dict(acierto=unit(score),alta=unit((v==b)/wh),unico=unit(win),empate=unit(tie),error=unit(lost),
        empate_min=unit(wm>1),silencio=unit(silent),silencio_total=unit(all0.sum(axis=2)==0),todas=win.all(axis=1).astype(float),
        antigua=mean_own,alternativas=mean_alt,supresion=suppress,sesgo=spread,tasa=z.mean(axis=(1,2))/scale,
        otras=all0[:,:,n:].mean(axis=(1,2))/scale,orden=(np.sign(suppress)+1)/2,cada_contraste=(effect>0).mean(axis=1),
        ip=x.ip_entrada.to_numpy().reshape(64,n).mean(axis=1),sst=x.sst_hz.to_numpy().reshape(64,n).mean(axis=1)),index=first)
 if n==2:
  zz=(score.mean(axis=1))
  assert np.array_equal((np.sign(np.rint((suppress-spread)*scale))+np.sign(np.rint((suppress+spread)*scale))+2)/4,zz)
  assert np.array_equal((suppress>spread+1.e-9),t.todas)
 checks=dict(historias=int(n*64),aciertos=int(win.sum()),empates=int(tie.sum()),errores=int(lost.sum()),
                 silencio=int(silent.sum()),dos_todas=int(win.all(axis=1).sum()),muestras_sin_actividad=int(silent.all(axis=1).sum()))
 return t,checks
def build(path,dest):
 q=completed(path);t={};o=[];joint=[];results=[];check=[];flip=[]
 for k,x in q.items():
  s,a,b,c=k
  if c in ('control','permutaD'):
   ref=q[s,a,b,'original'if c=='control'else'suelo']
   j=['red','serie','ventana'];use=['n'+str(i)for i in range(8)]+['historia','etiqueta','sst_hz','ip_entrada']
   pd.testing.assert_frame_equal(x.set_index(j).sort_index()[use],ref.set_index(j).sort_index()[use],check_exact=True)
   check.append(dict(semilla=s,grupo=a,tarea=b,condicion=c,comparados=len(x)*len(use)))
  for name,z in x.groupby('ventana'):
   r,h=metrics(z)
   t[s,a,b,c,name]=r
   info=dict(semilla=s,grupo=a,tarea=b,condicion=c,ventana=name,redes=64,opciones=int(x.opciones.iloc[0]))
   o.append(dict(**info,**h))
   results.append(dict(**info,**stats0(r)))
 for (s,a,b,c,w),r in sorted(t.items()):
  comps=[(a,b,'original'),(a,b,'suelo')]
  if a!='cambio':comps.append(('cambio',b,c))
  if b in ('mitad','sin','blanco','segunda'):comps.append((a,'normal',c))
  if b=='cuatro8':comps.append((a,'cuatro',c))
  for g,h,k in comps:
   ref=(s,g,h,k,w)
   if (a,b,c)==(g,h,k)or ref not in t:continue
   u=t[ref]
   assert u.index.equals(r.index)
   info=dict(semilla=s,grupo=a,tarea=b,condicion=c,ventana=w,frente_a='-'.join((g,h,k)))
   d=r-u
   joint.append(dict(**info,**stats0(d)))
   flip.append(dict(**info,suben=sum(d.acierto>0),bajan=sum(d.acierto<0),igual=sum(d.acierto==0),
            cambia_signo=sum(r.supresion*u.supresion<0),emparejadas=len(u)))
 for name,x in [('resultados',results),('decisiones',o),('contrastes',joint),('signos',flip),('cotejo',check)]:
  if not x:continue
  p=dest/('r73_nuevas_'+name+'.tsv')
  a=p.with_suffix('.nuevo.tsv');pd.DataFrame(x).to_csv(a,index=False,sep='\t',lineterminator='\n');a.replace(p)
 print('Condiciones',len(q),flush=True)
 if q:
  a=pd.DataFrame(results)
  print(a[a.ventana.eq('lectura_tarde')][['semilla','grupo','tarea','condicion','acierto','li_acierto','ls_acierto','todas','sesgo','supresion','tasa','silencio']].round(5).to_string(index=False),flush=True)
if __name__=='__main__':build(*map(Path,sys.argv[1:]))
