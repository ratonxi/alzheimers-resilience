"""Lectura causal de historias simuladas. Regla de dos alternativas fijada antes de leer."""
from r71_lectura_red import counts,E
import pandas as pd,numpy as np
from pathlib import Path
import sys
from scipy import stats
W=['theta_inicio','theta','post_1','nueva','breve2','tarde2','lectura','lectura_breve','lectura_tarde']
def completed(folder):
 files={}
 for f in sorted(folder.glob('*.parquet')):
  d,s,i=f.stem.rsplit('_',2);s=int(s);i=int(i)
  assert s in (80000,81000) and i in ([0,1]if s==80000 else [40,41])
  files.setdefault((s,*d.split('-')),[]).append(f)
 t={}
 for k,ps in files.items():
  if len(ps)!=2:continue
  s,g,m,u=k
  a=pd.concat([pd.read_parquet(p)for p in ps],ignore_index=True)
  assert np.array_equal(np.arange(s,s+64),np.sort(a.red.unique()))
  assert not a.duplicated(['red','historia','ventana']).any()
  assert set(a.historia)=={0,5 if m=='alternativa'else 4}
  assert a.grupo.eq(g).all()and a.modo.eq(m).all()and a.copia.eq(u).all()
  assert len(a)==128*(9 if u=='ninguna'else 3)
  assert a.select_dtypes('number').notna().all().all()
  t[k]=a
 return t
def one(d,target,other):
 q=d.loc[d.historia.eq(target)].sort_values('red')
 _,c,scale=counts(q)
 highest=c.max(1);running=c.sum(1)
 tc,oc=c[:,target],c[:,other]
 nmax=(c==highest[:,None]).sum(1)
 metric=dict(dif=(tc-oc)/scale,favorece=tc>oc,contra=tc<oc,empate=tc==oc,
  antigua=tc/scale,alternativa=oc/scale,activa_dos=(tc+oc)>0,total=running/scale,
  correcta8=(tc==highest)&(nmax==1),empata8=(tc==highest)&(nmax>1),
  repartida8=(tc==highest)/nmax,con_actividad=running>0)
 return c,pd.DataFrame(metric,index=q.red.to_numpy())
def sign(t):
 a=np.sign(t)
 return (a+1.)*.5
def summarize(v,b):
 c,a0=one(v,0,b);d,a1=one(v,b,0)
 assert a0.index.equals(a1.index)
 z=(a0.astype(float)+a1.astype(float))/2.
 z['dos_aciertos']=a0.favorece&a1.favorece
 z['dos_correctas8']=a0.correcta8&a1.correcta8
 z['ambas_opuestas']=a0.contra&a1.contra
 z['sin_senal_doble']=~(a0.activa_dos|a1.activa_dos)
 z['silencio_doble']=~(a0.con_actividad|a1.con_actividad)
 z['id2']=z.favorece+.5*z.empate
 z['orden']=sign(z.dif)
 z['igualdad']=z.dif==0
 z['divergencia']=(c!=d).any(1)
 z['l1']=np.abs(c-d).sum(1)
 z['tasa_desempate']=1-z.empate
 z['ganan_otros']=(z.correcta8+z.empata8)==0
 assert np.allclose(z.id2,.5*(sign(a0.dif)+sign(a1.dif)))
 return z
def interval(y):
 v=np.asarray(y,dtype=float);n=len(v)
 if n<2:return np.nan,np.nan
 rng=np.random.default_rng(216336)
 b=v[rng.integers(0,n,(5000,n),dtype=np.int16)].mean(1)
 return np.quantile(b,[.025,.975])
def desc(q):
 n=len(q)
 out=dict(redes=n)
 if n==0:return out
 out.update(q.mean().to_dict())
 for k in ['id2','orden','dif','divergencia']:
  out['li_'+k],out['ls_'+k]=interval(q[k])
 out['sin_empate']=q.favorece.sum()/q.tasa_desempate.sum()if q.tasa_desempate.sum()>0 else np.nan
 for k in ['dos_aciertos','dos_correctas8','ambas_opuestas','sin_senal_doble','silencio_doble','divergencia','igualdad']:out['n_'+k]=q[k].sum()
 r=q.dif[q.dif.ne(0)]
 out['p_signo']=stats.binomtest(r.gt(0).sum(),len(r)).pvalue if len(r)else 1.
 return out
def compare(z):
 res=[]
 for (s,g,m,u,w),q in z.items():
  for comp,mode,copy in [(r,m,u)for r in ['sana','cambio','dcv']if r!=g]+([(g,'normal',u)]if m!='normal'else [])+([(g,m,'ninguna')]if u!='ninguna'else []):
   k=(s,comp,mode,copy,w)
   if k not in z:continue
   a=z[k]
   assert q.index.equals(a.index)
   x=dict(semilla=s,grupo=g,modo=m,copia=u,ventana=w,frente=comp,otro_modo=mode,otra_copia=copy)
   for col in ['dif','id2','orden','divergencia','correcta8','antigua','alternativa','tasa_desempate','dos_aciertos']:
    d=q[col].astype(float)-a[col].astype(float)
    x[col]=d.mean()
    x['li_'+col],x['ls_'+col]=interval(d)
   res.append(x)
 return pd.DataFrame(res)
def run(folder,out):
 t=completed(folder);rows=[];z={}
 for (s,g,m,u),d in t.items():
  for w in W if u=='ninguna'else W[-3:]:
   q=summarize(d[d.ventana.eq(w)],5 if m=='alternativa'else 4)
   z[s,g,m,u,w]=q
   if u=='todas':assert q.divergencia.sum()==0 and q.id2.eq(.5).all() and q.orden.eq(.5).all()
 for (s,g,m,u,w),q in z.items():
  ref=dict(semilla=s,grupo=g,modo=m,copia=u,ventana=w)
  rows.append(dict(**ref,subgrupo='todos',**desc(q)))
  if w in W[-3:]:
   v=z[s,g,m,'ninguna','tarde2']
   for key in ['sin_senal_doble','silencio_doble']:
    rows.append(dict(**ref,subgrupo=key,**desc(q.loc[v[key]])))
 a=pd.DataFrame(rows)
 a.to_csv(out/'r71_historia.tsv',sep='\t',index=False)
 x=compare(z)
 if len(x):x.to_csv(out/'r71_historia_contrastes.tsv',sep='\t',index=False)
 return a,z
if __name__=='__main__':
 a,z=run(Path(sys.argv[1]),Path(sys.argv[2]))
 print(a.query("subgrupo=='todos' and ventana in ['tarde2','lectura','lectura_tarde']")[['semilla','grupo','modo','copia','ventana','id2','orden','n_dos_aciertos','n_sin_senal_doble','n_divergencia']].round(4).to_string(index=False))
