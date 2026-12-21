"""Reproduce el barrido prefiltrado desde correlaciones parciales publicadas en el paquete.
No procesa perfiles individuales ni verifica la clasificación celular de origen.
"""
from pathlib import Path
import numpy as np,pandas as pd
from scipy.special import betainc,erfcinv,erfc
D=Path(__file__).resolve().parent
R=D/('tablas' if (D/'tablas').is_dir() else 'res')
def read(name):return pd.read_csv(R/('r6_pan_'+name+'.tsv'),sep='\t',low_memory=False)
def check(name,a,b,tol=1.e-7):
 a=np.asarray(a);b=np.asarray(b)
 if not np.allclose(a,b,rtol=tol,atol=tol*1.e-4,equal_nan=True):
  k=np.argmax(np.abs(a-b));raise AssertionError((name,k,a.flat[k],b.flat[k]))
def fdr(p):
 m=len(p);i=np.argsort(p)
 return np.minimum.accumulate((p[i]*m/np.arange(1,m+1))[::-1])[::-1][i.argsort()].clip(max=1)
def partial(z,n):
 left=np.sort(erfc(-z/np.sqrt(2))/2,axis=1)
 right=np.sort(erfc(z/np.sqrt(2))/2,axis=1)
 return np.minimum(1,2*(z.shape[1]-n+1)*np.minimum(left[:,n-1],right[:,n-1]))
def family(k,a):
 label='cuatro' if k==4 else 'cinco'
 if k==4:a=a[a.serie!='GSE263468']
 reference=read(label).set_index(['clase','gen']).sort_index()
 g=a.set_index(['clase','gen','serie'])
 assert g.index.is_unique and reference.index.is_unique
 g=g.unstack('serie')
 idx=g.index[(g.mediana.min(axis=1)>=3)&(g.frac.min(axis=1)>=.6)&(g.varia==True).all(axis=1)&g.r.notna().all(axis=1)]
 b=reference[reference.incluido]
 assert len(idx)==len(b) and idx.equals(b.index)
 val=g.loc[idx]
 for col in ['r','varia','frac','gl','n']:assert val[col].shape==(len(b),k)
 df=val.gl.to_numpy()
 r=val.r.to_numpy()
 # La ley t se evalúa con la beta incompleta, independiente del cálculo con t.sf.
 p=np.clip(betainc(df/2,.5,np.maximum(1.-r*r,1e-14)),1e-14,1.)
 check('p de serie',p,val.p,tol=2.e-6)
 # Cálculo desde la tabla de coeficientes sin el p de origen.
 z=np.sign(r)*np.sqrt(2.)*erfcinv(p)
 m=val.n.to_numpy()
 score=np.sum(np.sqrt(m)*z,axis=1)/np.sqrt(m.sum(axis=1))
 check('n',m.sum(axis=1),b.n)
 check('z',score,b.z,tol=5.e-6)
 check('neg',(r<0).sum(axis=1),b.neg)
 sign=np.sign(score)
 # Algunos resultados numéricamente nulos pueden cambiar de signo por redondeo.
 ok=abs(score)>1.e-9
 check('acuerdo',(r*sign[:,None]>0).sum(axis=1)[ok],b.acuerdan[ok])
 for suffix,v in [('',erfc(abs(score)/np.sqrt(2))),('_2',partial(z,2)),('_3',partial(z,3)),('_todas',partial(z,k))]:
  check('p'+suffix,v,b['p'+suffix])
  check('q'+suffix,fdr(v),b['q'+suffix+'_global'])
  for c,ix in b.groupby(level='clase').indices.items():
   check('q por clase',fdr(v[ix]),b['q'+suffix].to_numpy()[ix])
 pick=(b.q_global<=.05)
 assert np.array_equal(fdr(erfc(abs(score)/np.sqrt(2)))<=.05,pick)
 return dict(series=k,pruebas=len(b),seleccion=int(pick.sum()),genes=b.index.get_level_values('gen')[pick].nunique(),
    disminuciones=int((score[pick]<0).sum()),aumentos=int((score[pick]>0).sum()),replica=int((b.q_2_global<=.05).sum()))
def main():
 t=read('series');ans=[]
 for k in [4,5]:
  a=family(k,t);ans.append(a);print(a)
 assert ans[0]['pruebas']==35968 and ans[0]['seleccion']==102
 return ans
if __name__=='__main__':main()
