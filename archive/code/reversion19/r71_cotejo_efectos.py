"""Comprobación independiente de los modelos principales por eliminación de efectos fijos."""
import numpy as np,pandas as pd,sys
from scipy import linalg,stats
from pathlib import Path
def test(path,out):
 df=pd.read_parquet(path/'principal.parquet')
 x=df.loc[(df.n>=30)&df.ab.notna()&df.tau.notna()].copy()
 assert len(x)==520 and x.n.sum()==179025
 x=x[x.groupby('grupo').region.transform('nunique')>1].copy().reset_index(drop=True)
 assert len(x)==519 and x.n.sum()==178866 and x.grupo.nunique()==82
 columns=[c for c in x if c.startswith(('pct_','log_','pb_','logOR_'))]
 def encode(field):return pd.get_dummies(x[field],dtype=float,drop_first=True).values
 blocks=np.column_stack([np.ones(len(x)),encode('bloque'),encode('grupo')])
 y=x[columns].values.astype(float)
 co=['rin']+[c for c in x if c.startswith(('qc_','s_Sst_','comp_'))]
 assert len(co)==35
 factors=x[co].values.astype(float);factors=(factors-factors.mean(0))/factors.std(0)
 ref=pd.read_csv(out/'r71_estado_ajustes.tsv',sep='\t')
 ref=ref.query("escala=='principal_30' and mutuo and ambito=='intra'")
 rows=[]
 for label,count in [('base',0),('mezcla',35)]:
  for key,target,other in [('tau','lg_t','lg_a'),('amiloide','lg_a','lg_t')]:
   for wt in ['unidad','persona'] if count else ['unidad']:
    weight=np.sqrt(1/x.groupby('grupo').grupo.transform('size').values) if wt=='persona'else np.ones(len(x))
    exog=np.column_stack([blocks,factors[:,:count],x[other]])*weight[:,None]
    u=x[target].to_numpy()*weight
    Q,U,P=linalg.qr(exog,mode='economic',pivoting=True)
    rr=int((abs(np.diag(U))>abs(U[0,0])*1.e-9).sum())
    Q=Q[:,:rr];z=u-Q@(Q.T@u)
    residual=y*weight[:,None]-Q@(Q.T@(y*weight[:,None]))
    b=z@residual/(z@z)
    err=residual-z[:,None]*b
    S=pd.DataFrame(z[:,None]*err).groupby(x.grupo).sum().to_numpy()
    n=len(x);k=rr+1;g=len(S)
    var=(S**2).sum(0)/(z@z)**2*g/(g-1)*(n-1)/(n-k)
    se=np.sqrt(var)
    df0=ref[ref.ajuste.eq(label)&ref.exposicion.eq(key)&ref.pesos.eq(wt)].set_index('indicador').loc[columns]
    assert len(df0)==len(columns)==144 and df0.rango.eq(k).all()
    gap=abs(df0.b.values-b).max();gap2=abs(df0.ee.values-se).max()
    assert gap<1.e-9 and gap2<1.e-9
    rows.append(dict(ajuste=label,exposicion=key,peso=wt,n=n,personas=g,respuestas=len(columns),rango=k,error_b=gap,error_ee=gap2))
 r=pd.DataFrame(rows)
 print(r.to_string(index=False),flush=True)
 r.to_csv(out/'r71_estado_cotejo.tsv',sep='\t',index=False)
if __name__=='__main__':test(*map(Path,sys.argv[1:]))
