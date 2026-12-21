from comparar_pares import *
from razon_prueba import verify,simulation
def main():
 rows=[]
 r=np.array(simulation())
 print('simulacion',len(r),r[:,1].sum(),r[:,3].max(),r[:,4].sum())
 gen=np.random.default_rng(83290)
 for k in CHI+UW+FR:
  d,x=frames(k)
  z=d[['APP17solo','tau354'] if k not in FR else ['appAB','mapt']].to_numpy(float)
  y=d.libre.astype(float).to_numpy()
  ix=np.isfinite(z).all(axis=1)
  t=x.loc[ix].dropna(axis=1)
  sel=gen.choice(len(t.columns),size=200,replace=False)
  q=t.to_numpy(float)[:,sel]
  u,v=np.triu_indices(200,k=1)
  assert len(d)==len(t)
  r=verify(y[ix],q,z[ix],u,v)
  print(k,len(v),r[3],r[4])
  rows.append(dict(area=k,**dict(zip('n pares error_absoluto error_normalizado violaciones fraccion techo techo_precision'.split(),r))))
 save(rows,'razon_validacion')
if __name__=='__main__':main()
