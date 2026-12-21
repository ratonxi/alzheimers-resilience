from ca1_precision import *
def sub(z,j):return z|dict(X=z['X'][:,j])
def many(tr,te,ss):
 return pd.DataFrame([{k:v for k,v in x.items() if k in ['escala','lectura','grados','error','error0','reduce','cos']} for s in ss for x in evaluate2(sub(tr,s),sub(te,s)) if x['lectura'] in ('actual','comun','antiguo')]).groupby('lectura',as_index=False).mean().to_dict('records')
def run(nrep=12):
 d=tabla();start=time.time();res=[]
 for ii,(animal,td) in enumerate(d.groupby('raton')):
  row=mkbase(td.iloc[0]);a=triplet(td)
  rng=np.random.default_rng(55002+ii)
  tr=area(a[0]);te=area(a[2])
  N=a[0]['n'];assert N>=24
  rr=np.argsort(rng.random((nrep,N)),axis=1)
  for k in (24,50,100):
   if k>N:continue
   selections=rr[:,:k] if k<N else np.arange(N)[None,:]
   out=many(tr,te,selections)
   res.extend(row|dict(cel=N,k=k,reps=len(selections))|q for q in out)
  print(ii,round(time.time()-start,1),flush=True)
 g=pd.DataFrame(res);save(g,'ca1_equilibra')
 t=g.pivot(index=['raton','ad','mk','k'],columns='lectura',values='grados').reset_index()
 t['ganancia']=t.actual-t.comun
 s=[]
 for k,r in t.groupby('k'):
  for y in ['actual','antiguo','comun','ganancia']:
   s.append(dict(k=k,medida=y,**prueba(r[y])))
 save(s,'ca1_equilibra_res')
 print(pd.DataFrame(s)[['k','medida','n','media','pos','p_media','li','ls']].round(5).to_string(index=False))
if __name__=='__main__':run()
