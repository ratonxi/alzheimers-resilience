from r6_rsrp1 import *
from signos_exactos import encode,score,sign_proofs,tests,pop
import itertools as it
import math
REF='RSRP1'
def prepare():
 modes=[[p.stem[len(site)+1:]for p in sorted((NUEVO/'cruce').glob(site+'_*.npz'))]for site in LOCI]
 items=[(site,k)for site,opts in zip(LOCI,modes)for k in opts]
 idx=get(LOCI[0],CORE[0])[0].columns
 for k in items:idx=idx.intersection(get(*k)[0].columns)
 assert len(idx)==17181
 return idx,dict(zip(LOCI,modes)),[CORE]+[p for p in it.product(*modes)if p!=CORE]
def base3(idx,keys):
 return [get(j,tag)[0][idx].to_numpy()for j,tag in zip(LOCI,keys)]
def group(idx):
 i=idx.get_loc(REF)
 vals=base3(idx,CORE)
 n=28
 own=np.vstack(vals)
 observed=score(*encode(own.T),n)
 al=tab('r6_rsrp_amplio').set_index('senal').reindex(idx)
 assert np.allclose(observed/2**n,al.p_signo,rtol=1.e-6,atol=1.e-12)
 assert observed[i]==58
 out=[]
 for j in range(3):
  u=np.vstack([q for k,q in enumerate(vals)if k!=j])
  w=vals[j]
  p=score(*encode(u.T),len(u))
  sign=np.sign(np.sign(u).sum(axis=0))
  direction=np.sign(w)*sign
  for a,case in [(p.min(),'lider'),(p[i],'igual_RSRP1'),(p[i],'mejor_o_igual')]:
   hit=(p<=a)if case=='mejor_o_igual'else(p==a)
   for g in np.flatnonzero(hit):
    f=int((direction[:,g]>0).sum());r=int((direction[:,g]<0).sum())
    out.append(dict(reservada=LOCI[j],regla=case,gen=idx[g],genes=hit.sum(),antes=int((p<p[g]).sum()),dir=int(sign[g]),n=len(u),p=p[g]/2**len(u),coinciden=f,contrarios=r,cola=binom.sf(f-1,f+r,.5),corr_bonf=min(1.,binom.sf(f-1,f+r,.5)*hit.sum())))
 d=pd.DataFrame(out)
 save(d,'r6_rsrp_fuera')
 print(report(d[d.gen.eq(REF)&d.regla.eq('igual_RSRP1')],'reservada genes antes n coinciden contrarios cola corr_bonf',6),flush=True)
def families():
 idx,modes,opts=prepare()
 print('métodos',modes,flush=True)
 group(idx)
 cache={}
 n=28;lim=58;i=idx.get_loc(REF)
 for j,site in enumerate(LOCI):
  for key in modes[site]:
   u=get(site,key)[0][idx].to_numpy().T
   s,t=encode(u)
   step=[0,8,18][j]
   cache[(site,key)]=(s<<step,t<<step)
 summary=[];best=[]
 def stream():
  for opt in opts:
   aa=[cache[site,k]for site,k in zip(LOCI,opt)]
   s,m=[np.bitwise_or.reduce(z)for z in zip(*aa)]
   p=score(s,m,n)
   pos=pop(s);neg=pop(m)-pos
   a=dict(zip(LOCI,opt))
   summary.append(dict(**a,genes=len(p),min_p=p.min()/2**n,extremos=(p<=lim).sum(),mas=(p<lim).sum(),rango=1+(p<p[i]).sum(),positivos=pos[i],negativos=neg[i],p=p[i]/2**n,principal=opt==CORE))
   for j in np.flatnonzero(p<=lim):
    best.append(dict(**a,gen=idx[j],favor=max(pos[j],neg[j]),omitidos=n-int(pos[j])-int(neg[j]),dir=int(np.sign(float(pos[j])-neg[j])),p=p[j]/2**n,principal=opt==CORE))
   yield s,m
 t,w,c=sign_proofs(stream(),n,lim,True)
 print(t,{k:v/(1<<28)for k,v in t.items()},len(w),len(c))
 g=pd.DataFrame(summary)
 b=pd.DataFrame(best)
 hit0=b[b.principal].gen.nunique()
 assert len(opts)==len(g)==180 and hit0==1 and len(c)==b.gen.nunique()
 table=pd.DataFrame([dict(regla=k,casos=v,total=1<<n,fraccion=v/(1<<n),genes=len(idx),extremos=dict(principal=hit0,alguna=len(c),todas=len(w))[k],opciones=len(opts)if k!='principal'else 1)for k,v in t.items()])
 save(table,'r6_rsrp_exacto')
 save(g,'r6_rsrp_opciones');save(b,'r6_rsrp_extremos')
 print(b.groupby(['gen','dir','favor']).size().sort_values(ascending=False).head(20))
 print(g.groupby(['BA9','negativos']).size())
if __name__=='__main__':tests();families()
