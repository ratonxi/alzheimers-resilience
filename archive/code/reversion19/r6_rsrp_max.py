from r6_rsrp_familia import prepare,LOCI,get,tab,save
from signos_exactos import encode,score,collect
import numpy as np
import pandas as pd
def matrices(idx,modes,opts):
 cache={}
 for j,site in enumerate(LOCI):
  for key in modes[site]:
   u=get(site,key)[0][idx].to_numpy().T
   s,t=encode(u)
   step=[0,8,18][j]
   cache[(site,key)]=(s<<step,t<<step)
 a=np.array([np.bitwise_or.reduce([cache[site,k]for site,k in zip(LOCI,opt)],axis=0)for opt in opts])
 return tuple(a.transpose(1,0,2))
def total(a,b,n,lim,step,progress=False):
 # Acumular por gen sin guardar la matriz permutaciones por genes.
 # Dos representantes complementarios por cada fila en freq.
 m=len(a);nb=a.shape[1];width=1<<(n-1)
 maxima=np.zeros(width,np.uint8)
 assert m<255
 per=np.zeros(nb,np.int64);orig=np.zeros(nb,np.int64);nrec=0
 for j in range(0,nb,step):
  i=slice(j,j+step)
  s=a[:,i];q=b[:,i]
  ids=[]
  r,h=collect(s.ravel(),q.ravel(),n,lim)
  ids.append((r%s.shape[1]).astype(np.uint64)*width+h)
  z,num=np.unique(np.concatenate(ids),return_counts=True)
  assert len(z)==0 or num.max()<=m
  w=(z%width).astype(np.int64)
  g=(z//width).astype(np.int64)
  np.maximum.at(maxima,w,num.astype(np.uint8))
  orig[j+g[w==0]]=num[w==0]
  np.add.at(per,j+g,num)
  nrec+=len(z)
  if progress and j%(step*10)==0:print(lim,j,nrec,flush=True)
 assert np.all(orig==(score(a,b,n)<=lim).sum(axis=0))
 assert maxima[0]==orig.max()
 freq=np.bincount(maxima,minlength=m+1)*2
 assert freq.sum()==1<<n
 return orig,freq,per
def small():
 rng=np.random.default_rng(12860);nn=0
 for n in range(5,11):
  for reps in range(3):
   a=np.array([encode(rng.integers(-1,2,(19,n)))for i in range(7)])
   s,q=a[:,0],a[:,1]
   for lim in [2,2*(n+1)]:
    orig,f,per=total(s,q,n,lim,11)
    t=np.array([(score(s,q,n,x)<=lim).sum(axis=0) for x in range(1<<n)])
    assert np.array_equal(f,np.bincount(t.max(axis=1),minlength=8))
    assert np.array_equal(per,t.sum(axis=0)//2)
    nn+=1
 print('pruebas',nn,flush=True)
def main():
 small()
 idx,modes,opts=prepare()
 u,v=matrices(idx,modes,opts)
 fs=[];st=[]
 for lim in [2,58]:
  orig,f,per=total(u,v,28,lim,448,True)
  t=np.cumsum(f[::-1])[::-1]
  assert t[0]==(1<<28)
  fr=t/t[0]
  if lim==58:assert t[1]==964684+24784404 and t[180]==64
  fs.append(pd.DataFrame(dict(umbral=lim,k=np.arange(len(f)),frecuencia=f,al_menos=t,proporcion=fr,maximo_observado=orig.max(),genes=(orig>0).sum())))
  st.append(pd.DataFrame(dict(umbral=lim,gen=idx,metodos=orig,intercambios=2*per,p_max=fr[orig]))[orig>0])
  print(lim,orig.max(),[(k,int(t[k]),fr[k])for k in sorted({1,16,24,72,180,orig.max()})],flush=True)
  print(st[-1].sort_values('metodos',ascending=False).to_string(index=False),flush=True)
 z=pd.concat(fs);r=pd.concat(st)
 r['bonf_dos']=np.minimum(1.,2*r.p_max)
 save(z,'r6_rsrp_permutaciones');save(r,'r6_rsrp_frecuencia')
if __name__=='__main__':main()
