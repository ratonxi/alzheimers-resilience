from r6_rsrp_familia import *
from r6_rsrp_max import total
from r6_somas_226901 import NEUR,PRE
import scipy.special as spc
import scipy.stats as sps
import signos_exactos as se
from functools import lru_cache
FOCUS='RSRP1 NRXN3 NRXN1 NRXN2 RMDN2 LONP1 NDRG4 ADARB1 SMAP2 HACE1 CADPS ANKS1B C3 TYROBP RPRML DDN TBCB SST VGF RPH3A HES4 MID1IP1'.split()
METHODS=['previo','empate','ambos','tasa','centro']
def get_raw(idx,modes):
 q,x=use()
 raw={};area='BA9'
 for key in modes[area]:
  m,cl=key.split('_')
  u=q[(q.modo==m)&(q.cl==int(cl))&q.n.ge(5)]
  def one(k):
   s=u[u.grupo==k];y=x.loc[s.index,idx].copy()
   y.index=s.idp
   return y.sort_index(),s.set_index('idp').lib.sort_index()
  a,la=one('AT8');b,lb=one('MAP2')
  assert a.index.equals(b.index)and len(a)==8
  z=np.log2((a+.5)/(b+.5)).sub(np.log2((la+1)/(lb+1)),axis=0)
  assert np.allclose(z,get(area,key)[0][idx])
  raw[area,key]=(a.values,b.values,la.to_numpy(),lb.to_numpy())
 x,u,y,g=getlcm()
 ex=x.loc[u.area.ne('ref')];a=ex.loc[:,ex.min()>0]
 meds=(x[a.columns]/np.exp(np.log(a).mean(axis=0))).median(axis=1)
 div={'mediana':meds,'cpm':x.sum(axis=1)}
 for tag,li in [('pre',PRE),('neuronas',NEUR)]:
  assert (y.loc[u.area.isin(['tangle','far']),li]>0).all().all()
  div[tag]=np.exp(np.log(y[li].clip(lower=1)).mean(axis=1))
 a=take(u,y[idx],'tangle').values
 b=take(u,y[idx],'far').values
 for k in modes['STG']:
  d=div.get(k,meds).to_frame('z')
  da,db=[take(u,d,c).z.to_numpy()for c in ['tangle','far']]
  raw['STG',k]=(a,b,da,db)
 return raw
def process(idx,modes):
 raw=get_raw(idx,modes)
 counts=[];xout={};subset=[]
 members=set(tab('r6_pan_cuatro').query('q_global<=0.05').gen)
 assert len(members)>20
 for j,site in enumerate(LOCI):
  for key in modes[site]:
   base=get(site,key)[0][idx].to_numpy()
   k=(site,key)
   if site=='EC':
    q=np.zeros_like(base,dtype=bool);both=~q
    a=base*0+1;b=a.copy();rate=base
   else:
    a,b,la,lb=raw[k]
    q=(a==0)&(b==0);both=(a>0)&(b>0)
    # Con escalas sin pseudocuenta, un cero queda en el extremo de la distribución. Solo se usa el signo.
    rate=np.where(both,np.log2(a.clip(1)/b.clip(1))-np.log2(la/lb)[:,None],np.sign(a-b).astype(float)*1.e6)
    if site=='STG'and key=='cuantil':
     rate=base.copy();rate[q]=0
    z=((base>0)==(la<lb)[:,None]) | ~q
    if site=='BA9':assert z.all()
   center=base-np.nanmedian(np.where(q,np.nan,base),axis=1)[:,None]
   allm={'previo':base,'empate':np.where(q,0.,base),'ambos':np.where(both,base,0.),'tasa':rate,'centro':np.where(q,0.,center)}
   for label,x in allm.items():
    xout[k+(label,)]=x
   if site=='EC':continue
   for group,ii in [('todos',np.ones(len(idx),bool)),('panel',idx.isin(members)),('comunes',both.all(0))]:
    zz=q[:,ii]
    counts.append(dict(serie=site,modo=key,grupo=group,genes=ii.sum(),pares=zz.size,doble_cero=zz.sum(),parece_cambio=(zz&(np.abs(base[:,ii])>1.e-10)).sum(),parece_sube=(zz&(base[:,ii]>1.e-10)).sum(),ninguna=zz.all(0).sum(),sin_datos_unanime=(zz.all(0)&((base[:,ii]>1.e-10).all(0)|(base[:,ii]< -1.e-10).all(0))).sum(),algun_cero=(~both[:,ii]).sum()))
   for g in FOCUS:
    if g not in idx:continue
    i=idx.get_loc(g)
    row=dict(serie=site,modo=key,gen=g,n=len(base),lecturas_a=a[:,i].sum(),lecturas_b=b[:,i].sum(),min_a=a[:,i].min(),min_b=b[:,i].min(),sin_datos=q[:,i].sum(),ambos=both[:,i].sum())
    for name,d in allm.items():
     row['pos_'+name]=(d[:,i]>1.e-10).sum();row['neg_'+name]=(d[:,i]< -1.e-10).sum()
    subset.append(row)
 save(pd.DataFrame(counts),'r6_ceros_cobertura');save(pd.DataFrame(subset),'r6_ceros_genes')
 return xout,raw
def makemat(xout,idx,modes,opts,method):
 cache={}
 for j,site in enumerate(LOCI):
  for key in modes[site]:
   s,t=encode(xout[site,key,method].T)
   step=[0,8,18][j]
   cache[(site,key)]=(s<<step,t<<step)
 a=np.array([np.bitwise_or.reduce([cache[site,k]for site,k in zip(LOCI,opt)],axis=0)for opt in opts])
 return tuple(a.transpose(1,0,2))
def exact(xout,idx,modes,opts):
 output=[];xt=[];by=[]
 for method in METHODS:
  u,v=makemat(xout,idx,modes,opts,method)
  neq=pop(v);ns=pop(u);neg=neq-ns
  for g in FOCUS:
   if g not in idx:continue
   i=idx.get_loc(g)
   by.extend([dict(metodo=method,gen=g,BA9=p[0],EC=p[1],STG=p[2],prim=p==CORE,positivos=ns[j,i],negativos=neg[j,i],validos=neq[j,i])for j,p in enumerate(opts)])
  pv=score(u,v,28)
  for lim in [2,58]:
   orig,f,per=total(u,v,28,lim,768)
   assert np.array_equal(orig,(pv<=lim).sum(axis=0))
   s=np.cumsum(f[::-1])[::-1]
   if method=='previo':
    qc=tab('r6_rsrp_permutaciones');assert np.array_equal(s,qc.loc[qc.umbral.eq(lim),'al_menos'])
   r,w=se.collect(u[0],v[0],28,lim)
   main=2*len(np.unique(w))
   pr=int((pv[0]<=lim).sum());leaders=idx[pv[0]<=lim]
   r,w=se.collect(u[opts.index(('qc_-1','cuantil','mediana'))],v[opts.index(('qc_-1','cuantil','mediana'))],28,lim)
   free=2*len(np.unique(w))
   for j in np.flatnonzero(orig>0):
    xt.append(dict(metodo=method,umbral=lim,gen=idx[j],principal=int(pv[0,j]<=lim),opt=orig[j],p_max=s[orig[j]]/(1<<28),max_neg=neg[:,j].max(),min_neg=neg[:,j].min(),min_val=neq[:,j].min()))
   output.append(dict(metodo=method,umbral=lim,genes=len(idx),principal=pr,lideres='|'.join(leaders),p_principal=main/(1<<28),nulos_principal=main,p_sin_modelo=free/(1<<28),cualquiera=int((orig>0).sum()),p_cualquiera=s[1]/(1<<28),maximo=orig.max(),lider_max='|'.join(idx[orig==orig.max()])if orig.max()else '',p_repite=s[orig.max()]/(1<<28),nulos_repite=s[orig.max()],nulos_any=s[1]))
   print(method,lim,pr,main,int((orig>0).sum()),s[1],orig.max(),s[orig.max()],flush=True)
 f=pd.DataFrame(output);z=pd.DataFrame(xt)
 save(f,'r6_ceros_exacto');save(z,'r6_ceros_extremos');save(pd.DataFrame(by),'r6_ceros_opciones')
 print(z[z.metodo.eq('tasa')].to_string(index=False),flush=True)
def go():
 idx,modes,opts=prepare()
 x,raw=process(idx,modes)
 exact(x,idx,modes,opts)
if __name__=='__main__':go()
