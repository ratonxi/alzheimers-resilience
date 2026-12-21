"""Comparación emparejada de núcleos. Cada participante tiene un voto.
No clasifica a pacientes, solo devuelve contrastes de grupo.
"""
from pathlib import Path
import numpy as np,pandas as pd,sys
from scipy import stats
from scipy.optimize import linear_sum_assignment
from scipy.spatial.distance import cdist
from r71_estado import ingredients,masks,MARKER
from vf_comun import bh,holm
CONFIG={'base':(2,None,None),'longitud':(6,1.5,.85),'principal':(13,1.5,.85),'estrecho':(13,1.,.65),'amplio':(13,2.,1.)}
def design(t,p):
 valid=masks(t)['principal']&t.estado.isin([3,0])
 ix=np.flatnonzero(valid)
 x=t[MARKER].to_numpy(dtype=float)
 v=pd.DataFrame({'u_sin_panel':np.log10(t.u.values-x.sum(1)),'g_sin_panel':np.log10(t.g.values-(x>0).sum(1))})
 w=pd.concat([v,p],axis=1)
 for key,r in [('mito',.001),('doblete',.025)]:
  w[key]=np.log10(t[key].to_numpy(dtype=float)+r)
 assert len(w)==len(t)and w.shape[1]==13 and np.all(np.isfinite(w))
 ms=w.iloc[ix].quantile(.5)
 scale=(w.iloc[ix].quantile(.75)-w.iloc[ix].quantile(.25))/1.349
 assert np.min(scale)>0.
 a=(w-ms)/scale
 c=a.to_numpy().copy()
 c[:,:2]=v.to_numpy()/np.array([.12,.10])
 return valid,a,c
def pair(t,valid,c):
 ix=np.flatnonzero(valid);lab=t.estado.to_numpy()
 groups=t.iloc[ix].groupby(['region','tipo','grupo','sub'],observed=True).indices
 out={k:[]for k in CONFIG};supported=np.zeros(len(t),bool)
 for k,j in groups.items():
  g=ix[j];a=g[lab[g]==3];b=g[lab[g]==0]
  if not len(a) or not len(b):continue
  supported[g]=True
  dd=c[a,None,:]-c[b][None,:,:]
  allowed=(np.abs(dd[:,:,:2])<=1).all(axis=2)
  if not allowed.any():continue
  for cat,(cols,cal,lim)in CONFIG.items():
   adm=allowed.copy()
   if cols>2:
    exc=dd[:,:,2:cols]
    adm&=(np.abs(exc).max(2)<=cal)&(np.mean(exc**2,axis=2)<=lim**2)
   if not adm.any():continue
   cost=np.linalg.norm(dd[:,:,:cols],axis=2)
   i,h=linear_sum_assignment(np.where(adm,cost,10*(1+min(len(a),len(b)))))
   keep=adm[i,h]
   out[cat].extend(zip(a[i[keep]],b[h[keep]],cost[i[keep],h[keep]]))
 pairs={}
 for cat,r in out.items():
  s=pd.DataFrame(r,columns=['pos','neg','dist'])
  assert s.pos.is_unique and s.neg.is_unique and not set(s.pos)&set(s.neg)
  for col in ['region','tipo','grupo','sub','alta']:
   z=t[col].to_numpy();assert np.array_equal(z[s.pos],z[s.neg]);s[col]=z[s.pos]
  key=['region','tipo','grupo']
  pairs[cat]=s[s.groupby(key).pos.transform('size')>=2].reset_index(drop=True)
  print(cat,len(r),len(pairs[cat]),pairs[cat].grupo.nunique(),flush=True)
 return pairs,supported
def context(t,exclude,name):
 if name=='ITG':return t.region.eq('ITG')&t.tipo.eq('10xV3.1_HT')
 if name=='MTG_ajeno':return t.region.eq('MTG')&t.tipo.eq('10Xv3.1')&~t.grupo.isin(exclude)
 if name=='todo':return np.ones(len(t),bool)
 raise ValueError(name)
def person(s):
 # Índice RangeIndex, pesos de las parejas iguales dentro del bloque y de cada bloque dentro de persona.
 m=s.groupby(['grupo','region','tipo'],sort=False).ngroup()
 n=s.groupby(m).pos.transform('size')
 zones=s[['grupo','region','tipo']].drop_duplicates().groupby('grupo').size()
 w=1/(n*s.grupo.map(zones))
 assert np.allclose(w.groupby(s.grupo).sum(),1.)
 return w
def cluster(x,y,s,w):
 # Regresión ponderada del cambio entre parejas, intercepto sin diferencias. Diagnóstico de extrapolación.
 g=pd.get_dummies(s.grupo,dtype=float).to_numpy()
 r=np.sqrt(w.to_numpy())[:,None]
 X=np.column_stack([np.ones(len(s)),x])*r
 z=y[:,None]*r
 n,k=X.shape;ng=g.shape[1]
 if n<=k+3 or ng<5 or np.linalg.matrix_rank(X)<k:return {}
 u=np.linalg.pinv(X)
 b=u@z; e=z-X@b
 v=g.T@(u[0,:,None]*e)
 se=np.linalg.norm(v)*np.sqrt(ng/(ng-1)*(n-1)/(n-k))
 effw=u[0]*r[:,0]
 assert np.isclose(effw.sum(),1.)and np.max(abs(effw@x))<1.e-7
 f=abs(g.T@effw)
 tcrit=stats.t.ppf(.975,ng-1)
 return dict(reg=b[0,0],ee=se,li_reg=b[0,0]-tcrit*se,ls_reg=b[0,0]+tcrit*se,
  p_reg=stats.t.sf(abs(b[0,0]/se),ng-1)*2,personas_efectivas=f.sum()**2/(f@f),masa_negativa=abs(effw[effw<0].sum()),cota_positiva=effw.max())
def pavg(s,Y,idx,w):
 q=pd.DataFrame(Y[idx]*w.to_numpy()[:,None],columns=MARKER)
 return q.groupby(s.grupo).sum()
def report(t,B,pairs,valid,eligible,out):
 exclude=set(t.loc[t.region.eq('ITG'),'grupo'])
 raw=t[MARKER].to_numpy(dtype=float);y=np.log1p(raw*10000./t.u.to_numpy()[:,None]);det=(raw>0).astype(float)
 col=MARKER.index('RAB3B');cov=B.to_numpy()
 bal=[];est=[];checks=[];inter=[]
 for name in ['ITG','MTG_ajeno','todo']:
  mask=context(t,exclude,name)&valid
  for cat,s0 in pairs.items():
   both={}
   for high in [True,False]:
    base=mask&t.alta.eq(high)
    a0=base&t.estado.eq(3);b0=base&t.estado.eq(0)
    s=s0[context(s0,exclude,name)&s0.alta.eq(high)].reset_index(drop=True)
    tag=dict(region=name,alta=high,control=cat,pares=len(s),personas=s.grupo.nunique())
    met=dict(**tag,ambas=a0.sum(),ninguna=b0.sum(),ambas_con_vecina=(a0&eligible).sum(),
       personas_candidatas=t.loc[a0&eligible,'grupo'].nunique(),cobertura=len(s)/max(1,a0.sum()))
    if s.grupo.nunique()<4:
     checks.append(met);continue
    ix,iy=s.pos.to_numpy(),s.neg.to_numpy()
    w=person(s)
    v=cov[iy]-cov[ix]
    mean=np.average(v,axis=0,weights=w)
    reg=cluster(v,y[iy,col]-y[ix,col],s,w)
    checks.append(dict(**met,**reg,max_desbalance=np.max(abs(mean))))
    for j,key in enumerate(B.columns):
     bal.append(dict(**tag,variable=key,antes=cov[b0,j].mean()-cov[a0,j].mean(),despues=mean[j],
       absoluto=np.average(np.abs(v[:,j]),weights=w),p95=np.quantile(abs(v[:,j]),.95)))
    gen=np.random.default_rng(20261220+int(high))
    n=s.grupo.nunique();rep=gen.multinomial(n,[1/n]*n,4999)
    for label,values in [('log',y),('deteccion',det)]:
     a=pavg(s,values,ix,w);b=pavg(s,values,iy,w)
     assert a.index.equals(b.index)
     delta=b-a
     ma=a.mean().to_numpy();mb=b.mean().to_numpy()
     xx=rep@a.to_numpy();r=np.divide(rep@b.to_numpy(),xx,out=np.full_like(xx,np.nan),where=xx>0)
     both[label,high]=delta
     for i,h in enumerate(MARKER):
      z=delta[h].to_numpy();t1=z.mean();nz=np.count_nonzero(z);sd=z.std(ddof=1)
      if np.isfinite(r[:,i]).sum()>4499:lo,hi=np.nanquantile(r[:,i],[.025,.975])
      else:lo,hi=np.nan,np.nan
      p=stats.binomtest(int((z<0).sum()),nz).pvalue if nz else 1.
      tval=stats.t.sf(abs(t1/sd)*np.sqrt(n),n-1)*2 if sd>1.e-10 else 1.
      est.append(dict(**tag,escala=label,gen=h,media_ambas=ma[i],media_ninguna=mb[i],delta=t1,
        razon=mb[i]/ma[i]if ma[i]>0 else np.nan,li=lo,ls=hi,bajan=(z<0).sum(),suben=(z>0).sum(),signos=p,p=tval))
   for label in ['log','deteccion']:
    if (label,True)in both and(label,False)in both:
     a=both[label,True];b=both[label,False]
     for g in MARKER:
      if max(a[g].std(),b[g].std())<=1.e-8:continue
      q=stats.ttest_ind(a[g],b[g],equal_var=False)
      inter.append(dict(region=name,control=cat,escala=label,gen=g,n_alta=len(a),n_baja=len(b),alta_baja=a[g].mean()-b[g].mean(),p=q.pvalue))
 for name,data in [('efectos',est),('balance',bal),('soporte',checks),('interaccion',inter)]:
  d=pd.DataFrame(data)
  if name in ['efectos','interaccion']:
   keys=['region','control','escala']+(['alta']if name=='efectos'else [])
   ok=~d.gen.isin(['SST','VGF'])
   for f in ['p']+(['signos']if name=='efectos'else []):
    d.loc[ok,'holm_'+f]=d[ok].groupby(keys)[f].transform(lambda x:holm(x.to_numpy()))
  d.to_csv(out/('r71_pares_'+name+'.tsv'),sep='\t',index=False)
def main(cache,out):
 t,p=ingredients(cache)
 valid,B,c=design(t,p)
 pairs,eligible=pair(t,valid,c)
 report(t,B,pairs,valid,eligible,out)
if __name__=='__main__':main(*map(Path,sys.argv[1:]))
