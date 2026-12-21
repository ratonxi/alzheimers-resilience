"""Proyección de la historia pasada sobre la respuesta a cada estímulo, con estímulos contemporáneos emparejados."""
from d73_base import *
def centered(v,levels):
 y=np.empty_like(v,dtype=float)
 for j in np.unique(levels):
  b=levels==j
  y[b]=v[b]-v[b].mean(axis=0)
 return y
def regression(x,y,z,ids,method='full'):
 assert x.shape==y.shape
 ky=z[:,0]*100+z[:,1]
 if method=='add':
  d=np.column_stack([np.ones(len(z))]+[z[:,i]==j for i in [0,1]for j in np.unique(z[:,i])])
  u=np.linalg.lstsq(d,np.column_stack([x,y]),rcond=None)[0]
  p,q=np.split(np.column_stack([x,y])-d@u,2,axis=1)
 else:p,q=centered(x,ky),centered(y,ky)
 assert np.abs(p.mean(0)).max()<1.e-9
 a=(p*q).sum(0);b=(p*p).sum(0);ok=b>1.e-12
 active=np.any(np.abs(p)>1.e-9,axis=1)
 if not ok.any():return None
 keys,ns=np.unique(ky[active],return_counts=True)
 return dict(b=a.sum()/b.sum(),numerador=a.sum(),den=b.sum(),unidades=int(ok.sum()),n=int(active.sum()),total=len(x),
    celdas=len(ns),pares_minimo=int(ns.min()),celdas_dos=int((ns==2).sum()),celdas_mayor=int((ns>=3).sum()))
def project(n,i,h,q):
 t,g,y,k=eligible(n,q)
 s=trains(q);qc=np.array([quality(v)['depurar']for v in s],bool)
 v=[np.sort(x) for x in s]
 site=areas(q)
 train=rate(v,t['A'][y],.2,.8)
 cv=train.std(0,ddof=1)
 cv[np.all(train==train[:1],axis=0)]=0
 levels=np.unique(g[y,0]);means=np.stack([train[g[y,0]==a].mean(0) for a in levels])
 assert len(levels)>1
 means-=means.mean(0)
 source=g[k,:3]
 lookup={v:j for j,v in enumerate(levels)}
 cols=[np.array([lookup.get(c,-1) for c in source[:,j]]) for j in range(3)]
 windows={'A':('A',.2,.6),'B':('B',.2,.6),'C':('C',.2,.6),'antes_C':('C',-.4,0),'fin_C':('C',.6,1.),'antes_A':('A',-.4,0),'inicio_C':('C',0,.2),'inicio_B':('B',0,.2),'mantenimiento':('P',-.8,0)}
 trials={name:rate(v,t[stim][k],a,b)for name,(stim,a,b)in windows.items()}
 trials['cambio_C']=trials['C']-trials['antes_C']
 # Same classes for training of the first image, but kept-out trials for all tests
 comb={0:['A','B','C','antes_C','fin_C','antes_A','cambio_C','inicio_C','mantenimiento'],1:['A','B','C','antes_C','fin_C','inicio_C','mantenimiento'],2:['A','B','C','antes_C','mantenimiento']}
 out=[]
 for xj,blocks in comb.items():
  classes=cols[xj];full=(classes>=0)
  z=np.delete(source,xj,axis=1)
  if not full.any():continue
  pp=means[classes]
  for area in REG:
   incl=(site==area)&(cv>0)
   if not incl.any():continue
   for win in blocks:
    main=xj==0 and win in ('A','C','antes_C','cambio_C','fin_C')
    kinds=['base']+(['limpias','piso','solo_preferida','umbral_diez','aditivo','dos_mitades','solo_correctos','tiempo']if main else [])
    for meth in kinds:
     keep=incl.copy();mask=full.copy()
     div=cv.copy();prefer=pp
     if meth=='limpias':keep&=~qc
     if meth=='piso':div=np.maximum(cv,1.)
     if meth=='umbral_diez':keep&=((train.sum(0)*.6)>=9.99)
     if meth=='solo_correctos':mask&=(q['response_accuracy'][k]==1)
     if meth=='solo_preferida':
      top=exacttop(train,g[y,0]);unique=top.sum(0)==1
      keep&=unique;prefer=top[classes].astype(float)
     if not mask.any()or not keep.any():continue
     a=prefer[mask][:,keep];b=trials[win][mask][:,keep];d=div[keep]
     p=a if meth=='solo_preferida'else a/d
     r=b/d
     pair=z[mask].copy()
     if meth=='dos_mitades':pair[:,0]+=(k[mask]>=(len(q['A'])/2))*10
     if meth=='tiempo':
      # Remove linear time and durations after conditioning on B and C to account for small duration differences.
      keys=pair[:,0]*100+pair[:,1]
      t1=np.column_stack([k[mask],(t['C']-t['A'])[k[mask]],(t['C']-t['B'])[k[mask]]])
      x=centered(t1,keys)
      c=np.column_stack([p,r])
      fit=x@np.linalg.lstsq(x,centered(c,keys),rcond=None)[0]
      p,r=np.split(c-fit,2,axis=1)
     u=regression(p,r,pair,k[mask],'add'if meth=='aditivo'else 'full')
     if u is None:continue
     out.append(dict(datos=n,ses=i,per=h,region=area,origen='ABC'[xj],tiempo=win,tipo=meth,**u))
 return out
def table(x,keys):
 v=[]
 for labs,q in x.groupby(keys,sort=True):
  assert not q.duplicated(['per','ses']).any()
  y=q.groupby('per').b.mean()
  if len(y)<2:continue
  u=dict(zip(keys,labs,strict=True))
  u.update(est(y.values),sesiones=len(q),unidades=q.unidades.sum(),ensayos=q.n.sum(),posibles=q.total.sum(),celdas=q.celdas.sum(),celdas_dos=q.celdas_dos.sum(),celdas_mayor=q.celdas_mayor.sum(),min_celda=q.pares_minimo.min(),pooled=q.numerador.sum()/q.den.sum())
  v.append(u)
 r=pd.DataFrame(v)
 r['holm']=r.groupby(['datos','tipo']).p.transform(adjust)
 return r
def main():
 t=[]
 for n in DATA:
  for i,h,q in ids(n):t.extend(project(n,i,h,q))
 x=pd.DataFrame(t)
 x.to_parquet(C/'historia.parquet',index=False)
 u=table(x,['datos','region','origen','tiempo','tipo'])
 assert (u.query('origen=="A" and tipo=="base" and tiempo=="C"').shape[0]==4)
 save(u,'historia')
 print(u.query('region=="hippocampus" and tipo=="base" and ((origen=="A") or origen==tiempo)')[['datos','origen','tiempo','personas','sesiones','unidades','ensayos','posibles','media','li','ls','mediana','positivas','p','holm']].round(5).to_string(index=False))
if __name__=='__main__':main()
