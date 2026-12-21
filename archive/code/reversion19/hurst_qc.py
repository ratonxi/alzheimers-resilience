from hurst_canal import *
def polish(Y,d,base='sinGIS',steps=35):
 # Median polish of log ratios; independent approximation, not the original authors' implementation.
 a=Y.to_numpy(dtype=float).copy()
 a-=np.nanmedian(a,axis=0,keepdims=True)
 idx=np.arange(len(a))
 z=[]
 for batch in d.lote.unique():
  v=(d.lote==batch)
  if base=='sinGIS':k=v&~d.ref
  elif base=='estandar':k=v&d.ref
  elif base=='todas':k=v
  elif base=='biol':k=v&d.uso
  else:raise ValueError(base)
  z.append((idx[v],idx[k]))
 for it in range(steps):
  orig=a.copy()
  for ix,key in z:
   a[ix]-=np.nanmedian(a[key],axis=0,keepdims=True)
  a-=np.nanmedian(a,axis=1,keepdims=True)
  diff=np.nanmean((a-orig)**2)
  if diff<1.e-13:break
 return pd.DataFrame(a,index=Y.index,columns=Y.columns)
def paired_quality(x,d,tag):
 # descriptive similarity of already defined pairs only, permuted identities remain anonymous
 a=d.loc[d.uso&d.zona.eq('BA37')].set_index('persona',drop=False)
 b=d.loc[d.uso&d.zona.eq('BA6')].set_index('persona',drop=False)
 k=a.index.intersection(b.index)
 v=x.loc[d.uso];v=v-v.mean(axis=0)
 s=v.copy();s.index=pd.MultiIndex.from_frame(d.loc[d.uso,['persona','zona']])
 z=[s.xs(j,level='zona').loc[k].values for j in ['BA37','BA6']]
 z=[q-q.mean(axis=0) for q in z]
 sim=z[0]@z[1].T/(np.linalg.norm(z[0],axis=1)[:,None]*np.linalg.norm(z[1],axis=1)[None,:])
 match=a.loc[k].dx.to_numpy()[:,None]==b.loc[k].dx.to_numpy()[None,:]
 same=a.loc[k].lote.to_numpy()[:,None]==b.loc[k].lote.to_numpy()[None,:]
 cross=~same&match
 sr=np.diag(sim)
 ref=np.where(cross&~np.eye(len(sr),dtype=bool),sim,np.nan)
 sim0=np.nanmean(ref,axis=1)
 elig=~np.diag(same)
 pr=(ref<sr[:,None]).sum(axis=1)/np.isfinite(ref).sum(axis=1)
 delta=sr-sim0
 if not elig.sum():return dict(metodo=tag,pares=0,same=np.nan,same_dx=np.nan,delta=np.nan,cuantil=np.nan)
 return dict(metodo=tag,pares=elig.sum(),same=sr[elig].mean(),same_dx=sim0[elig].mean(),delta=delta[elig].mean(),cuantil=pr[elig].mean())
def norm_compare(d,m,p,Y,V,G,core,extra=None):
 use=p['BA37'].index.intersection(core)
 use=use[~m.set_index('uniprot').loc[use,'gen'].isin(['NRN1','SYN1','SYN2','SYT1','STXBP1','GRIA1','GRIA2','GRIA3'])]
 results=[];duo=[];gg=[];panels=[]
 use=use[G[use].notna().all(axis=0)]
 core0=Y[use]
 pre=[('base',V[use]),('gis',G[use])]
 for b in ['sinGIS','todas','estandar','biol']:
  z=polish(core0,d,b);pre.append(('mediana_'+b,z))
 for q,x in pre:
  du=paired_quality(x,d,q)
  duo.append(du)
  for role,a in d.groupby('dx'):
   gg.append(dict(metodo=q,rol=role,n=len(a),sd=x.loc[a.index].std(axis=0).median(),
     disp=np.median(x.loc[a.index].sub(x.loc[d.uso].median(axis=0)).abs().median(axis=1))))
  std=x.loc[d.uso].std(axis=0)
  rr=x.loc[d.uso].sub(x.loc[d.uso].mean(axis=0)).div(std,axis=1)
  dist=np.linalg.norm(rr.to_numpy(),axis=1)
  qc=pd.Series(st(dist),index=rr.index)
  for area,pub in p.items():
   for dx,yname in [('AsymAD','delta'),('Control','control')]:
    a=d[d.zona.eq(area)&d.dx.isin(['AD',dx])].copy()
    a['libre']=a.dx.eq(dx).astype(float)
    ref=pub.loc[use,yname].values
    for how,s,keys in [('sin',a,[]),('canal',a,['tag']),('canal_edad',a.dropna(subset=['edad']),['tag','edad']),
              ('control_3DE',a.loc[qc.loc[a.index]<3],[]),('control_3DE_tag',a.loc[qc.loc[a.index]<3],['tag']),
              ('lote',mix(a),['lote']),('lote_canal',mix(a),['lote','tag'])]:
     W=covars(s,keys)
     h=np.c_[W,s.libre]
     b=np.linalg.pinv(h)[-1]@x.loc[s.index].values
     top=np.abs(ref)>np.percentile(np.abs(ref),95)
     cc=np.corrcoef(b,ref)[0,1]
     same=np.mean((b[top]*ref[top])>0)
     results.append(dict(region=area,comparacion=dx,normaliza=q,ajuste=how,n=len(s),m=len(b),r=cc,
                        rho=spearmanr(b,ref).statistic,signos=np.mean((b*ref)>0),top=same,
                        umbral=int(cc>.35 and same>.75)))
 tbl=pd.DataFrame(results);sim=pd.DataFrame(duo);ref=pd.DataFrame(gg)
 return tbl,sim,ref
def main():
 d,m,p,Y,V,G,core=design()
 t,s,u=norm_compare(d,m,p,Y,V,G,core)
 for df,k in [(t,'controles'),(s,'pares'),(u,'estandar')]:save(df,'hurst_'+k)
 print(report(s,None,4))
 print(report(t[t.ajuste.isin(['sin','canal','control_3DE'])&t.normaliza.isin(['mediana_sinGIS','mediana_estandar'])],'region comparacion normaliza ajuste n r signos top',3))
 print(report(u[u.metodo.eq('mediana_sinGIS')],None,3))
if __name__=='__main__':main()
