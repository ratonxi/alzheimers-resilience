from dispersion import *
from ndu_limite import log_bounds
from scipy.interpolate import interp1d
def stack26(year):
 if year==2026:
  d,a,b,r=mci_data();return d,a,b,r
 lab,a,b,r,_=eo25()
 d=pd.DataFrame({'dx':lab,'alta':lab!='Control','dem':(lab!='Control').astype(float)})
 return d,a.loc[d.alta].copy(),b,r
def equalize(h,ann):
 valid=ann.index[elig(ann)&h.notna().all()]
 ctrl=h[valid]
 mu=ctrl.mean(axis=1);sd=ctrl.std(axis=1)
 med=ctrl.median(axis=1);d80=ctrl.quantile(.9,axis=1)-ctrl.quantile(.1,axis=1)
 v=h.values.copy()
 x=np.sort(ctrl.values,axis=1);ref=x.mean(axis=0)
 quant=np.zeros_like(v)
 for i in range(len(h)):
  grid,first,n=np.unique(x[i],return_index=True,return_counts=True)
  dest=np.add.reduceat(ref,first)/n
  # Cap at boundary reference quantiles outside the range of the reference panel.
  quant[i]=np.interp(v[i],grid,dest)
 adjusted={
 'original':h,
 'mediana':h.sub(med,axis=0)+med.median(),
 'media_sd':h.sub(mu,axis=0).div(sd,axis=0)*sd.median()+mu.median(),
 'rango':h.sub(med,axis=0).div(d80,axis=0)*d80.median()+med.median(),
 'cuantiles':pd.DataFrame(quant,index=h.index,columns=h.columns),
 'rango_pct':h.rank(axis=1,pct=True)}
 assert np.allclose(adjusted['media_sd'][valid].std(axis=1),sd.median())
 return adjusted,pd.DataFrame({'escala':sd,'nivel':mu,'mediana':med,'rango':d80})
def special(x,ann):
 z=x.copy()
 z.columns=ann.uniprot
 h=z.loc[:,list(idsmain().values())].rename(columns={s:j for j,s in idsmain().items()}).copy()
 for j,v in {'VGF':VG,'SCG2':SC,'DBT':'P11182','PAFAH1B3':FA,'PAFAH1B2':FA2,'TRAPPC3':TR,'SYNM':'O15061','GFAP':'P14136','PRKCG':'P05129','PDCD6':'O75340'}.items():h[j]=z[v]
 h['CI']=h[[j for j in nduids() if j!='NDUFS8']].mean(axis=1,skipna=False)
 for k,a,b in [('S8_CI','NDUFS8','CI'),('S8_HR','NDUFS8','HNRNPR'),('S8_GR','NDUFS8','GRHPR'),('S8_S4','NDUFS8','NDUFS4'),
  ('VGF_SC','VGF','SCG2'),('VGF_PA','VGF','PAFAH1B3'),('VGF_SYN','VGF','SYNM'),('DBT_PA','DBT','PAFAH1B3'),('TR_PA','TRAPPC3','PAFAH1B3'),('PR_PD','PRKCG','PDCD6')]:
  h[k]=h[a]-h[b]
 return h
def summarise(d,v,k,adj,metadata):
 z=d.join(v.dropna(axis=1))
 names=v.dropna(axis=1).columns.to_list()
 q=massfit(z,names,k,adj,True)
 if not len(q):return pd.DataFrame()
 if metadata.get('transforma','')!='rango_pct':
  for col,key in [('b','cambio'),('li','cambio_li'),('ls','cambio_ls')]:q[key]=100*np.expm1(q[col]*np.log(2))
 return q.assign(**metadata)
def go():
 rows=[];maps=[];ext=[];support=[];rcheck=[]
 for year in [2026,2025]:
  d,a,b,t=stack26(year)
  assay=pd.concat([a,b],ignore_index=True)
  adj,disp=equalize(assay,t)
  print(year,assay.shape,flush=True)
  for label,h in adj.items():
   P=h.iloc[:len(a)].copy().set_axis(a.index)
   N=h.iloc[len(a):].copy().set_axis(b.index)
   if label=='original':assert np.allclose(P.values,a.values,equal_nan=True) and np.allclose(N.values,b.values,equal_nan=True)
   q=special(P,t);s=special(N,t)
   if year==2026:
    v0=h.iloc[len(a):].copy().set_axis(b.index).dropna(axis=1)
    g=v0.groupby(d.dx).mean()
    peak=g.loc['MCI']-(g.loc['AD']+g.loc['Control'])/2
    outside=((g.loc['MCI']-g.loc['AD'])*(g.loc['MCI']-g.loc['Control']))>0
    maps.append(dict(serie=year,transforma=label,n=len(g.columns),fuera=outside.sum(),mediana=peak.abs().median(),mayor05=(peak.abs()>.5).sum() if label!='rango_pct' else np.nan))
   for contrast,mask,key in groups0(year,d):
    for site,xx in [('placa',q),('vecina',s),('enriquecimiento',q-s.loc[q.index])]:
     if site!='vecina' and 'control' in contrast:continue
     ix=xx.index.intersection(d.index[mask]);u=d.loc[ix].copy()
     feat=CORE0 if contrast=='AD_MCI' else CORE0[:-1] if year==2026 else []
     meta=dict(serie=year,tejido=site,grupo=contrast,transforma=label)
     v=xx.loc[ix]
     scales=disp.iloc[len(a):].copy().set_axis(b.index) if site=='vecina' else disp.iloc[:len(a)].copy().set_axis(a.index)
     if site=='enriquecimiento':scales-=disp.iloc[len(a):].copy().set_axis(b.index).loc[a.index]
     q0=summarise(u,v,key,feat,meta|dict(modelo='base'))
     if len(q0):rows.append(q0)
     if label=='original' and site!='enriquecimiento':
      u=u.join(scales)
      j0=u[u[key]==1];j1=u[u[key]==0]
      low=max(j0.escala.min(),j1.escala.min());high=min(j0.escala.max(),j1.escala.max())
      rcheck.append(meta|dict(n0=len(j1),n1=len(j0),overlap0=j1.escala.between(low,high).sum(),overlap1=j0.escala.between(low,high).sum(),
       r=u[key].corr(u.escala),media1=j0.escala.mean(),media0=j1.escala.mean()))
      for nm,terms in [('sd',['escala']),('global',['nivel','escala']),('robusto',['mediana','rango'])]:
       z=summarise(u,v,key,feat+terms,meta|dict(modelo=nm))
       if len(z):rows.append(z)
      if year==2026:
       for bank,ix1 in [('ROS',u.index[u['map']==0]),('placas3',u.index[u.placas.ge(3)]),('rangoB',u.index[u.braak.between(4,5)]),('solape',u.index[u.escala.between(low,high)])]:
        if len(ix1)<15 or u.loc[ix1,key].value_counts().reindex([0,1],fill_value=0).min()<3:continue
        z=summarise(u.loc[ix1],v.loc[ix1],key,[x for x in feat if u.loc[ix1,x].nunique()>1],meta|dict(modelo=bank))
        if len(z):rows.append(z)
    if label=='rango_pct':continue
    for target in CAND+['VGF','VGF_SC','DBT_PA','VGF_PA','VGF_SYN','TR_PA','PR_PD']:
     aa=q.reindex(s.index).copy()
     aa.loc[~d.alta]=s.loc[~d.alta]
     ok=mask&aa[target].notna()&s[target].notna();left=d.loc[ok,key].eq(1).to_numpy()
     if min(left.sum(),(~left).sum())<3:continue
     if target=='S8_CI':
      low,high,_,_=log_bounds(aa[ok],s[ok],[c for c in nduids() if c!='NDUFS8'])
     else:
      pair=np.stack([aa.loc[ok,target],s.loc[ok,target]],axis=1)
      low=pair.min(1);high=pair.max(1)
     delta=high[left].mean()-low[~left].mean()
     ext.append(dict(serie=year,grupo=contrast,transforma=label,senal=target,n1=left.sum(),n0=(~left).sum(),maximo=100*np.expm1(delta*np.log(2)),
       p=stats.ttest_ind(high[left],low[~left],equal_var=False,alternative='less').pvalue,orden=(high[left][:,None]<low[~left]).mean()))
 g=pd.concat(rows,ignore_index=True)
 save(g,'disp_modelos');save(ext,'disp_cotas');save(maps,'disp_ajuste');save(rcheck,'disp_solape')
 print(report(pd.DataFrame(maps)))
 p=g[(g.tejido=='vecina')&(g.grupo=='AD_MCI')&g.senal.isin(['NDUFS8','S8_CI','S8_GR','VGF_SC','DBT_PA','VGF','PAFAH1B2'])]
 print(p.pivot(index=['modelo','transforma'],columns='senal',values='cambio').round(2).to_string())
 print(pd.DataFrame(ext).query("grupo in ['AD_MCI','LOAD_control'] and senal in ['S8_CI','VGF_SC','S8_GR','DBT_PA','NDUFS8']").pivot(index=['grupo','transforma'],columns='senal',values='maximo').round(2).to_string())
if __name__=='__main__':go()
