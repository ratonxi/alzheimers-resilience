from membrana_placa import *
from fuentes_extra import new,excel
def sup(k,n,h=0):
 i=next(i for i,s in enumerate(excel(str(k))) if ('MOESM'+str(n)+'_')in s)
 return new(k,i).get_sheet_by_index(h).to_python()
RED=[(3,2),(3,3),(3,4),(4,3),(4,4),(4,5),(5,5)]
fig=['APP','APOE','S100B','GFAP','MAP2','SYN1','MAPT','SORT1']
def vox(h=2):
 a=sup(13793253,12,0)
 t=pd.DataFrame(a[11:60],columns=['vacio','loc0','fila','col']).set_index('loc0')
 t=t[['fila','col']].astype(int)
 t['radio']=(t-4).abs().max(axis=1);t['rojo']=[(a,b) in RED for a,b in zip(t.fila,t.col)]
 t['dist']=np.hypot((t.fila-4),(t.col-4))
 assert len(t)==49 and t.index.is_unique and t.rojo.sum()==7 and t.loc['R25','dist']==0
 v=sup(13793253,12,h);y=pd.DataFrame(v[1:],columns=v[0])
 gg=y['PG.Genes'].map(lambda x:x.split(';')[0] if isinstance(x,str) and x and len(set(x.split(';')))==1 else None)
 valid=gg.notna()&~gg.duplicated(keep=False)
 w=y[t.index].apply(pd.to_numeric,errors='coerce')
 z=w[valid].set_axis(gg[valid],axis=0).T
 z=z.dropna(axis=1,how='all')
 assert (z.min()>0).all()
 t['detectadas']=w.notna().sum(axis=0)
 t['genes']=z.notna().sum(axis=1)
 for k in fig:
  if k not in z:continue
  t[k]=(z[k]-z[k].mean())/z[k].std()
 return t,np.log2(z)
def score_masks(g):
 p=annot().reindex(g).eq(True)
 q={}
 for key,(a,b) in {**SETS,**COMPS}.items():
  u=p[a].values;v=(p[b]&~p[a]).values
  if min(u.sum(),v.sum())>=5:q[key]=[u,v]
 dif={**DIF,**{k+'_corr':(k,'mc_otro') for k in ['mc_tm','mc_coincide','mc_topo']}}
 for k,(a,b) in dif.items():
  if a in q and b in q:q[k]=q[a]+q[b][::-1]
 return q
def matpairs(x):
 n=len(x);m=score_masks(x.columns)
 I,J=np.triu_indices(n,1)
 B=x.values[I]-x.values[J];obs=np.isfinite(B)
 A=np.where(obs,B,0.)
 vals={};cov={}
 for key,part in m.items():
  s=[];u=[];nv=[]
  for t,g in enumerate(part):
   nums=obs[:,g].sum(1);d=A[:,g].sum(1)
   s.append(np.divide(d,np.where(nums>=5,nums,np.nan))*(-1)**t);nv.append(nums)
  a=np.zeros((n,n));a[I,J]=np.sum(s,axis=0);a[J,I]=-a[I,J];vals[key]=a
  cov[key]=dict(min_a=nv[0].min(),min_b=nv[1].min(),med_a=np.median(nv[0]),med_b=np.median(nv[1]),total_a=part[0].sum(),total_b=part[1].sum())
 return vals,cov
def analyze():
 out=[];maps=[];qa=[]
 for h in [2,1]:
  t,x=vox(h);v=x.dropna(axis=1)
  a,cv=mt_scores(v)
  b,w=matpairs(x)
  # Los contrastes por pareja deben coincidir con el procedimiento de lista fija al eliminar ausencias.
  d,vv=matpairs(v)
  for k in a:assert np.allclose(a[k].values[:,None]-a[k].values[None,:],d[k])
  j=t.radio.values
  red=t.rojo.values
  targets={'central':(j==0,j==3),'tres':(j<2,j==3),'vecino':(j==1,j==3),'medio':(j==2,j==3),'rojo':(red,~red),'rojo_sin_centro':(red&(j!=0),~red),'centro_resto':(j==0,j!=0)}
  print('tabla',h,'tamaño',x.shape,v.shape,'centro detectadas',t.loc['R25','detectadas'],'mediana',t.detectadas.median(),flush=True)
  for k in fig:
   if k in t:
    s=t[k]
    qa.append(dict(tabla=h,marcador=k,n=s.count(),centro=s.loc['R25'],rojo=s[red].mean(),resto=s[~red].mean(),top_fila=t.loc[s.idxmax(),'fila'],top_col=t.loc[s.idxmax(),'col'],min_fila=t.loc[s.idxmin(),'fila'],min_col=t.loc[s.idxmin(),'col']))
  for mode in ['completa','cruces']:
   vv={q:a[q].values[:,None]-a[q].values[None,:] for q in a} if mode=='completa' else b
   z=t.copy()
   for k,r in vv.items():
    ma=np.nanmean(r,1)
    if k in ['dint','dmat','dint_abs','dno','tmem','mc','mc_tm_corr','mc_coincide_corr','dox']:z[k]=ma
    for target,(i,l) in targets.items():
     q=r[np.ix_(i,l)]
     obs=np.isfinite(q)
     if not obs.any():continue
     u=np.nanmean(q)
     out.append(dict(tabla=h,cobertura=mode,senal=k,region=target,izq=i.sum(),der=l.sum(),medidos=obs.sum(),diferencias_menores=(q<0).sum(),b=u,porc=100*np.expm1(u*np.log(2)),med=np.nanmedian(q),rango_centro=1+int((ma<ma[j==0][0]-1.e-10).sum()) if np.isfinite(ma[j==0][0]) else None,**(cv[k] if mode=='completa' else w[k])))
   maps.append(z.assign(cobertura=mode,tabla=h))
 res=pd.DataFrame(out);save(res,'mem_49');save(pd.concat(maps),'mem_49_mapas');save(qa,'mem_49_control')
 p=res[(res.tabla==2)&res.senal.isin(['dint','dmat','dint_abs','dno','tmem','mc','mc_tm_corr'])&res.region.isin(['central','tres','rojo','medio'])]
 print(p.pivot(index=['cobertura','senal'],columns='region',values='porc').round(2).to_string())
 print(report(pd.DataFrame(qa).query('tabla==2'),'marcador n centro rojo resto top_fila top_col min_fila min_col',2))
if __name__=='__main__':analyze()
