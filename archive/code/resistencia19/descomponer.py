from barrido import *
from scipy.spatial import cKDTree
def variables(typ,location,how):
 people,X,n=load(typ,location);t=T['MTG' if location=='MTGsolo' else location]
 idx=(ids if location=='MTGsolo' else S).intersection(t.index[t.N>=1000]).intersection(people[n>=10])
 v=X[people.get_indexer(idx)].astype(float);V=v*1.e6/v.sum(axis=1,keepdims=True)
 return idx,V,-odds(t).loc[idx].values,P.loc[idx,'casi'].values,P.loc[idx,BASE].values
def score(X,cols):return np.log2(.5+X[:,cols].sum(1))
def specificity():
 ppi=[];samples=[];control=[];looo=[]
 allreg=['MTGsolo','DFC','STG','ITG','MEC','AnG','HIP','FI','V1C','LEC']
 genevec=GD.simbolo.to_numpy()
 lng=np.log2(GD.simbolo.map(pd.read_parquet(DATA/'hg38.parquet').set_index('gen').length).to_numpy())
 sel=GD.index[GD.simbolo.isin(PANEL['plasticidad'].split())].to_numpy()
 panels=[('Vip','plasticidad'),('L2/3 IT','receptor_SST'),('L2/3 IT','receptor_GABA'),('L2/3 IT','vesiculas')]
 rng=np.random.default_rng(19057);matches={}
 for typ,panel in panels:
  jj=GD.index[GD.simbolo.isin(PANEL[panel].split())].to_numpy()
  others=set(DROP)|set(PANEL['tiempo_160'].split())
  for nam in allreg:
   if not ((inter.Subclass==typ)&(inter['Brain Region']==('MTG' if nam=='MTGsolo' else nam))).any():continue
   idx,V,x,y,c=variables(typ,nam,panel)
   if len(idx)<12:continue
   mx=V[:,jj];share=mx.mean(0)/mx.mean(0).sum()
   a=score(V,jj)
   def val(a0,gen,k,share0=1.):
    r1,r2,p1,p2,pu=mat_pr(a0[:,None],y,x,c)
    ppi.append([typ,panel,nam,len(idx),gen,k,share0,r1[0],r2[0],pu[0]])
   val(a,'todo','suma')
   val(np.log2(mx+.5).mean(1),'todos','media_log')
   for j,k in enumerate(jj):
    val(np.log2(mx[:,j]+.5),genevec[k],'solo',share[j])
    val(score(V,np.delete(jj,j)),genevec[k],'excluir',share[j])
   if nam not in ('MTGsolo','DFC'):continue
   for donor in idx:
    keep=idx!=donor
    r1,r2,*other=mat_pr(a[keep,None],y[keep],x[keep],c[keep])
    looo.append([typ,panel,nam,donor,r1[0],r2[0]])
   if nam=='MTGsolo':
    mu=np.log2(V.mean(0)+.01);sd=np.log2(np.log2(V+.5).std(axis=0)+.01);det=(V>0).mean(0)
    X=np.stack([mu/1.,sd/.6,det/.25,np.nan_to_num(lng,nan=15.)/2],axis=1)
    pool=np.flatnonzero((~GD.simbolo.isin(others)).to_numpy()&np.isfinite(lng)&(mu>-6))
    dist,index=cKDTree(X[pool]).query(X[jj],k=80)
    nbr=pool[index]
    for j,k in enumerate(jj):
     control.append([typ,panel,genevec[k],len(nbr[j]),*np.round(X[k],4),np.median(dist[j]),genevec[nbr[j,0]]])
    aidx=np.stack([rng.choice(nn,12000) for nn in nbr],axis=1)
    valid=np.all(np.diff(np.sort(aidx,axis=1),axis=1)!=0,axis=1)
    aidx=aidx[valid][:9999]
    matches[(typ,panel)]=aidx
   aidx=matches[(typ,panel)]
   mm=np.log2(.5+V[:,aidx].sum(axis=2))
   u=mat_pr(np.c_[a,mm],y,x,c)
   for i,z in enumerate(u[:2]):
    samples.append([typ,panel,nam,len(z)-1,'respuesta' if i==0 else 'cognicion',z[0],np.median(z[1:]),*(np.quantile(z[1:],[.025,.975])),(1+(z[1:]>=z[0]).sum())/len(z)])
   z=np.minimum(u[0],u[1]);samples.append([typ,panel,nam,len(z)-1,'minimo',z[0],np.median(z[1:]),*np.quantile(z[1:],[.025,.975]),(1+(z[1:]>=z[0]).sum())/len(z)])
   if nam=='MTGsolo':m1=z
   else:
    s=np.minimum(z,m1)
    samples.append([typ,panel,'ambas',len(z)-1,'minimo',s[0],np.median(s[1:]),*np.quantile(s[1:],[.025,.975]),(1+(s[1:]>=s[0]).sum())/len(s)])
 a=pd.DataFrame(ppi,columns=['tipo','programa','region','n','gen','modelo','fraccion','r1','r2','p_conj'])
 b=pd.DataFrame(samples,columns=['tipo','programa','region','n','prueba','obs','med','li','ls','fraccion_igual_o_superior'])
 save(a,'programas_desglose');save(b,'programas_controles')
 save(pd.DataFrame(control,columns=['tipo','programa','gen','control','mu','sd','det','l','dist_med','cercano']),'programas_vecinos')
 save(pd.DataFrame(looo,columns=['tipo','programa','region','sin','r1','r2']),'programas_influencia')
 print(a[(a.tipo=='Vip')&(a.region=='MTGsolo')&(a.modelo=='solo')].sort_values('fraccion',ascending=False).head(7).round(3).to_string(index=False))
 print(b[b.tipo=='Vip'].round(4).to_string(index=False))
if __name__=='__main__':specificity()
