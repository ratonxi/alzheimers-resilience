from diez_resumen import *
from itertools import permutations
GEN=read(I/'genes.tsv')
def import_data():
 L=np.load(DATA/'diez_medidas.npz')
 q=pd.read_parquet(DATA/'diez_resumen.parquet').sort_values('grp')
 assert np.array_equal(q.grp,np.arange(len(q)))
 assert np.array_equal(q.tot_umi,L['umi'].sum(axis=1))
 jj=GEN.index[GEN.simbolo=='SST'][0]
 assert np.allclose(q.d_SST,L['exp'][:,jj])
 return q,L['exp'],L['umi']
def pick(q,E,U,regions):
 sub=q[q.region.isin(regions)&q.ok&q.main&q.tau.notna()]
 donors=sub.groupby('id').size().loc[lambda s:s==len(regions)].index
 tbl=[sub[sub.region==r].set_index('id').loc[donors] for r in regions]
 basic=P.loc[donors,AGE]
 conf=[u[['lg_prof','mito','dbl','lg_t','lg_a']].add_suffix('_'+r) for r,u in zip(regions,tbl)]
 full=pd.concat([P.loc[donors,AGE+Q]]+conf,axis=1)
 ix=full.notna().all(axis=1)
 a=[u.loc[ix] for u in tbl]
 X=[E[u.grp] for u in a]
 Ns=[u.n4.to_numpy()[:,None] for u in a]
 ok=np.logical_and.reduce([((x>0).mean(axis=0)>=.5)&(x.sum(axis=0)/n.sum()>=.001) for x,n in zip(X,Ns)])
 G=GEN[ok].reset_index(drop=True)
 arr={'log':[np.log((x[:,ok]+.5)/(n+1)) for x,n in zip(X,Ns)],'lineal':[x[:,ok]/n for x,n in zip(X,Ns)],'cpm':[np.log2(.5+1.e6*U[u.grp][:,ok]/u.tot_umi.to_numpy()[:,None]) for u in a]}
 assert np.allclose(arr['log'][0][:,G.index[G.simbolo=='SST'][0]],a[0].deteccion)
 return G,arr,{'base':basic.loc[ix],'amplio':full.loc[ix]},a
def pvalue(r,df):
 return stats.t.sf(abs(r)*np.sqrt((df-1)/np.maximum(1.-r*r,1e-14)),df-1)*2
def assess(G,ar,cs,T,regions):
 name='_'.join(regions);summ=[];top=[];blocks=[];cross=[]
 pairs=list(permutations(range(len(T)),2));sst=G.index[G.simbolo=='SST'][0]
 for formula,X in ar.items():
  for nm,conf in cs.items():
   H,df=proj(conf);Z=[unorm(H@x) for x in X]
   match=np.stack([(Z[i]*Z[j]).sum(axis=0) for i,j in pairs if i<j])
   links=np.stack([Z[i][:,sst]@Z[j] for i,j in pairs])
   m=match.mean(axis=0);rank=(-m).argsort().argsort()+1
   pp=pvalue(links,df).max(axis=0)
   agree=np.sign(links.max(axis=0))==np.sign(links.min(axis=0))
   pp[~agree]=1
   pp[sst]=1
   qr=bh(pp)
   tab=G[['simbolo','Ensembl','columna_0']].copy()
   tab['correspondencia']=m;tab['puesto']=rank
   tab['min_r']=links.min(axis=0);tab['max_r']=links.max(axis=0)
   tab['media']=links.mean(axis=0);tab['p']=pp;tab['q']=qr
   tab['formula']=formula;tab['ajuste']=nm;tab['regiones']=name;tab['n']=len(conf)
   for (i,j),r in zip(pairs,links):tab[regions[i]+'_'+regions[j]]=r
   cross.append(tab)
   near=np.stack([np.log1p(x.mean(axis=0)) for x in ar['lineal']]).mean(axis=0)
   nearstd=np.stack([x.std(axis=0) for x in ar['lineal']]).mean(axis=0)
   pmat=stats.zscore(np.c_[np.log(near+1e-7),np.log(nearstd+1e-7)])
   nei=np.argsort(np.linalg.norm(pmat-pmat[sst],axis=1))[1:501]
   summ.append([name,nm,formula,len(conf),len(G),m[sst],rank[sst],np.median(m),np.quantile(m,.99),np.median(m[nei]),(m[nei]>m[sst]).sum(),int((qr<.05).sum()),int(((qr<.05)&(links.mean(axis=0)>0)).sum())])
   top.append(tab.nsmallest(20,'puesto')[['regiones','ajuste','formula','simbolo','Ensembl','puesto','correspondencia']])
   blocks.append(tab.nsmallest(20,'p')[['regiones','ajuste','formula','simbolo','Ensembl','correspondencia','min_r','max_r','media','p','q']])
 return summ,top,blocks,cross
def main():
 q,E,U=import_data();res=[];top=[];blocks=[];allz=[]
 for regs in [['MTG','DFC'],['MTG','DFC','MEC']]:
  vals=pick(q,E,U,regs)
  a,b,c,d=assess(*vals,regs)
  res+=a;top+=b;blocks+=c;allz+=d
 s=pd.DataFrame(res,columns=['regiones','ajuste','formula','n','genes','r_SST','puesto','mediana','p99','mediana_cercanos','mejores500','pasan','positivos'])
 save(s,'firma_resumen');save(pd.concat(top),'firma_orden');save(pd.concat(blocks),'firma_cruce')
 full=pd.concat(allz);full.to_parquet(DATA/'firma_completa.parquet',index=False)
 print(s.round(4).to_string(index=False),flush=True)
 g=full[(full.ajuste=='amplio')&(full.formula=='log')]
 for k,t in g.groupby('regiones'):
  print(k,t.nsmallest(10,'p')[['simbolo','correspondencia','min_r','max_r','p','q']].round(6).to_string(index=False),flush=True)
if __name__=='__main__':main()
