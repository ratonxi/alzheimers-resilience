from dbt_geo import *
from mpc_local import estimates
from dbt_quimica import pm2
from itertools import combinations
from math import comb,factorial
from scipy.stats import rankdata
G1='DBT PAFAH1B3 BCKDHA BCKDHB DLD BCKDK PPM1K BCAT1 BCAT2 IVD MCCC1 MCCC2 ACAD8 PCCA PCCB HIBCH BCKDHAL1 PAFAH1B1 PAFAH1B2 PAFAH2 PLA2G7 PLA2G4A LPCAT1 LPCAT2 PLA2G6 CHKA LCAT GPCPD1 PRKCG PRKCE GRHPR NDUFS8 RPH3A MAP1B VGF SCG2 NRN1 MPC1 MPC2 PDHA1 PDHB DLAT DLST ACO2 FH MDH2 VDAC1 VDAC2 OGDH ACTB RBFOX3'.split()
DBTR='DBT/PAFAH1B3'
RATIOS=[DBTR,'VGF/SCG2','NRN1/SCG2','MPC2/MPC1','BCKDHA/PAFAH1B3','BCKDHB/PAFAH1B3','DLD/PAFAH1B3','DBT/PAFAH1B1','DBT/PAFAH1B2','DBT/BCKDHA','DBT/BCKDHB','PAFAH1B2/PAFAH1B3','PAFAH1B1/PAFAH1B3','BCKDK/DBT','BCKDK/PPM1K','NDUFS8/GRHPR','PDHA1/PAFAH1B3','PRKCG/PRKCE']
PROGRAMS={'BCKD':'BCKDHA BCKDHB DBT','BCKD_otro':'BCKDHA BCKDHB','PAF':'PAFAH1B1 PAFAH1B2 PAFAH1B3','mito':'VDAC1 VDAC2 ACO2 MDH2','BCKD_PDH':'DBT DLAT DLST','PAF_D':'PAFAH1B1 PAFAH1B2','PDH':'PDHA1 PDHB DLAT','LIPO':'DBT DLST DLAT DLD'}
def ratios(m,t,off=.5):
 e=np.log2(m.div(t,axis=0)*1.e6+off)
 h=m.median()
 ratios0={}
 for v,genes in PROGRAMS.items():
  g=genes.split()
  if set(g).issubset(e.columns):
   ratios0[v]=e[g].mean(axis=1)
   h.loc[v]=h[g].min()
 if len(ratios0):e=e.join(pd.DataFrame(ratios0,index=e.index))
 for name in RATIOS+['BCKD/PAFAH1B3','BCKD_otro/PAFAH1B3','DBT/mito','PAFAH1B3/mito','PAFAH1B3/PAF_D','DBT/BCKD_otro','BCKD/PDH']:
  a,b=name.split('/')
  if a in e and b in e:
   e[name]=e[a]-e[b];h.loc[name]=min(h[a],h[b])
 return e,h
def all_combos(n,counts,labels):
 if len(counts)==1:
  yield np.full(n,labels[0],float);return
 allpos=np.arange(n)
 for combo in combinations(range(n),counts[0]):
  y=np.full(n,labels[0],float);sel=np.ones(n,bool);sel[list(combo)]=False
  for x in all_combos(n-counts[0],counts[1:],labels[1:]):
   y[sel]=x
   yield y.copy()
@lru_cache(maxsize=3)
def perm(x):
 x=np.array(x,float);labels,c=np.unique(x,return_counts=True)
 p=factorial(len(x))
 for i in c:p//=factorial(int(i))
 if p>1000000:
  rng=np.random.default_rng(413607)
  z=rng.permuted(np.broadcast_to(x,(99999,len(x))),axis=1)
 elif len(c)==2:
  a=pm2(int(c[0]),int(c[1]));z=np.where(a>0,labels[0],labels[1])
 else:z=np.array(list(all_combos(len(x),list(c),labels)))
 z=z-z.mean(axis=1,keepdims=True)
 assert z.shape[0]==min(p,99999) or z.shape[0]==p
 return z/np.linalg.norm(z,axis=1,keepdims=True),p<=1000000
def exact(q,m):
 x=q.adx.to_numpy(dtype=float);y=m.to_numpy(dtype=float,copy=True)
 xr=(x-x.mean())/np.linalg.norm(x-x.mean());y-=y.mean(axis=0)
 yr=y/np.linalg.norm(y,axis=0)
 op,all_=perm(tuple(x));r=xr@yr
 hit=np.zeros(len(r),int)
 for z in range(0,len(op),12000):hit+=(abs(op[z:z+12000]@yr)>=abs(r)-1.e-10).sum(axis=0)
 stats0=pd.DataFrame({'n':len(x),'r':r,'p_exacto':(hit+int(not all_))/(len(op)+int(not all_)),'nperm':len(op),'exacto':all_},index=m.columns)
 return stats0
def variants(k):
 meta=pd.read_parquet(meta_path(k))
 h=np.load(local_path(k));gn=pd.Index(h['genes'])
 select=[g for g in G1 if (gn==g).sum()==1]
 assert set(DBTR.split('/')).issubset(select)
 ix=[np.where(gn==g)[0][0] for g in select]
 n=h['n'];counts=h['x'];sub=counts[:,:,:,ix];total=counts.sum(axis=3)
 for area,g in meta.groupby('area'):
  for step,tag in enumerate(['calidad','estricto','todos']):
   for grp,ids in [('IT',FOUR),('todo',list(range(NC))),('I',list(range(9))),('E',list(range(9,18))),('G',list(range(18,NC)))]+[(s,[i]) for i,s in enumerate(CLASSES) if s in FIXED+['Sst','Pvalb','Vip','Lamp5','Astrocyte','Oligodendrocyte']]:
    if step==2 and grp not in ['IT','todo']:continue
    u=g[['adx']+(['edad','lote'] if 'edad' in g else [])].copy()
    u['n']=n[:,step][:,ids].sum(axis=1)[g.index]
    u['tot']=total[:,step][:,ids].sum(axis=1)[g.index]
    m=pd.DataFrame(sub[:,step][:,ids,:].sum(axis=1),columns=select).loc[g.index]
    valid=u.n>=50
    w=u[valid].copy();w['prof']=np.log(w.tot/w.n)
    z=m.loc[valid]
    yield dict(serie=k,area=area,celula=grp,filtro=tag,principal=(grp=='IT' and tag=='calidad')),w,z
def go():
 rows=[];sens=[];checks=[]
 for k in SERIES:
  print(k,flush=True)
  for cv,u,m in variants(k):
   tested=len(u)>=6 and u.adx.nunique()>=2 and u.adx.value_counts().min()>=2
   checks.append(cv|dict(n=len(u),grupos=u.adx.nunique(),apto=tested,celulas=u.n.sum(),mediana_DBT=m.DBT.median(),mediana_PAFA=m.PAFAH1B3.median()))
   if not tested:continue
   e,h=ratios(m,u.tot)
   main=cv['principal']
   keys=[s for s in e if e[s].std()>1.e-10 and (main or s in ['DBT','PAFAH1B3',DBTR,'BCKDK','PAFAH1B2','VGF','NRN1','SCG2','MAP1B']) and h[s]>=1]
   if not keys:continue
   t=u.join(e[keys])
   stats0=exact(u,e[keys].copy()) if main else None
   for x in keys:
    try:a=regress(t,'adx',x)
    except AssertionError:continue
    if main:
     b=stats0.loc[x].to_dict();assert abs(b['r']-a['r'])<1.e-8
     a.update(b)
    rows.append(cv|dict(gen=x,apta=h[x]>=5,mediana=h[x],paso=u.adx.max()-u.adx.min(),r_rangos=stats.spearmanr(u.adx,e[x]).statistic,**a,**scale(a,(u.adx.max()-u.adx.min())*np.log(2.))))
   if not main:continue
   adj=[['prof']]
   if 'edad' in u:
    b=pd.get_dummies(t.lote,drop_first=True,dtype=float,prefix='batch')
    t=t.join(b)
    adj.extend([['edad'],list(b),list(b)+['edad']])
   for x in [DBTR,'DBT','PAFAH1B3']:
    for c0 in adj:
     f=estimates(t,'adx',x,c0)
     if f:sens.append(cv|dict(gen=x,ajuste=','.join(c0),**f))
 x=pd.DataFrame(rows);x['q']=bh(x.p)
 keep=x[x.principal&x.gen.eq(DBTR)].copy()
 allc=pd.DataFrame(checks)
 prim=allc[allc.principal][['serie','area']].merge(keep,how='left',on=['serie','area'])
 assert len(prim)==4
 prim['holm4']=holm(prim.p_exacto.where(prim.apta==True,1.).fillna(1))
 save(prim,'dbt_transferencia_4');save(x,'dbt_transferencia');save(sens,'dbt_ajuste');save(allc,'dbt_cobertura')
 print(report(prim,'serie area n mediana cambio cambio_li cambio_ls r r_rangos p p_exacto holm4',5))
 print(report(x[x.principal&x.gen.isin(['DBT','PAFAH1B3','BCKDK'])],'serie area gen r p p_exacto cambio',4))
if __name__=='__main__':go()
