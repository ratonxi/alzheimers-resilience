from dos_mapas import *
from scipy.stats import hypergeom
FT=[('O00217','O43390'),('O00217','Q9UBQ7'),('O00217','O43181'),('O15240','O15061'),('O15240','P14136'),('P05129','O75340')]+SUITE
@lru_cache(None)
def fish(n1,n0):
 # Rows count correct for each group. Worst-case total with metric A<B: count1 + n0 - count0.
 k1=np.arange(n1+1)[:,None];k0=np.arange(n0+1)[None,:]
 p=hypergeom.sf(k1-1,n1+n0,k1+n0-k0,n1)
 assert np.nanmax(np.diff(p,axis=0))<1.e-12 and np.nanmax(np.diff(p,axis=1))<1.e-12
 return p
def addscore(z,year,a,b,v1,v0):
 suffix=str(year)[-2:]
 n1=a.shape[1];n0=b.shape[1]
 hits1=(a<0).sum(axis=1);hits0=(b>0).sum(axis=1)
 z['a'+suffix]=hits1.astype(np.int16)
 z['b'+suffix]=hits0.astype(np.int16)
 z['bal'+suffix]=.5*(hits1/n1+hits0/n0)
 z['min'+suffix]=np.minimum(hits1/n1,hits0/n0)
 z['pf'+suffix]=fish(n1,n0)[hits1,hits0]
 sums=np.zeros(len(a),dtype=np.int32);ties=sums.copy()
 for j in range(0,n1,6):
  sums+=(a[:,j:j+6,None]<b[:,None,:]).sum(axis=(1,2),dtype=np.int32)
  ties+=(a[:,j:j+6,None]==b[:,None,:]).sum(axis=(1,2),dtype=np.int32)
 z['auc'+suffix]=(sums+.5*ties)/(n1*n0)
 z['pares'+suffix]=sums.astype(np.int16)
 z['emp'+suffix]=ties.astype(np.int16)
def compute(step=5):
 ann,frames0=map_data();p=len(ann)
 rs=[]
 for i0 in range(0,p,step):
  a,b=np.nonzero(np.arange(i0,min(p,i0+step))[:,None]!=np.arange(p)[None,:]);a+=i0
  z={'a':a.astype(np.int16),'b':b.astype(np.int16)}
  for year,ok,mid,sp in frames0:
   u1=mid[a]+sp[a];u2=mid[b]+sp[b]
   v1=mid[a]-sp[a];v2=mid[b]-sp[b]
   m1=np.maximum(u1[:,ok]-u2[:,ok],v1[:,ok]-v2[:,ok])
   m0=np.minimum(u1[:,~ok]-u2[:,~ok],v1[:,~ok]-v2[:,~ok])
   addscore(z,year,m1,m0,None,None)
  rs.append(pd.DataFrame(z))
  if i0%200==0:print(i0,p,flush=True)
 g=pd.concat(rs,ignore_index=True)
 assert len(g)==p*(p-1)
 for key in ['bal','auc','min']:
  g[key]=np.minimum(g[key+'25'],g[key+'26'])
  g['ord_'+key]=stats.rankdata(-g[key],method='min').astype(np.int32)
 g['pf']=np.maximum(g.pf26,g.pf25)
 g['ord_pf']=stats.rankdata(g.pf,method='min').astype(np.int32)
 g['bonf_pf']=np.minimum(1.,g.pf*len(g));g['q_pf']=bh(g.pf)
 g.to_parquet(C/'mapas_orden.parquet',index=False)
 return ann,g
def describe(ann,g):
 d=pd.read_parquet(C/'mapas_dos.parquet')
 assert np.array_equal(d[['a','b']].values,g[['a','b']].values)
 selected=pd.Series(False,index=g.index)
 for name in ['bal','auc','min','pf']:selected|=g['ord_'+name].le(100)
 loc=pd.Series(ann.index,index=ann.ac)
 targets=[]
 for a,b in FT:
  if a in loc and b in loc:targets.extend(g.index[(g.a==loc[a])&(g.b==loc[b])])
 selected.loc[targets]=True
 z=attach(ann,d.loc[selected]).join(g.loc[selected].drop(columns=['a','b']))
 save(z,'mapas_orden')
 summary=dict(orientaciones=len(g),primero_pf=g.pf.min(),signif=(g.bonf_pf<.05).sum(),q05=(g.q_pf<.05).sum(),mas_60=(g['min']>=.6).sum(),bal_70=(g.bal>=.7).sum(),auc_80=(g.auc>=.8).sum(),auc_90=(g.auc>=.9).sum(),max_auc=g.auc.max(),max_min=g['min'].max(),max_bal=g.bal.max(),empatan25=(g.emp25>0).sum(),empatan26=(g.emp26>0).sum())
 print(summary)
 save([summary],'mapas_orden_resumen')
 for k in ['pf','min','bal','auc']:
  x=z.nsmallest(4,'ord_'+k)
  print(k,report(x,'gen_a gen_b a26 b26 a25 b25 min bal bonf_pf auc26 auc25',4))
 print(report(z.loc[targets],'gen_a gen_b a26 b26 a25 b25 bal bonf_pf auc26 auc25 ord_auc',4))
if __name__=='__main__':describe(*compute())
