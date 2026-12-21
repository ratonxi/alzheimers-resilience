from vgf_funcion import *
import json,itertools
FR=['banner','rosmap']
CHI=['BA37','BA6']
UW=['SMTG','HIPP','IPL','CAUD']
MULTI={'frontal':FR,'temporal_frontal':CHI,'cuatro':FR+CHI,'ocho':FR+CHI+UW,'washington':UW}
VG,SC='O15240','P13521'
NQ='A0A087WWT2'
FOCUS_PAIR=[(VG,SC),(VG,'P05060'),(VG,'P10645'),(VG,'P06307'),('O95502','Q15818'),(NQ,VG),(NQ,SC)]+[(s,t) for s in [NQ,VG] for t in REF_ACC['PRE']]
def cache_path(k,s):return C/f'pares0_{k}_{s}.parquet'
def prepare():
 for src,k,t,x,lab,lot in raw_frames():
  if k not in FR+CHI+UW:continue
  # Rows deliberately carry no IDs, diagnosis labels and lots remain in a separate analytic table.
  ann=pd.DataFrame({'uniprot':x.columns,'gen':lab.loc[x.columns].values})
  assert x.columns.is_unique
  f=x.reset_index(drop=True).copy()
  for name,z in [('x',f),('a',ann)]:z.to_parquet(cache_path(k,name),index=False)
  print(k,len(t),x.shape[1],flush=True)
def labels():
 y=pd.concat([pd.read_parquet(cache_path(k,'a')) for k in FR+CHI+UW],ignore_index=True)
 y=y.dropna().drop_duplicates('uniprot').set_index('uniprot').gen
 return y
def source(k):return 'Johnson' if k in FR else ('Chicago' if k in CHI else 'Washington')
def tag_col(k):return NQ if k in FR+CHI else 'Q9NPD7'
@lru_cache(maxsize=12)
def frames(k):
 d=pd.read_parquet(C/('gf_'+k+'.parquet'))
 t=pd.read_parquet(cache_path(k,'x'))
 assert t.index.equals(d.index) and np.allclose(t[VG],d.VGF,equal_nan=True) and np.allclose(t[tag_col(k)],d.NRN1)
 return d,t
def select(k,how):
 src=source(k)
 cc=dict(controls(src))
 d,t=frames(k)
 omit=[]
 if how=='amplio':
  adj=cc['amplio'] if k not in CHI else ['APP17solo','tau354','tau_cor','ab_rel']
 elif how=='simple':adj=[]
 else:adj=cc['local']
 if src=='Johnson':omit+=[MEAS[s] for s in adj if s in MEAS]
 elif how!='simple':omit+=['P05067','P10636']
 if how in ['nr','pre','suma']:
  adj=adj+['PRE']
  omit+=list(REF_ACC['PRE'])
 if how in ['nr','suma']:adj+=['NRN1'];omit+=[tag_col(k)]
 if how=='suma':adj+=['VGF','SCG2'];omit+=[VG,SC]
 j,Z,fr=cleanfit(d,adj,lot=k not in UW)
 x=t.loc[j.index].drop(columns=omit,errors='ignore').dropna(axis=1)
 x=x.loc[:,x.std()>1.e-9]
 return j,x,Z,adj
@lru_cache(28)
def residuals(k,how):
 d,x,Z,adj=select(k,how)
 H=np.eye(len(d))-Z@np.linalg.pinv(Z)
 yy=H@d.libre.to_numpy(dtype=float)
 yy/=np.linalg.norm(yy)
 M=H@x.to_numpy(dtype=float)
 assert np.min(np.linalg.norm(M,axis=0))>1.e-8
 return x.columns,M,yy
def shared(zones,how):
 bs=[residuals(k,how) for k in zones]
 ix=sorted(set.intersection(*(set(i[0]) for i in bs)))
 dsets=[]
 for ids,m,y in bs:
  u=m[:,ids.get_indexer(ix)]
  dsets.append((np.ascontiguousarray(u.T),u.T@y,np.sum(u*u,axis=0)))
 return np.array(ix),dsets
def vector(v,j,l):
 x,p,q=v
 d=x[j]-x[l]
 return (p[j]-p[l])/np.linalg.norm(d)
def block(v,h,base):
 x,p,q=v
 dist=q[h,None]+q[None,base]-2*(x[h]@x[base].T)
 np.maximum(dist,1e-22,out=dist)
 np.sqrt(dist,out=dist)
 return (p[h,None]-p[None,base])/dist
def scan(zones,how,tag,nkeep=100,step=192):
 ids,sets=shared(zones,how)
 p=len(ids);pos={x:i for i,x in enumerate(ids)}
 ranks=[];hist=[]
 for a,b in FOCUS_PAIR:
  if a in pos and b in pos:
   c=np.array([vector(z,pos[a],pos[b]) for z in sets])
   ranks.append(dict(izq=a,der=b,margen=min(c),n_superan=0,n_igual=0))
 limits=np.array([r['margen'] for r in ranks])
 tablist=[];found=0;good=0;vmax=-1
 cut=[0.,.1,.2,.3,.35,.375,.4,.425,.45,.475,.5,.55,.6,.65,.7,.75]
 totals=np.zeros(len(cut),dtype=np.int64)
 for s in range(0,p,step):
  h=slice(s,min(s+step,p));tail=slice(s,p)
  v1=block(sets[0],h,tail)
  lo=v1.copy();hi=v1.copy()
  for z in sets[1:]:
   a=block(z,h,tail)
   np.minimum(lo,a,out=lo);np.maximum(hi,a,out=hi)
  left,other=np.triu_indices(len(lo),1,len(hi[0]))
  upper=np.maximum(lo,-hi)[left,other]
  assert np.max(abs(upper),initial=0)<1+1e-8 and np.isfinite(upper).all()
  found+=len(upper);good+=(upper>0).sum()
  if not len(upper):continue
  keep=np.argpartition(upper,-min(nkeep,len(upper)))[-nkeep:]
  j=left[keep];k=other[keep]
  orient=lo[j,k]>=(-hi[j,k])
  tablist.append(np.column_stack([np.where(orient,j,k)+s,np.where(orient,k,j)+s,upper[keep]]))
  th=upper.max();vmax=max(th,vmax)
  for i,r in enumerate(ranks):
   r['n_superan']+=np.sum(upper>limits[i]+1.e-10)
   r['n_igual']+=np.sum(abs(upper-limits[i])<=1.e-10)
  totals+=np.asarray([(upper>=v).sum() for v in cut])
 assert found==p*(p-1)//2
 heap=np.vstack(tablist)
 best=heap[np.argsort(-heap[:,2],kind='stable')[:nkeep]]
 meta=dict(grupo=tag,modelo=how,m=p,pares=found)
 u=[]
 for r,t in enumerate(best):
  j,l=map(int,t[:2]);q=ids[j];z=ids[l]
  vals={k:vector(v,j,l) for k,v in zip(zones,sets)}
  assert abs(min(vals.values())-t[2])<1e-7
  u.append(dict(**meta,izq=q,der=z,margen=t[2],orden=r+1,**vals))
 f=[dict(**meta,**r,orden=r['n_superan']+1) for r in ranks]
 hist=[dict(**meta,umbral=v,n=k,fraccion=k/found,mejor=vmax) for v,k in zip(cut,totals)]
 return u,f,hist
def annotate(rows):
 d=pd.DataFrame(rows)
 h=labels()
 d.insert(4,'gen1',d.izq.map(h));d.insert(5,'gen2',d.der.map(h))
 return d
def go():
 tops=[];focus=[];sums=[]
 for group,areas in MULTI.items():
  for how in (['local','simple','amplio','pre','nr','suma'] if group=='frontal' else ['local']):
   a,b,c=scan(areas,how,group,nkeep=100)
   tops+=a;focus+=b;sums+=c
   print(group,how,len(areas),a[0]['pares'],a[0]['izq'],a[0]['der'],round(a[0]['margen'],5),str(b[0]['orden']) if b else '-',flush=True)
 u=annotate(tops);f=annotate(focus)
 save(u,'par_primero');save(f,'par_elegidos');save(sums,'par_distribucion')
 print(report(u.query("modelo=='local' and grupo=='frontal' and orden<=16"),'orden gen1 gen2 banner rosmap margen',4))
 print(report(u.query("modelo=='local' and grupo in ['cuatro','ocho'] and orden<=5"),'grupo orden gen1 gen2 banner rosmap BA37 BA6 SMTG HIPP IPL CAUD margen',4))
if __name__=='__main__':prepare();go()
