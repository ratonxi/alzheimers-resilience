from r6_somas_lee import *
from r6_pan import readfull
def masks(d):
 for name in ['qc','si','relajada','mil','estricta','mt02','solo']:
  sel=d['qc'].copy()
  if name=='si':sel&=d.si
  if name=='relajada':sel&=d.relajada
  if name=='mil':sel&=d.n.between(1500,15000)
  if name=='estricta':sel&=d.si&d.n.between(1500,15000)
  if name=='mt02':sel&=d.mt.lt(.02)
  if name=='solo':sel&=d.n.lt(5500)&d.genes.lt(3000)
  lab=d.cl
  g=d.loc[sel].groupby(['grupo','idp','cl'])
  for (a,b,c),u in g:
   if len(u)>=3:yield name,a,b,c,u.index.to_numpy()
  for (a,b),j in d.loc[sel].groupby(['grupo','idp']):
   for cl,w in [(-1,j),(-2,j[j.cl.between(9,17)]),(-3,j[j.cl.between(0,8)])]:
    if len(w)>=3:yield name,a,b,cl,w.index.to_numpy()
def agg():
 d,g,x=getarr()
 ii=[];jj=[];uu=[]
 for i,(name,grp,b,c,idx) in enumerate(masks(d)):
  jj.append(idx);ii.append(np.full(len(idx),i))
  z=d.iloc[idx]
  uu.append(dict(modo=name,grupo=grp,idp=b,cl=c,n=len(z),dep=z.n.median(),ng=z.genes.median(),lib=z.n.sum(),mito=z.mt.mean(),prob=z.prob.mean()))
 q=pd.DataFrame(uu)
 H=sparse.csr_matrix((np.ones(sum(map(len,ii)),np.int32),(np.concatenate(ii),np.concatenate(jj))),shape=(len(q),len(d)))
 print('agregar',x.shape,H.shape,flush=True)
 a=(H@x).toarray()
 assert np.array_equal(a.sum(axis=1),q.lib)
 keep=(~g.simbolo.duplicated(keep=False)&g.simbolo.notna()).to_numpy(bool)
 allg=g.simbolo[keep].to_numpy(str)
 s=pd.DataFrame(a[:,keep],columns=allg)
 stats=[]
 for j in [0,1,2,3,9,10]:
  for key,prev in [('qc','principal'),('si','segura'),('mil','mil')]:
   v,u=readfull('GSE129308',j,prev)
   pos=q[q.modo.eq(key)&q.grupo.ne('AT8')&q.cl.eq(j)&q.n.ge(5)]
   match=pos[['n','lib']].merge(v[['nuc','lib']].reset_index(),left_on=['n','lib'],right_on=['nuc','lib'])
   common=s.columns.intersection(u.columns)
   assert len(common)>10000
   stat=dict(cl=j,modo=key,previos=len(v),nuevos=len(pos),iguales=len(match),genes=len(common))
   if len(match)==len(pos)==len(v):
    assert np.array_equal(s.loc[pos.index,common].to_numpy(),u.loc[match.persona,common].to_numpy())
    stat['todos']=1
   stats.append(stat)
 stats=pd.DataFrame(stats);print(report(stats),flush=True);save(stats,'r6_somas_validacion')
 q.to_parquet(NUEVO/'pb.parquet');np.save(NUEVO/'pb.npy',s.to_numpy(np.int32));np.save(NUEVO/'genes.npy',allg)
def use():
 q=pd.read_parquet(NUEVO/'pb.parquet')
 s=pd.DataFrame(np.load(NUEVO/'pb.npy',mmap_mode='r'),columns=np.load(NUEVO/'genes.npy'),copy=False)
 return q,s
if __name__=='__main__':agg()
