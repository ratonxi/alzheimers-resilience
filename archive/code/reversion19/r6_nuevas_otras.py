from r6_nuevas import *
from math import comb
from itertools import combinations
from functools import lru_cache
comparisons={'Rexach':('INS','AD','control'),'243292':('DLPFC','AD','amiloide'),'272082':('PFC','AD','control'),'222494':('frontal','AD','control')}
def plan(k):
 if k=='Rexach':
  for a in ('INS','M1','V1','INS-M1','INS-V1','M1-V1'):
   for x,y in [('AD','control'),('Pick','control'),('PSP','control'),('AD','Pick'),('AD','PSP')]:
    yield a,x,y
 elif k=='222494':
  for x,y in [('AD','control'),('familiar','control'),('AD','familiar')]:yield 'frontal',x,y
 elif k=='243292':
  for x,y in [('AD','amiloide'),('amiloide','control'),('AD','control')]:yield 'DLPFC',x,y
 elif k=='272082':yield 'PFC','AD','control'
 elif k=='287652':yield 'EC','inicial','control'
@lru_cache(40)
def assign(n,m):
 B=comb(n,m)
 if B>100000:
  rng=np.random.default_rng(591721)
  return (rng.random((99999,n)).argsort(axis=1)<m).astype(float),False
 a=np.zeros((B,n));idx=np.array(list(combinations(range(n),m)))
 a[np.arange(B)[:,None],idx]=1
 return a,True
def unit(y):
 return y/np.maximum(np.linalg.norm(y,axis=0),1e-14)
def ptab(d,s,x,adjust=True):
 n=len(d);X=d.dx.eq(x).to_numpy(float)
 n1=int(X.sum())
 if min(n1,n-n1)<2 or n<6:return
 D=np.c_[np.ones(n),st(stats.rankdata(d.dep))] if adjust and d.dep.std()>1.e-10 else np.ones((n,1))
 H=np.eye(n)-D@np.linalg.pinv(D)
 y=s.values
 v=unit(H@stats.rankdata(y,axis=0))
 u=unit(H@X)
 if np.linalg.norm(u)<.9:return
 r=u@v
 perms,exact=assign(n,n1)
 z=unit(H@perms.T).T
 same=np.sum(np.linalg.norm(z,axis=1)<.9)
 assert same==0
 ab=abs(z@v)
 count=ab>=np.abs(r)[None,:]-1.e-10
 p=(count.sum(axis=0)+int(not exact))/(len(perms)+int(not exact))
 mx=(ab.max(axis=1)[:,None]>=np.abs(r)[None,:]-1.e-10).sum(axis=0)
 f=(mx+int(not exact))/(len(perms)+int(not exact))
 b=(X@H@y)/(X@H@X)
 delta=y[X==1].mean(axis=0)-y[X==0].mean(axis=0)
 return pd.DataFrame(dict(senal=s.columns,n=n,n1=n1,n0=n-n1,b=b,delta=delta,r=r,p=p,p_max=f,enumerada=int(exact),B=len(perms)))
def make(d,z,low,cls,full):
 p,t,y=signals(z,low)
 c={k:n for k,(_,n)in p.items() if k!='S-P'}
 s={key:x for key,(x,_)in p.items()}
 if full:
  for cl in cls:
   for gen in ['VGF','SST','NPTXR','NPPC','SYTL2','SLC25A29','GAD1','GAD2','NRXN3','SCG2','SLC32A1']:
    if gen in z[next(iter(z))]:s[cl+'_'+gen]=sum(w*z[j][gen] for j,w in W[cl].items())
  for i,r in t.iterrows():s['geo_'+r.clase+'_'+r.gen]=y[i]
 return c,pd.DataFrame(s,index=d.index)
def comparison(q,x,region,mode,cut,labels,classes=None,full=False):
 if classes is None:classes=['Sst','Pvalb'] if region=='EC' else ['Sst','Pvalb','L23-IT','I2-E']
 how=sorted(set(k for c in classes for k in W[c]))
 ds=[];ys=[];cs=[]
 for area in region.split('-'):
  u,z,l=rowset(q,x,how,area,mode,cut,labels)
  if u.empty:return
  c,s=make(u,z,l,classes,full)
  cs.append(c);ds.append(u);ys.append(s)
 idx=ds[0].index
 for d in ds[1:]:idx=idx.intersection(d.index)
 if len(idx)<6:return
 d=ds[0].loc[idx].copy();s=ys[0].loc[idx].copy()
 if len(ds)>1:
  e=ds[1].loc[idx]
  assert np.array_equal(e.dx,d.dx)
  d['dep']-=e.dep;s-=ys[1].loc[idx]
 return d,s,cs[0]
def run():
 rows=[];seps=[]
 for k in [*comparisons,'287652']:
  q,x=load(k)
  for a,r,l in plan(k):
   core=(a,r,l)==comparisons.get(k)
   for mode,cut in [('modelo',5)]+([('segura',5),('modelo',10),('suelta',5)]if core or k=='287652' or ('-' not in a and l=='control')else[]):
    if mode=='suelta'and k not in ['Rexach','222494','243292']:continue
    kw=dict(serie=k,area=a,grupo=r,referencia=l,modo=mode,umbral=cut)
    pair=comparison(q,x,a,mode,cut,[r,l],full=mode=='modelo'and cut==5 and '-' not in a)
    if pair:
     d,s,c=pair
     for adj in [True,False] if mode=='modelo'and cut==5 else [True]:
      h=ptab(d,s,r,adj)
      if h is None:continue
      h['componentes']=h.senal.map(c)
      h['principal']=core&h.senal.eq('todos')&h.componentes.ge(92)&(mode=='modelo')&(cut==5)&adj
      rows.append(h.assign(**kw,ajusta=int(adj)))
    if '-'in a or mode!='modelo' or cut!=5:continue
    for cl in W:
     if (a=='EC'and 9 in W[cl]) or cl=='S-P':continue
     one=comparison(q,x,a,mode,cut,[r,l],classes=[cl],full=True)
     if not one:continue
     d,s,c=one
     s=s[[g for g in s if g.startswith(cl+'_') or g==cl]]
     h=ptab(d,s,r)
     if h is not None:seps.append(h.assign(**kw,clase=cl))
  print(k,len(rows),flush=True)
 a=pd.concat(rows,ignore_index=True);b=pd.concat(seps,ignore_index=True)
 pri=a[a.principal]
 assert len(pri)<=4 and not pri.serie.duplicated().any()
 a.loc[pri.index,'holm4']=holm(np.r_[pri.p,np.ones(4-len(pri))])[:len(pri)]
 a['q_global']=bh(a.p)
 b['q_global']=bh(b.p)
 save(a,'r6_nuevas_otras');save(b,'r6_nuevas_individuales')
 print(report(a[a.principal],'serie area grupo referencia componentes n n1 n0 r p holm4 b delta',5))
 print(report(a[(a.serie=='Rexach')&a.senal.eq('todos')&a.modo.eq('modelo')&a.umbral.eq(5)&a.ajusta.eq(1)&a.area.isin(['INS','M1','V1'])],'area grupo referencia n1 n0 r p b',4))
if __name__=='__main__':run()
