"""Cribado completo de expresión por persona. No se exportan datos individuales."""
import warnings
from r6_nppc_lee import NP,SERIES,A46,NPGEN
from r6_maduro import raw,ADJUST
from r6_geo import component,unit,link,ndtr,ndtri
from r6_base import *
from functools import lru_cache
import sys
OUT=K/'pan'; OUT.mkdir(exist_ok=True)
LEX={'Sst':{0:1.},'Pvalb':{1:1.},'L23-IT':{9:1.},'I2-E':{0:.5,1:.5,9:-1.},'S-P':{0:1.,1:-1.}}
CORES='SST VGF SCG2 SCG3 NPTXR NTRK2 SLC32A1 GAD1 GAD2 NPPC NRN1 NPTX2'.split()
@lru_cache(None)
def trained():
 p=tab('panel',A/'res')
 return pd.Series([str(x) for i in range(7) for x in set(p.simbolo.iloc[np.load(OLD/f'modelo_rna_{i}.npz')['sel']])]).value_counts()
@lru_cache(None)
def source(h):
 meta=pd.read_parquet(NP/(h+'_masas.parquet'))
 with np.load(NP/(h+'_sumas.npz'),allow_pickle=False) as ff:
  idx=pd.Index(ff['genes']);z=ff['cnt']
 assert idx.is_unique and np.array_equal(z.sum(axis=1)+meta.ndup,meta.sum_n)
 return meta,pd.DataFrame(z,columns=idx)
@lru_cache(28)
def readfull(h,k,mode):
 if h==A46:
  d,x,y=raw(k,cla='autor' if mode=='autor' else 'firme' if mode=='segura' else 'modelo')
  return d,x
 m,x=source(h)
 pick=m.modelo.eq(mode if mode in ['segura','mil'] else 'principal')&m.cl.eq(k)
 if h==SERIES[1]:pick&=m.region.eq('SFG' if mode=='SFG' else 'EC')
 d=m[pick & m.n.ge(5)].copy()
 f=x.loc[d.index].copy()
 assert d.persona.is_unique
 d=d.rename(columns={'n':'nuc','sum_n':'lib','grupo':'x','mediana':'dep'}).set_index('persona')
 f.index=d.index;d=d.sort_index()
 return d,f.loc[d.index]
def validate():
 for h in SERIES[1:]:
  a=link(h)
  for m in ['principal','mil','segura']+(['SFG']if h==SERIES[1] else []):
   for j in [0,1,9]:
    q,w=readfull(h,j,m)
    t=a[a.qc&a.cl.eq(j)]
    if h==SERIES[1]:t=t[t.region==('SFG' if m=='SFG' else 'EC')]
    if m=='mil':t=t[t.n.between(1500,15000)]
    if m=='segura':t=t[t.sel]
    g=t.groupby('i',observed=True)
    assert np.array_equal(q.nuc,g.size().loc[q.index]) and np.array_equal(q.dep,g.n.median().loc[q.index]) and np.array_equal(q.lib,g.n.sum().loc[q.index])
    for y in CORES[:9]:assert np.array_equal(w[y],g[y].sum().loc[q.index])
  print('comprobado',h,flush=True)
def config(h,cl,m='principal',sub=None):
 how=LEX[cl]
 mode='segura' if m=='segura' else 'mil' if m=='mil' and h!=A46 else 'SFG' if m=='SFG' and h==SERIES[1] else 'autor' if m=='autor' and h==A46 else 'principal'
 data=[readfull(h,j,mode) for j in how]
 d,x=data[0];ids=d.index
 for e,_ in data[1:]:ids=ids.intersection(e.index)
 genes=x.columns if sub is None else x.columns.intersection(sub,sort=False)
 d=d.loc[ids].copy()
 if len(d)<5 or len(d.x.unique())<2:return
 t=np.zeros((len(d),len(genes)));a=[];b=[];adj=[]
 d['nuc']=0;d['rel']=0.
 for ix,((e,f),w) in enumerate(zip(data,how.values())):
  y=e.loc[ids];u=f.loc[ids,genes].to_numpy(float)
  assert np.array_equal(y.x,d.x)
  t+=w*np.log2(1e6*(u+.5)/(y.lib.to_numpy()[:,None]+1))
  d['nuc']+=y.nuc
  d['rel']+=w*np.log2(y.dep)
  d['dp'+str(ix)]=y.dep
  a.append(np.median(u,axis=0));b.append((u>0).mean(axis=0))
 if len(data)==1:adj=['dep']
 elif m=='completo':adj=['dp'+str(j) for j in range(len(how))]
 else:adj=['rel']
 if h==A46:
  for col in ADJUST:
   if col=='dep':continue
   if col in ['pre','vis','v2','v3']:d[col]=np.stack([e.loc[ids,col].to_numpy(float) for e,_ in data]).mean(axis=0)
   adj.append(col)
 if m=='sin_ajuste':adj=[]
 H,df=component(d,adj)
 if df<2:return
 rank=stats.rankdata(d.x)
 u=unit(H@rank)
 if np.linalg.norm(u)<.9:return
 v=unit(H@stats.rankdata(t,axis=0));r=u@v
 beta=d.x.to_numpy(float)@H@t/(d.x.to_numpy(float)@H@d.x.to_numpy(float))
 p=np.clip(2*stats.t.sf(abs(r)*np.sqrt(df/np.maximum(1.-r*r,1e-14)),df),1e-14,1.)
 hi=d.x.ge(5) if h==A46 else d.x.eq(6 if h==SERIES[1] else 1);lo=d.x.le(2) if h==A46 else d.x.eq(0)
 delta=t[hi].mean(0)-t[lo].mean(0) if hi.sum()and lo.sum() else np.full(len(genes),np.nan)
 z=pd.DataFrame(dict(n=len(d),celulas=d.nuc.sum(),gl=df,mediana=np.min(a,axis=0),frac=np.min(b,axis=0),r=r,p=p,b=beta,delta=delta,varia=np.linalg.norm(v,axis=0)>.9),index=genes)
 return z,(rank,H,df,u,v)
def wide(hs,cl,m='principal',sub=None):
 return {h:q for h in hs if (q:=config(h,cl,m,sub)) is not None}
def combine(z,r,n):
 m=len(n);w=np.sqrt(n)
 y=(w@z)/np.linalg.norm(w)
 # Heterogeneidad aproximada calculada en la escala z de Fisher para los coeficientes parciales.
 p=2*ndtr(-abs(y));direc=np.sign(y)
 leave=(w@z-w[:,None]*z)/np.sqrt((n.sum()-n)[:,None])
 rest=2*ndtr(-abs(leave))
 a=np.sort(ndtr(z),axis=0);b=np.sort(ndtr(-z),axis=0)
 part=lambda m0: np.minimum(1.,2.*(m-m0+1)*np.minimum(a[m0-1],b[m0-1]))
 d=dict(k=m,n=n.sum(),neg=(r<0).sum(axis=0),acuerdan=(direc*r>0).sum(axis=0),z=y,p=p,p_2=part(2),p_3=part(3) if m>=3 else np.nan,p_todas=part(m),
        p_peor=rest.max(axis=0),z_conservador=(leave*direc).min(axis=0))
 return pd.DataFrame(d)
def meta(info,hs=None):
 if hs is None:hs=list(info)
 common=info[hs[0]][0].index
 for h in hs[1:]:common=common.intersection(info[h][0].index,sort=False)
 assert common.is_unique
 block=[info[h][0].loc[common] for h in hs]
 stack=lambda name:np.stack([v[name].to_numpy() for v in block])
 n=np.array([v.n.iloc[0] for v in block]);df=np.array([v.gl.iloc[0] for v in block])
 p=stack('p');r=stack('r')
 z=-np.sign(r)*ndtri(p*.5)
 t=combine(z,r,n)
 t.index=common;t['mediana']=stack('mediana').min(0);t['frac']=stack('frac').min(0);t['varia']=np.all(stack('varia'),axis=0)
 weights=np.maximum(df-1,1)
 fisher=np.arctanh(np.clip(r,-1+1e-8,1-1e-8));p0=(weights@fisher)/weights.sum();Q=weights@(fisher-p0)**2
 t['r_f']=np.tanh(p0);t['Q']=Q;t['p_het']=stats.chi2.sf(Q,len(n)-1)
 t['I2']=np.maximum(0,(Q-(len(n)-1))/np.maximum(Q,1e-12))
 t['clasificadores']=trained().reindex(common,fill_value=0)
 t['neg_delta']=(stack('delta')<0).sum(0)
 return t
def correct(t):
 P=['p','p_2','p_3','p_todas']
 for threshold in [3,1,10]:
  ok=(t.mediana>=threshold)&(t.frac>=.6)&t.varia
  post='' if threshold==3 else '_m'+str(threshold)
  t['incluido'+post]=ok
  if not ok.any():continue
  for k in P if threshold==3 else ['p']:
   v=k.replace('p','q')
   for _,g in t[ok].groupby('clase'):
    t.loc[g.index,v+post]=bh(g[k])
   t.loc[ok,v+'_global'+post]=bh(t.loc[ok,k])
  t.loc[ok,'rango'+post]=t[ok].groupby('clase').p.rank(method='min')
 return t
def build(mode='principal',sub=None):
 prot={};outs=[];summ=[]
 for cl in LEX:
  z=wide(SERIES,cl,mode,sub)
  if len(z)<4:
   print('insuficiente',mode,cl,len(z));continue
  for name in ['cuatro','cinco']:
   hs=[h for h in z if name=='cinco' or h!=A46]
   if len(hs)<3:continue
   v=meta(z,hs);v['clase']=cl
   v=v.reset_index(names='gen')
   prot.setdefault(name,[]).append(v)
  for h,(r,w) in z.items():
   r=r.reset_index(names='gen');r['clase']=cl;r['serie']=h
   outs.append(r)
   v=r.iloc[0]
   summ.append(dict(clase=cl,serie=h,n=v.n,celulas=v.celulas,gl=v.gl,genes=len(r)))
  del z
 all0=pd.concat(outs,ignore_index=True);out={}
 for nm,ll in prot.items():
  b=pd.concat(ll,ignore_index=True)
  out[nm]=correct(b) if sub is None else b
 return pd.DataFrame(summ),all0,out
def main():
 validate()
 q,a,o=build()
 save(q,'r6_pan_cobertura')
 for n,b in o.items():
  s=b[b.incluido].copy();k=s.groupby('clase')
  t=k.agg(genes=('gen','size'),n=('n','min'),signo=('acuerdan','max')).join(k[['q','q_global','q_2','q_3','p_peor']].agg(lambda v:int((v<=.05).sum())))
  print(n,t.to_string(),flush=True)
  for cl,g in k:
   h=g.nsmallest(6,'p')
   print(cl,' '.join(h.gen+' '+h.z.round(2).astype(str)),flush=True)
  b.to_parquet(OUT/(n+'.parquet'),index=False)
  b=b[(b.incluido_m1)|(b.gen.isin(NPGEN))]
  save(b,'r6_pan_'+n)
 allg=pd.concat([x[x.incluido_m1][['clase','gen']] for x in o.values()]).drop_duplicates()
 a.to_parquet(OUT/'series.parquet',index=False)
 save(a.merge(pd.concat([allg,a[a.gen.isin(NPGEN)][['clase','gen']]]).drop_duplicates(),on=['gen','clase'],validate='m:1'),'r6_pan_series')
if __name__=='__main__':main()
