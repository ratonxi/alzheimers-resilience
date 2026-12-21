from r6_somas_agrupa import *
from r6_tres_sea import trio,TRIO
from itertools import product,combinations
from functools import lru_cache
from r6_pan import trained
@lru_cache(None)
def panels():
 out={}
 g=['RPH3A','HES4','MID1IP1','VGF','SST','NRXN3','SNAP25','SYT1','STXBP1','RAB3A','SYP','SNCA','GRIN2A','GRIN1','DLG4','SLC17A7','GAD1','MAPT','NEFL','GAPDH','TUBB3','CAMK2A','NRN1','NPTX2','SLC25A29','SYTL2']
 for source,tag in [('r6_somas_externo','externo'),('r6_pan_cuatro','inicial')]:
  f=tab(source)
  t=f[f.q_global.le(.05)&f.clase.eq('L23-IT')].set_index('gen')
  for lab,u in [('',t),('_sin',t[t.clasificadores.eq(0)]),('_neg',t[t.z.lt(0)]),('_pos',t[t.z.gt(0)]),('_4',t[t.acuerdan.eq(4)])]:
   if len(u):out[tag+lab]=np.sign(u.z)
 return g,out
def markers(z):
 g,pan=panels();w=trio(z)
 for e in g:
  if e in z:w[e]=z[e]
 for key,v in pan.items():
  g=v.index.intersection(z.columns)
  w[key]=(z[g]@v.loc[g])/len(g)
 w['pre_sin']=z[['RAB3A','SYT1','SNAP25','STXBP1','SYP']].mean(axis=1)
 w['RPH3A_pre']=w.RPH3A-w.pre_sin
 return w
@lru_cache(None)
def signo(n):
 return np.array(list(product([-1.,1.],repeat=n)))
@lru_cache(None)
def perms(n,m):
 a=np.zeros((len(list(combinations(range(n),m))),n))
 a[np.arange(len(a))[:,None],np.array(list(combinations(range(n),m)))]=1.
 return a/m-(1-a)/(n-m)
def cmp(a,b,paired,batch=250):
 if paired:
  idx=a.index.intersection(b.index)
  a=a.loc[idx];b=b.loc[idx]
 n=len(a);m=len(b)
 if min(n,m)<3:return
 w=a.to_numpy();r=b.to_numpy()
 if paired:
  x=w-r;perm=signo(n)/n
  lo=(x.sum(axis=0)-x)/(n-1)
  pos=(x>0).sum(axis=0);n0=(x==0).sum(axis=0)
  dp=x.mean(axis=0);se=x.std(axis=0,ddof=1)/np.sqrt(n);dof=n-1
 else:
  x=np.vstack((w,r));perm=perms(n+m,n)
  lo=np.vstack(((w.sum(axis=0)-w)/(n-1)-r.mean(axis=0),w.mean(axis=0)-(r.sum(axis=0)-r)/(m-1)))
  pos=n0=np.nan
  dp=w.mean(axis=0)-r.mean(axis=0);s=w.var(axis=0,ddof=1)/n;t=r.var(axis=0,ddof=1)/m;se=np.sqrt(s+t);dof=(s+t)**2/np.maximum(s*s/(n-1)+t*t/(m-1),1.e-70)
 p=[];mn=[]
 for j in range(0,x.shape[1],batch):
  u=slice(j,j+batch);a0=abs(perm@x[:,u]);p.extend((a0>=abs(dp[None,u])-1.e-11).mean(axis=0))
 half=stats.t.ppf(.975,dof)*se
 return pd.DataFrame(dict(senal=a.columns,n=n,m=m,B=len(perm),pares=int(paired),primera=w.mean(axis=0),segunda=r.mean(axis=0),b=dp,li=dp-half,ls=dp+half,delta=100*np.expm1(dp*np.log(2)),p=p,omite_min=lo.min(axis=0),omite_max=lo.max(axis=0),pos=pos,igual=n0))
def compare(q,y,full=True):
 out=[];v={}
 for k,h in q.groupby('grupo'):
  z=y.loc[h.index].copy()
  z.index=h.idp;assert z.index.is_unique
  v[k]=z
 for a,b in [('AT8','MAP2'),('AT8','control'),('MAP2','control')]:
  if not full and b=='control':continue
  if a not in v or b not in v:continue
  s=cmp(v[a],v[b],b=='MAP2')
  if s is not None:out.append(s.assign(primero=a,segundo=b))
 return pd.concat(out,ignore_index=True)if out else None
def make(q,s):
 k,p=panels();genes=set(k)|set(g for ix in p.values()for g in ix.index)
 print({h:(len(ix),len(ix.index.intersection(s.columns)))for h,ix in p.items()},flush=True)
 x=s[s.columns.intersection(sorted(genes))]
 rows=[];qc=[]
 for (mode,cl),u in q.groupby(['modo','cl']):
  core=cl==9 and mode=='si'
  if cl!=9 and mode not in ['si','qc']:continue
  for cut in [5,10,50,100]if cl==9 else [5]:
   t=u[u.n.ge(cut)]
   if len(t)<6:continue
   for pc in [.5,.1,1.,2.] if cl==9 and cut==5 else [.5]:
    w=x.loc[t.index]
    y=np.log2(w+pc).sub(np.log2((t.lib+2*pc)/1e6),axis=0)
    z=markers(y);a=compare(t,z,cl in [9,10,-1,-2]and cut==5 and pc==.5)
    if a is None:continue
    kw=dict(cl=cl,modo=mode,corte=cut,pc=pc)
    a=a.assign(**kw)
    rows.append(a)
    if cut==5 and pc==.5:
     q0=t[['n','dep','ng','lib','mito','prob']].join(w[TRIO])
     for g,j in t.groupby('grupo'):
      f=q0.loc[j.index]
      for col in f:
       qc.append(dict(**kw,grupo=g,medida=col,total=f[col].sum(),n=len(f),mediana=f[col].median(),p10=f[col].quantile(.10),p90=f[col].quantile(.90),ceros=int((f[col]==0).sum())))
 save(qc,'r6_somas_muestra')
 d=pd.concat(rows,ignore_index=True)
 mask=d.cl.eq(9)&d.corte.eq(5)&d.pc.eq(.5)&d.modo.eq('si')&d.segundo.eq('MAP2')
 d['principal']=mask&d.senal.isin(TRIO+['cociente'])
 assert d.principal.sum()==4
 d.loc[d.principal,'holm4']=holm(d.loc[d.principal,'p'])
 d.loc[mask,'holm_panel']=holm(d.loc[mask,'p'])
 d['q_todas']=bh(d.p)
 save(d,'r6_somas')
 print(report(d[mask&d.senal.isin(TRIO+['cociente','media','externo','inicial','pre_sin','RPH3A_pre','VGF','NRXN3','SYTL2','SLC25A29'])],'senal n b li ls delta pos p holm4 omite_min omite_max',4),flush=True)
 print(report(d[d.cl.eq(9)&d.senal.eq('cociente')&d.pc.eq(.5)&d.corte.eq(5)],'primero segundo modo n m b delta p',4))
if __name__=='__main__':make(*use())
