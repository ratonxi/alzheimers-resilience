"""Lectura y control de las dos tareas. Se guardan en la salida pública solo estimaciones agregadas."""
from d73_local import readlocal,cohort,listed,withfile,C,D,F,R,VERS
import numpy as np,pandas as pd,sys,math,hashlib,itertools
from scipy import stats
DATA=['001187','000469']
REG=['hippocampus','amygdala']
def save(v,k):
 if not isinstance(v,pd.DataFrame):v=pd.DataFrame(v)
 assert not any(c in v for c in ('ses','per','who','trial','id','unit','spike_times','native_id','stimulus','area_unit')),v.columns
 t=R/('d73_'+k+'.tsv')
 tmp=t.with_suffix('.nuevo.tsv');v.to_csv(tmp,index=False,sep='\t',lineterminator='\n');tmp.replace(t)
def db(key):
 return pd.read_csv(R/('d73_'+key+'.tsv'),sep='\t',low_memory=False)
def ids(x):
 a=listed(x);who=cohort(a)
 for i in range(len(a)):
  yield i,who[i],readlocal(x,i)
def trains(q):
 tt=q['spike_times']
 assert np.isfinite(tt).all()
 stop=q['spike_times_index'].astype(int)
 assert np.all(np.diff(stop)>=0) and len(stop)==len(q['area'])and stop[-1]==len(tt)
 return np.split(tt,stop[:-1])
def areas(q):
 return np.array([a.rsplit('_',1)[0].lower()for a in q['area']])
def clocks(q):
 return {k:q['timestamps_'+j].astype(float)for k,j in zip('XABCDEFHPR',['FixationCross','Encoding1','Encoding2','Encoding3','Encoding1_end','Encoding2_end','Encoding3_end','Maintenance','Probe','Response'],strict=True)}
def cats(n,q):
 ans=np.stack([q[k].astype(int)for k in 'ABCP'],axis=1)
 return ans//100 if n=='001187'else ans
def valid(n,q,t=None):
 if t is None:t=clocks(q)
 l=q['loads'];p=cats(n,q)
 ok=np.isin(l,[1,2,3])&(t['A']>0)&(t['D']-t['A']>=.8)
 ok&=(l<2)|((t['B']>t['A'])&(t['E']-t['B']>=.8))
 ok&=(l<3)|((t['C']>t['B'])&(t['F']-t['C']>=.8))
 ok&=(t['P']>t['H'])&(t['H']>t['A'])
 ok&=(p[:,0]>0)&(p[:,3]>0)&((l<2)|(p[:,1]>0))&((l<3)|(p[:,2]>0))
 return ok
def eligible(n,q):
 t=clocks(q);g=cats(n,q);ok=valid(n,q,t)
 one=(q['loads']==1)&ok
 three=(q['loads']==3)&ok&(np.diff(np.sort(g[:,:3]),axis=1)>0).all(1)
 y=np.flatnonzero(one);k=np.flatnonzero(three)
 return t,g,y,k
def quality(v):
 t=np.sort(v)
 r=float(np.mean(np.diff(t)<.0015))if len(t)>1 else 0
 return dict(desorden=int(np.any(np.diff(v)<0)),salto=int(np.any(np.diff(v)<-1)),corta=r,depurar=int(r>.01 or np.any(np.diff(v)<0)))
def describe(n,i,h,q):
 t,g,y,k=eligible(n,q)
 l=q['loads'];ok=valid(n,q,t)
 st=trains(q);reg=areas(q)
 qc=pd.DataFrame([quality(v)for v in st])
 p=q['P'];pics=np.stack([q['A'],q['B'],q['C']],-1)
 validm=q['probe_in_out']==(pics==p[:,None]).any(1)
 validc=q['probe_in_out']==(g[:,:3]==g[:,3,None]).any(1)
 v=len(l)
 assert len(p)==len(g)==len(validm)
 x=dict(datos=n,ses=i,per=h,ensayos=v,unidades=len(st),disparos=len(q['spike_times']),uno=len(y),tres=len(k),dos=(l==2).sum(),
  formato_excluido=(~ok).sum(),sin_reloj=(t['R']<=t['P']).sum(),rt_corta=(t['R']-t['P']<.6).sum(),error_sonda=sum(~validm),
  error_clase=sum(~validc),desorden=qc.desorden.sum(),salto=qc.salto.sum(),rapida=(qc.corta>.01).sum(),depurar=qc.depurar.sum())
 z=np.asarray(q['clk']);tags=q['ttl']
 assert z.ndim==1 and tags.ndim==1
 x['eventos']=0;x['ttl_distinto']=0
 for token,val,mask in [('X',11,np.ones(v,bool)),('A',1,l>=1),('B',2,l>=2),('C',3,l==3),('P',7,l>=1),('R',8,l>=1),('H',6,l>=1)]:
  x['eventos']+=int(mask.sum());x['ttl_distinto']+=int((~np.isin(t[token][mask],z[tags==val])).sum())
 if n==DATA[0] and 'l_PicIDs'in q:
  lp=q['l_PicIDs'];was=np.isin(lp,pics);twice=np.isin(lp,p)
  old=q['l_new_old']==1
  same=(q['l_num_times_shown']==1+twice)
  conf=q['l_confidence'];okl=np.isin(conf,np.arange(1,7))
  x.update(diferida=len(lp),antiguas=sum(old),soporte_diferido=sum(old&was&same&okl),
    antigua_ausente=sum(old&~was),carga_diferente=sum(old&was&~same),confianza_anomala=sum(~okl),desacuerdo=sum(okl&((conf>=4)!=np.where(old,q['l_response_accuracy']==1,q['l_response_accuracy']==0))))
 for name in REG:x[name]=int((reg==name).sum());x[name+'_desorden']=int(qc.desorden[reg==name].sum())
 return x
def control():
 tab=[]
 for n in DATA:
  a=pd.DataFrame([describe(n,i,h,q)for i,h,q in ids(n)])
  t=dict(datos=n,version=VERS[n],personas=a.per.nunique(),sesiones=len(a))
  for col in a.columns.drop(['datos','ses','per']):t[col]=int(a[col].sum())
  for r in REG:t[r+'_personas']=a[a[r].gt(0)].per.nunique();t[r+'_sesiones']=len(a[a[r].gt(0)])
  tab.append(t)
  print(t,flush=True)
 save(tab,'calidad')
def ht(v,lo,hi):
 return np.searchsorted(v,hi)-np.searchsorted(v,lo)
def rate(sp,on,a,b):
 starts=on+a;ends=on+b
 return np.stack([ht(v,starts,ends)for v in sp],axis=1).astype(float)/(b-a)
def adjust(v):
 p=np.asarray(v,dtype=float);ok=np.isfinite(p)
 z=p.copy();u=p[ok];j=np.argsort(u)
 z[ok]=np.minimum(1,np.maximum.accumulate(u[j]*np.arange(len(u),0,-1))[np.argsort(j)])
 return z
def sign_p(a,seed=2731):
 # Exacto hasta 17 personas. En los demás casos 99.999 réplicas independientes.
 a=np.asarray(a,float);a=a[a!=0]
 n=len(a)
 if not n:return 1.
 t=abs(a.sum());lim=1.e-12*max(1.,t)
 if n<=17:
  y=np.array([0.])
  for x in a:y=np.concatenate([y-x,y+x])
  return float(np.mean(abs(y)>=t-lim))
 rng=np.random.default_rng(seed);nge=1
 for m in [9999]+[10000]*9:
  r=rng.integers(0,2,(m,n),dtype=np.int8)*2-1
  nge+=np.sum(abs(r@a)>=t-lim)
 return float(nge/1.e5)
def est(a,seed=2731,B=19999):
 a=np.array(a,dtype=float);a=a[np.isfinite(a)];n=len(a)
 out=dict(personas=n)
 if n<2:return out
 rng=np.random.default_rng(seed)
 lo,hi=np.quantile(a[rng.integers(0,n,(B,n),dtype=np.int32)].mean(1),[.025,.975])
 mm=(a.sum()-a)/(n-1)
 return dict(**out,media=a.mean(),li=lo,ls=hi,mediana=np.median(a),positivas=int((a>0).sum()),negativas=int((a<0).sum()),p=sign_p(a,seed),sin_una_min=min(mm),sin_una_max=max(mm))
if __name__=='__main__':control()

def exacttop(values,classes):
 """Return the unique empirical maximum by cross-multiplying integer spike counts.
    Values are rates over 600 ms. Denominators are the numbers of training trials."""
 counts=np.rint(values*.6).astype('int64')
 assert np.max(abs(counts-values*.6))<1.e-7
 size=np.array([(classes==j).sum() for j in range(1,6)],dtype='int64')
 assert (size>0).all()
 totals=np.stack([counts[classes==j].sum(0) for j in range(1,6)])
 multiple=math.lcm(*map(int,size))
 assert int(totals.max())*multiple < 2**60
 a=totals*(multiple//size)[:,None]
 return a==a.max(0)
