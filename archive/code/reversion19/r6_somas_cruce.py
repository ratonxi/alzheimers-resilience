from r6_somas_4757 import data as getchip,normal,paired
from r6_somas_226901 import files as getlcm,scales,take
from r6_somas import *
from functools import lru_cache
from scipy.special import comb
from scipy.stats import binom
from itertools import product
from r6_somas_repite import aug
ALLNR=['NRXN1','NRXN2','NRXN3']
LOCI=['BA9','EC','STG']
def build129():
 q,x=use()
 for mode in ['si','qc']:
  for cl in [9,10,11,12,-2,-1]:
   u=q[(q.modo==mode)&(q.cl==cl)&q.n.ge(5)]
   if len(u[u.grupo!='control'])<16:continue
   def one(k):
    s=u[u.grupo==k];y=x.loc[s.index].copy()
    y.index=s.idp
    return y.sort_index(),s.set_index('idp').lib.sort_index()
   a,la=one('AT8');b,lb=one('MAP2')
   assert a.index.equals(b.index)and len(a)==8
   t=np.log2((a+.5)/(b+.5)).sub(np.log2((la+1)/(lb+1)),axis=0)
   yield mode+'_'+str(cl),t,info(a,b)
def info(a,b):
 return pd.DataFrame(dict(med=np.minimum(a.median(),b.median()),frac=np.minimum((a>0).mean(),(b>0).mean()),abund=np.log2(.5+(a.mean()+b.mean())/2)))
def arrays():
 x,g=getchip()
 ok=g.unico
 b=x[ok].groupby(g.loc[ok,'gen']).median()
 a,c=paired(b)
 uq=info(a,c);uq['global']=b.median(axis=1)
 for mode in ['cuantil','log','centro','rango']:
  a,c=paired(normal(np.log2(x),mode)[ok].groupby(g.loc[ok,'gen']).median())
  yield mode,a-c,uq
def timecc():
 x,u,y,g=getlcm()
 q=info(take(u,y,'tangle'),take(u,y,'far'))
 for key,z in scales(x,u,y).items():
  a=take(u,z,'tangle');b=take(u,z,'far')
  assert a.index.equals(b.index)and len(a)==10
  yield key,a-b,q
def cache():
 f=NUEVO/'cruce';f.mkdir(exist_ok=True)
 for site,reader in zip(LOCI,[build129,arrays,timecc]):
  for tag,z,u in reader():
   assert z.columns.equals(u.index)and z.columns.is_unique
   assert not z.isna().any().any()
   path=f/(site+'_'+tag+'.npz')
   np.savez(path,cols=z.columns.to_numpy(str),x=z.to_numpy(),labs=np.array(u.columns,dtype=str),v=u.to_numpy())
   print(site,tag,z.shape,flush=True)
@lru_cache(60)
def get(site,key):
 with np.load(NUEVO/'cruce'/(site+'_'+key+'.npz'))as f:
  x=pd.DataFrame(f['x'],columns=f['cols']);u=pd.DataFrame(f['v'],index=f['cols'],columns=f['labs'])
  return x,u
def nrc(a):
 val=a[ALLNR].copy()
 val['NRXN3_otras']=a.NRXN3-.5*(a.NRXN1+a.NRXN2)
 for g in ALLNR[:-1]:val['NRXN3_'+g]=a.NRXN3-a[g]
 return val
def calc(d):
 x=d.to_numpy();n=len(d)
 t=x.mean(axis=0);se=x.std(axis=0,ddof=1)/np.sqrt(n)
 rem=(x.sum(axis=0)-x)/(n-1)
 pm=signo(n)/n
 pos=(x>1.e-10).sum(axis=0);neg=(x< -1.e-10).sum(axis=0)
 up=[];dn=[];pabs=[]
 for j in range(0,x.shape[1],400):
  i=slice(j,j+400)
  delta=pm@x[:,i]
  up.extend((delta>=t[i]-1.e-10).mean(axis=0))
  dn.extend((delta<=t[i]+1.e-10).mean(axis=0))
  pabs.extend((abs(delta)>=abs(t[i])-1.e-10).mean(axis=0))
 return pd.DataFrame(dict(b=t,n=n,se=se,li=t-stats.t.ppf(.975,n-1)*se,ls=t+stats.t.ppf(.975,n-1)*se,
  p_p=up,p_n=dn,p=pabs,fpos=pos,fneg=neg,delta=100*np.expm1(t*np.log(2)),omite_min=rem.min(axis=0),omite_max=rem.max(axis=0)),index=d.columns)
CORE=('si_9','cuantil','mediana')
def joint(keys=CORE,med=3,chip=10):
 mats=[];qs=[]
 for j,site in enumerate(LOCI):
  d,u=get(site,keys[j])
  good=(u['global']>=chip)if site=='EC'else (u.med>=med)&(u.frac>=.6)
  idx=u.index[good];mats.append(d);qs.append(u)
  keep=idx if j==0 else keep.intersection(idx)
 return [w[keep]for w in mats],pd.concat([q.loc[keep].add_prefix(site+'_')for q,site in zip(qs,LOCI)],axis=1)
def evaluate(m):
 a=pd.concat([calc(w).add_prefix(site+'_')for w,site in zip(m,LOCI)],axis=1)
 a['patron']=a[[s+'_b'for s in LOCI]].apply(lambda r:''.join('+'if v>0 else '-' if v<0 else '0'for v in r),axis=1)
 a['n_igual']=0;a['peor_fr']=1.;a['max_p']=0.;a['p_global_fijo']=1.;a['minimo_mag']=np.inf
 for site in LOCI:
  w=a[site+'_b']>0
  b=np.where(w,a[site+'_fpos'],a[site+'_fneg'])
  f=b/a[site+'_n']
  a['n_igual']+=b;a['peor_fr']=np.minimum(a.peor_fr,f)
  p0=np.where(w,a[site+'_p_p'],a[site+'_p_n'])
  a['max_p']=np.maximum(a.max_p,p0)
  a['minimo_mag']=np.minimum(a.minimo_mag,np.abs(a[site+'_b']))
 a['p_conj']=np.minimum(1.,a.max_p*8.)
 # Bajo nulidad completa y signos aleatorios de los contrastes por persona, p individual superuniforme en su malla.
 a['p_global_fijo']=np.floor(a.max_p*256+1e-8)/256*(np.floor(a.max_p*1024+1e-8)/1024)**2
 a['p_global_bonf']=np.minimum(1.,a.p_global_fijo*8.*len(a))
 a['p_conj_holm']=holm(a.p_conj)
 a['q_conj']=bh(a.p_conj)
 a['rango']=a.max_p.rank(method='min').astype(int)
 a['rango_fr']=a.peor_fr.rank(method='min',ascending=False).astype(int)
 return a
def run():
 v,info0=joint()
 y=evaluate(v).join(info0).reset_index(names='gen')
 print(y.shape,flush=True)
 print(report(y.nsmallest(10,'max_p'),'gen patron n_igual peor_fr max_p p_global_bonf p_conj',5),flush=True)
 print(report(y[y.gen.eq('NRXN3')],'gen patron n_igual peor_fr max_p p_global_bonf p_conj rango rango_fr',7),flush=True)
 save(y,'r6_somas_cruce')
 nr=[];sum0=[]
 for s in LOCI:
  for path in sorted((NUEVO/'cruce').glob(s+'_*.npz')):
   k=path.stem[len(s)+1:]
   d,_=get(s,k)
   t=calc(nrc(d)).reset_index(names='senal')
   if k=='rango':t['delta']=np.nan
   nr.append(t.assign(serie=s,modo=k))
 f=pd.concat(nr,ignore_index=True);f['holm']=holm(f.p)
 f['principal']=(f.serie.map(dict(zip(LOCI,CORE)))==f.modo)
 save(f,'r6_somas_cruce_nrxn')
 print(report(f[f.principal&f.senal.isin(['NRXN3','NRXN3_otras'])],'senal serie fpos fneg b delta p',6))
 for keys in sorted(set([CORE]+[(mode,CORE[1],CORE[2])for mode in ['qc_9','qc_-2','si_-2','qc_-1','qc_10','qc_11','qc_12']]+[(CORE[0],mode,CORE[2])for mode in ['log','centro','rango']]+[(CORE[0],CORE[1],mode)for mode in ['cpm','cuantil','neuronas','pre']])):
  for med,chip in [(3,10)]+([(1,0),(5,30),(10,100)]if keys==CORE else []):
   try:m,_=joint(keys,med,chip)
   except FileNotFoundError:continue
   a=evaluate(m)
   for pat,z in a.groupby('patron'):
    r=z.loc['NRXN3']if 'NRXN3'in z.index else None
    sum0.append(dict(BA9=keys[0],EC=keys[1],STG=keys[2],med=med,chip=chip,grupo=pat,genes=len(a),n=len(z),
     al_menos_80=z.peor_fr.ge(.8).sum(),al_menos_90=z.peor_fr.ge(.9).sum(),max05=z.max_p.le(.05).sum(),max01=z.max_p.le(.01).sum(),global_bonf=z.p_global_bonf.le(.05).sum(),
     NRXN3=int(r is not None),rango_nr=r.rango if r is not None else np.nan,igual_nr=(a.max_p==r.max_p).sum()if r is not None else np.nan,peor_nr=r.max_p if r is not None else np.nan))
 out=pd.DataFrame(sum0);save(out,'r6_somas_cruce_familias')
 print(report(out[out.NRXN3.eq(1)],'BA9 EC STG med chip grupo genes n al_menos_80 max01 global_bonf rango_nr igual_nr peor_nr',5))
if __name__=='__main__':
 if 'usar' not in sys.argv:cache()
 run()
