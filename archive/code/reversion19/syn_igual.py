from syn_cola import *
METHODS={'crudo':{},'CD56':{'CD56':50},'SNAP25':{'SNAP25':50},'dos':{'CD56':15,'SNAP25':15},
 'sin_SNAP':{'CD56':12,'Tau':4,'VGLUT':3,'GAD65':3},
 'con_SNAP':{'CD56':6,'SNAP25':6,'Tau':3,'VGLUT':3,'GAD65':3},
 'CD56_tau':{'CD56':20,'Tau':5}}
CAN_CH=['pTau','pSyn','Ab42','APOE','Tau','BIN1','GATM','Ab40']
RESULT_CH='CD47 SNAP25 GATM CD56 VAMP2 PARK7 SLC6A8 GAD65 VGLUT CASP3 BIN1 GAMT APOE Ab42 NT3 PRKN pSyn Tau'.split()
def levels(d,method):
 s=np.zeros(len(d['CD56']),np.int32)
 for k,b in METHODS[method].items():
  z=d[k]
  cut=np.unique(np.quantile(z,np.arange(1,b)/b))
  s=s*(len(cut)+1)+np.searchsorted(cut,z)
 return s
def weights(m,a,b,min_b=3):
 # keep eligible strata with reference data. compare to distribution of eligible high events.
 i=np.nonzero(a)[0];j=np.nonzero(b)[0]
 n=m.max()+1
 sa=np.bincount(m[i],minlength=n)
 sb=np.bincount(m[j],minlength=n)
 good=(sb>=min_b)&(sa>0)
 i=i[good[m[i]]];j=j[good[m[j]]]
 if not len(i) or not len(j):return None
 w=sa[m[j]]/sb[m[j]]
 assert abs(w.sum()-len(i))<1.e-6
 return i,j,w/len(i),good.sum()
def runselect(d,h,z,cc,mod,x,nom,a,b):
 out=[]
 idx=weights(h,a,b)
 if idx is None:return []
 i,j,w,ng=idx
 if len(i)<12 or len(j)<24:return []
 g=z[i].mean(0)-w@z[j]
 raw=cc[i].mean(0)-w@cc[j]
 v=1./(w@w)
 dis=max([abs(g[RESULT_CH.index(key)]) for key in METHODS[mod]] or [0.])
 info=dict(l=d.l,metodo=mod,tau=x,corte=nom,conserva=len(i)/np.sum(a),m1=len(i),m0=len(j),n0ef=v,estratos=ng,desbalance=dis)
 for key in (RESULT_CH+['CD47menosSNAP']):
  if key in METHODS[mod] or key==x:continue
  if key=='CD47menosSNAP':
   if 'SNAP25' in METHODS[mod]:continue
   coef=g[0]-g[1];r0=np.nan
  else:
   k=RESULT_CH.index(key);coef=g[k];r0=raw[k]
  out.append({**info,'y':key,'coef':coef,'intensidad':r0})
 return out
def one(d):
 v=syn(d)
 ch={k:v[:,NAMES.index(k)] for k in set(RESULT_CH+CAN_CH)}
 cc=np.column_stack([ch[k] for k in RESULT_CH]).astype(float)
 z=np.column_stack([standard(ch[k]) for k in RESULT_CH])
 strata={k:levels(ch,k) for k in METHODS}
 rows=[]
 for x in CAN_CH:
  a=ch[x]
  cuts=np.quantile(a,[.90,.98,.995]);p=a>0
  designs=[('p98',a>cuts[1],p&(a<=cuts[1]))]
  if x=='pTau':designs+=[('todo',a>cuts[1],a<=cuts[1]),('p90',a>cuts[1],(a>cuts[0])&(a<=cuts[1])),('p995',a>cuts[2],p&(a<=cuts[2])),('uno',a>1,p&(a<=1))]
  for nom,a1,b1 in designs:
   if not a1.any() or not b1.any():continue
   for mod,stt in strata.items():
    if x in METHODS[mod]:continue
    if x!='pTau' and mod not in ['crudo','CD56','dos','sin_SNAP','con_SNAP']:continue
    rows+=runselect(d,stt,z,cc,mod,x,nom,a1,b1)
 return pd.DataFrame(rows)
def main():
 t=metadata()
 f=t[t.lado.eq('pre')&t.grupo.ne('tecnico')&t.region.isin(['BA9','Hipp','DLCau'])].copy()
 f['orden']=np.select([f.grupo.eq('PHAD')&f.region.eq('Hipp'),f.region.eq('Hipp')],[0,1],default=2)
 for i,d in enumerate(f.sort_values('orden').itertuples(index=False)):
  dest=S/(d.md5+'.igual.parquet')
  if dest.exists():continue
  u=one(d);u.to_parquet(dest,index=False)
  if i%5==0:print(i+1,flush=True)
 print('Archivos',len(f))
if __name__=='__main__':main()
