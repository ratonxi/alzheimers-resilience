from base import *
from suplementos import excel
from python_calamine import CalamineWorkbook
from itertools import combinations
from functools import lru_cache
import math
EGENES=['GRIA1','GRIA2','GRIA3','GRIA4']
IGENES=['GABRA1','GABRA3','GABRA5','GABRB1','GABRB2','GABRB3','GABRG2']
COMUNES=['SYP','SYN1','SNAP25','SV2A','STX1A','SYT1']
EV=EGENES[:3];IV=['GABRA1','GABRB2']
G=['CTRL','MCI','AD']
def mat(n,i=0,k='9925531'):
 p=F/next(x for x in excel(k) if 'MOESM'+str(n)+'_ESM.' in x)
 assert digest(p)==read(p.with_name(p.name+'.origen.tsv')).sha256.item()
 return CalamineWorkbook.from_path(str(p)).get_sheet_by_index(i).to_python()
def signals(q,log=True):
 u=q.copy()
 assert u[['i','e','rel']].gt(0).all().all()
 for k in ['i','e','rel']:u[k+'_log']=np.log(u[k])
 u['balance']=u.rel_log;u['separado']=u.e_log-u.i_log
 u['comun']=(u.e_log+u.i_log)*.5
 u['diferencia']=u.balance-u.separado
 return u
def patients():
 data=mat(1)
 d=pd.DataFrame(data[1:],columns=data[0]).set_index('Sample Code')
 assert d.index.is_unique and len(d)==29
 d['estadio']=d.Dx.map(dict(zip(G,range(3))))
 d['mujer']=d.Sex.map({'M':0,'F':1})
 d['edad']=d.Age
 d['test']=-pd.to_numeric(d.MMSE,errors='coerce')
 d['meses']=d['MMSE last visit (months) before death']
 d['braak']=d['Braak neurofibrillary tangle stage'].map(dict(zip(['I','II','III','IV','V','VI'],range(1,7))))
 d['cerad']=d['CERAD neuritic plaque score'].map(dict(zip(['None','A','B','C'],range(4))))
 assert d[['estadio','mujer','edad','braak','cerad']].notna().all().all()
 assert d.test.notna().sum()==28
 return d
def curves(d,literal=False):
 v=pd.DataFrame(mat(4)[3:]);ref=mat(4,1)
 result={};rows=[]
 for k,z,col,s in [('T',0,'Temporal Cortex',2),('H',10,'Hippocampus',9)]:
  u=v.iloc[:,z:z+9].apply(pd.to_numeric,errors='coerce')
  u.columns=['key','n_rmp','rmp','n_i','i','n_e','e','n_B','rel']
  if k=='H' and not literal:u=u.rename(columns={'i':'e','n_i':'n_e','e':'i','n_e':'n_i'})
  u=u.dropna(subset=['key'])
  assert u.notna().all().all()
  u.index='S'+u.key.astype(int).astype(str)
  assert u.index.is_unique and set(u.index)==set(d.index[d[col]=='Y'])
  u=d.loc[u.index].join(u,validate='1:1')
  assert (u.n_B<=u[['n_i','n_e']].min(axis=1)).all()
  result[k]=signals(u)
  for j,key in enumerate(['rmp','e','i','rel']):
   for l,grp in enumerate(G):
    a=u.loc[u.Dx.eq(grp),key]
    b=ref[s+j][l+1]
    rows.append(dict(region=k,grupo=grp,medida=key,n=len(a),observada=a.mean(),publicada=b,diferencia=a.mean()-b))
 return result,pd.DataFrame(rows)
def proteo(d):
 data=mat(6);z=pd.DataFrame(data[1:],columns=data[0]).set_index('Protein (gene name)').T
 assert set(z.index)==set(d.index) and z.columns.is_unique
 q=z.apply(pd.to_numeric,errors='coerce').dropna(how='all').copy()
 assert q.shape==(16,2902)
 q=q.where(q>0)
 g=d.loc[q.index].copy()
 assert q[EV+IV].notna().all().all()
 for lab,genes in [('E',EGENES),('I',IGENES),('EV',EV),('IV',IV)]:
  g['p'+lab]=np.log(q[genes].sum(axis=1,min_count=1))
 g['masa']=g.pE-g.pI
 g['masa5']=g.pEV-g.pIV
 g['media5']=np.log(q[EV]).mean(axis=1)-np.log(q[IV]).mean(axis=1)
 for balance in ['balance','separado']:
  for div in ['masa','masa5','media5']:
   g[balance+'_'+div]=g[balance]-g[div]
 return g,q
def datasets(literal=False):
 d=patients();r,audit=curves(d,literal)
 t,h=r['T'],r['H']
 ix=t.index.intersection(h.index)
 assert len(ix)==16
 b=t.loc[ix].copy()
 for v in ['balance','comun','separado','e_log','i_log','rmp','diferencia']:
  b[v]=t.loc[ix,v]-h.loc[ix,v]
 p,q=proteo(t)
 return d,t,h,b,p,q,audit
def parietal():
 m=mat(16,5,'8110554')
 a=pd.DataFrame(m[1:]);a.columns=['label','e','i','ampa','rel','con']
 a['Dx']=a.label.str.extract(r'^(AD|C|DS)\d+$',expand=False).replace('C','CTRL')
 a=a.dropna(subset=['Dx']).set_index('label')
 for k in ['e','i','ampa','rel','con']:a[k]=pd.to_numeric(a[k],errors='coerce')
 assert a.index.is_unique
 for k in ['e','i','ampa','rel']:a[k]=a[k].abs()
 a['estadio']=a.Dx.map({'CTRL':0,'AD':2,'DS':1})
 u=signals(a)
 u['AMPA']=np.log(u.ampa)
 u['AMPA_I']=u.AMPA-u.i_log
 return u
if __name__=='__main__':
 d,t,h,b,p,q,a=datasets()
 print('grupos por técnica',[(len(z),z.Dx.value_counts().to_dict()) for z in [t,h,b,p]])
 print('ambas y proteínas',len(b.index.intersection(p.index)))
 print(report(a[a.diferencia.abs()>1.e-4]))
 print(q[[x for x in COMUNES if x in q]].notna().sum().to_dict())
 print('2021',parietal().groupby('Dx')[['i','e','rel','AMPA']].count().to_dict())
