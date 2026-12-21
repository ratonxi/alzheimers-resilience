"""Solo para las coincidencias exactas señaladas en el aviso de corrección de SEA-AD."""
from comun import *
from control_metadatos import extraer
from functools import lru_cache
@lru_cache(maxsize=1)
def dictionary():
 rows=extraer()
 assert len(rows)==len(set(t[0] for t in rows))==42
 return pd.DataFrame(rows,columns='clave accion nuevo previo sexo sexo_ant area area_ant'.split()).set_index('clave')
def revision(a,modo='excluir'):
 ref=dictionary()
 j=a.lib.isin(ref.index)
 n=a[j]
 x=n.lib.map(ref.nuevo)
 u=n.id.map(P['Donor ID'])
 wrong=u.ne(x)
 assert n.region.eq(n.lib.map(ref.area)).all() and (u[wrong]==n.lib[wrong].map(ref.previo)).all()
 assert n.region[wrong].eq('V1C').all() and n.method[wrong].eq('10xATAC_v1.1').all()
 assert wrong.sum()==1152 and n.lib[wrong].nunique()==7
 assert (~wrong).sum()==397 and n.region[~wrong].eq('MTG').all()
 ix=wrong.index[wrong]
 if modo=='origen':return a
 if modo=='excluir':return a.drop(index=ix)
 if modo=='reasignar':
  b=a.copy()
  target=x.loc[ix].map(pd.Series(P.index,index=P['Donor ID']))
  assert target.notna().all()
  assert (target.map(P.mujer).map({0:'M',1:'F'})==n.lib.loc[ix].map(ref.sexo)).all()
  b.loc[ix,'id']=target
  return b
 raise ValueError(modo)
def grupos(modo):
 from diez import neuro
 a=revision(pd.read_parquet(DATA/'diez_cromatina.parquet'),modo)
 q=a.groupby(['region','method','id']).agg(n=('SST','size'),atac=('SST','mean'),prom=('SST_prom','mean'),anyS=('SST_raw','mean'),logP=('lg_peaks','median')).reset_index()
 q=q.merge(neuro(),how='left',on=['region','id'],validate='m:1')
 q['logT']=np.log(.01+q.tau)
 return q
def suffix(mode):return {'excluir':'','reasignar':'_aviso','origen':'_previo'}[mode]
