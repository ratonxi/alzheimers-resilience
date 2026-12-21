from tau_global import *
from deep_lesion import get_complete,MEAS,GRIDS
# Freeze the candidate programs derived before examining these contrasts outside frontal cortex.
@lru_cache(None)
def panels():
 t=pd.read_parquet(C/'deep_doble.parquet').query("modelo=='app'")
 blocks={'liberacion':['RPH3A','SEPT5','DOC2B','STX1A'],
  'seis':['OLFM3','RPH3A','SEPT5','DOC2B','SHISA7','STX1A'],
  'flip':['TMEM30A','ATP8A1']}
 for k,g in t.groupby('modo'):
  for positive in [True,False]:
   rank=g.r_min if positive else np.minimum(-g.r_b,-g.r_r)
   ls=g.loc[rank.sort_values(ascending=False).index,'gen'].dropna()
   blocks[('alto_' if positive else 'bajo_')+k]=[j for j in ls.unique() if j!='NRN1'][:9]
 return blocks
@lru_cache(None)
def references():
 t=pd.read_parquet(C/'deep_doble.parquet').query("modelo=='app'")
 aliases={}
 for k in REFC:aliases.update(dict(zip(REFC[k],REF_ACC[k])))
 aliases.update({'NRN1':'Q9NPD7','SEPT5':'Q99719','DOC2B':'Q14184','KALRN':'O60229','ATP8A1':'Q9Y2Q0',
      'CORO1A':'P31146','CPE':'P16870','SLC4A10':'Q6U841','WWC1':'Q8IX03','CD47':'Q08722','GATM':'P50440',
      'ATG9A':'Q7Z3C6','PLD3':'Q8IV08','LAMP1':'P11279','ATP8A2':'Q9NTI2','GFAP':'P14136','SNCA':'P37840'})
 for g in set(sum(panels().values(),[]))-set(aliases):
  sub=t[t.gen.eq(g)].uniprot.str.split('-').str[0].unique()
  assert len(sub)==1,(g,sub)
  aliases[g]=sub[0]
 return aliases
def select_fields(x,genes,seq=None):
 if seq is None:seq=pd.Series(x.columns,index=x.columns)
 assert x.columns.is_unique
 if not isinstance(seq,pd.Series):seq=pd.Series(seq,index=x.columns)
 lab=genes.loc[x.columns].fillna('').str.upper().replace({'SEPTIN5':'SEPT5','CDC50A':'TMEM30A'})
 acc=seq.loc[x.columns].fillna('')
 can=acc.str.split('-').str[0]
 covered=x.notna().all(axis=0)
 out=pd.DataFrame(index=x.index);log=[]
 for g,u in references().items():
  pick=covered&(can.eq(u)|lab.eq(g))
  precise=pick&acc.eq(u)
  if precise.any():pick=precise
  ids=x.columns[pick]
  if not len(ids):continue
  out[g]=x[ids].mean(axis=1,skipna=False)
  log.append(dict(gen=g,candidatos=len(ids),seleccion=' '.join(acc.loc[ids]),referencia=u,exacta=int(precise.any())))
 return out,log
def composite(s):
 vals=[]
 for key,genes in (REFC|panels()).items():
  ok=[k for k in genes if k in s]
  usable=(len(ok)==len(genes) if key in REFC else len(ok)>=np.ceil(2*len(genes)/3))
  vals.append(dict(panel=key,n_total=len(genes),n_disponibles=len(ok),incluidos=','.join(ok),ausentes=','.join(k for k in genes if k not in s),completo=int(usable)))
  if usable:s[key]=s[ok].mean(axis=1,skipna=False)
 if 'flip' in s:
  s['razon_flip']=s.TMEM30A-s.ATP8A1
  if 'NRN1' in s:s['nr_flip']=s.NRN1-s.flip
 s=s.copy()
 if 'PRE' in s:
  for k in list(panels())+['NRN1','VGF','NPTX2','TMEM30A','ATP8A1','PLD3','ATG9A','RPH3A','STX1A','SEPT5','DOC2B']:
   if k in s:s['R_'+k]=s[k]-s.PRE
 return s,vals
def combine(d,x,genes):
 z,l=select_fields(x,genes)
 z,k=composite(z)
 for check in ['NRN1','PRE','R_PRE']:
  if check not in d or check not in z:continue
  assert abs(d[check]-z[check]).max()<1.e-6,check
 merged=pd.concat([d.drop(columns=d.columns.intersection(z.columns)),z],axis=1)
 return merged,l,k
def frames():
 deep,x,u=get_complete()
 for co,t in deep.groupby('estudio'):
  t=mix(t[t.dx.ne('Control')])
  y=x.loc[t.index].copy()
  y.columns=u.loc[y.columns].uniprot
  assert y.columns.is_unique
  z,l,k=combine(t,y,u.set_index('uniprot').gen)
  for nm,ac in [('A1iso','Q9Y2Q0-3'),('A1can','Q9Y2Q0'),('S5iso','G3XAH0')]:z[nm]=y[ac]
  yield 'Johnson',co,z,True,l,k
 for source,zone,d,x,genes,lot in sources():
  t=mix(d) if lot else d
  z,l,k=combine(t,x.loc[t.index],genes)
  yield source,zone,z,lot,l,k
def make():
 feat=[];pan=[];s=[]
 for src,k,z,l,labels,sets in frames():
  feat.extend([dict(fuente=src,area=k,**r) for r in labels]);pan.extend([dict(fuente=src,area=k,**r) for r in sets])
  print(src,k,len(z),[o['panel'] for o in sets if not o['completo']],flush=True)
  # Local reusable numeric arrays, strip keys; no public subject identifier required.
  keep=['A1iso','A1can','S5iso','libre','lote','edad','mujer','bcat','cerad','origen','cohorte','pmi','slot','dx','grupo','control_tag','cov','R_PRE','R_AMPA','APP17solo','APPdentro','tau354','Tx','ABx','tau_cor','ab_rel','tau_neg','Tc']+list(MEAS)+['app2','app3']
  take=list(dict.fromkeys([col for col in keep+list(references())+list(panels())+list(REFC)+['razon_flip','nr_flip']+list(z.filter(regex='^R_').columns) if col in z]))
  z[take].reset_index(drop=True).to_parquet(C/('circuitos_'+k+'.parquet'))
  s.append(dict(fuente=src,area=k,n=len(z),lote=int(l)))
 for v,k in [(feat,'asigna'),(pan,'grupos'),(s,'areas')]:save(v,'circuitos_'+k)
def cached():
 for r in tab('circuitos_areas').itertuples():
  d=pd.read_parquet(C/('circuitos_'+r.area+'.parquet'))
  assert len(d)==r.n
  yield r.fuente,r.area,d,r.lote==1
if __name__=='__main__':make()
