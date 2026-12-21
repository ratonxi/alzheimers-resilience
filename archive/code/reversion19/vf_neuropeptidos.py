"""Cruce independiente de tablas de mensajeros de referencia y expresión en 5xFAD."""
from pathlib import Path
import numpy as np,pandas as pd, io,zipfile,hashlib
from scipy import stats
from xml.etree import ElementTree as ET
from vf_hip_clase import smith
from python_calamine import CalamineWorkbook
BOOK_V='PMC7414858__41467_2020_17405_MOESM9_ESM.xlsx'
S_CA1='PMC9120848__Data_Sheet_1.ZIP'
S_EL='PMC6881117.1.xml'
NPP='(cognate GPCR) NPP'
def tbl(folder):
 v=CalamineWorkbook.from_path(str(folder/BOOK_V))
 tab={}
 for i,(tag,orientation)in enumerate([('local',-1),('germinal',1)],1):
  a=v.get_sheet_by_index(i).to_python()
  assert a[7]==['geneName','logFC','FDR (BH)']
  d=pd.DataFrame(a[8:],columns=['gen','logFC','FDR'])
  assert d.FDR.between(0.,1.).all()and d.FDR.is_monotonic_increasing and np.isfinite(d.logFC).all()
  d['simbolo']=d.gen.str.upper()
  t=d[d.simbolo.notna() & d.simbolo.ne('') & ~d.simbolo.duplicated(keep=False)].set_index('simbolo').copy()
  t['efecto']=t.logFC*orientation
  assert t.at['VGF','logFC']<0
  tab[tag]=t
 return tab
def materials(folder):
 with zipfile.ZipFile(folder/S_CA1)as z:
  d=pd.read_csv(io.BytesIO(z.read('Supp_mats/Products/Comm258_CA1_cpms_by_class.csv')),low_memory=False)
 assert d.shape==(3305,288)and d.cluster_label.nunique()==42
 genes={}
 for k in d.columns[10:]:
  if d[k].nunique()==1:
   assert d[k].iloc[0]==0.
   group=k
  else:genes[k]=group
 assert len(genes)==258 and not pd.Index(genes).str.upper().duplicated().any()
 z=d.loc[:,list(genes)]
 assert z.ge(0).all().all()and np.isfinite(z).all().all()
 a=pd.DataFrame(dict(familia=genes))
 i=d.class_label=='GABAergic'
 assert i.sum()==1807
 for typ,g in [('cpm',z),('det',z.gt(0.).astype(float))]:
  for key,sel in [('I',i),('E',~i)]:
   t=g[sel]
   s=g[sel].groupby(d.subclass_label[sel]).mean()
   r=g[sel].groupby(d.cluster_label[sel]).mean()
   a[typ+'_'+key+'cel']=t.mean()
   a[typ+'_'+key+'tipo']=r.mean()
   a[typ+'_'+key+'sub']=s.mean()
   if key=='I':a[typ+'_Imax']=s.max()
   if typ=='cpm':
    for k in s.index:a['ref_'+k]=s.loc[k]
  pc=(1 if typ=='cpm' else .001)
  a[typ+'_esp']=np.log2((pc+a[typ+'_Isub'])/(pc+a[typ+'_Esub']))
 a.index=a.index.str.upper()
 a.index.name='gen'
 return a
def external(folder):
 t=ET.parse(folder/S_EL);lis=[]
 for n in ['table1','table2']:
  a=next(x for x in t.iter('table-wrap')if x.get('id')==n)
  rows=list(a.iter('tr'))[1:]
  vals=[''.join(list(x)[0].itertext()).upper()for x in rows]
  lis.append(vals)
 assert len(lis[0])==18 and len(lis[1])==29
 w={}
 for k,sub,tag in [(3,lis[0],'NPP'),(5,lis[1],'GPCR')]:
  s=smith(folder,k)
  assert len(s)==(94 if k==3 else 84) and s.index.is_unique
  s=s.rename(columns={'pFPKM':'pico'})[['pico']]
  s['corta']=s.index.isin(sub)
  s['grupo']=tag
  assert s.corta.sum()==len(sub)
  w[tag]=s
 return pd.concat(w.values())
def ranks(y):return stats.rankdata(y,axis=0)
def r0(x,y):
 a=x-x.mean(axis=0);b=y-y.mean(axis=0)
 den=np.linalg.norm(a,axis=0)*np.linalg.norm(b,axis=0)
 return np.sum(a*b,axis=0)/den if np.min(den)>1e-14 else np.nan
def summary(v,u):
 q=pd.concat([v,u],axis=1).dropna()
 if len(q)<5 or len(q.iloc[:,0].unique())<4:return None
 x=q.iloc[:,0].to_numpy(dtype=float);y=q.iloc[:,1].to_numpy(dtype=float)
 ord=np.argsort(-x,kind='stable')
 x=x[ord];y=y[ord]
 n=len(x);rho,p=stats.spearmanr(x,y)
 ind=np.arange(n)
 rm=np.array([r0(ranks(x[ind!=j]),ranks(y[ind!=j]))for j in ind])
 k=min(6,n//2)
 return dict(n=n,rho=rho,p_genes=p,r=r0(x,y),low=rm.min(),high=rm.max(),media=y.mean(),ndown=(y<0).sum(),mayores=k,top=y[:k].mean(),resto=y[k:].mean(),neg_top=(y[:k]<0).sum(),comienzo=' '.join(q.index[ord[:k]]))
def holm(p):
 x=np.array(p,float);assert np.isfinite(x).all()
 i=np.argsort(x)
 return np.minimum(1,np.maximum.accumulate(x[i]*np.arange(len(x),0,-1))[np.argsort(i)])
def estimate(src):
 a=materials(src)
 b=external(src)
 m=tbl(src)
 d=a.join(b,how='outer')
 for k,w in m.items():
  for f in ['logFC','efecto','FDR']:d[k+'_'+f]=w[f]
 out=[];en=[]
 for tag,t in m.items():
  for panel,keys in [('CA1',a.index),('corteza',b.index)]:
   r=d.loc[keys]
   rows=[]
   if panel=='CA1':
    for label,q in r.groupby('familia'):
     rows.append((label,q))
    rows.extend([('canales_y_receptores',r[r.familia!=NPP]),('los258',r)])
   else:
    for label,q in r.groupby('grupo'):
     rows.extend([(label+'_corta',q[q.corta]),(label+'_amplia',q)])
   for fam,q in rows:
    sub=t.reindex(q.index).dropna(subset=['efecto'])
    n=len(sub);low=sub.efecto.lt(0)
    for direction,which in [('bajan',t.efecto.lt(0)),('suben',t.efecto.gt(0))]:
     flags=which&t.FDR.lt(.05);ok=flags.reindex(sub.index)
     n1=ok.sum();n2=flags.sum()-n1
     odds,p=stats.fisher_exact([[n1,n-n1],[n2,len(t)-n-n2]],alternative='greater')
     en.append(dict(modelo=tag,fuente=panel,familia=fam,direccion=direction,genes=len(q),con_dato=n,media=sub.efecto.mean(),negativos=sum(low),n_sig=n1,n_fondo=n2,universo=len(t),p_genes=p,lista=' '.join(sorted(ok.index[ok]))))
    for col in (['cpm_Isub','cpm_Icel','cpm_Itipo','cpm_Imax','cpm_esp','cpm_Esub','det_Isub','det_Icel','det_Itipo','det_Imax','det_esp','det_Esub']if panel=='CA1'else['pico']):
     a0=summary(q[col],q[tag+'_efecto'])
     if a0:out.append(dict(modelo=tag,fuente=panel,familia=fam,medicion=col,**a0))
 u=pd.DataFrame(out);e=pd.DataFrame(en)
 for w in [u,e]:w['holm_total']=holm(w.p_genes)
 u['holm_panel']=u.groupby(['modelo','fuente','medicion']).p_genes.transform(holm)
 e['holm_panel']=e.groupby(['modelo','fuente']).p_genes.transform(holm)
 return d,u,e
def save0(t,root,name):
 k=root/('vf_'+name+'.tsv')
 t.to_csv(k,index=False,sep='\t',float_format='%.12g',lineterminator='\n')
def base_run(src,folder):
 d,u,e=estimate(src)
 save0(d.rename_axis('simbolo').reset_index(),folder,'ca1')
 save0(u,folder,'ca1_corr')
 save0(e,folder,'ca1_enriquece')
 return d,u,e
if __name__=='__main__':
 from origenes import R,F
 d,u,e=base_run(F,R)
 print(d.loc[d.familia==NPP].sort_values('cpm_Isub',ascending=False)[['cpm_Isub','cpm_Esub','pico','local_efecto','local_FDR','germinal_efecto']].round(4).to_string())
 print(u[(u.familia.isin([NPP,'canales_y_receptores','NPP_corta','NPP_amplia'])) & u.medicion.isin(['cpm_Isub','det_Isub','cpm_esp','pico'])].round(4).iloc[:,:12].to_string(index=False))
