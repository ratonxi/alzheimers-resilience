from receptores import mat
from pruebas_edi import *
from functools import lru_cache
import re,itertools
N='Deplecionado';M='Medio';Aβ='ConAb';PH='Phosph';BI='BACEi'
tx={'Control':M,'media':M,'Media':M,'C':M,'Bace Inh.':BI,'BACEi':BI,'BI':BI,'phosph':PH,'P':PH,
 'Aβ negative':N,'Aβ -ve':N,'AB-':N,'Aβ positive':Aβ,'Aβ +ve':Aβ,'AB+':Aβ}
def sheet(j):
 t=mat(4,j,'12044016')
 h,case,condition={3:(5,'Case ID','Condition'),4:(3,'Case','Treatment'),9:(5,'Case ID','Condition'),12:(4,'CaseID','Treatment'),13:(3,'Case ID','Group'),14:(4,'Case','Treatment')}[j]
 w=pd.DataFrame(t[h+1:],columns=t[h]).rename(columns={case:'clave',condition:'trat'})
 w['trat']=w.trat.map(lambda k:tx[' '.join(k.split())])
 w['clave']=w.clave.map(lambda k:int(re.search(r'\d+',str(k))[0]))
 assert not w.isna().any().any()
 return w
def datos(method='mean',skip=-1):
 tables={}
 for j in [3,4,9,12,13,14]:
  v=sheet(j)
  ix=['clave','trat']
  if j in [3,9]:
   r=v.pivot(index=ix,columns='Gene',values='CT')
   r=-np.log(2)*r.drop(columns='GAPDH').sub(r.GAPDH,axis='index')
  if j in [4,13]:
   names={'PSD95_density':'PSD','SYP_density' if j==4 else 'SYO_density':'SYP'}
   if j==13:
    names.update(PSD95SYO_density='conjunta')
    assert not v.duplicated(ix+['Stack']).any()
    assert v.groupby(ix).size().value_counts().to_dict()=={2:14,3:1}
    if skip!=-1:
     v=v.loc[~((v.groupby(ix).clave.transform('size')==3)&(v.groupby(ix).cumcount()==skip))]
   r=np.log(getattr(v.groupby(ix)[list(names)],method)().rename(columns=names))
   r['balance']=r.PSD-r.SYP
   if j==13:
    r['conj_pre']=r.conjunta-r.SYP
    r['conj_post']=r.conjunta-r.PSD
    r['conj_ambas']=r.conjunta-r.PSD-r.SYP
  if j in [12,14]:
   r=np.log(v.set_index(ix).iloc[:,:-1].rename(columns={'Synaptophysin':'SYP','PSD95':'PSD'}).astype(float))
   r['balance']=r.PSD-r.SYP
  assert r.index.is_unique and np.isfinite(r).all().all()
  tables[j]=r
 assert set(tables[13].index)==set(tables[14].index)
 tables[15]=tables[13][['SYP','PSD','balance']]-tables[14][['SYP','PSD','balance']]
 return tables
def estimar1(v):
 vals=v.dropna().to_numpy(float)
 n=len(vals);se=np.std(vals,ddof=1)*np.sqrt(n)/(n-1)
 b=vals.mean();bw=se*stats.t.ppf(.975,n-1)
 patterns=np.arange(2**(n-1))[:,None];sgn=1-2*((patterns>>np.arange(n))&1)
 pe=(np.abs(sgn@vals)>=abs(vals.sum())-1.e-10).mean()
 loo=(vals.sum()-vals)/(n-1)
 return dict(n=n,b=b,se=se,li=b-bw,ls=b+bw,p=2*stats.t.sf(abs(b)/se,n-1),p_perm=pe,
   positivos=int((vals>0).sum()),omitir_min=loo.min(),omitir_max=loo.max(),mismo_signo=int((loo*b>0).sum()))
def comparar_todos():
 grupos=[];rows=[];audit=[]
 for method,skip in [('mean',-1),('median',-1),('mean',0),('mean',1),('mean',2)]:
  tables=datos(method,skip)
  if skip==-1 and method=='mean':
   for i,j in itertools.combinations([3,4,9,12,13,14],2):
    ix=tables[i].index.get_level_values(0).unique()
    iy=tables[j].index.get_level_values(0).unique()
    audit.append(dict(hoja1=i,hoja2=j,n1=len(ix),n2=len(iy),comunes=len(ix.intersection(iy))))
  for j,d in tables.items():
   if (method!='mean' or skip!=-1) and j not in [4,13,15]:continue
   if skip!=-1 and j==4:continue
   conds=[(Aβ,N),(Aβ,M),(N,M)] if j in (9,13,14,15) else [(BI,M),(PH,M),(PH,BI)]
   if method=='mean' and skip==-1:
    for tr,v in d.groupby(level='trat'):
     for y in d:
      grupos.append(dict(hoja=j,condicion=tr,y=y,n=len(v),media_log=v[y].mean(),mediana_log=v[y].median()))
   for test,ref in conds:
    dif=d.xs(test,level='trat')-d.xs(ref,level='trat')
    for y in dif.columns:
     rr=estimar1(dif[y])
     rows.append(dict(hoja=j,resumen=method,omision=skip,comparacion=test+'-'+ref,y=y,**rr,**scale(rr)))
 t=pd.DataFrame(rows)
 save(grupos,'vivo_grupos');save(audit,'vivo_cobertura');save(t,'vivo_completo')
 sub=t[(t.resumen=='mean')&(t.omision==-1)&(t.comparacion==Aβ+'-'+N)]
 u=sub[(sub.hoja.eq(15)&sub.y.isin(['PSD','SYP']))|(sub.hoja.eq(13)&sub.y.eq('conjunta'))].copy()
 assert len(u)==3
 u['holm_perm']=holm(u.p_perm);u['holm']=holm(u.p)
 save(u,'vivo_principal')
 print(report(sub[sub.hoja.isin([13,15])|((sub.hoja==14)&(sub.y.isin(['PSD','SYP'])))],'hoja y n cambio cambio_li cambio_ls p p_perm positivos',3))
if __name__=='__main__':comparar_todos()
