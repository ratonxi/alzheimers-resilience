"""Señal relativa de proteoformas humanas en el giro angular. No exporta filas individuales."""
from pathlib import Path
import numpy as np,pandas as pd,hashlib,itertools
from scipy import stats
from python_calamine import CalamineWorkbook
from vf_comun import holm,save0,bh
Q15='js2c00341_si_015.xlsx'
Q12='js2c00341_si_012.xlsx'
Q3='js2c00341_si_003.xlsx'
Q4='PMC10966065__41598_2024_57104_MOESM4_ESM.csv'
Q5='PMC10966065__41598_2024_57104_MOESM5_ESM.csv'
p5='SST CCK TAC1 CRH NPY'.split()
p4='SST CCK CRH NPY'.split()
cg='SCG2 SCG3'.split()
gr='CHGA CHGB SCG2 SCG3'.split()
pre='SYP SYN1 SYN2 SYT1 SNAP25 STXBP1'.split()
struct=['MAP2','NEFL']
class_names=['Resilient','Dementia','Control','Frail']
def ze(x):
 return (x-x.mean(axis=0))/x.std(axis=0,ddof=0)
def loadq(src):
 def find(f):
  for p in src:
   if (p/f).exists():return p/f
  raise FileNotFoundError(f)
 tab=CalamineWorkbook.from_path(str(find(Q15))).get_sheet_by_index(1).to_python()
 assert len(tab)==4278
 t=pd.DataFrame(tab)
 samples=t.columns[t.iloc[0].ne('')]
 assert len(samples)==102 and t.loc[1,samples].nunique()==len(samples)
 m=t.loc[[3,4,5,6,7,8,9],samples].T.reset_index(drop=True)
 m.columns=['clase','lesion','declive','sexo','edad','lote','canal0']
 m['canal']=m.canal0.str.split('_').str[-1]
 assert m.canal.nunique()==17 and m.lote.nunique()==6 and m.canal0.is_unique
 m['edad']=m.edad.astype(float)
 m['mujer']=m.sexo.eq('f').astype(float)
 m['alta']=m.clase.isin(class_names[:2]).astype(float);m['sana']=m.clase.isin(['Resilient','Control']).astype(float)
 assert m.alta.eq(m.lesion.eq('Positive')).all() and m.alta.sum()==50
 m['inter']=m.sana*m.alta
 x=t.loc[10:,samples].T.astype(float).reset_index(drop=True);x.columns=np.arange(x.shape[1])
 f=t.loc[10:,[0,1,2,4,5,7,8,26]].copy().reset_index(drop=True)
 f.columns=['codigo','acc','nombre','mod','secuencia','psm','tabla','check']
 assert f.codigo.eq(f.check).all()and f.codigo.is_unique and f.secuencia.is_unique and np.isfinite(x).all().all()
 f['gen']=f.nombre.str.removeprefix('GN_')
 f['unica']=f.nombre.str.fullmatch(r'GN_[A-Za-z0-9.-]+')
 f['aa']=f.secuencia.str.len()
 a=pd.read_csv(find(Q4));b=pd.read_csv(find(Q5))
 assert a.FullPeptide.nunique()==3696 and set(a.FullPeptide)==set(b.FullPeptide)and len(a)==6*3696 and len(b)==2*3696
 tags=b.drop_duplicates('FullPeptide').set_index('FullPeptide').FullPeptideID
 f['publicada']=f.codigo.isin(tags.index)
 f['id_pub']=f.codigo.map(tags)
 f['etiqueta']=f.codigo.map(lambda v:hashlib.sha256(v.encode()).hexdigest()[:14])
 assert f.publicada.sum()==3696 and f.etiqueta.is_unique
 assert f.loc[f.gen.eq('SST'),'aa'].tolist()==[14,12]
 assert f.loc[f.gen.eq('SST')&f.aa.eq(14),'id_pub'].item()=='SST_AGCK_14'
 # El contraste aritmético sin ajuste es una comprobación de sentido del diseño, no el modelo publicado.
 raw=x[m.clase.eq('Dementia')].mean(axis=0)-x[m.clase.eq('Resilient')].mean(axis=0)
 assert raw.corr(f.tabla.astype(float))>.8
 return m,x,f,a,b
def prep(x,f,scale):
 if scale=='z_mediana' or scale=='z_media':x=ze(x)
 mask=f.unica&(f.publicada if scale!='todos' else True)
 groups=f.loc[mask,'gen']
 u=x.loc[:,mask].T.groupby(groups)
 y=u.median()if 'mediana'in scale else u.mean()
 if scale=='z_mediana':y=ze(y.T).T
 return y.T,groups.value_counts()
def indexmean(y,lst):
 v=y.columns.intersection(lst);assert len(v)>0
 return y[v].mean(axis=1)
def build(x,f,scale,external,ref):
 y,counts=prep(x,f,scale)
 ix=f.index[f.gen.eq('SST')]
 a=x[ix].copy()
 if scale.startswith('z'):a=ze(a)
 g=y[p5+['VGF','CHGA','CHGB','SCG2','SCG3','PCSK1','PCSK2']].copy()
 g['SST14']=a.iloc[:,0];g['SST12']=a.iloc[:,1]
 g['SST14_12']=g.SST14-g.SST12
 g['promedio_SST']=(g.SST14+g.SST12)/2
 for name,genes in [('cinco',p5),('cuatro',p4),('graninas',gr),('SCG',cg),('PRE',pre),('estructura',struct),('CA1',ref['CA1']),('R6',ref['R6']),('CA1V',ref['CA1']+['VGF']),('enzimas',['PCSK1','PCSK2'])]:
  g[name]=indexmean(y,genes)
 g['VGF_SCG']=g.VGF-g.SCG
 g['VGF_otros']=g.VGF-g.cinco
 g['SST14_otros']=g.SST14-indexmean(y,p5[1:])
 g['SST14_SCG']=g.SST14-g.SCG
 g['TAC1_otros']=g.TAC1-indexmean(y,[k for k in p5 if k!='TAC1'])
 g['SST_TAC1_resto']=.5*(g.SST14+g.TAC1)-indexmean(y,['CRH','NPY','CCK'])
 g['VGF_SST_TAC1_resto']=(g.VGF+g.SST14+g.TAC1)/3.-indexmean(y,['CRH','NPY','CCK'])
 g['SST14_PRE']=g.SST14-g.PRE
 g['cinco_PRE']=g.cinco-g.PRE
 g['cinco_SCG']=g.cinco-g.SCG
 g['VGF_PRE']=g.VGF-g.PRE
 g['SST14_VGF']=g.SST14-g.VGF
 for k in ['VGF_local','VGF_germinal','NRN1','placa']:
  v=external[k].reindex(y.columns).dropna()
  v=v[~v.index.isin(set(ref['fuera'])|set(p5+gr+pre+struct+['VGF']))]
  assert len(v)>30,(k,len(v))
  v=v.clip(*v.quantile([.01,.99]));v-=v.mean()
  v/=v.loc[v>0].sum()
  g['firma_'+k]=y[v.index]@v
 assert np.isfinite(g).all().all()
 return g,y,counts
def selection(m,term):
 if term=='alta':return m.alta.eq(1.)
 if term=='baja':return m.alta.eq(0.)
 if term=='interaccion' or term=='conjunta':return m.alta.notna()
 raise ValueError(term)
def design(m,term,cov='base',q=None,mask=None):
 z=m.loc[selection(m,term)if mask is None else mask]
 ns=['edad','mujer']if cov!='sin' else[]
 if term=='interaccion':ns=ns+['sana','alta']
 elif term=='conjunta':ns=ns+['alta']
 a=z[ns].copy()
 if cov!='sin':a=pd.concat([a,pd.get_dummies(z.lote,dtype=float,drop_first=True)],axis=1)
 if cov=='canal':a=pd.concat([a,pd.get_dummies(z.canal,dtype=float,drop_first=True)],axis=1)
 if cov in ['controles','global','estructura','longitud','calidad','otros','completo','procesado','sinapsis']:
  adj={'global':['mediana'],'controles':['PRE','estructura','graninas'],'estructura':['estructura'],'sinapsis':['PRE'],'longitud':['delta_largo'],'calidad':['mediana','delta_largo','delta_mod','delta_lab'],'otros':['otros'],'completo':['PRE','estructura','otros','delta_largo','delta_mod','delta_lab'],'procesado':['enzimas']}
  a=pd.concat([a,q.loc[z.index,adj[cov]]],axis=1)
 A=np.c_[np.ones(len(z)),ze(a).to_numpy(float)]
 X=z['inter' if term=='interaccion'else'sana'].to_numpy()
 assert np.isfinite(A).all()
 return X,A
def solve(X,A,Z):
 n=len(X)
 D=np.c_[A,X]
 assert n>len(D[0])+4 and np.linalg.matrix_rank(D)==D.shape[1]
 a=np.linalg.pinv(D);P=A@np.linalg.pinv(A)
 h=(D*a.T).sum(axis=1);assert h.max()<1-1.e-7
 coeff=a@Z;B=coeff[-1];E=Z-D@coeff
 U=(a[-1]/(1.-h))[:,None]*E
 return B,U,E,P,n-D.shape[1],h
def rowstat(Z,B,U,E,P,df,h):
 st=np.sqrt((U*U).sum(axis=0))
 tq=stats.t.ppf(.975,df)
 p=2*stats.t.sf(abs(B)/st,df)
 R=Z-P@Z
 vp=np.maximum((R*R).sum(axis=0),1e-18)
 r=np.sign(B)*np.sqrt((1-(E*E).sum(axis=0)/vp).clip(0,1))
 return pd.DataFrame(dict(n=len(h),b=B,ee=st,li=B-tq*st,ls=B+tq*st,p=p,r=r,gl=df,palanca=h.max(),omite_min=B-U.max(axis=0),omite_max=B-U.min(axis=0)))
def calc(m,z,term,cov='base',q=None):
 ix=selection(m,term)
 y=z.loc[ix].to_numpy(dtype=float)
 X,A=design(m,term,cov,q)
 ans=rowstat(y,*solve(X,A,y))
 ans['panel']=z.columns
 return ans
def adj(m,x,f,g):
 q=g[['estructura','PRE','graninas','enzimas']].copy()
 ref=f.unica&f.publicada&~f.gen.isin(p5+['VGF']+gr+pre+struct)
 q['mediana']=x.loc[:,ref].median(axis=1)
 q['delta_largo']=x.loc[:,ref&f.aa.ge(22)].median(axis=1)-x.loc[:,ref&f.aa.le(12)].median(axis=1)
 aa=f.aa.between(10,20)
 mod=f['mod'].str.contains(r'Carbamidomethyl',regex=True,na=False)
 assert (ref&aa&mod).sum()>10
 q['delta_mod']=x.loc[:,ref&aa&mod].median(axis=1)-x.loc[:,ref&aa&~mod].median(axis=1)
 lab=f['mod'].str.count('TMTpro')>1
 q['delta_lab']=x.loc[:,ref&aa&lab].median(axis=1)-x.loc[:,ref&aa&~lab].median(axis=1)
 q['otros']=g[['CRH','CCK','NPY']].mean(axis=1)
 assert q.notna().all().all()
 return q
