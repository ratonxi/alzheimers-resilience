"""Dos propiedades de ABCB1 en datos públicos. La comparación química solo sirve para verificar solapamiento."""
from pathlib import Path
import numpy as np,pandas as pd,sys
from scipy import stats
from sklearn.metrics import roc_auc_score
from rdkit import Chem, rdBase, RDLogger
from rdkit.Chem import inchi
from rdkit.Chem.MolStandardize import rdMolStandardize as std
from functools import lru_cache
SRC='PMC12587445__mp5c01065_si_002.xlsx'
S='Pgp_substrate'
I='Pgp_inhibitor'
@lru_cache(maxsize=None)
def key(s,mode):
 if pd.isna(s):return None
 m=Chem.MolFromSmiles(s)
 if not m:return None
 if mode=='padre':m=std.ChargeParent(m)
 if mode=='canon':return Chem.MolToSmiles(m,isomericSmiles=True)
 ans=inchi.MolToInchiKey(m)
 return ans if ans else None
def grouped(x,col,mode):
 a=x.copy()
 a['clave']=a[col].map(lambda v:key(v,mode))
 return a.dropna(subset='clave')
def clean(d,y):
 q=d.dropna(subset=y).groupby('clave')[y]
 return q.first()[q.nunique()==1]
def auc(a,b):
 if len(np.unique(a))<2:return np.nan
 return roc_auc_score(a,b)
def describe(y,p,base,rows,boot=3000):
 assert len(y)==len(p)and list(y.index)==list(p.index)
 p=p.to_numpy().astype(float);y=y.to_numpy().astype(int)
 lo,hi=np.nan,np.nan
 if np.unique(y).size==2:
  gen=np.random.default_rng(74511)
  a=p[y==1];b=p[y==0]
  rs=stats.rankdata(np.column_stack([gen.choice(a,(boot,len(a))),gen.choice(b,(boot,len(b)))]),axis=1)
  vals=(rs[:,:len(a)].sum(axis=1)-len(a)*(len(a)+1)/2)/(len(a)*len(b))
  lo,hi=np.quantile(vals,[.025,.975])
  assert np.all((vals>=0)&(vals<=1))
 for lim in [.5,.55,.6,.8]:
  s=p>=lim;g=y==1
  tp=(g&s).sum();fp=(~g&s).sum();tn=(~g&~s).sum();fn=(g&~s).sum()
  rows.append(dict(**base,n=len(g),umbral_ge=lim,positivos=g.sum(),negativos=(~g).sum(),auc=auc(y,p),li=lo,ls=hi,
      verdaderos_pos=tp,falsos_pos=fp,verdaderos_neg=tn,falsos_neg=fn,fraccion_en_altas=tp/(tp+fp)if tp+fp else np.nan,
      sesgo=p.mean()-g.mean()if len(g)else np.nan))
def run(src,lab,out):
 RDLogger.DisableLog('rdApp.*')
 x=pd.read_excel(src/SRC,sheet_name='Table S2',header=2,engine='calamine')
 assert len(x)==8794
 o=pd.read_parquet(lab/'results/bbb/oof_pgp_broccatelli.parquet')
 x=x[x[S].notna()|x[I].notna()].copy()
 for y in [S,I]:x[y]=pd.to_numeric(x[y],errors='raise')
 counts=[];rows=[]
 for mode in ['completa','canon','padre']:
  d=grouped(x,'SMILES',mode)
  j=grouped(o,'canonical_smiles',mode)
  a=clean(d,S);b=clean(d,I);c=clean(j,'y')
  pred=j.groupby('clave').pred_ensemble.mean().reindex(c.index)
  u=pd.DataFrame({S:a,I:b,'y':c,'oof':pred})
  rel=u[[S,I]].dropna()
  counts.append(dict(clave=mode,pares=len(rel),ambos=(rel[S]*rel[I]).sum(),solo_inhibidor=((1-rel[S])*rel[I]).sum(),
   solo_sustrato=(rel[S]*(1-rel[I])).sum(),ninguno=((1-rel[S])*(1-rel[I])).sum(),corr=rel[S].corr(rel[I]),sustratos_n=len(a),inhibidor_n=len(b),n_y=len(c),
   n_errores_clave_local=len(o)-len(j),n_errores_clave_fuente=len(x)-len(d),rdkit=rdBase.rdkitVersion))
  for title,sub in [('todos',u),('con_ambas',u.dropna(subset=[S,I])),('sin_ambas',u[u[[S,I]].isna().any(axis=1)])]:
   for target in [S,I,'y']:
    z=sub.dropna(subset=[target,'oof'])
    if len(z):describe(z[target],z.oof,dict(clave=mode,panel=title,pred='oof_broccatelli',objetivo=target),rows)
  describe(rel[S],rel[I],dict(clave=mode,panel='ambas_etiquetas',pred=I,objetivo=S),rows)
  for t in [S,I]:
   p=u.dropna(subset=['y',t])
   describe(p[t],p.y,dict(clave=mode,panel='solapamiento',pred='y_inhibicion_Broccatelli',objetivo=t),rows)
 for k,q in [('pares',counts),('observados',rows)]:pd.DataFrame(q).to_csv(out/('r7_bomba_'+k+'.tsv'),sep='\t',index=False)
 print(pd.DataFrame(counts).to_string(index=False))
 print(pd.DataFrame(rows).query("clave=='completa' and umbral_ge==0.5").round(3).to_string(index=False))
if __name__=='__main__':run(Path('fuentes'),Path(sys.argv[1]),Path('res'))
