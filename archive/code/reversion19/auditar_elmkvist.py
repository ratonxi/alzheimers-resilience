"""Dos estimadores de cambio proteico en el suplemento de Elmkvist et al. (2026).
python auditar_elmkvist.py pr5c01160_si_002.zip --output auditoria.json
Solo Python 3, numpy, pandas y python-calamine. No hay ficheros individuales de salida.
"""
from pathlib import Path
from zipfile import ZipFile
from io import BytesIO
from functools import lru_cache
import argparse,hashlib,json
import numpy as np,pandas as pd
from python_calamine import CalamineWorkbook as CW
ORD=[2,5,3,6]
N={2:(5,5),3:(10,10),5:(5,6),6:(9,10)}
@lru_cache(None)
def source(path,k):
 with ZipFile(path) as z:w=CW.from_filelike(BytesIO(z.read('Table S'+str(k)+'.xlsx')))
 return w
def table(path,k,i=0):
 u=source(path,k).get_sheet_by_index(i).to_python()
 return pd.DataFrame(u[1:],columns=u[0]).replace('',np.nan)
def amounts(t,k):
 # Usar posiciones. La cabecera 131N AD de S5A aparece por duplicado.
 mask=t.columns.str.startswith('Log2 Abundances')
 y=t.iloc[:,mask].apply(pd.to_numeric,errors='raise')
 case=y.columns.str.contains('AD')
 assert ((~case).sum(),case.sum())==N[k]
 assert not y.isna().any().any()
 return y,case
def dif(x,m):
 pos,neg=x[:,m],x[:,~m]
 b=pos.mean(axis=1)-neg.mean(axis=1)
 a=np.log2(np.exp2(pos).mean(axis=1)/np.exp2(neg).mean(axis=1))
 return b,a
def audit(path):
 if hashlib.md5(Path(path).read_bytes()).hexdigest()!='cdee35ae17405fe98ec597fbb86f5d6b':raise ValueError('Archivo distinto al depositado')
 result={}
 for k in ORD:
  t=table(path,k)
  assert t.iloc[:,0].is_unique
  fdrcol=11 if k in [2,5] else (6 if k==3 else 5)
  fdr=pd.to_numeric(t.iloc[:,fdrcol],errors='coerce')
  x,case=amounts(t,k)
  a,b=dif(x.to_numpy(),case)
  val=pd.to_numeric(t.iloc[:,10 if k in [2,5] else 4],errors='coerce')
  non=val.isna()
  fit=a if k in [2,5] else b
  err=(val-fit).abs().max()
  assert err<1.e-6
  assert non.sum()==int(k==5)
  rep=x.columns.duplicated(keep=False)
  ans=dict(filas=int(len(t)),n_control=int((~case).sum()),n_ad=int(case.sum()),estimador='geometrico' if k in [2,5] else 'aritmetico',n_numericos=int(val.count()),max_error=float(err),duplicadas=int(rep.sum()),cambios_signo=int((a*b<0).sum()),minimo_absoluto=float(np.minimum(abs(a),abs(b)).min()),cambios_umbral=int(((abs(a)>.3785)!=(abs(b)>.3785)).sum()))
  if rep.sum():
   assert k==5 and rep.sum()==2
   p,q=x.iloc[:,rep].values.T
   assert not np.array_equal(p,q)
   i=np.flatnonzero(non)[0]
   assert t.iloc[i,0]=='P60880' and t.iloc[i,1]=='SNAP25'
   ans.update(filas_con_valores_distintos=int((p!=q).sum()),texto=str(t.iloc[i,10]),gen=str(t.iloc[i,1]),FC_recalculado=float(a[i]),FDR=float(fdr.iloc[i]))
   naive=t.loc[:,x.columns]
   assert naive.shape[1]==13
   u=naive.columns.str.contains('AD')
   naive_b=dif(naive.to_numpy(dtype=float),u)[0]
   ans.update(cambios_signo_por_duplicar=int((naive_b*a<0).sum()),diferencias_mayores_1e_menos6=int((abs(naive_b-a)>1.e-6).sum()))
  selected=set(table(path,k,1).iloc[:,0])
  observed=set(t.loc[~non&fdr.lt(.05)&val.abs().gt(.3785),t.columns[0]])
  ans['publicadas_B']=len(selected);ans['segun_A']=len(observed);ans['solo_B']=len(selected-observed);ans['solo_A']=len(observed-selected)
  result['S'+str(k)]=ans
 return result
if __name__=='__main__':
 arg=argparse.ArgumentParser(description=__doc__);arg.add_argument('fichero',type=Path);arg.add_argument('--output',type=Path)
 opt=arg.parse_args();d=audit(opt.fichero)
 s=json.dumps(d,ensure_ascii=False,allow_nan=False,indent=2)
 if opt.output:opt.output.write_text(s+'\n',encoding='utf8')
 print(s)
