"""Reproduce the CA1 comparison from PXD023199 using the packaged independent CA1 map.
Python 3.10+ and numpy, pandas, openpyxl. No project imports, no correspondence key.
Run with: python auditar_gvd.py DIRECTORIO [--output calculos.json]
Names may have prefix PXD023199_. intensity fields are addressed by their names.
"""
from pathlib import Path
import argparse,hashlib,itertools,json,math,re
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parent
DIGEST={'AllProteinGroups.tsv':'1c25ecd993370d236240547d04b621b5d6095d7ad86be0f96592f5c81e73afc5',
 'AllQuantifiedPeptides.tsv':'f3e0a2bcc58bfe08f053e75517d98cda8bb2320c3021cbe844bdc035b686b993',
 'sample_metadata.xlsx':'57d8aeda99fb34d419b25ef2b970f4b734b49eb2dd425b372264014a3f044af3'}
def path(basekey,fn):
 for t in ['', 'PXD023199_']:
  p=basekey/(t+fn)
  if p.exists():
   if hashlib.sha256(p.read_bytes()).hexdigest()!=DIGEST[fn]:raise ValueError('SHA256 '+fn)
   return p
 raise FileNotFoundError(fn)
def clean(v):
 if not isinstance(v,str):return None
 z=set(re.split('[;|]',v))
 return next(iter(z)) if len(z)==1 and re.fullmatch(r'[A-Za-z0-9._-]+',next(iter(z))) else None
def inputdata(d):
 m=pd.read_excel(path(d,'sample_metadata.xlsx'),engine='openpyxl',keep_default_na=False)
 assert m.sample_id.nunique()==35==len(m)
 assert m.exclude.astype(str).str.upper().eq('FALSE').all()
 col=['Intensity_'+s for s in m.sample_id];st=['Detection Type_'+s for s in m.sample_id]
 g=path(d,'AllProteinGroups.tsv')
 with g.open(encoding='utf-8-sig') as f:
  h=next(f).rstrip('\r\n').split('\t')
  assert len(h)==56 and all(v.rstrip('\r\n').endswith('\t') and v.count('\t')==56 for v in f)
 a=pd.read_csv(g,sep='\t',index_col=False,low_memory=False)
 assert len(a)==4977
 a=a[a['Protein QValue'].lt(.01)&a['Protein Decoy/Contaminant/Target'].eq('T')].copy()
 assert min(a[col].min())>0
 proteins=np.log2(a[col]).groupby(a['Gene'].map(clean)).median()
 proteins.columns=m.index
 raw=pd.read_csv(path(d,'AllQuantifiedPeptides.tsv'),sep='\t',low_memory=False)
 assert len(raw)==19868==raw.Sequence.nunique()
 raw['gene']=raw['Gene Names'].map(clean)
 raw=raw[raw.gene.isin(proteins.index)].copy()
 raw=raw[raw.groupby('Base Sequence').gene.transform('nunique')==1]
 amounts=raw[col].to_numpy(dtype=float);det=raw[st].to_numpy()
 assert np.array_equal(amounts>0,np.isin(det,['MSMS','MBR']))
 direct=pd.DataFrame(np.log2(np.where(det=='MSMS',amounts,np.nan)),index=raw.index)
 w=pd.read_csv(ROOT/'pesos_SP.tsv',sep='\t',index_col='gen')['SP']
 assert w.index.is_unique and w.count()==8134
 return m,proteins,direct,raw.gene,w
def slope(w,g):
 s=pd.concat([w,g.rename('valor')],axis=1,join='inner').dropna()
 # Corr(x,y) * SD(y) is the same slope as fitting against standardized x.
 return s.SP.corr(s.valor)*s.valor.std(),len(s)
def comparisons(m,proteins,direct,genes,w):
 sel={'proteinas_23':m.type.ne('control'),'proteinas_35':m.type.notna()}
 common={k:proteins.loc[:,u].dropna().index for k,u in sel.items()}
 result={}
 for lot in 'AB':
  idx=[m.index[(m.type==h)&(m.cohort==lot)].tolist() for h in ['AT8','GVD']]
  for name in list(sel)+['MSMS']:
   v,n=[],[]
   for i,j in itertools.product(*idx):
    if name=='MSMS':x=(direct[i]-direct[j]).groupby(genes).median()
    else:x=proteins.loc[common[name],i]-proteins.loc[common[name],j]
    b,k=slope(w,x);v.append(b);n.append(k)
   shape=tuple(map(len,idx))
   q=np.array(v).reshape(shape)
   assert min(n)>=30 and np.isfinite(q).all()
   result.setdefault(name,[]).append((q,np.asarray(n)))
 return result
def vectors(a):
 k,h=a.shape
 cols=np.array(list(itertools.permutations(range(h),k)))
 return a[np.arange(k),cols]
def sums(d):
 y=np.zeros((len(d),1))
 for f in d.T:y=np.column_stack([y,y+f[:,None]])
 return y
def exhaustive(a,b):
 # If total contrast T<0 then two-sided tail = twice the number of subsets with sum >=0.
 # All upper bounds and minima are taken over the full Cartesian product of injections.
 u,v=vectors(a),vectors(b)
 n=u.shape[1]+v.shape[1]
 t=u.sum(axis=1)[:,None]+v.sum(axis=1)[None,:]
 assert t.max()<-1e-8
 A,B=sums(u),sums(v)
 num=np.zeros_like(t,dtype=int)
 for i,row in enumerate(A):
  num[i]=np.searchsorted(np.sort(-row),B+1.e-11,side='right').sum(axis=1)
 p=num/(2**(n-1))
 for i,j in [(0,0),np.unravel_index(p.argmax(),t.shape),(len(u)-1,len(v)-1)]:
  x=np.r_[u[i],v[j]]
  y=np.array(list(itertools.product([-1,1],repeat=n)))@x
  assert p[i,j]==(abs(y)>=abs(x.sum())-2.e-11).mean()
 z=(u<0).sum(axis=1)[:,None]+(v<0).sum(axis=1)[None,:]
 return {'asignaciones':int(t.size),'pares':n,'signos_min':int(z.min()),'signos_max':int(z.max()),
  'b_min':float(t.min()/n),'b_max':float(t.max()/n),'p_min':float(p.min()),'p_max':float(p.max()),
  'p_bajo_005':int((p<.05).sum()),'inferiores':int((a<0).sum()+(b<0).sum()),'cruces_posibles':a.size+b.size}
def run(d):
 c=comparisons(*inputdata(d));out={}
 for name,((a,u),(b,v)) in c.items():
  g=exhaustive(a,b)
  g.update(genes_min_A=int(u.min()),genes_min_B=int(v.min()),genes_med_A=float(np.median(u)),genes_med_B=float(np.median(v)))
  out[name]=g
 return out
if __name__=='__main__':
 arg=argparse.ArgumentParser(description=__doc__)
 arg.add_argument('fuentes',type=Path);arg.add_argument('--output',type=Path)
 opt=arg.parse_args();d=run(opt.fuentes)
 t=json.dumps(d,ensure_ascii=False,indent=2,allow_nan=False)
 if opt.output:opt.output.write_text(t+'\n',encoding='utf-8')
 print(t)
