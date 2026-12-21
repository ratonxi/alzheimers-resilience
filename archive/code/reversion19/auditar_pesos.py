"""Optional verification of CA1 weights with the external mouse atlas and human orthology."""
from pathlib import Path
import numpy as np,pandas as pd
import argparse,re,hashlib
BASE=Path(__file__).resolve().parent
def calc(p):
 f=next(p.glob('*41467_2025_63119_MOESM4_ESM.xlsx'))
 assert hashlib.sha256(f.read_bytes()).hexdigest()=='cc08334e81790371e8e235e067d7e7994c2586872abe7a961da624bcdb64a582'
 # Read paired homologous protein-coding genes. Tables are periodically updated.
 rpt=pd.read_csv(p/'HOM_ProteinCoding.rpt',sep='\t',header=None)
 allg=pd.read_csv(p/'HOM_AllOrganism.rpt',sep='\t',low_memory=False)
 t=[]
 for spec in (10090,9606):
  x=allg[allg['NCBI Taxon ID'].eq(spec)][['DB Class Key','Symbol']].dropna().drop_duplicates()
  z=x[~x.duplicated(keep=False,subset=['DB Class Key'])&~x.duplicated(keep=False,subset=['Symbol'])].set_index('DB Class Key')
  t.append(z.Symbol.rename(str(spec)))
 d=pd.concat(t,axis=1).dropna()
 d['10090']=d['10090'].str.upper()
 j=d.merge(pd.DataFrame({'10090':rpt[1].str.upper(),'9606':rpt[4]}).drop_duplicates())
 h=j[~j['10090'].duplicated(keep=False)&~j['9606'].duplicated(keep=False)].set_index('10090')['9606']
 u=pd.read_excel(f,sheet_name=2,header=None,engine='openpyxl')
 i=np.where((u=='log2fc_SP').any(axis=1))[0][0]
 q=u.iloc[i+1:].copy();q.columns=u.iloc[i]
 def only(g):
  x=set(str(g).strip().split(';'))
  return next(iter(x)).upper() if len(x)==1 and re.fullmatch('[a-zA-Z0-9._-]+',next(iter(x))) else None
 out=pd.to_numeric(q['log2fc_SP'],errors='coerce').replace([np.inf,-np.inf],np.nan).groupby(q.Genes.map(only).map(h)).median()
 return out.dropna().sort_index()
if __name__=='__main__':
 arg=argparse.ArgumentParser(description=__doc__);arg.add_argument('fuentes',type=Path)
 w=calc(arg.parse_args().fuentes)
 r=pd.read_csv(BASE/'pesos_SP.tsv',sep='\t',index_col='gen')['SP']
 n=w.index.intersection(r.index)
 print(f'Atlas actual {len(w)}, atlas congelado {len(r)}, comunes {len(n)}, discrepancias >1e-10 {sum(abs(w[n]-r[n])>1.e-10)}')
 assert w.index.equals(r.index) and np.allclose(w,r,rtol=0,atol=1.e-10)
