"""Cotejar identificadores publicados y de GEO con doce anotaciones de ratón."""
from pares_arn import *
import re
def table0(src,k):
 name=f'pgen.1011359.s{k+17:03d}.xlsx'
 p=src/name
 if not p.exists():p=src/('PMC11309398__'+name)
 w=load_workbook(p,read_only=True,data_only=True)
 try:genes={r[0] for r in w.worksheets[0].iter_rows(min_row=2,values_only=True) if r[0] is not None}
 finally:w.close()
 return genes
def versions(src):
 with tarfile.open(checked(src,'GSE237258_RAW.tar')) as f:
  with gzip.open(f.extractfile(f.getmembers()[0])) as r:title=set(pd.read_csv(r,sep='\t',usecols=['Name']).Name)
 d=[table0(src,k) for k in (12,13,14,15)]
 tab0=table0(src,16);all4=set.union(d[0],d[2],d[3],tab0)
 assert all('.' not in y for y in d[1])
 v=[]
 for k in range(24,36):
  genes=set();ref=set();trs=set();names=set()
  with gzip.open(src/f'wgEncodeGencodeAttrsVM{k}.txt.gz','rt',encoding='utf8') as f:
   for row in f:
    q=row.split('\t',5);tx=q[4];g=q[0];genes.add(g)
    if q[2]=='protein_coding':names.add(tx)
    trs.add(tx)
    if tx in title:ref.add(g)
  def hit(a,b):
   return len(a&{x.split('.')[0] for x in b})
  v.append(dict(M=k,TX_coinciden=len(trs&title),TX_total=len(trs),TX_code=len(title&names),
    n4=len(all4),en4=len(genes&all4),en4_con_TX=len(ref&all4),s16ref=len(genes&tab0),s16pres=len(ref&tab0),
    **{f's{j+12}':hit(lst,genes) if j==1 else len(genes&lst) for j,lst in enumerate(d)},
    **{f't{j+12}':hit(lst,ref) if j==1 else len(ref&lst) for j,lst in enumerate(d)}))
 a=pd.DataFrame(v)
 assert a.M[a.TX_coinciden.eq(len(title))].tolist()==[29]
 return a
if __name__=='__main__':
 arg=argparse.ArgumentParser(description=__doc__);arg.add_argument('directorio',type=Path);arg.add_argument('--out',type=Path,default=Path('resultados'))
 opt=arg.parse_args();v=versions(opt.directorio);write(v,opt.out/'arn_versiones.tsv');print(v.to_string(index=False))
