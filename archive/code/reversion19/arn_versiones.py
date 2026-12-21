from base import *
from pares_arn import checked,annot
import tarfile,gzip
def version(k):
 with gzip.open(F/f'wgEncodeGencodeAttrsVM{k}.txt.gz','rt',encoding='utf8') as f:
  for row in f:
   a=row.split('\t',5)
   yield a[4],a[0],a[1],a[2]
def titles():
 with tarfile.open(checked(F,'GSE237258_RAW.tar')) as f:
  with gzip.open(f.extractfile(f.getmembers()[0])) as r:
   w=pd.read_csv(r,sep='\t')
 return set(w.Name)
def test():
 title=titles();submit=tab('arn_filas').query('tabla==16')
 tab0=set(submit.ensembl)
 d=[];v=[]
 for p in (12,13,14,15):
  from fuentes_extra import new
  w=new(11309398,p-1).get_sheet_by_index(0).to_python()
  d.append({r[0] for r in w[1:]})
 all4=set.union(d[0],d[2],d[3],tab0)
 assert all('.' not in y for y in d[1])
 for k in range(24,36):
  genes={};ref=set();trs=set();names=set()
  for tx,g,s,c in version(k):
   genes[g]=(s,c)
   if c=='protein_coding':names.add(tx)
   trs.add(tx)
   if tx in title:ref.add(g)
  hit=lambda a,b:len(a&{x.split('.')[0] for x in b})
  v.append(dict(M=k,TX_coinciden=len(trs&title),TX_total=len(trs),TX_code=len(title&names),n4=len(all4),en4=len(set(genes)&all4),en4_con_TX=len(ref&all4),s16ref=len(set(genes)&tab0),s16pres=len(ref&tab0),
    **{f's{j+12}':hit(lst,genes) if j==1 else len(set(genes)&lst) for j,lst in enumerate(d)},**{f't{j+12}':hit(lst,ref) if j==1 else len(ref&lst) for j,lst in enumerate(d)}))
 save(v,'arn_versiones')
 print(pd.DataFrame(v).to_string(index=False))
if __name__=='__main__':test()
