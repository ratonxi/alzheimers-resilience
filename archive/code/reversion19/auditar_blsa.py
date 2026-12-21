"""Internal check of sample counts for two open BLSA supplementary sheets.
Python 3.10+, openpyxl, numpy, scipy. No individual data.
"""
import argparse,csv,hashlib,io,urllib.request
from pathlib import Path
import numpy as np
from openpyxl import load_workbook
from scipy import stats,special
HASHES={4:'32416abe35479185e71c55f8194a8882b92087431d02fab2735ae7ffd44012b9',
        7:'dbf2b5001d02a43c4200309cd31d9fcac637b4de1ae3701bfa1152ed445486d6'}
def url(k):
 return 'https://pmc-oa-opendata.s3.amazonaws.com/PMC6453881.1/41467_2019_9613_MOESM'+str(k)+'_ESM.xlsx'
def readbook(root,k,download=False):
 file=root/url(k).split('/')[-1]
 if not file.exists() and download:
  with urllib.request.urlopen(url(k),timeout=90) as f:data=f.read(15_000_000)
  if hashlib.sha256(data).hexdigest()!=HASHES[k]:raise ValueError('sha256')
  root.mkdir(parents=True,exist_ok=True)
  with file.open('xb') as f:f.write(data)
 data=file.read_bytes()
 if hashlib.sha256(data).hexdigest()!=HASHES[k]:raise ValueError('sha256')
 book=load_workbook(io.BytesIO(data),read_only=True,data_only=True)
 tables={}
 for j,site in enumerate(['Banner','BLSA']):
  rows=book.worksheets[j].iter_rows(values_only=True)
  title=next(rows)[0]
  assert site in title
  for row in rows:
   if len(row)>1 and row[1]=='N':break
  assert tuple(row[1:6])==('N','Beta','Beta_SE','P_Val','Adj_P_Val')
  frame={}
  for ix,row in enumerate(rows):
   if row[0] is None:continue
   name=str(row[0]);n,b,e,p,q=map(float,row[1:6])
   assert name not in frame and 4<n<105 and 0<p<1 and e>0 and n.is_integer()
   frame[name]=(int(n),b,e,p,q,ix)
  assert len(frame)==[3710,3933][j]
  tables[site]=frame
 book.close()
 return tables
def matrices(tab):
 names=sorted(tab[4]);assert names==sorted(tab[7])
 return names,{k:np.asarray([f[n] for n in names],float).T for k,f in tab.items()}
def tolerance(a):
 a=abs(a)
 return np.where(a<1.e-3,0.50001*np.power(10.,np.floor(np.log10(a))-2),1.e-10*np.maximum(1,a))
def admissible(b,e,p,possible,df0):
 eb=tolerance(b);ep=tolerance(p);ee=tolerance(e)
 lo=2*special.stdtr(possible[:,None]-df0,-((abs(b)+eb)/(e-ee))[None,:])
 hi=2*special.stdtr(possible[:,None]-df0,-(np.maximum(0,abs(b)-eb)/(e+ee))[None,:])
 return (lo<=p[None,:]+ep[None,:]+1.e-13)&(hi>=p[None,:]-ep[None,:]-1.e-13)
def audit(tables):
 out=[['cohorte','modelo','n_usado','total','n_discrepante_entre_modelos','err_mayor_1e5','err_max','n_p_menor_05','cambia_umbral','n_baja_90pct','n_completo','n_unico_tolerancia','n_compatible_tolerancia','err_max_beta']]
 for site,total in [('BLSA',39),('Banner',104)]:
  labels,frames=matrices({k:z[site] for k,z in tables.items()})
  amb=[]
  for model,k in enumerate([4,7]):
   n,b,e,p,q,_=frames[k]
   df0=[2,4][model]
   # Interval calculation in coefficient units. 3 significant decimal digits or better.
   possible=np.arange(5,total+1)
   allow=admissible(b,e,p,possible,df0)
   cnt=allow.sum(axis=0);amb.append(allow)
   for candidate in [4,7]:
    use=frames[candidate][0]
    fitted=2*special.stdtr(use-df0,-abs(b/e))
    err=abs(fitted-p)
    implied=e*stats.t.isf(p/2,use-df0)
    consistent=allow[use.astype(int)-5,np.arange(len(n))]
    row=[site,[2,5][model],{4:2,7:5}[candidate],len(labels),int((n!=frames[11-k][0]).sum()),int((err>1.e-5).sum()),
     f'{err.max():.8g}',int((p<.05).sum()),int(((p<.05)!=(fitted<.05)).sum()),
     int((use<.90*total).sum()),int((use==total).sum()),int(((cnt==1)&consistent).sum()),int(consistent.sum()),f'{abs(implied-abs(b)).max():.8g}']
    if site=='BLSA':
     assert row[4]==1437
     if candidate==7:assert not row[5]
    out.append(row)
  joint=amb[0]&amb[1]
  assert joint[frames[7][0].astype(int)-5,np.arange(len(labels))].all(),(site,(joint.sum(0)==0).sum())
  print(site,'unicas en conjunto',int((joint.sum(0)==1).sum()),len(labels))
 return out
def common(root,download=False):
 return {k:readbook(root,k,download) for k in [4,7]}
def main():
 a=argparse.ArgumentParser()
 a.add_argument('fuentes',type=Path);a.add_argument('--download',action='store_true');a.add_argument('--salida',default='conteos.tsv')
 g=a.parse_args();rows=audit(common(g.fuentes,g.download))
 for r in rows:print(*r)
 with open(g.salida,'w',encoding='utf-8',newline='') as h:csv.writer(h,delimiter='\t',lineterminator='\n').writerows(rows)
if __name__=='__main__':main()
