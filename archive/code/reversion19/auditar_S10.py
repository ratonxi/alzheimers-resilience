"""Reproduce the sample-size test with openpyxl, NumPy and SciPy. Uses no participant-level information."""
from pathlib import Path
import argparse, csv, hashlib, urllib.request, os, sys
import openpyxl
import numpy as np
from scipy.special import betaincc
FILE='NIHMS1932299-supplement-2.xlsx'
URL='https://pmc-oa-opendata.s3.amazonaws.com/PMC10750427.1/'+FILE
SHA='5298a6a070cfba86d7f72349d4a056c5aea4dbe7c87fcc689b0ebe4341d3a10e'
def fetch(d,allow):
 f=d/FILE
 if not f.exists() and allow:
  d.mkdir(exist_ok=True,parents=True)
  with urllib.request.urlopen(URL,timeout=80) as h:b=h.read(20_000_001)
  assert len(b)==19_255_757 and hashlib.sha256(b).hexdigest()==SHA
  with f.open('xb') as h:h.write(b)
 assert f.is_file() and hashlib.sha256(f.read_bytes()).hexdigest()==SHA,'Revise la versión del suplemento'
 return f
def matrix(w,k,nrow):
 rows=w['Table S'+str(k)].iter_rows(min_row=5,values_only=True)
 h=next(rows);sub=next(rows)
 positions=[j for j,s in enumerate(sub) if s=='bicor']
 assert len(positions)==51 and all(tuple(sub[j:j+3])==('bicor','pvalue','numObs') for j in positions)
 names=[h[j].strip('†‡') for j in positions]
 r=np.empty((nrow,len(positions),3))
 for i,line in enumerate(rows):
  r[i]=[line[j:j+3] for j in positions]
 assert i+1==nrow and np.isfinite(r).all()
 corr,prob,n=np.moveaxis(r,2,0)
 assert np.all(n==n[0]) and (n==n.astype(int)).all()
 return names,corr,prob,n[0].astype(int)
def p2(r,n):
 # Stable two-sided Student probability converted to a regularized incomplete beta.
 return betaincc(.5,(n-2)/2,r*r)
def guess(r,p,axis):
 # Choose the first usable pair in sheet order, then search every integer rather than iterating a root solver.
 if axis==0:r,p=r.T,p.T
 usable=(p>.05)&(p<.9)
 assert np.all(usable.any(axis=1))
 idx=np.argmax(usable,axis=1)
 ix=np.arange(len(idx))
 n=np.arange(3,1001)
 f=p2(r[ix,idx,None],n)
 delta=np.abs(f-p[ix,idx,None])
 picked=n[np.argmin(delta,axis=1)]
 tol=1.e-6 if axis==0 else 1.e-9
 assert ((delta<tol).sum(1)==1).all()
 # Keep the entry used to select n out of the test set.
 held=np.ones(r.shape,dtype=bool);held[ix,idx]=False
 error=np.abs(p2(r,picked[:,None])-p)
 return picked,held.sum(),(error[held]<tol).sum(),error[held].max()
def bh_num(p):
 rows=np.sort(p,axis=0)
 cut=np.arange(1,1+len(rows))[:,None]
 return np.where(rows<=.05*cut/len(rows),cut,0).max(axis=0)
def main():
 a=argparse.ArgumentParser()
 a.add_argument('carpeta',type=Path)
 a.add_argument('--download',action='store_true')
 a.add_argument('--salida',default='recuento_s10.tsv')
 g=a.parse_args()
 f=fetch(g.carpeta,g.download)
 book=openpyxl.load_workbook(f,read_only=True,data_only=True)
 try:
  h5,r5,p5,n5=matrix(book,5,44)
  h,r,p,n=matrix(book,10,7814)
 finally:book.close()
 assert h==h5 and np.array_equal(n,n5)
 N,count,equal,err=guess(r,p,1)
 M,c5,e5,err5=guess(r5,p5,0)
 print('S10',count,equal,err,'S5',c5,e5,err5,flush=True)
 assert count==equal==390700 and c5==e5==2193
 assert N.max()==572 and M.max()==572 and np.sum(N==572)==4898
 N=N[:,None]
 over=(N>n).sum(0)
 assert over.sum()==101582
 lo=N+M-572
 hi=np.minimum(N,M)
 # Last two scenarios assume a common universe of 572 samples for the protein and trait marginals.
 cases=[p,p2(r,np.minimum(N,n)),p2(r,hi),np.where(lo<3,1.,p2(r,np.maximum(3,lo)))]
 q=np.stack([bh_num(c) for c in cases],axis=1)
 it=np.array([k.endswith('_it') for k in h])
 print('ITG',q[it].sum(0),'13',q[over>0].sum(0),'total',q.sum(0),flush=True)
 assert q[it].sum(0).tolist()==[6204,78,60,22]
 assert q[over>0].sum(0).tolist()==[25797,297,142,40]
 assert q.sum(0).tolist()==[54783,29283,28953,28778]
 with open(g.salida,'w',encoding='utf-8',newline='') as fp:
  w=csv.writer(fp,delimiter='\t',lineterminator='\n')
  w.writerow(['rasgo','numObs','n_S5','n_fila_excede_numObs','BH_tabla','BH_tope_numObs','BH_tope_S5','BH_minimo_S5'])
  for j,trait in enumerate(h):w.writerow([trait,n[j],M[j],over[j],*q[j]])
if __name__=='__main__':main()
