from vf_msf import *
import numpy as np
def leaves(db,name,gap=24,log=False):
 pages=[db.tables[name][0]]
 for lev in range(7):
  if db.page(pages[0])[0]==13:return pages
  db.pre(pages,gap)
  new=[]
  for p in pages:new+=parts(db.page(p))[0]
  pages=new
  if log:print('interior',len(new),min(new),max(new),flush=True)
 raise ValueError(name)
def cols(db,name):return re.findall(r'"([^"]+)" (?:int|double|BLOB|\[varchar\]|bigint|real)',db.tables[name][1])

selected=['TargetPsms','QuanSpectrumInfo','ReporterQuanResults']
def describe(q):
 d=np.diff(sorted(q))
 print('Páginas',len(q),min(q),max(q),'huecos',[(x,int((d>x+1).sum()+1),int((len(q)+np.maximum(d[d<=x+1]-1,0).sum())*P/1.e6))for x in [0,6,24,80,150,256]],flush=True)
def blocks(db,tab,fetch=False,gap=24):
 print('Lote',db.lote,tab,'interior',flush=True)
 pages=leaves(db,tab,gap=6)
 assert len(pages)==len(set(pages))
 describe(pages)
 if fetch:
  print('Lote',db.lote,tab,'transferencia',flush=True)
  db.pre(pages,gap=gap)
  assert all(t in db.sites for t in pages)
  print(tab,'bytes nuevos acumulados',db.loaded,flush=True)
 return pages
def bulk(k,folder,names=None,fetch=False,users=3,limit=1_500_000_000):
 db=DB(k,folder,first=512,block=1024,users=users,limit=limit)
 for s in names or selected:blocks(db,s,fetch=fetch)
 return db
if __name__=='__main__':
 from origenes import C
 import sys
 folder=C/'msf_21323'
 names=[s for s in sys.argv[1:]if s[0].isalpha()]
 for k in [int(s)for s in sys.argv[1:]if s.isnumeric()]:
  bulk(k,folder,names,'--datos'in sys.argv)
