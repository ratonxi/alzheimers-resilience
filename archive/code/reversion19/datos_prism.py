"""Read the public GraphPad Prism tables in 10.5281/zenodo.18623500 as CSV without running Prism."""
from pathlib import Path
import pandas as pd, numpy as np
from zipfile import ZipFile
from io import BytesIO
from functools import lru_cache
import argparse,hashlib,json,urllib.request
PRISMS={
 '1':'75965e90ec92a5bbd42cb6e4ba141a6c533179631d5840e44db70b5c56113066',
 '2':'96669d14c768d54fce105b1154e700a075753788b210590ff02940259b2834d5',
 '3':'e6ba6b76a40773d78721e33a8c62fb979b3be154efb22e2a1b31f5e01e5f7261',
 '4':'2f8c76b2c2ab596b9d698ebee6e4f8a6621e5783d8228d800bb75710c655523a',
 '5':'46073ffdf33b190a7142bac1217413ed2cd391a3cadb1c411c99aa5c8a92e7ef',
 '6':'d3e18479e5f1ff042bbfcea8282995930c1a5cb1dc11728257203ee8ef674cd4',
 '7':'599dc31aa738de0f3ca9348c6d69aa62c997da378fec8bb9e438ac25df7062c2',
 'S2':'0320a9f05f7ed434233947efae27bc81ddae8839890893198cc1042a8301cda2',
 'S3':'a8127726acccdade073753d05eff69c486eb296f56f0cf810fd01847f7d65754',
 'S4':'019c90ed0040e10a7b253d262593bcb6fd442e4923b7c680030ba34657964072',
 'S5':'312ca77cb0f6301960cc643fe2a527e7f3ec3fe56d41f623de391a22f5e995b6',
 'S6':'20101821ea0804a78ed93c3482fb2a38b11d072118c8a31d416716bf50e76c67',
 'S7':'6f8d163346a8c1ba3f0253c3432f50e98a60e1664bf8d34d095b8e54e9b913a7',
}
def filename(fig):
 return '18623500__Figure_'+str(fig)+'.prism'
def get(folder,fig,download=False):
 name=filename(fig)
 p=folder/name
 if not p.exists() and download:
  folder.mkdir(exist_ok=True,parents=True)
  url='https://zenodo.org/records/18623500/files/Figure%20'+str(fig)+'.prism?download=1'
  with urllib.request.urlopen(url,timeout=45) as r:b=r.read(3_000_000)
  if hashlib.sha256(b).hexdigest()!=PRISMS[str(fig)]:raise ValueError(name)
  p.write_bytes(b)
 if hashlib.sha256(p.read_bytes()).hexdigest()!=PRISMS[str(fig)]:raise ValueError(name)
 return p
def title(t):
 return str(t.get('string','')) if isinstance(t,dict) else str(t)
@lru_cache(None)
def tables(path):
 with ZipFile(path) as z:
  ar=z.namelist()
  sets={};tables={}
  for n in ar:
   if not n.endswith('json'):continue
   if n.startswith('data/sets/'):
    v=json.loads(z.read(n));sets[v['uid']]=title(v.get('title',{}))
   elif n.startswith('data/sheets/'):
    v=json.loads(z.read(n));k=title(v.get('title','?'))
    if k.startswith('Figure '):
     assert k not in tables
     tables[k[7:]]=v.get('table',{})
  out={}
  for k,v in sorted(tables.items()):
   titlevec=[sets[c] for c in v.get('dataSets',[])]
   t=json.loads(z.read('data/tables/'+v['uid']+'/content.json'))
   p='data/tables/'+v['uid']+'/data.csv'
   df=pd.read_csv(BytesIO(z.read(p)),header=None,encoding='utf-8-sig',dtype=str,low_memory=False)
   assert df.shape[1]==t['numberOfColumns'] and df.shape[0]<=t['numberOfRows']
   if 'rowTitlesDataSet' in v:
    df.index=df[0]
    df=df.drop(columns=0)
   df=df.dropna(how='all').dropna(axis=1,how='all')
   out[k]=(df,titlevec,v)
 return out
def raw(folder,nb,key):
 return tables(get(folder,nb))[key]
def col(folder,nb,key):
 df,labels,t=raw(folder,nb,key)
 assert t['format']=='column'
 a=df.reset_index(drop=True).astype(float)
 a.columns=[s.replace('\r',' ') for s in labels[:a.shape[1]]]
 return a
def prep(nums,desc):
 p=argparse.ArgumentParser(description=desc)
 p.add_argument('folder',type=Path)
 p.add_argument('--download',action='store_true')
 p.add_argument('--out',type=Path,required=True)
 o=p.parse_args()
 if not __debug__:raise SystemExit('Run without -O')
 for n in nums:get(o.folder,n,o.download)
 o.out.mkdir(exist_ok=True,parents=True)
 return o.folder,o.out
def emit(folder,name,rows):
 out=pd.DataFrame(rows)
 out.to_csv(folder/(name+'.tsv'),sep='\t',float_format='%.12g',index=False)
 return out
if __name__=='__main__':
 folder,out=prep(PRISMS,__doc__)
 for fig in PRISMS:print(fig,len(tables(get(folder,fig))))
