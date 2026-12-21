"""Independent, aggregate-only reproduction using two open workbooks.

Usage: python auditar_pxd040224.py /path/to/fuentes [--download]
Requirements: Python 3.10+, numpy >=1.24, openpyxl >=3.1.
This script does not use any of the research project's Python modules or clinical files.
No sample identifiers or individual measurements are written to the output.
"""
from pathlib import Path
import argparse, csv, hashlib, sys, urllib.request, shutil
import numpy as np
from openpyxl import load_workbook
from collections import Counter

DATA = [
 ("https://pmc-oa-opendata.s3.amazonaws.com/PMC10233303.1/mmc11.xlsx",
  "36e5117ba53aa55891c0d1addbafd2b7dc403763c038b184fe0311bcd0406c03"),
 ("https://ftp.pride.ebi.ac.uk/pride/data/archive/2023/07/PXD040224/synaptictmt_PX_Traits_12222020_LY_DMD_EBD.xlsx",
  "db0233bcb941592124c9ee21c121264864607d00a6ac2b11fb70e0db11d423fd")]
OMIT = set("APOE APP DLG2 DLG4 DLGAP1 GRIA1 GRIA2 GRIA3 HOMER1 MAPT NCAM1 NLGN1 NPTX1 NPTX2 NPTXR NRN1 NRXN1 NRXN2 SNAP25 STXBP1 SV2A SYN1 SYN2 SYP SYT1 VAMP2".split())

def source(folder, k, download):
 url,checksum=DATA[k]
 path=folder/url.split("/")[-1]
 if not path.exists() and k==1 and (folder/("PXD040224_"+path.name)).exists():
  path=folder/("PXD040224_"+path.name)
 if not path.exists() and download:
  folder.mkdir(parents=True,exist_ok=True)
  partial=path.with_suffix(".partial")
  with urllib.request.urlopen(url,timeout=80) as r,partial.open("wb") as w:
   shutil.copyfileobj(r,w)
  if hashlib.sha256(partial.read_bytes()).hexdigest()!=checksum: raise ValueError("Check source versions")
  partial.replace(path)
 if hashlib.sha256(path.read_bytes()).hexdigest()!=checksum: raise ValueError("Check source versions")
 return load_workbook(path,data_only=True,read_only=True)

def workbook_metadata(ws):
 # A is the technical tag. E contains the tube described on a row.
 # M is the tube expected at this tag. N is listed as the actual sample number.
 rows=list(ws.iter_rows(min_row=2,values_only=True))
 labels={r[0]:(r[1],r[2],r[7]) for r in rows}
 assert len(rows)==len(labels)==286
 by_tube={int(r[4]):labels[r[0]] for r in rows if isinstance(r[4],(float,int))}
 assert len(by_tube)==254
 assert all(r[4]==r[13] for r in rows if isinstance(r[4],(float,int)))
 map2={r[0]:by_tube.get(int(r[12]),(None,None,None))
       for r in rows if isinstance(r[12],(float,int))}
 bridge={r[0] for r in rows if r[7]=="GIS"}
 assert len(bridge)==26
 return labels,map2,bridge

def get_published(ws):
 rows=list(ws.iter_rows(min_row=4,values_only=True))
 counts=Counter(r[0] for r in rows)
 return {r[0]:(float(r[6]),float(r[7])) for r in rows if r[0] and counts[r[0]]==1}

def abundances(ws,pub):
 rows=ws.iter_rows(min_row=2,values_only=True)
 h=next(rows)
 assert h[2]=='UniqueID' and h[1]=='50% Cutoff'
 ix=[i for i,f in enumerate(h) if str(f).startswith('b') and '.' in f and str(f)[1:3].isdigit()]
 assert len(ix)==286
 labels=[h[j] for j in ix]
 names=[];data=[]
 for row in rows:
  p=row[2]
  if not row[1] or p not in pub or p.split('|')[0] in OMIT:continue
  y=[row[j] for j in ix]
  if not all(isinstance(z,(int,float)) and z>0 for z in y):continue
  data.append(y)
  names.append(p)
 assert len(set(names))==len(names)
 return labels,names,np.log2(np.array(data,dtype=np.float64))

def norms(x,cols,bridge):
 # Center proteins globally, then within batch over non-bridge channels,
 # then center samples. This is a transparent median-polish approximation.
 v=x-np.median(x,axis=1)[:,None]
 blocks=[]
 for batch in sorted({c.split('.')[0] for c in cols}):
  all_idx=[j for j,c in enumerate(cols) if c.split('.')[0]==batch]
  usable=[j for j in all_idx if cols[j] not in bridge]
  assert len(all_idx)==11 and len(usable)==10
  blocks.append((all_idx,usable))
 for _ in range(35):
  previous=v.copy()
  for ii,jj in blocks:
   v[:,ii]-=np.median(v[:,jj],axis=1)[:,None]
  v-=np.median(v,axis=0)[None,:]
  if np.mean((previous-v)**2)<1.e-13:break
 return v

def run(folder,download):
 m=source(folder,1,download)
 current,tube,gis=workbook_metadata(m.worksheets[1]);m.close()
 w=source(folder,0,download)
 pub={reg:get_published(w.worksheets[key]) for reg,key in [('BA6',1),('BA37',2)]}
 cols,proteins,x=abundances(w.worksheets[19],pub['BA37'].keys() & pub['BA6'].keys())
 w.close()
 assert set(cols)==set(current)
 v=norms(x,cols,gis)
 out=csv.writer(sys.stdout,delimiter='\t',lineterminator='\n')
 out.writerow(['orden','region','contraste','m','pares','mismo_lote','r','acuerdo','top','n_top'])
 for kind,mapping in [('fila',current),('tubo',tube)]:
  records=[mapping.get(c,(None,None,None)) for c in cols]
  complete={r[0] for r in records if r[2] in ('Control','AD','AsymAD')}
  pairs=[[i for i,(p,z,g) in enumerate(records) if p==case and g in ('Control','AD','AsymAD')] for case in complete]
  pairs=[p for p in pairs if len(p)==2]
  assert all(records[i][1]!=records[j][1] for i,j in pairs)
  same=sum(cols[i].split('.')[0]==cols[j].split('.')[0] for i,j in pairs)
  for region in ['BA37','BA6']:
   def means(group):
    take=[j for j,(_,z,g) in enumerate(records) if z==region and g==group]
    return np.mean(v[:,take],axis=1)
   for k,group in enumerate(['AsymAD','Control']):
    computed=means(group)-means("AD")
    published=np.array([pub[region][k0][k] for k0 in proteins])
    top=np.abs(published)>np.quantile(np.abs(published),.95)
    agree=published*computed>0
    out.writerow([kind,region,group,len(proteins),len(pairs),same,
                  '%.9f'%np.corrcoef(computed,published)[0,1],
                  '%.9f'%agree.mean(),'%.9f'%agree[top].mean(),int(top.sum())])

if __name__=="__main__":
 ap=argparse.ArgumentParser(description=__doc__)
 ap.add_argument("folder",type=Path)
 ap.add_argument("--download",action="store_true",help="Retrieve both original workbooks if missing")
 args=ap.parse_args()
 run(args.folder,args.download)
