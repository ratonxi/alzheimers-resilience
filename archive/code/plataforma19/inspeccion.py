from pathlib import Path
import csv,requests
B=Path('../datos16/sea')
mtg='MTG/RNAseq/SEAAD_MTG_RNAseq_all-nuclei_metadata.2026-06-22.csv'
spat='middle-temporal-gyrus/combined_anndata_object/SEAAD_MTG_MERFISH.2024-12-11.h5ad'
def link(t,clave):
 with (B/('sea-ad-'+t+'.tsv')).open(encoding='utf-8-sig') as f:
  return next(r for r in csv.DictReader(f,delimiter='\t') if r['clave']==clave)
s=link('spatial-transcriptomics',spat)
n=link('single-cell-profiling',mtg)
if __name__=='__main__':
 for row in [s,n]:
  with requests.get(row['url'],headers={'Range':'bytes=0-4095'},timeout=16,stream=True) as resp:
   print(resp.status_code,resp.headers.get('Content-Range'),resp.headers.get('ETag'))
   dat=next(resp.iter_content(4096))
   if row==n:print(dat.split(b'\n')[0][-900:])
   else:print(dat[:20])
