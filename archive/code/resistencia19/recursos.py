from pathlib import Path
import sys,csv,hashlib,requests,os,time
D=Path(__file__).parent.resolve()
B=D.parent/'datos16'
R=D/'res';R.mkdir(exist_ok=True)
DATA=Path('data/resistencia_20261219')
DATA.mkdir(exist_ok=True)
sys.path.insert(0,str(B/'vendor'))
files={'RNA':'SEAAD_MTG_RNAseq_all-nuclei.2026-06-22.h5ad','ATAC':'SEAAD_MTG_ATACseq_all-nuclei.2026-12-08.h5ad','rna_csv':'SEAAD_MTG_RNAseq_all-nuclei_metadata.2026-06-22.csv','atac_csv':'SEAAD_MTG_ATACseq_all-nuclei.2026-12-08.csv','MER':'SEAAD_MTG_MERFISH.2024-12-11.h5ad'}
def links():
 out={}
 for what in ['single-cell-profiling','spatial-transcriptomics']:
  with (B/'sea'/('sea-ad-'+what+'.tsv')).open(encoding='utf-8-sig') as f:
   for row in csv.DictReader(f,delimiter='\t'):
    path=row['clave']
    if path.startswith(('MTG/','middle-temporal-gyrus/combined_anndata_object/')) and path.count('/')==2:
     for code,file in files.items():
      if path.split('/')[-1]==file:out[code]=row
 assert len(out)==len(files)
 return out
M=links()
if __name__=='__main__':
 for key,row in M.items():
  with requests.get(row['url'],headers={'Range':'bytes=0-4095'},stream=True,timeout=20) as r:
   print(key,r.status_code,r.headers.get('Content-Range'),r.headers.get('ETag'),r.headers.get('ETag','').strip('"')==row['etag'])
   if key.endswith('csv'):
    cols=next(r.iter_content(4096)).split(b'\n')[0].decode('utf-8-sig').split(',')
    print(cols[:5],cols[-18:])
