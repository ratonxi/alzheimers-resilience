from bajar import *
def regfiles():
 with (B/'sea'/'sea-ad-single-cell-profiling.tsv').open(encoding='utf-8-sig') as fh:
  for row in csv.DictReader(fh,delimiter='\t'):
   k=row['clave'];fn=k.split('/')[-1]
   if k.count('/')==2 and fn.startswith('SEAAD_') and fn.endswith('_RNAseq_final-nuclei.2026-06-22.h5ad'):
    code=fn.split('_')[1]
    files[code]=fn;M[code]=row
regfiles()
def source(code):
 path=DATA.parent/'resiliencia_20261216'/'regiones'/files[code]
 return path if path.exists() else DATA/files[code]
if __name__=='__main__':
 for code in sys.argv[1:]:
  assert code in ['STG','DFC']
  if not source(code).exists() or source(code)==DATA/files[code]:
   n=int(M[code]['bytes']);assert int(M[code]['etag'].split('-')[1])==(n+chunk-1)//chunk
   download(code)
