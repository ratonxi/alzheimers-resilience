from regiones import *
def subset():
 with (B/'sea'/'sea-ad-single-cell-profiling.tsv').open(encoding='utf-8-sig') as fh:
  for row in csv.DictReader(fh,delimiter='\t'):
   k=row['clave'];fn=k.split('/')[-1]
   if k.startswith('Multiregion_2026/subclass_objects/SEAAD_Sst_') and fn.endswith('.h5ad'):
    code='Sst_'+('ATAC' if 'ATACseq' in k else 'RNA')
    assert code not in files
    files[code]=fn;M[code]=row
subset()
if __name__=='__main__':
 for code in sys.argv[1:]:
  assert code in ['Sst_ATAC','Sst_RNA']
  print(code,M[code]['bytes'],M[code]['etag'],flush=True)
  n=int(M[code]['bytes']);assert int(M[code]['etag'].split('-')[1])==(n+chunk-1)//chunk
  download(code)
