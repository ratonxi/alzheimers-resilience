from comun import *
from cohortes_abiertas import DIR
import tarfile,io,gzip
s=DIR/'GSE147528'
with tarfile.open(s/'GSE147528_RAW.tar','r:') as t:
 with h5py.File(io.BytesIO(t.extractfile(t.getmembers()[0]).read()),'r') as h:
  print(h.keys())
  for k in h:
   ii=h[k];print(k,list(ii.keys())[:14],ii['shape'][:])
   if 'genes' in ii:print(ii['genes'][:3],ii['gene_names'][:3])
print(pd.read_csv(DIR/'GSE220442'/'GSE220442_metadata.csv.gz',nrows=2).iloc[:,:10].to_string(index=False))
