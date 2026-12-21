from cohortes_abiertas import *
import tarfile,gzip,io
for num in sys.argv[1:]:
 folder=DIR/('GSE'+num)
 paths=list(folder.glob('*.tar'))+list(folder.glob('*.tar.gz'))
 if not paths:continue
 with tarfile.open(paths[0],'r:*') as t:
  print(num)
  for m in t.getmembers()[:20 if num=='220442' else 4]:
   print(m.name,m.size)
   if not m.isfile() or not (m.name.endswith(('.txt','.gz','.tsv','.csv','.mtx','.h5'))):continue
   f=t.extractfile(m)
   if m.name.endswith('.gz'):f=gzip.GzipFile(fileobj=f)
   print(f.read(185))
