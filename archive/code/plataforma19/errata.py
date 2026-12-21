from pathlib import Path
import hashlib,csv
root=Path(__file__).parent.resolve()
B=root.parent/'neuronas17'
names=['pagina.html','../../outputs/Neuronas_Seattle_20261217.html']
m=B/'manifiesto.tsv'
before=m.read_bytes()
u=before.decode('utf-8')
r={x['ruta_desde_neuronas17']:x for x in csv.DictReader(u.splitlines(),delimiter='\t')}
changes=[]
for s in names:
 f=B/s
 x=f.read_bytes();sha=hashlib.sha256(x).hexdigest()
 assert r[s]['SHA256']==sha and r[s]['bytes']==str(len(x))
 old='Los cuatro primeros se muestran por magnitud.'.encode()
 new='Se muestran cuatro de los cinco primeros por magnitud. AC005519.1 ocupa el cuarto puesto (r = +0,524) y CCDC18 el quinto.'.encode()
 if x.count(new)==1:continue
 assert x.count(old)==1
 y=x.replace(old,new)
 line=s+'\t'+str(len(x))+'\t'+sha
 assert u.count(line)==1
 u=u.replace(line,s+'\t'+str(len(y))+'\t'+hashlib.sha256(y).hexdigest())
 changes.append((f,y))
if changes:
 assert len(changes)==2
 dst=root/'manifiesto17_previo.tsv'
 if not dst.exists():dst.write_bytes(before)
 for f,y in changes:f.write_bytes(y)
 m.write_bytes(u.encode('utf-8'))
print(len(changes),'correcciones de texto',len(r),'archivos inventariados.')
