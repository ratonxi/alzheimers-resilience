from pathlib import Path
import csv,os,hashlib,collections,json,sys
root=Path(__file__).parent.resolve()
os.chdir(root)
def rel(p):
 try: return os.path.relpath(p.resolve(),root).replace('\\','/')
 except ValueError:return p.resolve().as_posix()
def sha(p):
 with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def leer(p,sep='\t'):
 with open(p,encoding='utf-8-sig',newline='') as f:
  for row in csv.DictReader(f,delimiter=sep):yield {k.lower():v for k,v in row.items()}
def escribir(p,cols,records):
 with open(p,'w',encoding='utf-8-sig',newline='') as f:
  w=csv.writer(f,delimiter='\t');w.writerow(cols);w.writerows(records)
sources={}
def alta(path,cohort,n,digest,url,estado='descarga',info='datos o documentación'):
 p=Path(path);r=rel(p)
 assert p.is_file() and p.stat().st_size==int(n),(r,n)
 assert len(digest)==64 and url.startswith(('https://','http://','ftp://')),(p,url)
 if r in sources:
  assert sources[r][4]==digest
  return
 sources[r]=[cohort,estado,r,int(n),digest,url,info]
for file,section in [('sea/descargas.tsv','Seattle SEA-AD'),('sea/nucleos/descargas.tsv','Seattle · núcleos'),('sea/regiones.tsv','Seattle · matrices regionales'),('sea/validacion_externa/descargas.tsv','Hipocampo y Edimburgo'),('replica/manifest.tsv','Allen y series GEO'),('replica/manifest_sueno.tsv','Lieja'),('atlas/manifest.tsv','TACA'),('ndan/manifest.tsv','Huang'),('chicago/archivos.tsv','Chicago'),('lcm/archivos.tsv','Microdisección')]:
 for a in leer(file):
  if 'url' in a and not a['url']: continue
  p=Path(file).parent/(a.get('ruta') or a.get('archivo'))
  estado='reutilizado' if 'reutilizado' in a.get('origen','') else 'descarga'
  alta(p,section,a['bytes'],a['sha256'],a.get('url') or a['origen'],estado,a.get('alcance','datos o documentación'))
for group in ['genetica','mit','mount','complementos','glico']:
 with open(group+'/origen.tsv',encoding='utf-8-sig',newline='') as f:
  for r in csv.reader(f,delimiter='\t'):
   alta(r[0],group,r[1],r[2],r[3])
for a in leer('../hito/fuentes.csv',';'):
 if a['archivo'] in ['GSE84422_96.gz','GPL96.gz','donors.xlsx','cog.xlsx','qPath.xlsx']:
  alta(Path('../hito')/a['archivo'],'Hito 1',a['bytes'],a['sha256'],a['url'],'reutilizado')
for a in leer('../hito3/fuentes.csv',';'):
 if a['fichero'].startswith('File'):
  alta(Path('../hito3/fuentes')/a['fichero'],'Edimburgo',a['bytes'],a['sha256'],a['origen'],'reutilizado')
for p,group,url in [('../hito/GSE84422_570.gz','Hito 1','https://ftp.ncbi.nlm.nih.gov/geo/series/GSE84nnn/GSE84422/matrix/GSE84422-GPL570_series_matrix.txt.gz'),('../pentraxin/NRN1_mmc11.xlsx','Neuritina','https://ars.els-cdn.com/content/image/1-s2.0-S153594762300052X-mmc11.xlsx')]:
 alta(p,group,Path(p).stat().st_size,sha(Path(p)),url,'reutilizado')
records=sorted(sources.values(),key=lambda x:(x[1]=='descarga',x[2]))
seen={}
for v in records:
 previous=seen.setdefault(v[4],v[2])
 v.append(previous if previous!=v[2] else '')
if '--integral' in sys.argv:
 for j,v in enumerate(records):
  assert sha(Path(v[2]))==v[4],v[2]
  if j%300==0:print(j,flush=True)
escribir('fuentes.tsv',['bloque','estado','ruta','bytes','sha256','url','contenido','copia_exacta_de'],records)
summary=[]
for k in sorted(set(r[0] for r in records)):
 rows=[r for r in records if r[0]==k]
 summary.append([k,len(rows),sum(r[3] for r in rows),sum(r[1]=='descarga' for r in rows),sum(r[3] for r in rows if r[1]=='descarga'),sum(bool(r[7]) for r in rows)])
escribir('resumen_fuentes.tsv',['bloque','archivos','bytes','archivos_descargados','bytes_descargados','copias_exactas'],summary)
print('registros',len(records),'huellas',len(seen),'bytes',sum(v[3] for v in records),'descargas',sum(v[1]=='descarga' for v in records),'bytes descargados',sum(v[3] for v in records if v[1]=='descarga'))
print('discordancias de ruta o tamaño',0)
