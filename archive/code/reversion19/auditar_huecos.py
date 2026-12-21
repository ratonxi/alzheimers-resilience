"""Independent, aggregate-first reanalysis of Hurst Supplementary Table 19 and PXD040224.
Python >=3.10, NumPy, openpyxl and companion auditar_pxd040224.py. Run without -O.
Usage: python auditar_huecos.py ./fuentes --download --output verificado.json
       python auditar_huecos.py ./fuentes --protein-file "...Proteins.txt" --hgnc-file "...2020-07-01.txt"
Downloads are opt-in. The remote archive is read via a single member's published byte range.
No patient IDs or clinical fields are exported. With --matrix only, save normalized intensities per technical channel to a new local file.
"""
from pathlib import Path
import argparse, csv, hashlib, io, json, os, re, struct, time, urllib.request, zlib
import numpy as np
from auditar_pxd040224 import source,workbook_metadata,get_published,norms
BASE='https://ftp.pride.ebi.ac.uk/pride/data/archive/2023/07/PXD040224/'
ZIP=BASE+'Search-PD_multiconsensus.zip'
NAME='PD_multiconsensus/cgaiteri_26batchmulticoncensus_Proteins.txt'
OFFSET=1361810978
PACK=198467539
SIZE=1469501816
CRC=0x535db026
SHA='00e1fe2cdadd952dfc4fa40778b1c10d982984b3cac90fa0ccaddd51bf96361b'
HGURL='https://storage.googleapis.com/public-download-files/hgnc/archive/archive/quarterly/tsv/hgnc_complete_set_2020-07-01.txt'
HGSHA='3dd1e1868ef503be401c909b71f6c99a21c8a0a187d173eb05ad36d6e7acadcd'
def digest(path):
 h=hashlib.sha256()
 with path.open('rb') as f:
  for block in iter(lambda:f.read(2**20),b''):h.update(block)
 return h.hexdigest()
def getrange(s,n):
 for i in range(4):
  try:
   req=urllib.request.Request(ZIP,headers={'Range':f'bytes={s}-{s+n-1}','Accept-Encoding':'identity'})
   with urllib.request.urlopen(req,timeout=140) as r:
    if r.status!=206 or not r.headers.get('Content-Range','').startswith(f'bytes {s}-{s+n-1}/'):
     raise ValueError('El servidor no respeta los rangos del archivo de referencia')
    b=r.read(n+1)
    if len(b)!=n:raise OSError('Longitud de bloque incompleta')
    return b
  except OSError:
   if i==3:raise
   time.sleep(2**i)
def get_start():
 h=getrange(OFFSET,1024)
 data=struct.unpack_from('<4s5H3I2H',h)
 if data[0]!=b'PK\x03\x04' or data[3]!=8 or h[30:30+data[-2]].decode('UTF-8')!=NAME:
  raise ValueError('Versión del archivo incompatible')
 return OFFSET+30+data[-2]+data[-1]
def download_member(path):
 start=get_start()
 z=zlib.decompressobj(-15)
 part=path.with_suffix('.tmp.'+str(os.getpid()))
 size=0;crc=0
 with part.open('xb') as f:
  for s in range(0,PACK,4*2**20):
   b=getrange(start+s,min(4*2**20,PACK-s))
   while b:
    raw=z.decompress(b,2*2**20)
    b=z.unconsumed_tail
    size+=len(raw);crc=zlib.crc32(raw,crc)
    if size>SIZE:raise ValueError('Tamaño inesperado')
    f.write(raw)
  if z.flush() or not z.eof or z.unused_data or size!=SIZE or crc!=CRC:raise ValueError('CRC o longitud erróneos')
 if digest(part)!=SHA:raise ValueError('SHA incorrecta')
 part.replace(path)
def study_rows(book):
 t=book.worksheets[19].iter_rows(min_row=2,values_only=True)
 h=next(t)
 assert h[1:3]==('50% Cutoff','UniqueID') and h[7]=='Accession'
 ix=[i for i,f in enumerate(h) if re.fullmatch(r'b\d\d\.\d{3}[NC]?',str(f))]
 assert len(ix)==286
 cols=[h[i] for i in ix]
 records={}
 for row in t:
  name=row[7]
  assert name and name not in records
  assert row[2].split('|')[-1]==name
  r=[row[j] for j in ix]
  assert all(s in (None,'NA','') or isinstance(s,(int,float)) and s>0 for s in r)
  vals=np.array([v if isinstance(v,(int,float)) else np.nan for v in r])
  records[name]=(row[2],bool(row[1]),vals)
 assert len(records)==10426
 return cols,records
def pd_values(path,cols,records):
 if digest(path)!=SHA:raise ValueError('Versión de Proteins.txt incorrecta')
 data={}
 pat=re.compile(r'^Abundances \(Normalized\): F(\d+): (\d+[NC]?),')
 with path.open(encoding='UTF-8-sig',newline='') as f:
  t=csv.reader(f,delimiter='\t')
  h=next(t)
  fields={}
  for i,s in enumerate(h):
   m=pat.search(s)
   if m:
    key='b%02d.%s'%(int(m[1]),m[2])
    assert key not in fields
    fields[key]=i
  assert set(cols)==set(fields)
  j=h.index('Accession');k=h.index('Master');q=h.index('Protein FDR Confidence: Combined')
  ix=[fields[c] for c in cols]
  for row in t:
   if row[j] not in records:continue
   assert row[j] not in data and row[k]=='IsMasterProtein' and row[q]=='High'
   data[row[j]]=np.array([float(row[i]) if row[i] else np.nan for i in ix])
 assert data.keys()==records.keys()
 return np.stack([data[g] for g in records])
def catalog(path,records,selected,gap):
 if digest(path)!=HGSHA:raise ValueError('Versión de HGNC incorrecta')
 u={}
 with path.open('r',encoding='UTF-8-sig',newline='') as f:
  for x in csv.DictReader(f,delimiter='\t'):
   for ac in x['uniprot_ids'].split('|'):
    if ac:u.setdefault(ac,[]).append(x['symbol'])
 out={k:[0,0] for k in ['igual','distinto','no_evaluable']}
 for i,(ac,(label,flag,_)) in enumerate(records.items()):
  if not selected[i]:continue
  k='no_evaluable'
  if ac in u and len(u[ac])==1:
   k='igual' if u[ac][0]==label.split('|')[0] else 'distinto'
  out[k][0]+=1
  out[k][1]+=int(gap[i])
 return out
def getting(folder,k,download):
 for j in range(5):
  try:return source(folder,k,download)
  except OSError:
   if not download or j==4:raise
   time.sleep(2**j)
def run(folder,path,hg,download,matrix=None):
 if download:folder.mkdir(exist_ok=True,parents=True)
 if path is None:
  path=folder/Path(NAME).name
  if not path.exists() and download:download_member(path)
 if hg is None:
  hg=folder/HGURL.split('/')[-1]
  if not hg.exists() and download:
   with urllib.request.urlopen(HGURL,timeout=90) as r:
    b=r.read(30*2**20)
    if hashlib.sha256(b).hexdigest()!=HGSHA:raise ValueError('Datos HGNC distintos')
    hg.write_bytes(b)
 ref=getting(folder,0,download)
 pub={region:get_published(ref.worksheets[j]) for j,region in [(1,'BA6'),(2,'BA37')]}
 cols,records=study_rows(ref)
 ref.close()
 d=getting(folder,1,download)
 direct,tube,bridge=workbook_metadata(d.worksheets[1]);d.close()
 assert set(cols)==set(direct)
 a=np.stack([r[2] for r in records.values()])
 b=pd_values(path,cols,records)
 assert a.shape==b.shape==(10426,286)
 m=np.isfinite(a);n=np.isfinite(b)
 assert (b[n]>0).all() and (n[m]).all() and np.array_equal(a[m],b[m])
 extra=n&~m
 sel=np.array([t[1] for t in records.values()]);gap=extra.any(axis=1)
 assert not (gap&m.any(axis=1)).any()
 full=n.all(axis=1)
 both=pub['BA6'].keys()&pub['BA37'].keys()
 names=np.array([v[0] for v in records.values()])
 use=sel&full&np.isin(names,list(both))
 idx=gap[use]
 assert set(names[sel&gap])<=both
 out=dict(filas=len(a),canales=b.shape[1],comunes=int(m.sum()),extra=int(extra.sum()),total=int(n.sum()),filas_vacias=int((~m.any(axis=1)).sum()),filas_con_recuperacion=int(gap.sum()),marcadas=int(sel.sum()),vacias_marcadas=int((sel&~m.any(axis=1)).sum()),filas_nuevas_aceptadas=int((sel&gap).sum()),valores_nuevos_aceptados=int(extra[sel].sum()),completas_nuevas=int(idx.sum()),presentes_en_dos_tablas=int((sel&gap&np.isin(names,list(both))).sum()))
 out['hgnc_total_y_vacias']=catalog(hg,records,sel,gap)
 v=norms(np.log2(b[use]),cols,bridge)[idx]
 out['contrastes']=[]
 for how,info in [('tubo',tube),('fila',direct)]:
  labels=[info.get(c,(None,None,None)) for c in cols]
  for region in ['BA6','BA37']:
   def avg(k):
    return v[:,[j for j,(_,z,g) in enumerate(labels) if z==region and g==k]].mean(axis=1)
   for i,comp in enumerate(['AsymAD','Control']):
    est=avg(comp)-avg('AD')
    obs=np.array([pub[region][nm][i] for nm in names[use][idx]])
    top=abs(obs)>np.percentile(abs(obs),95)
    out['contrastes'].append(dict(metodo=how,region=region,contraste=comp,n=len(est),r=float(np.corrcoef(est,obs)[0,1]),acuerdos=int((est*obs>0).sum()),extremos=int(top.sum()),extremos_iguales=int((est[top]*obs[top]>0).sum())))
 if matrix is not None:
  import gzip
  with gzip.open(matrix,'xt',encoding='utf-8',newline='') as h:
   wr=csv.writer(h,delimiter='\t',lineterminator='\n')
   wr.writerow(['accession','unique_id','cutoff','recovered']+cols)
   for i,ac in enumerate(records):
    wr.writerow([ac,names[i],int(sel[i]),int(gap[i])]+[str(v) if np.isfinite(v) else 'NA' for v in b[i]])
 return out
if __name__=='__main__':
 arg=argparse.ArgumentParser(description=__doc__)
 arg.add_argument('folder',type=Path);arg.add_argument('--download',action='store_true')
 arg.add_argument('--protein-file',type=Path);arg.add_argument('--hgnc-file',type=Path);arg.add_argument('--output',type=Path)
 arg.add_argument('--matrix',type=Path,help='Optional file.tsv.gz with per-channel measurements for local use. Must not exist.')
 opt=arg.parse_args()
 if not __debug__:raise SystemExit('Ejecutar sin -O')
 res=run(opt.folder,opt.protein_file,opt.hgnc_file,opt.download,opt.matrix)
 txt=json.dumps(res,allow_nan=False,indent=2,ensure_ascii=False)
 if opt.output:opt.output.write_text(txt+'\n',encoding='utf8')
 print(txt)
