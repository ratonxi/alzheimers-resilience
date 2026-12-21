"""Descarga la referencia GENCODE 19 GRCh37.p13. Se comprueba la huella MD5 publicada."""
from pathlib import Path
import csv,hashlib,gzip,requests,re,datetime
from collections import Counter
base=Path(__file__).resolve().parent
raw=base/'referencia'
raw.mkdir(exist_ok=True)
URL='https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_19/'
GTF='gencode.v19.annotation.gtf.gz'
def write(name,rows):
 with (base/name).open('w',encoding='utf-8-sig',newline='') as h:
  w=csv.writer(h,delimiter='\t',lineterminator='\n')
  w.writerows(rows)
def sha(f,algo='sha256'):
 h=hashlib.new(algo)
 with f.open('rb') as r:
  for b in iter(lambda:r.read(1048576),b''):h.update(b)
 return h.hexdigest()
def get(n):
 p=raw/n
 if not p.exists():
  tmp=raw/(n+'.tmp')
  with requests.get(URL+n,stream=True,timeout=(15,120)) as r:
   r.raise_for_status()
   with tmp.open('wb') as h:
    for block in r.iter_content(1024*1024):h.write(block)
  tmp.replace(p)
 return ['referencia/'+n,datetime.datetime.fromtimestamp(p.stat().st_mtime).date().isoformat(),p.stat().st_size,sha(p),URL+n]
def build():
 manifest=[get(f) for f in ('MD5SUMS',GTF)]
 d={t[1]:t[0] for t in (l.split() for l in (raw/'MD5SUMS').read_text().splitlines()) if len(t)==2}
 assert sha(raw/GTF,'md5')==d[GTF]=='bd83e28270e595d3bde6bfcb21c9748f'
 write('referencia/origen.tsv',[['ruta','fecha','bytes','SHA256','url']]+manifest)
 rows=[];skips=Counter()
 with gzip.open(raw/GTF,'rt',encoding='utf-8') as g:
  for l in g:
   if l.startswith('#') or '\tgene\t' not in l:continue
   chrom,source,kind,left,right,score,strand,frame,props=l.strip().split('\t')
   if kind!='gene':continue
   a=dict(re.findall(r'(\w+) "([^"]+)"',props))
   rawid=a['gene_id']
   gid=re.sub(r'\.\d+$','',rawid)
   if not re.fullmatch(r'ENSG\d+',gid):skips[rawid[:5]]+=1;continue
   assert int(left)>0 and int(left)<=int(right)
   rows.append([gid,a['gene_name'],chrom.removeprefix('chr'),int(left),int(right),strand,a['gene_type'],rawid])
 counts=Counter(r[0] for r in rows)
 print('filas',len(rows),'ENSG',len(counts),'repetidos',sum(n>1 for n in counts.values()),'no_ENSG',skips,'cromosomas',Counter(r[2] for r in rows))
 write('referencia/genes_grch37.tsv',[['ENSG','gen','chr','inicio','fin','hebra','biotipo','id_original']]+sorted(rows))
if __name__=='__main__':build()
