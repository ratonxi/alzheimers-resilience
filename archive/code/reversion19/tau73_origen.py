from origenes import public,save_rows
from pathlib import Path
import json,re,time,sys
D=Path(__file__).parent.resolve()
F=D/'fuentes'
def source(a):
 return 'R72_zen_'+str(a)+'.json'
def obtain(num):
 meta=public(source(num),'https://zenodo.org/api/records/'+str(num),root=F)
 index=json.loads(meta.read_bytes());assert index['id']==num
 sel=[x for x in index['files']if x['key'].endswith(('.m','.txt','.xls'))]
 rows=[('archivo','nombre','url','md5','bytes')]
 seen=set()
 for x in sorted(sel,key=lambda y:y['key']):
  assert x['size']<1000000
  name='tau73_'+str(num)+'_'+re.sub('[^0-9A-Za-z._-]','_',x['key'])
  assert name not in seen;seen.add(name)
  assert x['links']['self'].startswith('https://zenodo.org/api/records/'+str(num)+'/files/')
  checks=x['checksum'].split(':')
  assert checks[0]=='md5'
  for j in range(4):
   try:
    f=public(name,x['links']['self'],root=F,limit=1000000,md5=checks[1])
    assert f.stat().st_size==x['size']
    break
   except Exception as e:
    if j==3:print('Falta',name,str(e)[:140],flush=True);break
    time.sleep(3+j*5)
  else:raise AssertionError
  if not (F/name).exists():continue
  rows.append((name,x['key'],x['links']['self'],checks[1],x['size']))
  print(name,x['size'],flush=True)
 assert len(rows)==len(sel)+1,(len(rows),len(sel))
 save_rows(D/'res'/('tau73_indice_'+str(num)+'.tsv'),rows)
if __name__=='__main__':
 for n in sys.argv[1:]:obtain(int(n))
