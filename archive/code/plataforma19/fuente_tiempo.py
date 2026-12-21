from pathlib import Path
import sys,requests,hashlib
sys.path.insert(0,str(Path('../datos16/vendor')))
from openpyxl import load_workbook
F=Path('referencia');F.mkdir(exist_ok=True)
name='41467_2026_68872_MOESM3_ESM.xlsx'
url='https://pmc-oa-opendata.s3.amazonaws.com/PMC13021938.1/'+name
f=F/name
if not f.exists():
 r=requests.get(url,timeout=22)
 r.raise_for_status()
 assert r.content[:2]==b'PK'
 f.write_bytes(r.content)
body=f.read_bytes()
(F/'origen.tsv').write_text('url\tbytes\tsha256\n'+url+'\t'+str(len(body))+'\t'+hashlib.sha256(body).hexdigest()+'\n',encoding='utf-8')
def leer():return load_workbook(f,read_only=True,data_only=True)
if __name__=='__main__':
 a=leer()
 for sh in a:
  print(sh.title,sh.max_row,sh.max_column)
  if '5' in sh.title or 'art' in sh.title.lower():
   for row in sh.iter_rows(max_row=4,values_only=True):print(str(row)[:400])
