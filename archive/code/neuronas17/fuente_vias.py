from pathlib import Path
import requests,hashlib
D=Path('referencia');D.mkdir(exist_ok=True)
for nm in ['c2.cp.reactome','c5.go.bp','h.all']:
 fn=nm+'.v2025.1.Hs.symbols.gmt'
 url='https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2025.1.Hs/'+fn
 p=D/fn
 if not p.exists():
  try:
   res=requests.get(url,timeout=22)
   print(res.status_code,fn,len(res.content),res.text[:65])
   if res.ok and res.text.count('\t')>2000:p.write_bytes(res.content)
  except Exception as e:print(e)
 if p.exists():
  print(len(p.read_text(encoding='utf8').splitlines()))
  (D/(fn+'.origen')).write_text(url+'\n'+hashlib.sha256(p.read_bytes()).hexdigest()+'\n',encoding='utf8')
