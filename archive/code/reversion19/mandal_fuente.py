from origenes import *
import json
def record():
 p=public('zenodo_19633113.json','https://zenodo.org/api/records/19633113')
 return json.loads(p.read_bytes())
def code_source():
 j=record()
 for f in j.get('files',[]):
  name=f['key'];print(name,f['size'],flush=True)
  if not (name.lower().endswith(('.ipynb','.r','.py','.rmd')) and '/' not in name):continue
  url=f'https://zenodo.org/records/19633113/files/{name}?download=1'
  try:p=public('mandal__'+name,url,md5=f['checksum'].split(':')[-1])
  except Exception:p=public('mandal__'+name,f['links']['self'],md5=f['checksum'].split(':')[-1])
if __name__=='__main__':code_source()
