from origenes import *
import json
ED='https://datashare.ed.ac.uk/server/api/core/'
ZEN='https://zenodo.org/api/records/'
ED_IDS=['1a2e4d9e-e2d6-43f0-bde6-0852ddc7f829', 'eb3ab19b-3603-40c5-8b63-bec488971c84', '20b21037-3a0d-41e0-8400-18384e27fb7c', 'd62e823e-2b5d-4e13-83bd-f767c5a8a59c', 'db35633e-2489-467b-ac31-71361cfe333e', '155c70f4-22b1-46b2-bf28-3edcb2bb4432', '6b86f03d-390a-4e91-8f74-eddf97947eb9']
ZEN_IDS=['5523860','5606203','4608775','10891892','4969716','22049821']
def meta(url,file):
 return json.loads(public(file+'.json',url).read_text(encoding='utf-8'))
def ed(k):
 a=meta(ED+'items/'+k+'/bundles','ed-'+k)
 i=next(y['uuid'] for y in a['_embedded']['bundles'] if y['name']=='ORIGINAL')
 c=meta(ED+'bundles/'+i+'/bitstreams?size=500','ed-files-'+k)
 return [(f['name'],f['sizeBytes'],ED+'bitstreams/'+f['uuid']+'/content',f['checkSum']['value'] if f['checkSum']['checkSumAlgorithm']=='MD5' else None) for f in c['_embedded']['bitstreams']]
def zen(k):
 c=meta(ZEN+str(k),'zen-'+str(k))
 return [(f['key'],f['size'],f['links']['self'],f['checksum'].split(':')[-1] if f['checksum'].startswith('md5:') else None) for f in c['files']]
def see(k):
 try:
  f=zen(k) if k.isnumeric() else ed(k)
  print(k[:7],len(f),sum(y[1] for y in f)/1.e6,[(z[0][:36],round(z[1]/1.e6,3)) for z in f if not z[0].endswith(('tiff','tif','bin','fcs','avi'))][:12],flush=True)
 except Exception as e: print(k[:7],str(e)[:108],flush=True)
def pick(k,pattern,limit=1_000_000_000):
 f=zen(k) if k.isnumeric() else ed(k);out=[]
 for i,(name,siz,url,h) in enumerate(f):
  if re.search(pattern,name):
   p=public((k[:7]+'_'+name).replace(' ','_'),url,limit=limit,root=C,md5=h,wait=130)
   assert p.stat().st_size==siz
   out.append(p)
 return out
if __name__=='__main__':
 with cf.ThreadPoolExecutor(4) as ex:list(ex.map(see,sys.argv[1:] or ED_IDS+ZEN_IDS))
