from obtener import *
from urllib.parse import quote
import csv
def digest(p,alg='sha256'):
 with open(p,'rb') as f:return hashlib.file_digest(f,alg).hexdigest()
basic={'ds004856_README':'README','ds004856_dataset_description.json':'dataset_description.json','ds004856_participants.tsv':'participants.tsv','ds004856_participants.json':'participants.json','ds004856_CHANGES':'CHANGES','task-Scenes_events.json':'task-Scenes_events.json'}
for f in ['Template17_Amyloid.xlsx','Template18_Tau.xlsx','Template_Structural_MRI.xlsx']:
 basic[f]='derivatives/brainsummary/'+f
for f in ['Construct1_SpeedOfProcessing.xlsx','Construct2_WorkingMemory.xlsx','Construct4_EpisodicMemory.xlsx']:
 basic[f]='derivatives/cognition/'+f
basic={k:url+'/'+ds+'/'+v for k,v in basic.items()}
basic['Episodica_120.xlsx']='https://s3.amazonaws.com/openneuro.org/ds004856/cognition/Construct4_EpisodicMemory.xlsx?versionId=fayjT1Cwv1JCOXfXLOrH_iDyqbJ5X4MH'
for tag in ['1.2.0','1.3.0']:
 for fname in ['Construct2_WorkingMemory.xlsx','Construct4_EpisodicMemory.xlsx']:
  basic[tag+'_'+fname+'.txt']='https://raw.githubusercontent.com/OpenNeuroDatasets/ds004856/'+tag+('/derivatives' if tag=='1.3.0' else '')+'/cognition/'+fname
def pathfile(rel):
 if rel.startswith('bold/') and (b/'ruta_local_irm.txt').is_file():return Path((b/'ruta_local_irm.txt').read_text('utf8'))/Path(rel).name
 return b/rel
def manifest():
 ids=set(json.loads((P/'cohorte.json').read_text()));other=set(json.loads((P/'validacion.json').read_text()))
 files=[[k,v,''] for k,v in basic.items()]
 for f,n,tag in list_s3():
  sub=f.split('/')[1];wave3='/ses-wave3/' in f
  if not (sub in ids|other and ('/ses-wave2/' in f or wave3)):continue
  if wave3 and sub in other and not f.endswith('.tsv'):continue
  what='bold' if f.endswith('.nii.gz') else 'eventos'
  rel=what+'/'+Path(f).name
  assert pathfile(rel).stat().st_size==n
  files.append([rel,url+'/'+f,tag])
 def hashed(job):
  rel,source,tag=job
  path=pathfile(rel)
  h=hashlib.sha256()
  md=hashlib.md5()
  with path.open('rb') as stream:
   while chunk:=stream.read(2**20):
    h.update(chunk);md.update(chunk)
  if tag and '-' not in tag:assert md.hexdigest()==tag,rel
  return rel,source,path.stat().st_size,h.hexdigest()
 assert len(set(t[0] for t in files))==len(files)
 with ThreadPoolExecutor(4) as pool, (P/'origenes.csv').open('w',encoding='utf-8-sig',newline='') as h:
  w=csv.writer(h,delimiter=';');w.writerow(['fichero','origen','bytes','SHA256'])
  w.writerows(pool.map(hashed,files))
 print('Verificados',len(files),'archivos',sum(x[0].endswith('nii.gz') for x in files),'series')
def obtain():
 with (P/'origenes.csv').open(encoding='utf-8-sig') as file:jobs=list(csv.DictReader(file,delimiter=';'))
 def grab(row):
  dest=b/row['fichero']
  assert dest.resolve().is_relative_to(b.resolve())
  dest.parent.mkdir(exist_ok=True,parents=True)
  if dest.exists():
   assert dest.stat().st_size==int(row['bytes']) and digest(dest)==row['SHA256'],dest.name
   return
  for i in range(4):
   try:
    with requests.get(row['origen'],timeout=(16,100)) as response:
     response.raise_for_status()
     buf=response.content
     assert hashlib.sha256(buf).hexdigest()==row['SHA256']
     dest.write_bytes(buf);return
   except Exception as e:
    if i==3:raise
    time.sleep(i+2)
 with ThreadPoolExecutor(5) as pool:list(pool.map(grab,jobs))
if __name__=='__main__':
 if 'crear' in sys.argv:manifest()
 elif 'descargar' in sys.argv:obtain()
 else:print('Usar descargar para la reconstrucción desde las fuentes originales.')
