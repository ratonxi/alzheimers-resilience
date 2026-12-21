"""Read the public numerical data without importing any external NWB extensions. Never open external movies."""
from c74_local import *
from collections import defaultdict, Counter
from datetime import datetime
import pandas as pd
def out(v,k):
 if not isinstance(v,pd.DataFrame):v=pd.DataFrame(v)
 assert not any(c in v for c in ('gid','global_cell_id','animal','who','identificador','mouse','cell','component_row','row','clave','i','sub'))
 dest=R/('c74_'+k+'.tsv')
 tmp=dest.with_suffix('.nuevo.tsv')
 v.to_csv(tmp,index=False,sep='\t',lineterminator='\n');tmp.replace(dest)
def table(k):return pd.read_csv(R/('c74_'+k+'.tsv'),sep='\t')
def info(i):
 x=listed()[i]
 m=re.fullmatch(r'sub-([A-Za-z0-9]+)/sub-\1_ses-([A-Z]+)-\1-(S\d+)_(behavior\+image\+ophys|ophys)\.nwb',x['path'])
 assert m and (m.group(4)=='ophys')==(i%2==1),x['path']
 return m.group(1,2,3)
def readv(v):
 if v.dtype.kind=='O':return v.asstr()[:].astype('U')
 return v[:]
def digest_a(a):
 return digest(np.ascontiguousarray(a).view('u1'))
def hash_rows(o):
 h=hashlib.sha256()
 for i in range(0,len(o),32):
  h.update(np.ascontiguousarray(o[i:i+32]).view('u1'))
 return h.hexdigest()
def local(i):return C/'parsed'/f'{i:03}.npz'
def load(i):
 with np.load(local(i),allow_pickle=False) as t:return dict(t)
def seconds(g):
 if 'timestamps'in g:return g['timestamps'][:]
 s=g['starting_time']
 return np.arange(len(g['data']))/float(s.attrs['rate'])+float(s[()])
def pin(i):
 assert i%2==0
 if local(i).exists():return
 one(i,False)
 name,kind,step=info(i)
 with h5py.File(path(i),'r')as f:
  def val(k):return str(f[k].asstr()[()])
  assert val('general/session_id')==f'{kind}_{name}_{step}'
  dob=datetime.fromisoformat(val('general/subject/date_of_birth'))
  when=datetime.fromisoformat(val('session_start_time'))
  gene=val('general/subject/genotype')
  assert gene in ('5xFAD hemizygous','wild type'),gene
  desc=val('general/subject/description')
  arm=('MK'if 'MK-801'in desc else 'sal'if 'saline'in desc else'otro')
  sex=val('general/subject/sex');assert sex in ('F','M')
  item=dict(kind=kind,step=step,gen='FAD'if gene.startswith('5')else'WT',arm=arm,sex=sex,
          age=(when.date()-dob.date()).days,date=when.date().toordinal(),time=when.timestamp())
  a=f['processing/ophys/ImageSegmentation'];p=a['PlaneSegmentation'];g=a['PlaneSegmentationRegistration']
  ev=f['processing/ophys/Fluorescence/events'];tr=f['processing/ophys/Fluorescence/C']
  assert np.array_equal(ev['timestamps'][:],tr['timestamps'][:])
  ids=p['id'][:];assert np.array_equal(ids,np.arange(len(ids)))
  tag=f'{name}_{kind}_'
  hits=p['global_cell_id'].asstr()[:]
  assert all(s==''or s.startswith(tag)and s[len(tag):].isdigit()for s in hits)
  gid=np.array([int(x[len(tag):])if x else 0 for x in hits],np.int32)
  assert len(set(gid[gid>0]))==sum(gid>0)
  accepted=p['accepted'][:].astype(bool)
  assert not ((gid>0)&~accepted).any()
  row=g['component_row'][:]
  assert len(set(row))==len(row)and set(row)<=set(ids[accepted])
  t=ev['timestamps'][:].astype(float)
  assert len(t)>1000 and np.isfinite(t).all()
  eidx=ev['rois'][:];assert len(set(eidx))==len(eidx)and set(eidx)<=set(ids)
  assert ev['data'].shape==(len(t),len(eidx))
  assert np.array_equal(tr['rois'][:],ids) and tr['data'].shape==(len(t),len(ids))
  has=np.isin(ids,eidx)
  aa=[];bb=[];cc=[]
  for j in range(0,len(t),4096):
   y=ev['data'][j:j+4096]
   assert np.isfinite(y).all()
   ii,jj=np.where(y!=0)
   aa.append((ii+j).astype(np.int32));bb.append(eidx[jj]);cc.append(y[ii,jj])
  item.update(gid=gid,row=row,accepted=accepted,t=t,has=has,frame=np.concatenate(aa),com=np.concatenate(bb),strength=np.concatenate(cc))
  for col in ['cellmap_number','cnmf_component_idx','snr','noise_sn','r_value','decision','ml_keep_probability','delete','merge','center_x','center_y','events_per_min','area','edge_distance','event_snr']:
   if col in p:item[col]=readv(p[col])
  if 'ml_keep_probability'in p:
   assert np.array_equal(accepted,p['ml_keep_probability'][:]>=.72)
  m=f.get('analysis/cell_registration')
  if m is not None:
   keys=sorted(k for k in m if k!='id')
   mat=np.stack([m[k][:]for k in keys],axis=1)
   assert step in keys and np.array_equal(m['id'][:],np.arange(len(mat)))
   ix=mat[:,keys.index(step)];ix0=np.nonzero(ix)[0]
   assert all(len(set(r[r>0]))==sum(r>0)for r in mat.T)
   assert 'cellmap_number'in item
   assert np.array_equal(ix[gid[gid>0]-1],item['cellmap_number'][gid>0])
   assert np.array_equal(np.sort(gid[gid>0]),ix0+1)
   assert np.array_equal(row[ix[ix0]-1],np.where(gid>0)[0][gid[gid>0].argsort()])
   item.update(regcol=keys,regmat=mat)
  if kind=='OF':
   assert m is None and np.array_equal(gid[row],np.arange(1,len(row)+1))
   assert len(row)==sum(accepted)
   item['mask']=hash_rows(g['image_mask'])
   item['mask_raw']=hash_rows(p['image_mask'])
  pr=f.get('processing/ophys/event_properties')
  if pr is not None:
   item['events_list']=len(pr['roi'])
   item['events_list_neg']=int(np.sum(pr['amplitude_abs'][:]<0))
   code=lambda z,k:np.asarray(z,dtype='int64')*(len(ids)+2)+k
   assert np.array_equal(np.unique(code(pr['peak_frame'][:],pr['roi'][:])),np.sort(code(item['frame'],item['com'])))
  b=f['processing/behavior']
  if 'injection'in b:
   v=b['injection'];item['inject']=readv(v['drug']);item['inject_before']=v['seconds_from_session_start'][:]
  if 'Position'in b:
   xy=b['Position/xy'];a=xy['data'][:];s=seconds(xy)
   assert len(a)==len(s)and a.shape[1]==2 and np.isfinite(s).all()
   item.update(xy=a,bt=s)
  if 'BehavioralTimeSeries/speed'in b:
   sp=b['BehavioralTimeSeries/speed'];item.update(speed=sp['data'][:],st=seconds(sp))
  if 'arena_geometry'in b:
   a=b['arena_geometry'];names=readv(a['element'])
   k=re.search(r'Scale: ([\d.]+) px per cm along x, ([\d.]+) px',a.attrs['description'])
   if k and 'Arena'in names:
    pos=list(names).index('Arena');bounds=[]
    for j,key in enumerate(('x_px','y_px')):
     ix=np.r_[0,a[key+'_index'][:]]
     v=a[key][int(ix[pos]):int(ix[pos+1])]/float(k[j+1])
     bounds.append([np.nanmin(v),np.nanmax(v)])
    item['arena']=bounds
  for k in ('locomotion','walk','rest','center','walls','freezing','rear','injection','objects','object1','object2','object3','object4'):
   if k in b and 'start_time'in b[k]and 'stop_time'in b[k]:
    item[k]=np.stack([b[k+'/start_time'][:],b[k+'/stop_time'][:]],axis=1)
 dest=local(i);dest.parent.mkdir(exist_ok=True,parents=True)
 tmp=dest.with_suffix('.partial.npz')
 np.savez_compressed(tmp,**item);tmp.replace(dest)
def available(task=None):
 return [i for i in range(0,len(listed()),2)if path(i).exists()and path(i).with_suffix('.json').exists()and (task is None or info(i)[1]==task)]
def ready(task=None):
 return [i for i in available(task)if local(i).exists()]
def run(args):
 keys=available() if len(args)==0 else list(map(int,args))
 n=0
 for i in keys:
  if local(i).exists():continue
  try:pin(i)
  except Exception:
   print('Problema',i,info(i)[1:],flush=True);raise
  n+=1
  if n%10==0:print('Listas',n,'de',len(keys),flush=True)
 print('Cache',Counter(info(i)[1]for i in ready()),'NWB',len(available()),flush=True)
if __name__=='__main__':run(sys.argv[1:])
