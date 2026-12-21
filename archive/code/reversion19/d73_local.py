"""Caché privada y control de tablas y relojes. Sin formas de onda, imágenes o demografía."""
from d73_nwb import *
def array(f,name):
 v=f[name]
 if v.dtype.kind=='O':return v.asstr()[:].astype('U')
 return v[:]
def trial(q,cols):
 return {col:array(q,col)for col in cols}
def get(num,index,down=True):
 a={}
 with Sparse(num,index,down) as s:
  with h5py.File(s,'r')as f:
   names=['loads','probe_in_out','response_accuracy']+['timestamps_'+k for k in ['FixationCross','Encoding1','Encoding1_end','Encoding2','Encoding2_end','Encoding3','Encoding3_end','Maintenance','Probe','Response']]
   pics=['PicIDs_'+k for k in ['Encoding1','Encoding2','Encoding3','Probe']]if num=='001187'else['loads'+k+'_PicIDs'for k in ['Enc1','Enc2','Enc3','Probe']]
   q=f['intervals/WM_trials'if num=='001187'else 'intervals/trials']
   a.update(trial(q,names))
   for k,col in zip(['A','B','C','P'],pics,strict=True):a[k]=array(q,col)
   if num=='001187' and 'intervals/LTM_trials'in f:
    q=f['intervals/LTM_trials']
    for col in ['PicIDs','load','new_old','num_times_shown','response_accuracy','confidence','timestamps_PicOnset','timestamps_Response']:
     if col in q:a['l_'+col]=array(q,col)
   z=f['general/extracellular_ephys/electrodes']
   sites=array(z,'location')
   u=f['units']
   a.update(trial(u,['spike_times_index','spike_times']))
   idx=array(u,'electrodes').astype(int)
   assert idx.min()>=0 and idx.max()<len(sites)
   a['area']=sites[idx];a['el']=idx
   for col in ['waveforms_mean_snr','waveforms_peak_snr','waveforms_isolation_distance']:
    if col in u:a[col]=array(u,col)
   av='acquisition/'+('events_WM'if num=='001187'else 'events')
   if av in f:
    a['ttl']=array(f[av],'data');a['clk']=array(f[av],'timestamps')
  assert a['spike_times_index'][-1]==len(a['spike_times'])and len(a['area'])==len(a['spike_times_index'])
  assert all(t.dtype.kind!='O'for t in a.values())
  return a,s.received
def withfile(num,index):
 return C/num/(str(index).zfill(3)+'.npz')
def readlocal(num,index):
 with np.load(withfile(num,index),allow_pickle=False)as f:return {k:f[k]for k in f}
def save(num,index,new=False):
 f=withfile(num,index)
 if f.exists():
  a=readlocal(num,index)
  if new:
   b,_=get(num,index,False);assert a.keys()==b.keys()
   for k in a:np.testing.assert_equal(a[k],b[k])
  return len(a['area']),len(a['spike_times']),len(a['A']),0
 a,n=get(num,index)
 tmp=f.with_suffix('.nuevo.npz');np.savez(tmp,**a);tmp.replace(f)
 return len(a['area']),len(a['spike_times']),len(a['A']),n
def allfiles(num,new=False):
 a=listed(num);v=[];err=[]
 for i in range(len(a)):
  try:v.append(save(num,i,new))
  except Exception as e:
   print('Problema',num,i,type(e).__name__,repr(e)[:150],flush=True);err.append(i)
  if (i%5==4 or i==len(a)-1)and v:print(num,i+1,'/',len(a),'unidades, eventos, ensayos y bytes',np.sum(v,axis=0),flush=True)
 if err:raise ValueError((num,err))
if __name__=='__main__':
 for k in sys.argv[1:]:allfiles(k.strip('+'),k.startswith('+'))
