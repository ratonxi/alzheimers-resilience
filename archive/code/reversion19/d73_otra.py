from d73_local import *
from d73_base import REG,quality,trains
def get_more(index,down=True):
 n='000004'
 with Sparse(n,index,down) as s:
  with h5py.File(s,'r')as f:
   q=f['intervals/trials']
   cols=['stim_phase','category_name','new_old_labels_recog','response_time','response_value','stim_off_time','stim_on_time','stimCategory','delay1_time']
   a=trial(q,cols)
   # Convert full public image reference into a session-local category-independent integer, never store the name.
   a['pic']=np.unique(array(q,'external_image_file'),return_inverse=True)[1].ravel()
   z=f['general/extracellular_ephys/electrodes']
   sites=array(z,'location')
   u=f['units']
   a.update(trial(u,['spike_times_index','spike_times']))
   idx=array(u,'electrodes').astype(int)
   assert idx.min()>=0 and idx.max()<len(sites)
   assert np.all(np.diff(np.r_[0,array(u,'electrodes_index')])==1)
   a['area']=np.array(['_'.join(v.strip().lower().split()[::-1]) for v in sites[idx]])
   a['el']=idx
   av=f['acquisition/events']
   a['ttl']=array(av,'data').astype(float);a['clk']=array(av,'timestamps').astype(float)
  assert len(a['area'])==len(a['spike_times_index'])
  assert all(t.dtype.kind!='O'for t in a.values())
  return a,s.received
def more(download=True):
 n='000004';d=listed(n);log=[];err=[]
 for i in range(len(d)):
  f=withfile(n,i)
  try:
   if f.exists():
    a=readlocal(n,i);size=0
    if not download:
     b,_=get_more(i,False);assert a.keys()==b.keys()
     for k in a:np.testing.assert_equal(a[k],b[k])
   else:
    a,size=get_more(i,download)
    tmp=f.with_suffix('.nuevo.npz');np.savez(tmp,**a);tmp.replace(f)
   mask=a['stim_phase']=='learn';was=np.isin(a['pic'],a['pic'][mask]);rec=~mask;truth=a['new_old_labels_recog']=='0'
   st=trains(a);assert len(st)==len(a['area'])
   log.append([len(st),len(a['spike_times']),sum(mask),sum(rec),sum(was[rec]!=truth[rec]),size])
  except Exception as e:
   print('Problema',n,i,type(e).__name__,repr(e)[:165],flush=True);err.append(i)
  if (i%10==9 or i==len(d)-1) and log:print(n,i+1,'/',len(d),'unidades, eventos, ensayo, prueba, discrepancias y bytes',np.sum(log,axis=0),flush=True)
 if err:raise ValueError((n,err))
if __name__=='__main__':more('--cotejar' not in sys.argv)
