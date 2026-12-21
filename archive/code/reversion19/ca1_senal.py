from ca1_mapas import *
import time
def detalle(path,force=False):
 p=Path(path).with_suffix('.senal.npz')
 if p.exists() and not force:return
 v=leer(path);store={}
 with h5py.File(path,'r') as h:
  fl=h['processing/ophys/Fluorescence']
  for name in ['C','residual']:
   idx=fl[name]['rois'][:];assert len(idx)==len(v['mask']) and np.array_equal(idx,np.arange(len(idx)))
   z=fl[name]['data'][:].T.copy()
   assert np.array_equal(v['t'],tiempo(fl[name])) and np.isfinite(z).all()
   s=np.percentile(z,[5,50,95,99,99.9],axis=1)
   noise=np.median(np.abs(np.diff(z,axis=1)),axis=1)/(.67448975*np.sqrt(2))
   store[name+'_hf']=noise
   store[name+'_r90']=s[2]-s[0]
   store[name+'_r99']=s[3]-s[1]
   store[name+'_r999']=s[4]-s[1]
   store[name+'_base']=s[1]
   store[name+'_std']=np.std(z,axis=1)
   if name=='C':
    ix,iy=np.where(v['events'])
    # Mediana de elevación sobre la mediana de la traza en marcas de evento.
    amp=z[iy,ix]-s[1,iy]
    stat=pd.Series(amp).groupby(iy).median().reindex(idx)
    store['amp_marca']=stat.to_numpy()
   del z
  e=fl['events'];x=e['data'][:]
  i,j=np.where(x!=0)
  store['evento_amp']=pd.Series(x[i,j]).groupby(e['rois'][:][j]).median().reindex(idx).to_numpy()
  mask=np.isfinite(v['center_x']+v['center_y'])
  assert np.all(mask[v['mask']])
  for name in ['mean','max','pnr_motion_corrected']:
   img=h['processing/ophys/Images/'+name][:]
   dy,dx=np.mgrid[-5:6,-5:6];win=(dx**2+dy**2<=25)
   iy=np.nan_to_num(v['center_y']).round().astype(int)[:,None]+dy[win]
   ix=np.nan_to_num(v['center_x']).round().astype(int)[:,None]+dx[win]
   pix=img[iy.clip(0,img.shape[0]-1),ix.clip(0,img.shape[1]-1)]
   store['img_'+name]=np.where(mask,np.median(pix,axis=1),np.nan)
 tmp=p.with_suffix('.tmp.npz');np.savez(tmp,**store);tmp.replace(p)
def detalle_lee(path):
 with np.load(Path(path).with_suffix('.senal.npz')) as w:return {k:w[k] for k in w.files}
if __name__=='__main__':
 t=time.time()
 for j,p in enumerate(tabla().path):
  detalle(p)
  if j%6==0:print(j,round(time.time()-t,1),flush=True)
