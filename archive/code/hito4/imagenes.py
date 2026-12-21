"""RM funcional de escenas en el espacio nativo. Una matriz de similitud por persona."""
from pathlib import Path
import os,sys,json,time,traceback,hashlib
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P/'lib'))
for key in ['OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS']:os.environ[key]='1'
import numpy as np,pandas as pd,nibabel as nib
from scipy import ndimage as ndi,stats
from scipy.spatial.transform import Rotation
from scipy.linalg import pinv
from concurrent.futures import ThreadPoolExecutor
b=P/'fuentes'
lote=sys.argv[1] if len(sys.argv)>1 and sys.argv[1] in ('tercera','validacion') else ''
visita=3 if lote=='tercera' else 2
cache=P/('matrices'+('_'+lote if lote else ''));cache.mkdir(exist_ok=True)
base_irm=Path((b/'ruta_local_irm.txt').read_text('utf8')) if (b/'ruta_local_irm.txt').is_file() else b/'bold'
def loadfile(s,k):
 name=s+f'_ses-wave{visita}_task-Scenes_run-'+str(k)
 f=base_irm/(name+'_bold.nii.gz')
 img=nib.load(f)
 header=json.loads((b/'eventos'/(name+'_bold.json')).read_text('utf8'))
 ev=pd.read_csv(b/'eventos'/(name+'_events.tsv'),sep='\t')
 assert img.ndim==4 and len(ev)==32 and np.allclose(ev.duration,3)
 assert set(ev.trial_type).issubset({1,2,3,4}) and np.all(np.diff(ev.onset)>0)
 tr=float(header['RepetitionTime']);assert abs(tr-2)<1e-4
 # La escala global del escáner es arbitraria. Se aplica una normalización multiplicativa.
 imgdata=img.get_fdata(dtype=np.float32,caching='unchanged')
 vol=np.moveaxis(imgdata,3,0).transpose(0,3,2,1) # volumen, z, y, x
 assert np.isfinite(vol).all()
 med=vol.mean(axis=0)
 sc=np.quantile(med,.95)
 assert sc>0 and ev.onset.max()<len(vol)*tr
 vol/=sc
 return vol,med/sc,np.array(img.header.get_zooms()[:3][::-1],float),img.affine,ev,tr
def largest(mask):
 a,n=ndi.label(mask);bc=np.bincount(a.ravel());bc[0]=0
 return a==bc.argmax()
def mask_points(ref):
 # La máscara es de señal EPI, no una segmentación anatómica.
 mask=largest(ndi.binary_opening(ndi.gaussian_filter(ref,.7)>.38,iterations=1))
 mask=ndi.binary_fill_holes(mask)
 mask=ndi.binary_erosion(mask,iterations=1)&(ref>.32)&(ref<1.6)
 coords=np.stack(np.nonzero(mask)).astype(float)
 assert coords.shape[1]>5000,coords.shape
 rng=np.random.default_rng(88214)
 points=coords[:,np.sort(rng.choice(coords.shape[1],size=min(10000,coords.shape[1]),replace=False))]
 # Para el registro se da peso a bordes y surcos.
 e=ndi.binary_dilation(mask,iterations=2)&ndi.binary_erosion(np.ones(ref.shape,bool),iterations=2)
 grad=np.stack(np.gradient(ndi.gaussian_filter(ref,.55)))
 g=np.linalg.norm(grad,axis=0)
 coords=np.stack(np.nonzero(e&(g>.04))).astype(float)
 rind=coords[:,np.sort(rng.choice(coords.shape[1],size=min(3800,coords.shape[1]),replace=False))]
 return points,rind,grad,int(mask.sum())
def sampler(a,xyz):
 return ndi.map_coordinates(a,xyz,order=1,mode='nearest',prefilter=False)
def setup(ref,unit):
 points,m,g,n=mask_points(ref)
 c=np.asarray(ref.shape)[:,None]/2-.5
 pm=(m-c)*unit[:,None];pv=(points-c)*unit[:,None]
 r=sampler(ref,m).astype(float)
 grad=np.stack([sampler(a,m) for a in g])/unit[:,None]
 R=np.cross(pm.T,grad.T).T
 X=np.vstack([grad,R,r,np.ones(len(r))]).T
 left=pinv(X)[:6]
 return c,unit[:,None],pm,pv,r,left,n
def coords(p,xyz,c,unit):
 R=Rotation.from_rotvec(p[3:]).as_matrix()
 return c+(R@xyz+p[:3,None])/unit
def fit_motion(image,p,reg,nit=5):
 c,unit,pm,pv,r,left,_=reg
 for _ in range(nit):
  v=sampler(image,coords(p,pm,c,unit))
  delta=left@(v-r)
  step=np.linalg.norm(delta[:3])+50*np.linalg.norm(delta[3:])
  p=p-delta*min(1.,2./max(step,1e-9))
  if step<.012:break
 return p
def register(vol,avg,reg,mode=1):
 c,unit,pm,pv,r,left,n=reg
 p=fit_motion(avg,np.zeros(6),reg,22)
 a=sampler(avg,coords(p,pm,c,unit))
 corr=np.corrcoef(r,a)[0,1]
 z=np.empty((len(vol),pv.shape[1]),dtype='float32')
 mot=np.empty((len(vol),6))
 for t,img in enumerate(vol):
  p=fit_motion(img,p,reg)
  mot[t]=p;z[t]=sampler(img,coords(p,pv,c,unit))
 return z,mot,corr
def design(ev,T,tr):
 # Respuesta de doble gamma continuada, convolucionada con la presentación de 3 s.
 t=(np.arange(T)*tr+tr/2)[:,None]-ev.onset.to_numpy()[None,:]
 def cdf(x):return stats.gamma.cdf(x,6)-stats.gamma.cdf(x,16)/6
 H=cdf(t)-cdf(t-3)
 return H
def nuisance(mot,fd,tr):
 T=len(mot)
 n=int(2*tr*T/128)
 dct=np.cos((np.arange(T)+.5)[:,None]*(np.pi/T)*np.arange(n+1)[None,:])
 m=mot-mot.mean(0)
 d=np.diff(m,axis=0,prepend=m[:1])
 X=np.column_stack([m,d,m*m,d*d])
 X=(X-X.mean(0))/np.maximum(X.std(0),1e-12)
 bad=fd>.6
 return np.column_stack([dct,X,np.eye(T)[:,bad]])
def glm(z,mot,ev,tr):
 T=len(z);d=np.diff(mot,axis=0,prepend=mot[:1])
 fd=np.sum(np.abs(d)*np.array([1.,1.,1.,50.,50.,50.]),axis=1)
 H=design(ev,T,tr)
 N=nuisance(mot,fd,tr);X=np.column_stack([H,N])
 # Descomponer el espacio de imágenes una sola vez. Variante de mínimos cuadrados con un regresor por escena.
 V=z.astype(float)
 means=V.mean(axis=0)
 V-=means
 I=pinv(X)
 coeff=I@V
 rss=np.maximum((V*V).sum(0)-(coeff*(X.T@V)).sum(0),1e-12)
 dof=T-np.linalg.matrix_rank(X)
 sd=np.sqrt(rss/max(1,dof))
 tsnr=means/np.maximum(sd,1e-8)
 valid=(tsnr>15)&(tsnr<1000)&(means>.25)&(means<1.8)
 A=coeff[:len(ev)]/np.maximum(sd,.001)
 amp=H.T@fd/np.maximum(H.sum(0),1e-9)
 quality=dict(tomos=T,fd=fd.mean(),p95_fd=np.quantile(fd,.95),fuera=(fd>.6).sum(),max_fd=fd.max(),
    tsnr=np.median(tsnr),validos=valid.sum(),gl=dof,cond_H=np.linalg.cond(H))
 return A,valid,amp,quality,fd
def kernel(Y):
 D=Y@Y.T/Y.shape[1];return D.astype('float32')
def process(sub):
 t0=time.time();f=cache/(sub+'.npz')
 if f.exists():return True
 paths=[Path(sub+f'_ses-wave{visita}_task-Scenes_run-'+str(k)+'_bold') for k in [1,2,3]]
 if not all((base_irm/(p.name+'.nii.gz')).exists() and (b/'eventos'/(p.name+'.json')).exists() for p in paths):return False
 out=[];labels=[];md=[];records=[];valid=[];fs=[];motion=[]
 for k in range(1,4):
  vol,avg,unit,aff,ev,tr=loadfile(sub,k)
  if k==1:
   reg=setup(avg,unit);ref=aff
  assert np.max(np.abs(aff-ref))<.2,(sub,k,np.max(np.abs(aff-ref)))
  z,mot,corr=register(vol,avg,reg)
  del vol
  A,ok,amp,r,fd=glm(z,mot,ev,tr)
  r.update(serie=k,registro=corr,mascara=reg[-1],voxeles=A.shape[1],inicio=ev.onset.min(),fin=ev.onset.max())
  valid.append(ok);out.append(A);records.append(r);md.extend(amp);labels.extend(ev.trial_type.to_numpy());fs.append(fd);motion.append(mot)
 good=np.all(valid,axis=0);A=np.concatenate(out)[:,good]
 if A.shape[1]<500:A=np.full((96,1),np.nan)  # conservar la tabla de calidad y excluir del análisis
 # Centrar espacialmente, sin usar el resultado de reconocimiento.
 A-=A.mean(1,keepdims=True)
 K=kernel(A)
 # Contraste por escena dentro de serie y escala por vóxel (acotada para evitar amplificar ruido).
 Z=A.reshape(3,32,-1);Z=Z-Z.mean(axis=1,keepdims=True)
 Z/=np.maximum(Z.std(axis=1,keepdims=True),.1)
 Q=kernel(Z.reshape(96,-1))
 stats_df=pd.DataFrame(records)
 np.savez_compressed(f,K=K,Q=Q,y=np.array(labels,dtype=np.int8),efdm=np.array(md),n=good.sum(),qc=stats_df.to_numpy(float),
     cols=np.array(stats_df.columns,str),fd=np.concatenate(fs),motion=np.vstack(motion))
 return True
def safe(s):
 try:return process(s)
 except Exception as e:
  print(s,type(e).__name__,str(e)[:113],flush=True)
  (cache/(s+'_error.txt')).write_text(traceback.format_exc())
  return False
def allpeople():
 participants=json.loads((P/('validacion.json' if lote=='validacion' else 'cohorte.json')).read_text())
 if len(sys.argv)>1 and sys.argv[1]!='todos' and not lote:participants=sys.argv[1:]
 if lote and len(sys.argv)>2:participants=sys.argv[2:]
 count=0
 with ThreadPoolExecutor(4) as pool:
  for i,t in enumerate(pool.map(safe,participants)):
   count+=int(t)
   if (i+1)%10==0:print('Procesados',i+1,'correctos',count,flush=True)
 print('OK',count,'de',len(participants),flush=True)
if __name__=='__main__':allpeople()
