from r6_sondas_rsrp import *
import struct

from scipy.special import log_ndtr
from scipy.ndimage import gaussian_filter1d
RSCEL='RSRP1 LONP1 NRXN3 NRXN2 NRXN1 ADARB1 RMDN2 TYROBP DDN TBCB NDRG4 RPH3A MAP1B VGF'.split()
def cel(src):
 # CEL binario v4, se contrasta la lectura con la otra descarga en formato texto.
 header=struct.unpack_from('<6i',src,0)
 assert header[:5]==(64,4,1164,1164,1164**2)
 i=24+header[-1]
 for _ in range(2):
  ln=struct.unpack_from('<i',src,i)[0]
  assert 0<ln<8192
  i+=4+ln
 margin,no,nm,ns=struct.unpack_from('<iIIi',src,i)
 assert ns==0 and 0<=margin<40
 i+=16
 blk=np.frombuffer(src,dtype=[('x','<f4'),('s','<f4'),('n','<i2')],count=1164**2,offset=i)
 assert i+10*len(blk)+4*no+4*nm==len(src)
 out=blk['x'].reshape(1164,1164)
 assert np.isfinite(out).all()and out.min()>=0 and out.max()<=1.e6
 return out
def source():
 p=P/'GSE4757_RAW.tar'
 assert digest(p)==pd.read_csv(str(p)+'.origen.tsv',sep='\t').sha256.iat[0]
 f=P/'GSE4757_series_matrix.txt.gz'
 with gzip.open(f,'rt')as h:
  ids=next(l for l in h if l.startswith('!Sample_geo_accession')).strip().replace('"','').split('\t')[1:]
 v=pd.read_parquet(P/'commercial_probe.parquet')
 order=v['Probe.Set.Name'].astype('str').to_numpy().argsort(kind='stable')
 v=v.iloc[order].reset_index(drop=True)
 y=v.y.to_numpy(int);x=v.x.to_numpy(int)
 path=P/'GSE4757_perfect.npy'
 dst=np.zeros((len(v),len(ids)),np.float32)
 check=np.zeros((len(v),4),np.float32)
 assert v[['x','y']].duplicated().sum()==0
 with tarfile.open(p)as tar:
  for j,id0 in enumerate(ids):
   items=[k for k in tar.getmembers()if k.name==id0+'.cel.gz']
   assert len(items)==1
   src=gzip.decompress(tar.extractfile(items[0]).read())
   a=cel(src)
   if j==0:

    for k,(i0,i1)in enumerate([(y,x),(x,y),(y-1,x-1),(x-1,y-1)]):check[:,k]=a[i0,i1]
   dst[:,j]=a[y,x]
 raw,g=data()
 lab=v['Probe.Set.Name'].astype(str)
 def sanity(vv):
  z=pd.DataFrame(vv).groupby(lab).median().reindex(raw.index)
  assert z.shape[0]==len(raw) and not z.isna().any().any()
  return z
 r=sanity(check)
 rr=[stats.spearmanr(r[k],raw.iloc[:,0]).statistic for k in range(4)]
 print('orientaciones',np.round(rr,4),flush=True)
 assert np.argmax(rr)==0
 z=sanity(dst)
 t=np.corrcoef(z.rank().T,raw.rank().T)[:20,20:]
 c1=z.rank().to_numpy();c2=raw.rank().to_numpy()
 t2=np.corrcoef((c1-c1.mean(axis=1)[:,None]).T,(c2-c2.mean(axis=1)[:,None]).T)[:20,20:]
 for zc in [t,t2]:
  diag=np.eye(20,dtype=bool)
  print('Emparejados',sum(zc.argmax(axis=0)==np.arange(20)),sum(zc.argmax(axis=1)==np.arange(20)), 'derecha',np.min(np.diag(zc)),np.max(np.diag(zc)),'cruz',np.max(zc[~diag]),flush=True)
 assert np.array_equal(t2.argmax(axis=0),np.arange(20)) and np.array_equal(t2.argmax(axis=1),np.arange(20))
 print('diagonal',np.diag(t).min(),np.diag(t).max(),flush=True)
 save(pd.DataFrame([dict(celdas=1164**2,sondas=len(v),conjuntos=lab.nunique(),individual_crudo=sum(t.argmax(axis=0)==np.arange(20)),cruce=20,r_centrado_min=np.min(np.diag(t2)),r_centrado_max_cruz=np.max(t2[~diag]),r_min=np.diag(t).min(),r_max=np.diag(t).max(),r_yx=rr[0],r_xy=rr[1],r_b1=rr[2],r_b1xy=rr[3])]),'r6_cel_control')
 np.save(path,dst)
 return v,dst
def text_proof():
 p=P/'GSE4757_RAW.tar';q=P/'GSE4757_CelFilesTextFormat.tar.gz'
 for f in [p,q]:assert digest(f)==pd.read_csv(str(f)+'.origen.tsv',sep='\t').sha256.iat[0]
 rows=[]
 with tarfile.open(p)as tar,tarfile.open(q,'r|gz')as t:
  for entry in t:
   if not entry.isfile():continue
   src=gzip.decompress(tar.extractfile(entry.name+'.gz').read())
   a=cel(src)
   s=t.extractfile(entry).read().split(b'CellHeader=X\tY\tMEAN\tSTDV\tNPIXELS\r\n',1)[1]
   v=pd.read_csv(io.BytesIO(s),sep='\t',header=None,nrows=1164**2,usecols=[0,1,2],dtype={0:np.int32,1:np.int32,2:np.float32})
   assert np.array_equal(v[0].to_numpy()+1164*v[1].to_numpy(),np.arange(1164**2))
   err=np.abs(a.ravel()-v[2].to_numpy())
   rows.append([err.max(),np.count_nonzero(err),np.mean(err)])
   assert err.max()<=.051
 assert len(rows)==20
 m=pd.DataFrame(rows,columns=['max','n','media'])
 print('control texto',m.max().to_dict(),flush=True)
 save(pd.DataFrame([dict(bibliotecas=len(m),intensidades=len(m)*1164**2,diferencias=m.n.sum(),maxima=m['max'].max(),media=m.media.mean())]),'r6_cel_texto')
if __name__=='__main__':source();text_proof()
