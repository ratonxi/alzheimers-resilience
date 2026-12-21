from base import *
from zipfile import ZipFile
MC=C/'mibi'
MC.mkdir(exist_ok=True)
A1=['Synaptophysin','PSD95','CD47','PHF1Tau','TotalTau','CD56','PanGAD','VGLUT1','ApoE','HH3','MAP2','Background','VGAT','pTDP43','Calbindin','Abeta','Ar38','S36','Na23']
def raw_mibi():
 z=ZipFile(next(C.glob('5523860_MIBI_data_tables.zip')))
 vf=next(q for q in z.namelist() if q.endswith('asinh_norm_data.csv'))
 with z.open(vf) as fd:
  for i,t in enumerate(pd.read_csv(fd,usecols=A1+['Point','Unnamed: 0'],chunksize=2**20,dtype=np.float32)):
   assert t.Point.nunique()==1 and int(t.Point.iloc[0])==i+1
   assert np.all(np.diff(t['Unnamed: 0'])==1)
   a=np.array(t[A1].to_numpy().T.reshape((len(A1),1024,1024)),dtype=np.float32)
   assert np.isfinite(a).all() and len(t)==2**20
   np.save(MC/f'calibrado{i+1}.npy',a)
   print(i+1,flush=True)
 assert i==11
def planes(i):return dict(zip(A1,np.load(MC/f'calibrado{i}.npy',mmap_mode='r')))
if __name__=='__main__':raw_mibi()
