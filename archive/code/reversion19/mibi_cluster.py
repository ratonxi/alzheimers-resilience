from mibi_leer import *
from scipy.ndimage import gaussian_filter
def box(a,k=6,paso=3):
 h,w=a.shape
 b=np.zeros((h+1,w+1),float)
 b[1:,1:]=np.cumsum(np.cumsum(a,0,dtype=float),1)
 return b[k::paso,k::paso]-b[k::paso,:-k:paso]-b[:-k:paso,k::paso]+b[:-k:paso,:-k:paso]
def cluster():
 z=ZipFile(next(C.glob('5523860_MIBI_data_tables.zip')))
 classes=pd.read_csv(z.open(next(n for n in z.namelist() if 'phenotypes' in n)))
 enc={r['name']:list(map(int,r.clusters.split(','))) for _,r in classes.iterrows()}
 fil=next(n for n in z.namelist() if 'Clustering_data' in n)
 data=np.zeros((12,1024,1024),np.uint8)
 counter=0
 with z.open(fil) as fd:
  for t in pd.read_csv(fd,usecols=['x','y','point','hCluster'],chunksize=2**20,dtype=np.int32):
   assert t.hCluster.between(1,20).all()
   data[t.point-1,t.x,t.y]=t.hCluster
   counter+=len(t)
 assert (data>0).sum()==counter
 np.save(MC/'clusters.npy',data)
 print('Contados',counter,flush=True)
 return data,enc
def reproduce():
 c,enc=cluster();rows=[]
 for j,a in enumerate(c):
  v=planes(j+1)
  masks={k:box(np.isin(a,enc[k])) for k in ['Synaptophysin','PSD95','CD47','PHF1Tau']}
  phf=masks['PHF1Tau'];cd=masks['CD47'];syn0=masks['Synaptophysin']
  raw={k:box(gaussian_filter(v[k].astype(float),sigma=2))/36 for k in ['CD47','PHF1Tau','Synaptophysin']}
  agree=[np.corrcoef(raw[key].ravel(),masks[key].ravel())[1,0] for key in raw]
  agree_alt=[np.corrcoef(raw[key].T.ravel(),masks[key].ravel())[1,0] for key in raw]
  for cut in [0,3.6,9]:
   m=(syn0>cut)&(masks['PSD95']==0)
   x=(cd>cut)&m;y=(phf>cut)&m
   assert x.sum()>0 and m.sum()>0
   rows.append(dict(grupo='PHAD' if j<6 else 'LowNo',campo=j%6+1,corte=cut,n=m.sum(),cd=x.sum(),tau=y.sum(),
      ambas=(x&y).sum(),p_tau=y.sum()/m.sum(),p_tau_cd=(x&y).sum()/x.sum(),p_cd=x.sum()/m.sum(),
      enriquecimiento=(x&y).sum()/x.sum()-y.sum()/m.sum(),doble=(x&y).sum()/m.sum(),
      tau_media=raw['PHF1Tau'][x].mean(),cd_media=raw['CD47'][x].mean(),
      tau_alt=raw['PHF1Tau'].T[x].mean(),cd_alt=raw['CD47'].T[x].mean(),
      rcd=agree[0],rtau=agree[1],rsyp=agree[2],r_alt_cd=agree_alt[0],r_alt_tau=agree_alt[1],r_alt_syp=agree_alt[2]))
 t=pd.DataFrame(rows)
 save(t,'mibi_cluster')
 print(t.groupby(['grupo','corte'])[['n','cd','p_tau_cd','p_tau','enriquecimiento','tau_media','cd_media','rcd','rtau','rsyp','r_alt_cd','r_alt_tau','r_alt_syp']].mean().round(4).to_string())
if __name__=='__main__':reproduce()
