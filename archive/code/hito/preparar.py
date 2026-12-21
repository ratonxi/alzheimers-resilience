from pathlib import Path
import numpy as np,pandas as pd,gzip,csv,io,sys,h5py
from scipy import sparse
w=Path(__file__).resolve().parent
raw=Path(sys.argv[1]) if len(sys.argv)>1 else w
sdir=Path(sys.argv[2]) if len(sys.argv)>2 else Path('data/seaad')
d=w/'entrada';d.mkdir(exist_ok=True)
def write(x,name):
 x.to_csv(d/(name+'.csv'),encoding='utf-8',index=False)
def regional():
 dd=pd.read_excel(raw/'donors.xlsx').set_index('Donor ID').sort_index()
 cc=pd.read_excel(raw/'cog.xlsx')
 assert (cc.groupby('Donor ID').nunique()[['slope_zmem0','slope_zcasi_irt0']].max()<=1).all()
 p=cc.groupby('Donor ID').first().reindex(dd.index)
 q=pd.read_excel(raw/'qPath.xlsx',sheet_name='Travaglini 2026 (multi-region)')
 s=pd.read_csv(sdir/'donor_metadata.csv').set_index('Donor ID').loc[dd.index]
 for k in ['Braak','Thal','Sex','CERAD score','Overall AD neuropathological Change','Cognitive Status']:
  assert (dd[k]==s[k]).all(),k
 z=pd.DataFrame(index=dd.index)
 z['id']=['S%02d'%j for j in range(1,len(dd)+1)]
 z['edad']=dd['Age at Death'];z['mujer']=(dd.Sex=='Female').astype(int)
 z['estudios']=dd['Years of education']
 z['visitas']=cc.groupby('Donor ID').size()
 z['anos_visitas']=cc.groupby('Donor ID').age_vis.agg(lambda x:x.max()-x.min())
 z['act']=(dd['Primary Study Name']=='ACT').astype(int)
 z['casi']=p.slope_zcasi_irt0
 z['memoria']=p.slope_zmem0
 z['ejecutiva']=p.slope_zexf0
 z['lenguaje']=p.slope_zlan0
 z['espacial']=p.slope_zvsp0
 assert ((z.act==1)==z.casi.notna()).all()
 z['demencia']=(dd['Cognitive Status']=='Dementia').astype(int)
 z['adnc']=dd['Overall AD neuropathological Change'].map({'Not AD':0,'Low':1,'Intermediate':2,'High':3})
 z['braak']=dd.Braak.str.split().str[-1].map({n:i for i,n in enumerate(['0','I','II','III','IV','V','VI'])})
 z['thal']=dd.Thal.str[-1].astype(int)
 z['cerad']=dd['CERAD score'].map({'Absent':0,'Sparse':1,'Moderate':2,'Frequent':3})
 z['late']=dd.LATE.str.extract('([123])')[0].fillna('0').astype(int)
 z.loc[dd.LATE=='Unclassifiable','late']=np.nan
 z['lewy']=dd['Highest Lewy Body Disease'].str.startswith(('Limbic','Neocortical')).astype(int)
 z['microinfartos']=np.log1p(dd['Total Microinfarcts (not observed grossly)'])
 z['arteriolas']=dd['Arteriolosclerosis'].map({'Mild':1,'Moderate':2,'Severe':3})
 z['caa']=dd['Overall CAA Score'].map({'Not identified':0,'Mild':1,'Moderate':2,'Severe':3})
 z['pmi']=dd.PMI;z['rin']=dd.RIN;z['ph']=dd['Brain pH']
 z['APOE4']=dd['APOE Genotype'].astype(str).str.contains('4').astype(int)
 for col,kind in [('percent AT8 positive area','tau'),('percent 6e10 positive area','ab')]:
  for region in ['MTG','HIP','DFC','STG']:
   z[kind+'_'+region]=q[q['brain region']==region].set_index('Donor ID')[col]
 mtg=q[q['brain region']=='MTG'].set_index('Donor ID')
 for name,col in [('neun',33),('iba',9),('activa',10),('gfap',22),('neu_area',34),('tdp',31),('sinucleina',25),('nucleos',21)]:
  z[name]=mtg.iloc[:,col-1]
  print(name,mtg.columns[col-1])
 assert z.shape[0]==84
 print('Missing',z[z.act==1].isna().sum().loc[lambda t:t>0].to_dict())
 return z
def expression(z):
 with h5py.File(sdir/'seaad_curated_4celltypes.h5ad') as f:
  def cat(n):
   x=f['obs/'+n];return np.array(x['categories'].asstr()[:])[x['codes'][:]]
  pop=cat('cell_population');don=cat('Donor ID')
  assert np.all(cat('Subclass')[pop=='L2/3_IT']=='L2/3 IT')
  genes=pd.Index(f['var/index/values'].asstr()[:]);assert not f['var/index/mask'][:].any() and genes.is_unique
  t=f['layers/UMIs']
  a=sparse.csr_matrix((t['data'][:],t['indices'][:],t['indptr'][:]),shape=t.attrs['shape'])
  sel=pop=='L2/3_IT'; donors=don[sel]
  index=pd.Categorical(donors,categories=z.index).codes
  assert min(index)>=0
  agg=sparse.csr_matrix((np.ones(len(index),dtype=np.int64),(index,np.arange(len(index)))),shape=(len(z),len(index)))
  m=(agg@a[sel]).toarray()
  z['n_celulas']=np.bincount(index,minlength=len(z));z['umis']=m.sum(axis=1)
  print('núcleos',len(index),'ACT',z[z.act==1].n_celulas.describe().to_dict(), 'total matrix',m.shape,flush=True)
  return pd.DataFrame(m,index=z.index,columns=genes)
def geo_meta(f):
 with gzip.open(raw/f,'rt',errors='ignore') as g:
  rows={}
  for l in g:
   if l.startswith('!series_matrix_table_begin'):break
   if l.startswith('!Sample_'):
    a=next(csv.reader([l],delimiter='\t'));k=a[0];r=a[1:]
    if k=='!Sample_characteristics_ch1':
     k=r[0].split(': ')[0];r=[v.split(': ',1)[-1] for v in r]
    rows[k]=r
 return pd.DataFrame(rows).set_index('!Sample_geo_accession')
def annot():
 with gzip.open(raw/'GPL96.gz','rt',errors='ignore') as a:
  for l in a:
   if l.startswith('!platform_table_begin'):break
  p=pd.read_csv(a,sep='\t',usecols=[0,2],dtype=str).dropna()
 p=p[p['Gene symbol'].str.fullmatch(r'[A-Za-z0-9][A-Za-z0-9.-]*')]
 return p.set_index('ID')['Gene symbol']
def ext(f,site,probe):
 b=geo_meta(f)
 if site=='M':
  b=b[b['brain region']=='Middle Temporal Gyrus']
  assert b['subject id'].is_unique
 m=pd.DataFrame(index=b.index)
 m['id']=[site+('%03d'%(j+1)) for j in range(len(b))]
 m['edad']=pd.to_numeric(b.age,errors='coerce');m['mujer']=b.Sex.str.lower().str.startswith('f').astype(int)
 if site=='M':
  for k,key in [('cdr','clinical dementia rating'),('braak','braak neurofibrillary tangle score'),('placas','average neuritic plaque density'),('ovillos','sum of neurofibrillary tangles density in multiple brain regions'),('pmi','postmortem interval minutes'),('ph','ph')]:
   m[k]=pd.to_numeric(b[key],errors='coerce')
 else:
  for k in ['mmse','braak','nft','pmi']:m[k]=pd.to_numeric(b[k],errors='coerce')
 print(site,len(m),m.isna().sum().to_dict(),m.mujer.sum())
 with gzip.open(raw/f,'rt',errors='ignore') as h:
  for l in h:
   if l.startswith('!series_matrix_table_begin'): break
  x=pd.read_csv(h,sep='\t',usecols=['ID_REF',*m.index],index_col='ID_REF',low_memory=False)
 x=x.loc[x.index.intersection(probe.index),m.index]
 if site=='K':x=np.log2(x.clip(lower=1))
 x=x.groupby(probe.reindex(x.index)).mean().T
 assert x.index.equals(m.index) and not x.isna().any().any()
 print('geo',x.shape,np.percentile(x,[0,50,100]))
 return m,x
if __name__=='__main__':
 z=regional();rawdata=expression(z)
 probe=annot();m,mx=ext('GSE84422_96.gz','M',probe);k,kx=ext('GSE1297.gz','K',probe)
 genes=sorted(set(rawdata)&set(mx)&set(kx))
 assert len(genes)>7000
 print(len(genes),'sin filtro biológico')
 write(z,'seattle');write(m,'mount');write(k,'kentucky')
 np.savez_compressed(d/'arn.npz',genes=np.array(genes),sea=rawdata[genes].to_numpy(dtype=np.int32),mount=mx[genes].to_numpy(dtype=np.float32),ken=kx[genes].to_numpy(dtype=np.float32),ids_sea=np.array(z.id.tolist()),ids_mount=np.array(m.id.tolist()),ids_ken=np.array(k.id.tolist()))
