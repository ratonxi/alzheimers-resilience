from r6_somas_cruce import *
from fuentes_extra import new,excel
from scipy import stats
from itertools import combinations
POOL={'RSRP1':'ENSG00000117616','LONP1':'ENSG00000196365','ADARB1':'ENSG00000197381','NRXN3':'ENSG00000021645','RMDN2':'ENSG00000115841'}
FIX=['ENST00000243189','ENST00000498238','ENST00000566395','ENST00000569495']
KEEP='RSRP1 LONP1 ADARB1 NRXN3 NRXN2 NRXN1 RMDN2 HACE1 CADPS ANKS1B C3 TYROBP RPRML DDN TBCB SST VGF RPH3A HES4 MID1IP1'.split()
@lru_cache(None)
def supp(k,j=0,i=0,n=0):
 v=new(k,j).get_sheet_by_index(i).to_python()
 return pd.DataFrame(v[n+1:],columns=v[n])
def clean(a):
 return a.astype(str).str.split('.').str[0]
@lru_cache(None)
def arrays_long():
 p=F/'8180677__counts_transcript.txt'
 assert digest(p)==pd.read_csv(str(p)+'.origen.tsv',sep='\t').sha256.iat[0]
 v=pd.read_csv(p,sep='\t',keep_default_na=False)
 y=v.set_index('TXNAME').drop(columns='GENEID')
 m=supp(11863200,0,0,3)
 mid=m['Sample ID'].map(lambda x:int(re.search(r'\d+',str(x)).group()))
 sample=pd.Index([int(re.search(r'\d+',str(x)).group()) for x in y.columns])
 assert len(sample)==12 and sample.is_unique and set(mid)==set(sample) and mid.is_unique
 w=m.set_index(mid).loc[sample]
 u=pd.DataFrame(dict(ad=(w.Group=='AD').to_numpy(float),edad=w.Age.to_numpy(float),sexo=w.Sex.eq('Female').to_numpy(float),pmi=w.iloc[:,5].to_numpy(float),rin=w.RIN.to_numpy(float),long=w.iloc[:,19].to_numpy(float),n50=w.iloc[:,20].to_numpy(float),pase=w.iloc[:,17].to_numpy(float),mapq=w.iloc[:,18].to_numpy(float)))
 y.columns=u.index
 g=pd.Series(clean(v.GENEID).to_numpy(),index=y.index)
 assert y.index.is_unique and len(g)==len(y) and (y>=0).all().all()
 ix=clean(y.index)
 if not ix.is_unique:
  assert (g.groupby(ix).nunique()==1).all()
  y=y.groupby(ix).sum();g=g.groupby(ix).first()
 else:y.index=g.index=ix
 assert y.index.equals(g.index)
 u['lect']=y.sum().to_numpy()
 assert u.ad.sum()==6
 return u,y,g
def readin():
 u,y,g=arrays_long()
 print('shape',y.shape,g.nunique(),flush=True)
 print('lecturas vs publicadas',u.corr('spearman').lect[['mapq','pase']].round(5).tolist())
 print('entre dx',u.groupby('ad')[['long','n50','rin','edad','pmi','lect']].mean().round(2).to_string())
 print('min max frac',np.min(y.values),np.max(y.values),(np.abs(y.values-np.round(y.values))>1.e-6).mean())
 for key,gene in POOL.items():
  w=y[g.eq(gene)];print(key,len(w),int(w.sum().min()),int(w.sum().max()),flush=True)
  if key=='RSRP1':print(pd.DataFrame(dict(n=(w>0).sum(axis=1),minimo=w.min(axis=1),media=w.mean(axis=1),maximo=w.max(axis=1))).sort_values('media',ascending=False).head(11).round(2).to_string())
if __name__=='__main__':readin()
