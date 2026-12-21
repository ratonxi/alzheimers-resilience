from base import *
from depositos import zen
S=C/'synpares'
S.mkdir(exist_ok=True)
def meta_syn():
 fields=[]
 for j,(fn,nb,url,md5) in enumerate(zen('5523860')):
  if not ('_hSyn_' in fn and fn.endswith('.txt')):continue
  name=fn.split('.fcs')[0]
  yr=int(name.split('_')[1])
  test='TC10' in name
  co=re.search(r'(?:HF[0-9]+[_-][0-9]+|TC10[12])',name)[0]
  dx='tecnico' if test else next(k for k in ['LBD','PHAD','LowNo'] if k in name)
  region=name.split('_')[4] if yr==2019 else ('pool' if test else re.search('_Co_(BA9|Hipp|DLCau)_',name)[1])
  f=C/('5523860_'+fn).replace(' ','_')
  fields.append(dict(l=j,path=f,md5=md5,size=nb,grupo=dx,suj=co,region=region,lado='pre' if fn.endswith('Gep-.txt') else 'post',serie=yr,batch=re.search(r'BC\d+',name)[0],presente=f.exists()))
 s=pd.DataFrame(fields)
 assert s.groupby('suj').grupo.nunique().max()==1
 return s
NAMES='EAAT1 VMAT2 VAMP2 LRRK2 SNCA GFAP PRKN CASP3 BIN1 TMEM230 CD47 GATM VGLUT DAT SNAP25 NET pTau pSyn PARK7 Ab42 CALR CD56 GBA1 NT3 PRP APOE Ab40 GAD65 GAMT LC3B Tau APP K48 SERT SLC6A8'.split()
KEYS='EAAT1 VMAT2 Synaptobrevin2 LRRK2 a-Synuclein GFAP PARKIN Casp3_Acti BIN1 TMEM230_C20orf30 CD47 GATM_1 VGLUT DAT SNAP25 NET p-Tau_S202_T205 a-Synuclein_pS129 DJ-1_PARK7 b-Amyloid_X42 Calreticulin CD56 GBA1 3NT PrP_CD230 ApoE b-Amyloid_X40 GAD65 GAMT_2 LC3B Tau APP K48-Ubiquitin SERT SLC6A8'.split()
def raw(d):
 with d.path.open('r',encoding='utf-8-sig') as file:
  file.readline()
  fields=file.readline().strip().split('\t')
  q=[t.split('_',1)[-1].split('_(')[0] for t in fields[1:]]
 assert d.path.stat().st_size==d.size and digest(d.path,'md5')==d.md5
 assert set(q)==set(KEYS),(d.l,sorted(set(q)-set(KEYS)),sorted(set(KEYS)-set(q)))
 df=pd.read_csv(d.path,skiprows=1,sep='\t',dtype=np.float32,low_memory=False)
 df=df.iloc[:,1:]
 df.columns=[NAMES[KEYS.index(t)] for t in q]
 v=np.ascontiguousarray(df[NAMES].values)
 assert np.isfinite(v).all() and v.shape[1]==35
 return v
def synfile(d):return S/('serie_'+d.md5+'.npy')
def syn(d):
 p=synfile(d)
 if p.is_file():return np.load(p,mmap_mode='r')
 v=raw(d)
 with p.with_suffix('.tmp').open('wb') as f:np.save(f,v)
 p.with_suffix('.tmp').replace(p)
 return v
def main():
 t=meta_syn()
 print(t.groupby(['serie','grupo','lado']).agg(ficheros=('l','size'),presentes=('presente','sum'),donantes=('suj','nunique')).to_string())
 print(pd.crosstab([t.serie,t.grupo,t.lado],t.region))
 print('Repetidos',t[t.grupo.ne('tecnico')].duplicated(['suj','region','lado']).sum())
 stats0=[]
 for i,d in enumerate(t.sort_values('size').itertuples(index=False)):
  if not d.presente:continue
  a=syn(d)
  stats0.append(dict(grupo=d.grupo,serie=d.serie,region=d.region,lado=d.lado,eventos=len(a),negativos=np.sum(a<0),ceros=np.sum(a==0),nulas=np.sum(np.all(a==0,axis=1))))
  if i%20==0:print(i+1,flush=True)
 f=pd.DataFrame(stats0)
 if len(t)==len(f):
  by=f.groupby(['grupo','serie','region','lado']).agg(n=('eventos','size'),eventos=('eventos','sum'),minimo=('eventos','min'),maximo=('eventos','max'),negativos=('negativos','sum'),ceros=('ceros','sum'),nulas=('nulas','sum')).reset_index()
  save(by,'syn_inventario')
 print('Leídos',len(f),f.eventos.sum(),flush=True)
if __name__=='__main__':main()
