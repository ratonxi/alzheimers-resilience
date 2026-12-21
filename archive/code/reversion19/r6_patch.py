from r6_base import *
from itertools import product
VARS='SST VGF NPTXR GAD2 GAD1 SCG3 SLC32A1 NTRK2 GRIA4 SYT1 SYP NPTX2 NRN1 SCG2'.split()
FEATURES='rheobase_i fi_fit_slope input_resistance tau adapt_mean width_rheo'.split()
def dataset():
 p=OLD/'patchseq'
 t=pd.read_parquet(p/'datos.parquet')
 n=np.load(p/'nombres.npz')
 x=np.memmap(p/'exp.bin',mode='r',dtype='float32',shape=(len(n['cells']),len(n['genes'])))
 ids=pd.Index(n['cells']).get_indexer(t.patched_cell_container)
 j=pd.Index(n['genes']).get_indexer(VARS)
 assert min(ids)>=0 and min(j)>=0
 for gen,ix in zip(VARS,j):
  if gen in t:assert np.array_equal(t[gen],x[ids,ix])
  t[gen]=x[ids,ix].astype(float)
 t['GAD2_GAD1']=t.GAD2-t.GAD1
 t['nuevos']=(t.NPTXR+t.SCG3+t.GAD2)/3
 t['dos']=(t.SST+t.VGF)/2
 t['cultura']=t.condition.eq('culture').astype(float)
 t['estado']=(t.SST.gt(0).astype(int)+t.VGF.gt(0).astype(int))
 return t
def raw(t):
 s=t[t.tipo=='SST'];print('total',len(t),len(s),flush=True)
 tp=s.groupby('Donor')[['SST','rheobase_i']].mean()
 print('todos',len(tp),stats.spearmanr(tp.SST,tp.rheobase_i))
 w=s[s.rheobase_i.notna()].copy()
 assert w.correcto.all() and len(w)==145
 rows=[]
 for group,k in [('todos',s),('medidos',w),('coinciden',w[w.groupby('Donor').condition.transform('nunique')>1])]:
  for label,a in [('total',k),('cultivo',k[k.cultura==1]),('agudo',k[k.cultura==0])]:
   z=a.groupby('Donor')[['SST','rheobase_i']].mean().dropna()
   rr=stats.spearmanr(z.SST,z.rheobase_i) if len(z)>2 else (np.nan,np.nan)
   rows.append(dict(analisis=group,tipo=label,n=len(a),n_sst=a.SST.notna().sum(),n_reo=a.rheobase_i.notna().sum(),personas=a.Donor.nunique(),subtipos=a.subtipo.nunique(),comun=a.groupby(['Donor','subtipo']).condition.nunique().gt(1).sum(),sin_dos=(a.estado==0).sum(),ambos=(a.estado==2).sum(),mediana_sst=a.SST.median(),mediana_reo=a.rheobase_i.median(),rho_n=len(z),rho=rr[0],p=rr[1]))
 save(rows,'r6_patch_muestras')
 p=w.groupby(['Donor','condition'])[['rheobase_i','SST','VGF','GAD2']].mean().unstack()
 d=p.xs('culture',axis=1,level=1)-p.xs('acute',axis=1,level=1)
 d=d.dropna()
 weights=np.asarray(list(product([-1,1],repeat=len(d))))
 q=np.mean(abs(weights@d.values)>=abs(d.values.sum(axis=0))-1e-10,axis=0)
 save(pd.DataFrame(dict(senal=d.columns,n=len(d),delta=d.mean().values,mediana=d.median().values,mayor=(d>0).sum().values,p=q)),'r6_patch_comparten')
 return w
def fit(t,mode=0,seed=220046):
 cats=[] if mode=='cruda' else ['condition']+(['subtipo'] if mode not in ['condicion'] else [])
 cont=[] if mode=='cruda' else ['log_genes']
 if mode=='enlace':cont+=['SST','VGF']
 if mode=='persona':cats+=['Donor']
 if mode=='estrato':cats=['Donor','subtipo','condition']
 if mode=='exacta':
  t=t.copy()
  t['unidad']=t.groupby(['Donor','subtipo','condition']).ngroup().astype(str)
  cats=['unidad']
 if 'Donor' in cats or 'unidad' in cats:
  t=t[t.groupby('unidad' if 'unidad' in cats else 'Donor').SST.transform('size')>1].copy()
 X=np.c_[np.ones(len(t)),t[cont]] if cont else np.ones((len(t),1))
 if cats:X=np.c_[X,pd.get_dummies(t[cats],dtype=float)]
 b=np.linalg.matrix_rank(X)
 H=np.eye(len(t))-X@np.linalg.pinv(X,rcond=1e-10)
 assert np.allclose(H@H,H,atol=1.e-10) and np.allclose(H.T,H,atol=1e-10)
 genes=VARS+['GAD2_GAD1','nuevos','dos'] if mode!='enlace' else VARS[2:]+['GAD2_GAD1','nuevos']
 gp=t.groupby('Donor').indices; n=len(gp)
 ex=H@t[genes].to_numpy(float)
 ey=H@t[FEATURES].to_numpy(float)
 vals=ex.T@ey
 num=np.stack([ex[i].T@ey[i] for i in gp.values()])
 xx=np.sum(ex**2,axis=0);yy=np.sum(ey**2,axis=0)
 assert np.allclose(vals,num.sum(axis=0))
 corr=vals/np.sqrt(xx[:,None]*yy[None,:])
 beta=vals/xx[:,None]
 signs=np.random.default_rng(seed).choice([-1.,1.],(39999,n))
 z=num.reshape(n,-1)
 z=z/np.maximum(np.linalg.norm(z,axis=0),1e-12)
 obs=np.abs(z.sum(axis=0));ref=np.abs(signs@z)
 p=(1+(ref>=obs-1e-10).sum(0))/40000
 pmax=(1+(ref.max(axis=1)[:,None]>=obs[None,:]-1e-10).sum(0))/40000
 m=pd.DataFrame(dict(modelo=mode,gen=np.repeat(genes,len(FEATURES)),variable=np.tile(FEATURES,len(genes)),celdas=len(t),personas=n,rango=b,r=corr.ravel(),b=beta.ravel(),p=p,pmax=pmax))
 s=m.gen.isin(['SST','VGF','NPTXR','GAD2','SCG3','GAD2_GAD1'])&m.variable.eq('rheobase_i')
 if s.sum()==6:m.loc[s,'holm6']=holm(m.loc[s,'p'])
 return m
def main():
 t=raw(dataset())
 f=pd.concat([fit(t,k)for k in ['cruda','condicion','subtipo','persona','exacta','enlace']],ignore_index=True)
 v=tab('patch_electrica',A/'res').query("grupo=='revisada' and ajuste in ['cruda','subtipo','persona']")
 b=v.merge(f[f.gen=='SST'],left_on=['ajuste','variable'],right_on=['modelo','variable'],validate='1:1')
 assert len(b)==18 and np.allclose(b.r_x,b.r_y)
 save(f,'r6_patch')
 print(report(f[(f.gen=='SST')&(f.variable=='rheobase_i')]))
 print(report(f[f.modelo.isin(['subtipo','persona','exacta'])].nsmallest(6,'pmax')))
if __name__=='__main__':main()
