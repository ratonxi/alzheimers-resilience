from base import *
from depositos import pick,ED_IDS
from zipfile import ZipFile
from io import BytesIO
from functools import lru_cache
RAD=list(range(1,21));A0='Nothing';ADP='AD_placa';ADN='AD_ovillo';AD0='EA_control'
TESTS=[AD0,ADP,ADN]
OTROS=['EA_todos','EA_placa_ovillo','Todos_placa','Todos_ovillo','Ctrl_placa','Ctrl_ovillo']
def edzip(k=0,pat='Data.zip'):
 p=pick(ED_IDS[k],pat)[0]
 return ZipFile(p)
def look(z,pat):
 files=[x for x in z.namelist() if re.search(pat,x) and not x.startswith('__MACOSX') and not Path(x).name.startswith('.')]
 assert len(files)==1,(pat,len(files))
 return files[0]
def frame(z,pat,enc='utf-8-sig'):
 return pd.read_csv(BytesIO(z.read(look(z,pat))),encoding=enc,encoding_errors='replace',low_memory=False)
def rawdata(emit=False):
 z=edzip();x=frame(z,r'/densities_text_v7\.csv$').set_index('image_ID');codes=frame(z,r'/Caitlin_Samples\.csv$').set_index('sequence_name')
 assert codes.index.is_unique and x.index.is_unique and x.case_ID.nunique()==32 and len(x)==231
 assert (x.case_ID==codes.case_ID.loc[x.index]).all()
 assert x.groupby('case_ID')[['disease','age','sex','PMI','apoe','BBN']].nunique().max().max()==1
 assert x.BBN.nunique()==32 and x.groupby('BBN').case_ID.nunique().max()==1
 x['dx']=(x.disease=='AD').astype(float)
 x['e4']=(x.apoe=='E4').astype(float)
 x['mujer']=(x.sex=='f').astype(float)
 x['zona']=x.image_region.str.strip()
 assert set(x.zona)=={A0,'Plaque','NFT'}
 x['thick']=x.stack_length.astype(float)
 x['tau_alz50']=np.log1p(x.unpaired_density_ALZ50/1.e6)
 metrics={};checks=[];seen=None
 for ch,tag in [('SY38','pre'),('PSD','post')]:
  x['d'+tag]=x['unpaired_density_'+ch]/1.e9
  x['q'+tag]=x['paired_density_'+ch]/1.e9
  x['f'+tag]=x['q'+tag]/x['d'+tag]
  assert x['f'+tag].between(0,1,inclusive='neither').all()
 for r in RAD:
  w=frame(z,rf'/{r//10}_{r%10}_microns\.csv$')
  raw=len(w)
  w=w.drop_duplicates().copy()
  assert not w.duplicated(['name','channel']).any() and len(w)==456
  assert raw==(912 if r==1 else 456)
  for ch,ot,tag in [('SY38','PSD','pre'),('PSD','SY38','post')]:
   v=w[w.channel==ch].set_index('name').sort_index()
   assert (v[ch]==0).all() and (v.objects>0).all() and v[ot].between(0,v.objects).all()
   if seen is None:seen=v.index
   else:assert v.index.equals(seen)
   if r==1:metrics['n'+tag]=v.objects
   else:assert (metrics['n'+tag]==v.objects).all()
   f=v[ot]/v.objects
   if r>1:
    assert (f>=metrics[f'f{tag}{r-1}']).all()
   metrics[f'f{tag}{r}']=f
   dif=(x[f'f{tag}']-f).abs().dropna() if r==5 else []
   if r==5:
    assert len(dif)==214 and dif.max()<1.e-7
   checks.append(dict(nm=100*r,canal=tag,n_filas=raw,campos=len(v),vinculados=len(v.index.intersection(x.index)),media_global=f.mean(),
        media_mediana_caso=f.reindex(x.index).groupby(x.case_ID).median().mean(),completos=(f==1).sum(),sin_par=(f==0).sum(),error_max_500=max(dif) if len(dif) else np.nan))
 m=pd.DataFrame(metrics)
 a=x.join(m,how='inner')
 assert len(a)==214 and a.index.is_unique
 if emit:
  save(checks,'edi_integridad')
  out=[]
  for tag,n in [('fig1',x),('radios',a)]:
   for (dx,zona),v in n.groupby(['disease','zona']):
    out.append(dict(origen=tag,grupo=dx,campo=zona,n_imagenes=len(v),casos=v.case_ID.nunique(),cortes_mediana=v.thick.median()))
  save(out,'edi_cobertura')
  vd=(a.npre/a.dpre)/(a.npost/a.dpost)
  print('volumen relativo pre/post',vd.quantile([0,.5,1]).round(6).tolist())
  # The same neuropil volume should be used in both markers.
  save([dict(n=len(a),mediana=vd.median(),p05=vd.quantile(.05),p95=vd.quantile(.95),discrepan_1pct=((vd-1).abs()>.01).sum())],'edi_volumen')
 return x,a
def features(u,r=5,full=False):
 v=u[['case_ID','zona','dx','age','mujer','e4','PMI','thick','tau_alz50']].copy()
 assert r in RAD
 for a,b in [('pre','post'),('post','pre')]:
  f=u['f'+a+str(r)] if not full else u['f'+a]
  assert f.gt(0).all()
  h=-np.log1p(-np.minimum(1-1.e-10,f))
  v['F'+a]=np.log(f)
  v['D'+a]=np.log(u['d'+a])
  v['P'+a]=v['D'+a]+np.log(f)
  v['K'+a]=np.log(f)-np.log(u['d'+b])
  v['H'+a]=np.log(h)-np.log(u['d'+b])
  if r==3 and not full:
   def hr(k):return -np.log(1.-u['f'+a+str(k)])
   v['C'+a]=np.log(f)-np.log(u['f'+a+'8'])
   v['CH'+a]=np.log(h)-np.log(hr(8))
   v['X'+a]=h-(hr(9)-hr(6))*(.3**3)/(.9**3-.6**3)
 for name in ['F','D','P','K','H','C','CH','X']:
  if name+'pre' in v:v[name]=.5*(v[name+'pre']+v[name+'post'])
 assert np.max(np.abs(v.P-v.Dpre-v.Dpost-v.K))<1.e-10
 assert np.isfinite(v.select_dtypes('number')).all().all()
 return v
def contraste(v,t,mode='median'):
 f=lambda z:getattr(z.groupby('case_ID',sort=True),mode)(numeric_only=True)
 if t in [AD0,'EA_todos']:
  u=f(v.loc[v.zona.eq(A0)] if t==AD0 else v)
  assert u.dx.nunique()==2
  return u,False
 field='Plaque' if 'placa' in t else 'NFT'
 ref='NFT' if t=='EA_placa_ovillo' else A0
 w=v if t.startswith('Todos_') else v.loc[v.dx.eq(0 if t.startswith('Ctrl_') else 1)]
 p=f(w.loc[w.zona.eq(field)])
 n=f(w.loc[w.zona.eq(ref)])
 common=p.index.intersection(n.index)
 d=p.loc[common]-n.loc[common]
 d[['age','mujer','e4','PMI','dx']]=p.loc[common,['age','mujer','e4','PMI','dx']]
 return d,True
def estimar(d,par,y,adj=()):
 if not par:return regress(d,'dx',y,list(adj))
 z=d[[y]+list(adj)].dropna()
 w=np.c_[np.ones(len(z)),z[list(adj)].to_numpy(float)]
 inv=np.linalg.pinv(w);h=(w*inv.T).sum(axis=1)
 assert np.linalg.matrix_rank(w)==w.shape[1] and h.max()<1-1.e-7
 feature=z[y].to_numpy(float);b=inv@feature;err=(feature-w@b)/(1-h)
 loo=b[0]-inv[0]*err;se=np.linalg.norm(inv[0]*err)
 n=len(z);df=n-w.shape[1];t=stats.t.ppf(.975,df)
 return dict(n=n,b=b[0],se=se,li=b[0]-se*t,ls=b[0]+se*t,p=2*stats.t.sf(abs(b[0])/se,df),
  palanca=h.max(),omite_min=loo.min(),omite_max=loo.max(),mismo_signo=int((loo*b[0]>0).sum()),
  concordantes=int((feature*b[0]>0).sum()),p_signo=stats.binomtest((feature>0).sum(),(feature!=0).sum()).pvalue)
def row(v,t,y,r,mode='median',adj=(),grupo='',origen='radios'):
 d,par=contraste(v,t,mode)
 if grupo:d=d.loc[d.e4.eq(1 if grupo=='E4' else 0)]
 if len(d)<4:return None
 if not par and d.dx.value_counts().min()<2:return None
 h=estimar(d,par,y,adj)
 return dict(serie=origen,nm=100*r,contraste=t,y=y,ajuste=' + '.join(adj) or 'sin',resumen=mode,subgrupo=grupo or 'todos',**h,**(scale(h) if not y.startswith('X') else {}))

if __name__=='__main__':
 x,a=rawdata(True)
 for t in TESTS:
  y=contraste(features(a,3),t)
  print(t,len(y[0]),y[0].dx.value_counts().to_dict())
