from ovillos_clases import *
from ovillos_cuatro import profiles_by_cell
from ovillos_tests import scalar
from mpc_local import estimates
import itertools
from scipy.optimize import brentq
SITES=['AT8-','AT8+','control']
PROBES0=FIVE+['MPC1','MPC2','PDHA1','PDHB','NDUFS8','GRHPR','DBT','PAFAH1B3','PRKCE','SYP','SYN1','SNAP25','STX1A','STXBP1','VAMP2','ATP8A1','MYH10','SARM1','CAMK2A','NPTX2','SATB2','TUBB3','UCHL1','ENO2','MAP2','GAP43','GAD1','GAD2','SLC17A7','PVALB','VIP','SST','SYT1','DLG4','APP','MAPT','BCKDK','RBFOX3','SLC32A1']
RAT0=['VGF/SCG2','NRN1/SCG2','VGF/NRN1','DBT/PAFAH1B3','MPC2/MPC1','NDUFS8/GRHPR']
@lru_cache(None)
def pm():
 a=np.array(list(itertools.combinations(range(16),8)))
 op=np.full((len(a),16),-1./8)
 op[np.arange(len(a))[:,None],a]=1./8.
 return op
def diff(values):
 y=np.array(values);assert y.shape==(16,) and np.all(np.isfinite(y))
 d=y[:8];c=y[8:];b=d.mean()-c.mean()
 T=pm()@y
 p=np.mean(abs(T)>=abs(b)-1.e-11)
 v=stats.ttest_ind(d,c,equal_var=False)
 ci=v.confidence_interval()
 rem=np.r_[(d.sum()-d)/7-c.mean(),d.mean()-(c.sum()-c)/7]
 z=dict(m_ad=d.mean(),m_control=c.mean(),b=b,li=ci.low,ls=ci.high,p=p,p_welch=v.pvalue,p_u=stats.mannwhitneyu(d,c).pvalue,omite_min=rem.min(),omite_max=rem.max())
 return z|scale(z,np.log(2.))
def normalized(x):
 return .5+1.e6*x/x.sum(axis=-1,keepdims=True)
def mix(a,p):
 # p indexes a fraction of total recovered RNA from the AT8+ sorted arm. Pseudocount common to all arms.
 return np.vstack([(1.-p)*a[::2][:8]+p*a[1::2][:8],a[16:]])
def extract(a,keys):
 x=pd.DataFrame(np.log2(a),columns=keys)
 for s in RAT0:
  aa,bb=s.split('/')
  if aa in x and bb in x:x[s]=x[aa]-x[bb]
 return x
def envelope(a,keys):
 u=extract(mix(a,0.),keys)
 v=extract(mix(a,1.),keys)
 assert np.allclose(v.iloc[8:],u.iloc[8:])
 for g in u.columns:
  ctrl=u[g].to_numpy()[8:]
  c=ctrl.mean()
  n=u[g].to_numpy()[:8]
  p=v[g].to_numpy()[:8]
  def at(z):
   if '/' in g:
    x,y=g.split('/')
    def vv(name):return (1.-z)*np.exp2(u[name].to_numpy()[:8])+z*np.exp2(v[name].to_numpy()[:8])
    return np.log2(vv(x)/vv(y))
   else:return np.log2((1.-z)*np.exp2(n)+z*np.exp2(p))
  def f(z):return at(z).mean()-c
  grid=np.linspace(0,1,101);d=np.array([f(z) for z in grid])
  idx0=np.flatnonzero(d[:-1]*d[1:]<=0)
  roots=[brentq(f,grid[k],grid[k+1]) for k in idx0]
  lows=np.minimum(n,p);highs=np.maximum(n,p)
  # ratios of positive affine functions are monotone or constant for any donor.
  for z in [.063,.08,.2,.6]:
   assert (at(z)<=highs+1.e-9).all() and (at(z)>=lows-1.e-9).all()
  lo=lows.mean()-c;hi=highs.mean()-c
  extreme=highs if hi<0 else lows if lo>0 else None
  ztest=diff(np.r_[extreme,ctrl]) if extreme is not None else {}
  yield dict(gen=g,positivo=(p>n).sum(),d0=d[0],d1=d[-1],d063=f(.063),minimo=lo,maximo=hi,signo_estable=bool(lo>0 or hi<0),p_extremo=ztest.get('p',np.nan),n_raices=len(roots),primer_cruce=roots[0] if roots else np.nan,**{v:100.*np.expm1(s*np.log(2)) for v,s in [('sin_pct',d[0]),('con_pct',d[-1]),('peso063_pct',f(.063)),('minimo_pct',lo),('maximo_pct',hi)]})
def balance(y,n):
 # fixed profile over the common support of all 24 libraries in each class.
 if y.ndim==3:y=y[:,None,:,:];n=n[:,None,:]
 lo=n.min(axis=0)
 z=np.einsum('ijk,ijkl->ijl',lo[None,:,:]/np.maximum(n,1),y)
 return normalized(z),lo.sum(axis=1)
def simulations():
 h=np.load(C/'ovillos_somas.npz');c=np.load(C/'ovillos_sanos.npz')
 genes=pd.Index(h['genes']);keys=[k for k in PROBES0 if (genes==k).sum()==1]
 pos=np.array([np.flatnonzero(genes==s)[0] for s in keys])
 assert set(FIVE).issubset(keys)
 nt=np.vstack([h['nbin'],c['n']])
 yt=np.concatenate([h['bins'],c['y']])
 assert np.array_equal(yt[:16].sum(axis=1),h['inicial'])
 y=yt.sum(axis=1)
 yield 'todos',normalized(y)[:,pos],keys,nt.sum(axis=1).min(),y.sum(axis=1)/nt.sum(axis=1)
 b,minn=balance(yt,nt)
 yield 'igual_umi',b[:,0,pos],keys,minn.min(),None
 for tag in ['asignada','calidad','principal']:
  u,n=profiles_by_cell(tag,FIXED)
  files=[np.load(ROOTM/f'{tag}_c{i}.npz') for i in range(8)]
  h1=np.stack([f['y'][FOUR] for f in files]);n1=np.stack([f['n'][FOUR] for f in files])
  full=np.concatenate([u,h1]);co=np.vstack([n,n1])
  if co.min()<10:continue
  # Equal-weight geometric mean across four classes, per participant. Do not mix the resulting ratio as a physically pooled tissue.
  z=np.exp2(np.log2(normalized(full)[:,:,pos]).mean(axis=1))
  yield tag,z,keys,co.min(),None
  if tag=='asignada':
   allf=[np.load(ROOTM/f'{tag}_{i}.npz') for i in range(16)]+files
   q=np.stack([f['bins'] for f in allf]);n=np.stack([f['binn'] for f in allf])
   b,minn=balance(q,n)
   if minn.min()>=10:yield 'clase_umi',np.exp2(np.log2(b[:,:,pos]).mean(axis=1)),keys,minn.min(),None
def lab():
 a,b=meta()
 t=pd.concat([a,b],ignore_index=True)
 d=pd.DataFrame(index=t.index)
 for v,k in [('edad','age'),('rin','rin'),('pmi','pmi (hr)')]:d[v]=pd.to_numeric(t[k])
 d['mujer']=t.gender.eq('F').astype(int)
 d['ad']=np.repeat([1.,0.],[16,8])
 return d
def run():
 d=lab()
 rows=[];sens=[];parts=[];curves=[];cross=[];qc=[]
 for tag,a,genes,nmin,prof in simulations():
  print(tag,nmin,flush=True)
  positive=(tag=='todos')
  x=extract(a,genes)
  if positive:
   d['prof']=np.log(prof)
   for label,idx in [('AT8-',np.arange(0,16,2)),('AT8+',np.arange(1,16,2)),('control',np.arange(16,24))]:
    w=d.iloc[idx]
    for k in ['edad','mujer','pmi','rin','prof']:
     vals=np.exp(w[k]) if k=='prof' else w[k]
     qc.append(dict(grupo=label,medida=k,n=len(vals),media=vals.mean(),mediana=vals.median(),p25=vals.quantile(.25),p75=vals.quantile(.75)))
  if tag in ['todos','igual_umi']:
   parts.extend([dict(modelo=tag,**r) for r in envelope(a,genes)])
   for w in [0.,.01,.03,.063,.1,.2,.3,.4,.5,.75,1.]:
    q=extract(mix(a,w),genes)
    for k in q:
     vals=q[k].values
     curves.append(dict(modelo=tag,peso=w,gen=k,b=vals[:8].mean()-vals[8:].mean()))
  for state,ind in [('AT8-',np.arange(0,16,2)),('AT8+',np.arange(1,16,2))]:
   idx=np.r_[ind,16:24]
   u=d.iloc[idx].copy()
   for g in x:
    y=x[g].to_numpy()[idx]
    f=diff(y)
    rows.append(dict(modelo=tag,estado=state,gen=g,principal=positive and g in ['VGF','VGF/SCG2'] and state=='AT8-',umin=nmin,**f))
    if positive and g in FIVE+RAT0+['MPC1','MPC2','PDHA1']:
     u['expresion']=y
     for cc in [['edad','mujer','pmi'],['edad','mujer','pmi','rin'],['prof'],['edad','mujer','pmi','prof']]:
      q=estimates(u,'ad','expresion',cc)
      if q:sens.append(dict(modelo=tag,estado=state,gen=g,control=','.join(cc),**q,**scale(q,np.log(2.))))
  for g in x:
   u=x[g].to_numpy()[:16]
   f=scalar(u[1::2]-u[::2])
   cross.append(dict(modelo=tag,gen=g,**f,**scale(f,np.log(2.))))
 r=pd.DataFrame(rows);assert r.principal.sum()==2
 r.loc[r.principal,'holm2']=holm(r.loc[r.principal,'p'])
 r['q']=bh(r.p);r['holm']=holm(r.p)
 save(r,'ovillos_control');save(parts,'ovillos_intervalo');save(sens,'ovillos_sensible')
 save(curves,'ovillos_curvas');save(qc,'ovillos_control_calidad');save(cross,'ovillos_divergencia')
 print(report(r[r.gen.isin(['VGF','VGF/SCG2'])],'modelo estado gen umin cambio cambio_li cambio_ls p holm2'))
 a=pd.DataFrame(parts)
 print(report(a[(a.modelo=='todos')&a.gen.isin(FIVE+RAT0)],'gen positivo sin_pct con_pct peso063_pct minimo_pct maximo_pct primer_cruce',3))
if __name__=='__main__':run()
