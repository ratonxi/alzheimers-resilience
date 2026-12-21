from estadistica import *
from ocultos import paired
from identidad import rare,raw
from scipy.optimize import brentq
def observed(p,depth,all_low):
 keep=p.rok&(p.n>=depth)
 t=p[keep]
 a=rare(t.n.to_numpy(),t.SST.to_numpy(),depth)
 assert np.isfinite(a).all()
 u=t.assign(det=a).groupby('id').agg(observados=('det','size'),senales=('det','sum'))
 u['nt']=p[p.rok].groupby('id').size()
 u['n']=p.loc[(p.n>=depth)|all_low].groupby('id').size()
 u['sinRNA']=p.loc[(p.n>=depth)&~p.rok].groupby('id').size().reindex(u.index,fill_value=0)
 u['conPoca']=p.loc[(p.n<depth)&p.rok].groupby('id').size().reindex(u.index,fill_value=0)
 u=u.loc[(u.nt>=20)&(u.observados>=15)].copy()
 u['media']=u.senales/u.observados
 u['falta']=u.n-u.observados
 if not all_low:assert np.array_equal(u.falta,u.sinRNA)
 assert (u.n>=u.observados).all() and u.media.min()>=0 and u.media.max()<1
 return u
def caps(z,v,eps,wt,mode):
 lo=(1-v)*z+v*np.maximum(z-eps,0)
 hi=(1-v)*z+v*np.minimum(z+eps,1.)
 if mode=='log':lo=np.log(lo);hi=np.log(hi)
 q=wt*lo;r=wt*hi
 return np.stack((np.minimum(q,r).sum(axis=-1),np.maximum(q,r).sum(axis=-1)),axis=-1)
def trans(v,m):return 100*(np.expm1(v) if m=='log' else v)
def run(t,adj,mode):
 z=P.loc[t.index,'tau_MTG'].rank(pct=True)
 cols={'tau':AGE,'calidad':AGE+Q,'copatologia':AGE+CO}[adj]
 a=P.loc[z.index,cols];ix=a.notna().all(axis=1)
 X=np.column_stack([np.ones(ix.sum()),z[ix],a[ix]])
 w=np.linalg.pinv(X)[1]*.5
 assert np.max(np.abs(w@X-np.eye(X.shape[1])[1]*.5))<1.e-6
 f=t.loc[ix];smooth=int(mode=='log' and f.media.min()==0)
 p=((f.senales+.5*smooth)/(f.observados+smooth)).to_numpy();r=(f.falta/(f.n+smooth)).to_numpy()
 ob=w@(np.log(p) if mode=='log' else p)
 edges=np.linspace(0,1,101);mat=trans(caps(p,r,edges[:,None],w,mode),mode)
 assert np.allclose(mat[0],trans(ob,mode))
 assert np.min(np.diff(mat[:,1]))>-1.e-6 and np.max(np.diff(mat[:,0]))<1.e-6
 change=np.nan
 if mat[-1,0]<=0<=mat[-1,1]:
  which=1 if ob<0 else 0
  change=brentq(lambda e:caps(p,r,e,w,mode)[which],0.,1.)
 # Verificar ambos extremos por reajustes directos en escalas lineal y logarítmica.
 for c in range(2):
  sel=(w>0) if c else (w<0)
  mu=(1-r)*p+r*sel
  b=np.linalg.lstsq(X,np.log(mu) if mode=='log' else mu,rcond=None)[0][1]/2
  assert abs(trans(b,mode)-mat[-1,c])<1e-6
 rng=np.random.default_rng(4118)
 draws=rng.integers(len(X),size=(9999,len(X)))
 W=np.linalg.pinv(X[draws])[:,1,:]*.5
 x0=trans(caps(p[draws],r[draws],0,W,mode)[:,0],mode)
 x=trans(caps(p[draws],r[draws],1,W,mode),mode)
 q=np.quantile(x,[.025,.975],axis=0)
 return [len(f),f.observados.sum(),f.n.sum(),f.falta.sum(),f.sinRNA.sum(),f.conPoca.sum(),np.median(r),np.max(r),trans(ob,mode),*np.quantile(x0,[.025,.975]),*mat[-1],*q[:,0],*q[:,1],100*change,smooth],mat
def main():
 t=paired()
 valid=t.rok
 counts=raw()
 y=pd.read_parquet(DATA/'rna_final.parquet')
 assert np.array_equal(y.n.to_numpy()[t.rf[valid]],t.n[valid])
 t['SST']=np.nan;t.loc[valid,'SST']=counts.SST.to_numpy()[t.rf[valid]]
 s=read(R/'partes_ATAC.tsv')
 d=read(R/'partes_valores_ATAC.tsv').query("tipo=='Sst'").set_index('id')
 out=[];curve=[]
 for name,m in [('red',t.altaA&(t.cA==0)),('atlas',t.aok&t.asub.eq('Sst'))]:
  for label,n,full in [('4k',4000,False),('1.5k',1500,False),('todos',4000,True)]:
   u=observed(t[m],n,full)
   if name=='red' and label=='4k':
    assert set(d.index)==set(u.index)
    assert np.allclose(u.media,d.loc[u.index].detection)
   for adj in ['tau','calidad','copatologia']:
    for mode in ['log','lineal']:
     key=[name,label,adj,mode];stats0,grid=run(u,adj,mode)
     if name=='red' and label=='4k' and mode=='log':
      v=s[(s.tipo=='Sst')&(s.ajuste==adj)&(s.medida=='detection')&(s.parte=='marcador')]
      assert np.isclose(v.cambio.item(),stats0[8])
     out.append(key+stats0)
     for j,values in enumerate(grid):curve.append(key+[j,*values])
 keys=['modelo','profundidad','ajuste','escala']
 cols='personas observados total ausentes sin_arn someros fr_med fr_max efecto li ls peor mejor peor_li peor_ls mejor_li mejor_ls cambio_signo_pp suavizado'.split()
 a=pd.DataFrame(out,columns=keys+cols);b=pd.DataFrame(curve,columns=keys+['margen','limite_menor','limite_mayor'])
 save(a,'cotas');save(b,'cotas_curva')
 print(a.query("escala=='log' and ajuste=='tau'").round(3).to_string(index=False),flush=True)
if __name__=='__main__':main()
