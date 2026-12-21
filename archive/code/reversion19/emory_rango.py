"""Cotas de contrastes lineales a partir de correlaciones publicadas completas.
No estimamos niveles proteicos individuales ni usamos correlaciones incompletas.
"""
from emory import *
GR=['AD','AsymAD','Control']
DEN='spine_density'
def decomp(y,t):
 n=len(y);k=len(GR)
 ns=y[GR].sum().values
 sd=y[DEN].std()
 c=t[GR].values*np.sqrt((n-1)/n*(n-ns)/ns)
 d=y[GR].values.T@(y[DEN]-y[DEN].mean()).values/ns
 assert np.max(abs(c@ns))<1e-6
 within_x=(n-1)*sd**2-(d*d)@ns
 within_z=(n-1)-(c*c)@ns
 total=(n-1)*sd*t[DEN].to_numpy()
 between=c@(d*ns)
 within=total-between
 b=within/within_x
 df=n-k-1
 res=(within_z-within*b)/df
 rr=within/np.sqrt(within_z*within_x)
 gap=c[:,1]-c[:,0];gapd=d[1]-d[0]
 ga=gap-b*gapd
 se=np.sqrt(res*(1./ns[1]+1./ns[0]+gapd**2/within_x))
 delta=se*stats.t.ppf(.975,df)
 p=2*stats.t.sf(abs(ga/se),df)
 a=pd.DataFrame(dict(par=t.index,n=n,r=total/((n-1)*sd),entre=between/((n-1)*sd),dentro=within/((n-1)*sd),
  r_parcial=rr,pendiente=b,brecha=gap,b=ga,li=ga-delta,ls=ga+delta,se=se,p=p,
  media_AD=c[:,0],media_AsymAD=c[:,1],media_CT=c[:,2]))
 ref=partial(y,t,GR[1],[GR[2],DEN])
 assert np.allclose(a[['b','li','ls','se','p']].values,ref[['b','li','ls','se','p']].values,atol=1.e-7,rtol=0.)
 return a
def extras(y):
 d=embook(3).replace('',np.nan).set_index('Case Number').reindex(y.index)
 v=y.copy()
 for j in ['Age','BRAAK','CERAD','PMI']:v[j]=pd.to_numeric(d[j])
 v['female']=d.Sex.eq('f').astype(float)
 v['sub']=10*v[PT].sum(1)
 return v
def weight(v,k,adj,e='AsymAD'):
 # w'z = slope of e in the selected sample, adjusted for adj, with an intercept
 X=np.column_stack([np.ones(k.sum()),v.loc[k,adj].to_numpy(float)])
 u=v.loc[k,e].to_numpy(float)
 res=u-X@np.linalg.lstsq(X,u,rcond=None)[0]
 assert res@res>1e-7
 w=np.zeros(len(v));w[k]=res/(res@res)
 return w
def interval(y,t,cols,W):
 n=len(y);W=np.atleast_2d(W).T
 X=y[cols].to_numpy(dtype=float)
 X=(X-X.mean(0))/X.std(0,ddof=1)
 r=t[cols].to_numpy(dtype=float)
 S=X.T@X/(n-1)
 G=np.linalg.inv(S)
 eta=1.-(r*(r@G)).sum(1)
 assert min(eta)>-1e-7
 # proj(W) = X(X'X)^(-1)X'W. Work only with inner products.
 K=X.T@W
 center=(r@G)@K
 dist2=(W*W).sum(0)-((G@K)*K).sum(0)/(n-1)
 assert abs(W.sum(0)).max()<1.e-8 and min(dist2)>-1.e-8
 radius=np.sqrt(np.maximum(eta,0.)[:,None]*(n-1)*np.where(dist2>1.e-12,dist2,0.)[None,:])
 return center-radius,center+radius
def configs(v):
 at=v.Control.eq(0);ones=np.ones(len(v),bool)
 a=v.AsymAD.eq(1);b=v.AD.eq(1)
 l=max(v.loc[a,DEN].min(),v.loc[b,DEN].min())
 r=min(v.loc[a,DEN].max(),v.loc[b,DEN].max())
 for etiqueta,s,ct in [('todos',ones,['Control']),('casos',at,[])]:
  for code,extra in [('sin',[]),('dens',[DEN]),('suma',['sub']),('edad_sexo',[DEN,'Age','female']),('Braak',['BRAAK']),
               ('Braak_edad_sexo',['BRAAK','Age','female']),('dens_Braak',[DEN,'BRAAK']),('dens_Braak_edad_sexo',[DEN,'BRAAK','Age','female']),
               ('dens_Braak_CERAD',[DEN,'BRAAK','CERAD']),('forma',SKEYS[2:])]:
   yield etiqueta+'_'+code,s,ct+extra
 yield 'soporte_densidad',at&v[DEN].between(l,r),[DEN]
 yield 'solo_clasif',at&(abs(v[DEN]-v['sub'])<1.e-6),[DEN]
 yield 'Braak_3_4',at&v.BRAAK.between(3,4),[]
 yield 'Braak_3_4_dens',at&v.BRAAK.between(3,4),[DEN]
def bounds(y,t):
 v=extras(y)
 cfg=list(configs(v))
 weights=[weight(v,s,adj) for _,s,adj in cfg]
 m=v.Control.eq(0)
 for k in [np.ones(len(v),bool),m.to_numpy()]:
  for i in np.flatnonzero(k):
   z=k.copy();z[i]=False
   weights.append(weight(v,z,[DEN]+(['Control'] if k.sum()==len(v) else [])))
 output=[]
 for nom,cols in [('minimos',['AsymAD','Control',DEN]),('completos',y.dropna(axis=1).columns.drop('AD').tolist())]:
  lo,hi=interval(y,t,cols,weights)
  for j,(et,s,adj) in enumerate(cfg):
   output.append(pd.DataFrame(dict(par=t.index,modelo=et,informacion=nom,n=s.sum(),n_asym=int(v.loc[s,'AsymAD'].sum()),
      n_ad=int(v.loc[s,'AD'].sum()),minimo=lo[:,j],maximo=hi[:,j])))
  j=len(cfg)
  for et,k in [('todos_omite_uno',len(v)),('casos_omite_uno',int(m.sum()))]:
   output.append(pd.DataFrame(dict(par=t.index,modelo=et,informacion=nom,n=k-1,n_asym=np.nan,n_ad=np.nan,
      minimo=lo[:,j:j+k].min(1),maximo=hi[:,j:j+k].max(1))))
   j+=k
 return pd.concat(output,ignore_index=True)
def unit():
 rng=np.random.default_rng(692301)
 n=41;u=pd.DataFrame(rng.normal(size=(n,9)))
 w=rng.normal(size=(24,n));w-=w.mean(axis=1,keepdims=True)
 z=rng.normal(size=(n,32));z=(z-z.mean(0))/z.std(0,ddof=1)
 r=pd.DataFrame(z.T@((u-u.mean())/u.std()).to_numpy()/(n-1))
 a,b=interval(u,r,u.columns,w)
 assert (a<=z.T@w.T+1e-8).all() and (b>=z.T@w.T-1e-8).all()
 wa=w@((u-u.mean())/u.std()).to_numpy()
 X=((u-u.mean())/u.std()).to_numpy();H=X@np.linalg.inv(X.T@X)@X.T
 for i in range(len(w)):
  t=w[i]@(np.eye(n)-H)
  zmin=H@z-t[:,None]/np.linalg.norm(t)*np.linalg.norm((np.eye(n)-H)@z,axis=0)
  assert np.allclose(w[i]@zmin,a[:,i]) and np.allclose(X.T@z,X.T@zmin) and np.allclose(zmin.std(axis=0,ddof=1),1)
def main():
 unit()
 y,t,c=collect();d=decomp(y,t)
 g=corrfiles()
 ls=y.dropna(axis=1).columns
 assert g[g.par.isin(t.index)&g.rasgo.isin(ls)].n.eq(41).all()
 h=bounds(y,t)
 dm=d[d.par.str.startswith('NRN1|')];hm=h[h.par.str.startswith('NRN1|')]
 save(dm,'emory_covar');save(hm,'emory_cotas')
 h.to_parquet(C/'emory_cotas.parquet',index=False)
 a=h.assign(positivo=h.minimo.gt(0.),negativo=h.maximo.lt(0.)).groupby(['modelo','informacion']).agg(m=('par','size'),positivos=('positivo','sum'),negativos=('negativo','sum')).reset_index()
 save(a,'emory_n_cotas')
 v=extras(y);v['clase']=y[GR].idxmax(axis=1);v['dif']=abs(v[DEN]-v['sub'])>1e-6
 save(v.groupby('clase').agg(n=('Age','size'),edad=('Age','mean'),mujeres=('female','sum'),Braak=('BRAAK','mean'),CERAD=('CERAD','mean'),
    densidad=(DEN,'mean'),sd_densidad=(DEN,'std'),dif=('dif','sum')).reset_index(),'emory_descripcion')
 print(report(dm,None,5));print(report(hm[(hm.informacion=='completos')|hm.modelo.eq('casos_dens')],'modelo n n_asym n_ad minimo maximo',4))
if __name__=='__main__':main()
