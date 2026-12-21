from calibrar import *
from comun import read,R,files,h5py
from estadistica import AGE,Q,CO
types=['Sst','Pvalb','Vip','L2/3 IT','L4 IT']
genes=['SST','PVALB','VIP','CUX2','RORB']
def get():
 m=read(R/'partes_valores_ARN.tsv').query("grupo=='RNA_pred'").copy()
 assert (m[['f','detection','relative']]>0).all().all()
 z={k:v.set_index('id') for k,v in m.groupby('tipo')}
 c,den,st,gross,raw,*_=tissue()
 with h5py.File(DATA/files['MER']) as f:panel=f['var/_index'].asstr()[:].tolist()
 assert len(panel)==180 and 'SST' not in panel
 print('Marcadores incluidos en MERFISH',set(panel).intersection(genes))
 return z,st,gross
def measure(d,y,adj,B=19999):
 # Mantener el rango de tau fijado a la población analizada.
 d=d[['tau',y]+adj].dropna()
 x=np.column_stack([np.ones(len(d)),d.tau,d[adj]])
 n=len(x);Y=d[y].to_numpy()
 assert np.isfinite(x).all() and np.isfinite(Y).all()
 t=single(d,d.tau,adj,y)
 b=np.linalg.lstsq(x,Y,rcond=None)[0][1]
 assert abs(b-t['coef'])<1e-8
 rng=np.random.default_rng(57632)
 def slopes(ii):
  a=x[ii]
  r=np.linalg.matrix_rank(a)==x.shape[1]
  return ((np.linalg.pinv(a[r])@Y[ii[r],None])[:,1,0])
 ii=rng.integers(0,n,(B,n))
 beta=slopes(ii)
 jj=np.arange(n);loo=slopes(np.asarray([jj[jj!=k] for k in jj]))
 assert len(loo)==n and len(beta)>.98*B
 lo,hi=np.quantile(beta,[.025,.975])
 vals=100*np.expm1(.5*np.asarray([b,lo,hi,loo.min(),loo.max()]))
 return dict(n=len(d),r=t['r'],p=t['p'],validas=len(beta),**dict(zip(['cambio','li','ls','min_omite','max_omite'],vals)))
def tau(z,st,gross):
 arr=[];tstats={};sg=[]
 for k,g in zip(types,genes):
  v=z[k]
  p=P.loc[st.index.intersection(v.index)].copy()
  assert len(p)>=18
  p['dens']=np.log(st[k]);p['bruta']=np.log(gross[k]);p['imagen']=np.log(st[k]/st.N)
  p['fraccion']=np.log(v.f);p['marcador']=np.log(v.detection)
  p['cpm']=np.log(v.relative);p['prof']=np.log(v.meanumi)
  p['tau']=p.tau_MTG.rank(pct=True)
  assert np.isfinite(p[['dens','bruta','imagen','marcador','tau','fraccion']]).all().all()
  tstats[k]=p
  for term,adjust,adj in [('dens','base',[]),('fraccion','dens',['dens']),('marcador','dens',['dens']),('marcador','base',[]),('fraccion','base',[]),('marcador','imagen',['imagen']),('marcador','bruta',['bruta']),('marcador','fraccion',['fraccion']),('marcador','calidad',['dens']+Q),('marcador','otras',['dens']+CO),('marcador','profundidad',['dens','prof']),('cpm','dens',['dens'])]:
   d=measure(p,term,AGE+adj,19999 if k=='Sst' and adjust in ['dens','base'] else 4999)
   arr.append(dict(tipo=k,marcador=g,medida=term,ajuste=adjust,**d))
 t=pd.DataFrame(arr)
 prim=t.index[(t.tipo=='Sst')&(((t.medida=='dens')&(t.ajuste=='base'))|(t.medida.isin(['fraccion','marcador'])&(t.ajuste=='dens')))]
 assert len(prim)==3
 t.loc[prim,'p_holm']=holm(t.loc[prim,'p'].to_numpy())
 t['q']=stats.false_discovery_control(t.p.to_numpy())
 save(t,'marcador_imagen')
 print(t[(t.tipo=='Sst')|((t.ajuste=='dens')&(t.medida=='marcador'))].round(4).to_string(index=False),flush=True)
 for panel,keys in [('cuatro',types[1:]),('dos',types[1:3])]:
  f=tstats['Sst'].copy()
  for i,k in enumerate(keys):
   f=f.join(tstats[k][['marcador','dens']].rename(columns={'marcador':'x'+str(i),'dens':'d'+str(i)}),how='inner')
  f['tau']=f.tau_MTG.rank(pct=True)
  f['mean_d']=f[['d'+str(i) for i in range(len(keys))]].mean(axis=1)
  f['comparar']=f.marcador-f[['x'+str(i) for i in range(len(keys))]].mean(axis=1)
  for tag,adj in [('base',[]),('mutuo',['dens','mean_d']),('calidad',['dens','mean_d']+Q)]:
   sg.append(dict(panel=panel,ajuste=tag,**measure(f,'comparar',AGE+adj)))
 t=pd.DataFrame(sg);t['q']=stats.false_discovery_control(t.p.to_numpy())
 save(t,'marcador_comparacion');print(t.round(4).to_string(index=False))
def time(z,st):
 train=st.index.difference(ids)
 x=pd.DataFrame({name:features(t)['Sst'] for name,t in sources().items()})
 a=np.column_stack([x.loc[train],np.log(st.loc[train,'Sst'])])
 m=learn(a,'dual')
 d=P.loc[ids].copy()
 d['indice']=evaluate(m,x.loc[ids].to_numpy())[:,0]
 d['fraccion']=np.log(z['Sst'].f);d['marcador']=np.log(z['Sst'].detection)
 d['cpm']=np.log(z['Sst'].relative)
 rows=[]
 for group,idx in [('todas',ids),('sin_imagen',ids.difference(st.index))]:
  for key in ['memoria','casi']:
   for tag,adj in [('base',[]),('indice',['indice']),('fraccion',['fraccion']),('indice_calidad',['indice']+Q)]:
    for marker in ['marcador','cpm']:
     e=d.loc[idx].dropna(subset=[key,marker]+base+adj)
     v=single(e,e[marker],base+adj,key)
     rows.append(dict(muestra=group,variable=key,ajuste=tag,medida=marker,**v))
 s=pd.DataFrame(rows)
 s['q']=stats.false_discovery_control(s.p.to_numpy())
 save(s,'marcador_memoria')
 print(s.query("medida=='marcador' and variable=='memoria'")[['muestra','ajuste','n','r','mejora','p','q']].round(4).to_string(index=False))
if __name__=='__main__':
 z,st,gross=get();tau(z,st,gross);time(z,st)
