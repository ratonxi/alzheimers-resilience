from xy_contrastes import *
from anatomia import NEUR,INH,EXC
from estadistica import odds2,info
from comun import mtg,readcol
def audit():
 d=pd.read_parquet(DATA/'merfish.parquet')
 key=['Section','x','y']
 dup=d.duplicated(key,keep=False)
 # Sensibilidad sobre todas las filas, incluso las no utilizadas para densidades.
 q=d[d.Subclass.isin(NEUR)].copy()
 q['peso']=1-.5*dup.loc[q.index].astype(float)
 res=[]
 for label,w in [('filas',q.groupby(['id','Subclass'],observed=True).size()),('posiciones',q.groupby(['id','Subclass'],observed=True).peso.sum())]:
  g=w.unstack(fill_value=0)
  g['N']=g[NEUR].sum(axis=1)
  t=odds2(g,NEUR,'N')
  r=info(t);r['base']=label
  n=odds2(mtg.loc[g.index],NEUR,'N')
  r['r_nuc']=r.tipo.map(n.corrwith(t))
  res.append(r)
 r=pd.concat(res)
 save(r,'xy_global')
 print(r[r.tipo.isin(['Sst','Lamp5'])][['tipo','base','n','r','r_nuc']].round(4).to_string(index=False))
 del q
 x=d[dup].copy()
 x['anot']=x.layer.isin(layers)
 with h5py.File(DATA/files['MER']) as f:x['genes']=readcol(f['obs'],'Genes detected')[dup.to_numpy()]
 a=x.sort_values('anot',ascending=False,kind='stable')
 a1=a.drop_duplicates(key).set_index(key)
 a2=a[a.duplicated(key)].set_index(key).loc[a1.index]
 assert a2.index.equals(a1.index) and a2.anot.sum()==0 and a1.anot.sum()==38012
 a1=a1.reset_index();a2=a2.reset_index()
 u=pd.read_parquet(DATA/'xy_asignacion.parquet')
 x1=a1.anot.to_numpy()
 x2=x1&a1.Section.isin(u[u.exacta].Section.unique()).to_numpy()
 assert x2.sum()==35216
 details=[];types=[];agree=[];qs=[];couples=[]
 for label,v in [('todas',np.ones(len(x1),bool)),('anotadas',x1),('exactas',x2)]:
  l=a1[v].reset_index(drop=True);r=a2[v].reset_index(drop=True)
  def family(f):return np.select([f.Subclass.isin(INH),f.Subclass.isin(EXC)],['I','E'],default='resto')
  agree.append([label,len(l),l.id.nunique(),l.Section.nunique(),(l.Subclass==r.Subclass).sum(),(l.Supertype==r.Supertype).sum(),(family(l)==family(r)).sum()])
  if label=='todas':continue
  for side,data in [('capa',l),('alterna',r)]:
   for c in ['genes','spots','conf']:
    vals=data[c].to_numpy(dtype=float)
    qs.append([label,side,c,len(data),np.sum(np.isfinite(vals)),np.sum(vals<=0),*np.nanquantile(vals,[.05,.5,.95])])
  cross=pd.crosstab(l.Subclass.astype(str),r.Subclass.astype(str))
  for k in sorted(set(cross.index)|set(cross.columns)):
   aa=(l.Subclass==k);bb=(r.Subclass==k)
   i=(aa&bb).sum();den=(aa|bb).sum()
   types.append([label,k,aa.sum(),bb.sum(),i,den,i/den,i/aa.sum() if aa.sum() else np.nan,i/bb.sum() if bb.sum() else np.nan])
   if k in ['Sst','Lamp5']:
    for k2 in sorted(set(cross.index)|set(cross.columns)):
     a=int((aa&(r.Subclass==k2)).sum());b=int((bb&(l.Subclass==k2)).sum())
     if a+b>0:couples.append([label,k,k2,a,b])
 a=pd.DataFrame(agree,columns='grupo posiciones personas cortes subclase subtipo clase'.split())
 z=pd.DataFrame(types,columns='grupo tipo a b ambas union jaccard fraccion_a fraccion_b'.split())
 w=pd.DataFrame(qs,columns='grupo fila campo n validas no_positivo p05 mediana p95'.split())
 save(a,'xy_pares');save(w,'xy_campos');save(z,'xy_etiquetas')
 save(pd.DataFrame(couples,columns='grupo tipo pareja a_b b_a'.split()),'xy_parejas')
 print(a.to_string(index=False))
 print(w.query("grupo=='anotadas'").round(3).to_string(index=False))
 print(z.query("tipo in ['Sst','Lamp5']").round(4).to_string(index=False))
def test_new():
 u=pd.read_parquet(DATA/'xy_asignacion.parquet')
 ar=pd.read_parquet(DATA/'xy_superficie.parquet')
 orig=u[u.antigua].id.unique()
 o=pd.Index(orig)
 train=o.difference(ids)
 x=sources()
 gn={k:features(z) for k,z in x.items()}
 ref=read(R/'calibrar_pesos.tsv')
 out=[]
 for label in ['actual','otra']:
  a=ar.groupby(['id','layer'],observed=True).area.sum()
  z=u[u.exacta].groupby(['id','layer',label],observed=True).size().unstack(fill_value=0)
  z['I']=z[INH].sum(axis=1)
  den=z[['Sst','Lamp5','I']].div(a,axis=0)*1e6
  def measure_xy(keys):
   v=a[a.index.get_level_values(0).isin(keys)]
   w=v.groupby(level=1).sum()/v.sum()
   m=den.mul(w,axis=0,level=1).groupby(level=0).sum()
   return tissue_measures(m)
  vs=measure_xy(o)
  a13=vs.index.difference(train)
  a12=vs.index.intersection(ids)
  assert len(a13)==13 and len(a12)==12 and len(train)==14 and set(a12)<=set(a13)
  h=measure_xy(train)
  for obj in TARGETS:
   sig='Sst' if obj=='dens_s' else obj
   X=pd.DataFrame({k:g[sig] for k,g in gn.items()})
   def fit(indices,y):
    return learn(np.column_stack([X.loc[indices],y.loc[indices,obj]]),'dual')
   for weights,img in [('original',vs),('entrenamiento',h)]:
    theta=fit(train,img)
    if weights=='original':
     m=ref[(ref.modelo=='dual')&(ref.objetivo==obj)].iloc[0]
     assert np.allclose(theta[-1].ravel(),[m.beta_ARN,m.beta_ATAC])
     assert np.isclose(theta[2][0,0],m.media_imagen)
    for group,test in [('ampliado',a13),('seguimiento',a12)]:
     y=img.loc[test,obj].to_numpy();estim=evaluate(theta,X.loc[test].to_numpy())[:,0]
     eff=metrics(dict(etiqueta=label,objetivo=obj,pesos=weights,muestra=group),y,estim,np.full(len(test),theta[2][0,0]))
     out.append(eff)
   if label=='actual':
    values=[]
    for ix in o:
     ix_train=o.drop(ix)
     img=measure_xy(ix_train)
     theta=fit(ix_train,img)
     values.append([img.loc[ix,obj],evaluate(theta,X.loc[[ix]].to_numpy())[0,0],theta[2][0,0]])
    out.append(metrics(dict(etiqueta=label,objetivo=obj,pesos='entrenamiento',muestra='turnos'),*np.array(values).T))
 df=pd.DataFrame(out)
 save(df,'xy_validacion')
 print(df.query("objetivo=='dens_s'").round(4).to_string(index=False))
if __name__=='__main__':test_new();audit()
