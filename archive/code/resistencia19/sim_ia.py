from estadistica import *
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
LAB=['captura','marcador','perdida','compensacion']
def noise():
 a=read(R/'areas_exactas.tsv').groupby(['id','Section']).area.sum()
 x=pd.read_parquet(DATA/'merfish.parquet');x=x[x.good].copy();x['Section']=x.Section.astype(str)
 c=x[x.Subclass=='Sst'].groupby(['id','Section'],observed=True).size()
 logsp=np.log((c+.5)/a*1.e6)
 tb=pd.read_parquet(DATA/'local.parquet')
 s=tb[(tb.Subclass=='Sst')&(tb['Brain Region']=='MTG')&(tb.method=='10Xv3.1')].groupby(['id','library_prep'])[['n','g_SST','suma_X']].sum()
 r=L[(L.method=='10Xv3.1')&(L['Brain Region']=='MTG')&L.Class.str.startswith('Neuronal:',na=False)].groupby(['id','library_prep']).n.sum()
 s['total']=r;s=s[s.n>=10]
 s['logf']=np.log((s.n+.5)/(s.total+1))
 s['logmol']=np.log((s.g_SST+.5)/(s.suma_X+1)*1.e6)
 eligible=sorted(i for i in P.index if (s.index.get_level_values(0)==i).sum()>=2 and (a.index.get_level_values(0)==i).sum()>=2)
 records=[]
 for i in eligible:
  u=s.loc[i];w=logsp.loc[i].to_numpy()
  assert np.isfinite(w).all()
  for a1 in range(len(u)):
   for a2 in range(a1):
    for j in range(len(w)):
     for k in range(j):records.append([i,u.logf.iat[a1]-u.logf.iat[a2],u.logmol.iat[a1]-u.logmol.iat[a2],w[j]-w[k]])
 z=pd.DataFrame(records,columns=['id','dif_f','dif_m','dif_d'])
 save(z,'replicas_tecnicas');return z
def simulate():
 z=noise();print('donantes para ruido',z.id.nunique(),'pares',len(z),z.iloc[:,1:].abs().median().to_dict())
 seed=np.random.default_rng(10887)
 features=[[0],[0,1],[0,1,2],[0,1,2,3]]
 def gen(nd=200,which='ideal'):
  X=[];info=[]
  for donor,t in z.groupby('id'):
   vals=t.iloc[:,1:].to_numpy()
   a=vals[seed.integers(len(vals),size=nd)]
   a[:,:2]*=seed.choice([-1.,1.],size=(nd,1));a[:,2]*=seed.choice([-1.,1.],size=nd)
   u,v,w=a.T
   # Ruido funcional supuesto, sin referencia humana. La salida tiene la misma escala logarítmica del déficit simulado.
   sd=.15 if which=='ideal' else .30
   fn=seed.normal(0,sd,nd)
   deficit=seed.uniform(.12,.65,size=nd)
   delta=np.log(1.-deficit)
   for label in LAB:
    # Los cuatro escenarios tienen la misma caída global del marcador.
    total=u+v+delta
    identities=u+(0 if label=='marcador' else delta)
    density=w+(delta if label in ['perdida','compensacion'] else 0)
    output=fn+(delta if label=='perdida' else 0)
    if which=='parcial' and label=='compensacion':output=fn+delta*.5
    X.append(np.c_[total,identities,density,output])
    info.append(pd.DataFrame({'id':donor,'real':LAB.index(label),'deficit':deficit}))
  return np.vstack(X),pd.concat(info,ignore_index=True)
 X,a=gen(280);Y,b=gen(180);Y2,b2=gen(180,'parcial')
 # Prueba de identidad de los observables. Con solo núcleos pérdida y captura deben coincidir exactamente.
 for n,d in enumerate([[[0,1,2,3]],[[0,2,3]],[[2,3]],[]]):
  for same in d:
   for j in same:assert np.array_equal(X[a.real==j,:n+1],X[a.real==same[0],:n+1])
 stats0=[];cm=[]
 for f,keep in enumerate(features):
  for key,test,t,perm in [('esperado',Y,b,False),('parcial',Y2,b2,False),('permutado',Y,b,True)]:
   allp=np.full(len(t),-1)
   for lid in z.id.unique():
    train=a.id!=lid;sel=t.id==lid
    yy=a.real.to_numpy()[train]
    if perm:yy=seed.permutation(yy)
    model=make_pipeline(StandardScaler(),LogisticRegression(C=1.,max_iter=400,tol=1.e-6))
    model.fit(X[train][:,keep],yy)
    pred=model.predict(test[sel][:,keep]);allp[sel]=pred
    for cat,mask in [('todos',sel),('pequena',sel&(t.deficit<.30)),('media',sel&t.deficit.between(.30,.5)),('grande',sel&(t.deficit>.5))]:
     stats0.append((lid,f+1,key,cat,mask.sum(),np.mean(allp[mask]==t.real.to_numpy()[mask])))
   assert (allp>=0).all()
   for i in range(4):
    mask=t.real==i
    cm.append([f+1,key,LAB[i],*(np.bincount(allp[mask],minlength=4)/mask.sum())])
 s=pd.DataFrame(stats0,columns=['id','vista','mundo','efecto','n','exactitud'])
 summ=s.groupby(['vista','mundo','efecto']).agg(personas=('id','nunique'),acierto=('exactitud','mean'),menor=('exactitud','min'),mayor=('exactitud','max')).reset_index()
 summ['techo']=summ.vista*.25
 save(s,'sim_ia_ind');save(summ,'sim_ia');save(pd.DataFrame(cm,columns=['vista','mundo','origen']+LAB),'sim_ia_confusion')
 print(summ[summ.efecto=='todos'].round(4).to_string(index=False))
if __name__=='__main__':simulate()
