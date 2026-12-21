from respuesta import *
from tiempo import visits
from prediccion import weights,predict
from diez_resumen import rare
from vgf_humano import linear,zscore,fields
GENES=['NPTX2','VGF','SST']
def collect():
 t=visits().loc[ids].copy()
 assert t.shape[0]==47 and np.isfinite(t.fraccion).all()
 wide={};out=[]
 for meth,key in [('MTG','ambos'),('MTGsolo','v31')]:
  k,X,n=load('Sst',meth);i=k.get_indexer(t.index);assert min(i)>=0
  z=X[i,:].astype(float);tot=z.sum(axis=1)
  t['n_'+key]=n.loc[t.index];t['prof_'+key]=np.log(tot/t['n_'+key])
  U=np.log2(.5+1e6*z/tot[:,None]);wide[key]=(z,U)
  for g in GENES:
   j=np.flatnonzero(GD.simbolo==g).item();t[g+'_'+key]=U[:,j]
   out.append([key,g,len(t),z[:,j].sum(),np.median(z[:,j]),np.sum(z[:,j]==0),n.loc[t.index].min(),n.loc[t.index].median(),n.loc[t.index].sum()])
 print(pd.DataFrame(out).to_string(index=False),flush=True)
 for typ,var in [('L2/3 IT','L23'),('L4 IT','L4'),('L6 IT','L6')]:
  k,X,n=load(typ,'MTG')
  loc=GD.index[GD.simbolo=='NPTX2'][0]
  t[var]=pd.Series(np.log2(.5+1.e6*X[:,loc]/X.sum(axis=1)),index=k)
 s=pd.read_parquet(DATA/'diez_sst.parquet')
 v=pd.read_parquet(DATA/'vgf_rna.parquet')
 assert s.SST.equals(v.SST)
 u=s.assign(VGF=v.VGF,NPTX2=v.NPTX2)
 q=u[u.region.eq('MTG')&u.method.eq('10Xv3.1')&u.id.isin(t.index)].copy()
 assert len(q)==t.n_v31.sum()
 deep=q[q.n>=4000].copy()
 for g in GENES:
  gd=deep[g].to_numpy()
  d=pd.Series(rare(deep.n.to_numpy(),gd,4000),index=deep.index)
  f=d.groupby(deep.id).sum()
  n=d.groupby(deep.id).count()
  t[g+'_4k']=np.log((f+.5)/(n+1))
  assert np.all(np.isfinite(t[g+'_4k']))
  h=wide['v31'][0][:,np.flatnonzero(GD.simbolo==g).item()]
  assert np.array_equal(q.groupby('id')[g].sum().loc[t.index].to_numpy(),h)
 t['s_aux']=np.log(t.n_ambos)
 save(pd.DataFrame(out,columns='fuente gen n lecturas mediana ceros minimo_nuc mediana_nuc total_nuc'.split()),'memoria_cobertura')
 buf=[]
 for nm,cohort in [('todos',q),('profundos',deep)]:
  for a in [True,False]:
   z=cohort.loc[(cohort.NPTX2>0)==a]
   x=z.groupby('id')[['VGF','SST']].agg(lambda v:(v>0).mean())
   buf.append([nm,a,len(x),len(z),(z.SST>0).sum(),(z.VGF>0).sum(),x.SST.mean(),x.VGF.mean()])
 save(pd.DataFrame(buf,columns='seleccion NPTX2 n nucleos SST VGF media_sst media_vgf'.split()),'memoria_lecturas')
 return t,wide
def assoc(t,wide):
 out=[];wideall=[]
 for key in ['ambos','v31','4k']:
  depth='prof_ambos' if key=='ambos' else 'prof_v31'
  for endpoint in ['memoria','lineal','menos_ultima','casi']:
   for tag,add in [('base',[]),('fraccion',['fraccion']),('calidad',['fraccion',depth]+Q),('otras',['fraccion']+CO),('excitadoras',['fraccion','L23','L4','L6']),('local',['fraccion','l_tau','l_ab']),('subtipo',['fraccion','s_aux','deteccion']),('tiempo',['fraccion','primera','meses','duracion'])]:
    for g in GENES:
     col=g+'_'+key;data=t[[col,endpoint]+BASE+add].dropna()
     x=data[col];y=data[endpoint];C=data[BASE+add]
     fp=family(y,data[[col]],C,4999,147).iloc[0].p_perm
     out.append([key,endpoint,tag,g,*linear(zscore(x.to_numpy()),y,C),fp])
    if key=='4k' or tag not in ['base','fraccion'] or endpoint!='memoria':continue
    X,U=wide[key]
    keep=((X>=1).mean(axis=0)>=.75)&((X>=5).mean(axis=0)>=.5)
    assert len(data)==47
    H,df=proj(C)
    a=H@zscore(U[:,keep]);b=H@y.to_numpy()
    r=unorm(a).T@unorm(b);w=a/(a*a).sum(axis=0);beta=w.T@b
    se=np.sqrt(((w*(b[:,None]-a*beta[None,:])/(np.diag(H)[:,None]-a*w))**2).sum(axis=0))
    p=stats.t.sf(np.abs(beta/se),df-1)*2
    dat=GD.loc[keep,['simbolo','Ensembl']].reset_index(drop=True).copy()
    dat=dat.assign(fuente=key,ajuste=tag,n=len(data),r=r,beta=beta,p_hc3=p,q=bh(p),puesto=pd.Series(p).rank(method='min').astype(int))
    wideall.append(dat)
 a=pd.DataFrame(out,columns=['fuente','resultado','ajuste','gen']+fields+['p_perm']);a['q']=bh(a.p_hc3)
 b=pd.concat(wideall,ignore_index=True);b['q_global']=bh(b.p_hc3)
 save(a,'memoria_ajustes');save(b,'memoria_barrido')
 tests=a.query("gen=='NPTX2' and resultado=='memoria'")
 print(tests.query("ajuste in ['base','fraccion','calidad','excitadoras']")[['fuente','ajuste','n','r','p_hc3','p_perm','q']].round(5).to_string(index=False),flush=True)
 print(b[b.simbolo=='NPTX2'].round(4).to_string(index=False),flush=True)
 for c in b[b.simbolo.isin(GENES)].itertuples():
  q=a[(a.fuente==c.fuente)&(a.gen==c.simbolo)&(a.resultado=='memoria')&(a.ajuste==c.ajuste)].iloc[0]
  assert np.isclose(q.p_hc3,c.p_hc3)
def predictive(t):
 out=[]
 for label in ['memoria','casi','lineal','menos_ultima']:
  m=t.dropna(subset=[label]);y=m[label].to_numpy();rng=np.random.default_rng(6004)
  for key,base in [('estadios',BASE),('fraccion',BASE+['fraccion'])]:
   C=m[base].to_numpy();H,_=proj(C);u=H@y;n=len(y)
   Y=np.c_[y,(y-u)[:,None]+rng.permuted(np.tile(u[:,None],(1,1999)),axis=0)]
   y0=Y-H@Y/np.diag(H)[:,None]
   errors=((Y-y0)**2).mean(axis=0);group=[]
   terms=['fraccion','NPTX2_ambos'] if key=='estadios' else ['NPTX2_ambos','VGF_ambos','SST_ambos','NPTX2_v31','NPTX2_4k']
   for col in terms:
    W,Wi=weights(C,m[col].to_numpy());pred,_=predict(Y,W,Wi)
    yp=np.tile(y[:,None],(1,n))+np.eye(n)
    assert np.allclose(predict(yp,W,Wi)[0].diagonal(),pred[:,0])
    err=((Y-pred)**2).mean(axis=0);imp=100*(1-np.sqrt(err/errors));group.append(imp)
    out.append([label,key,col,n,np.sqrt(errors[0]),np.sqrt(err[0]),imp[0],np.mean(imp>=imp[0]-1.e-10)])
   hi=np.max(group,axis=0)
   for i,z in enumerate(group):out[-len(terms)+i].append(np.mean(hi>=z[0]-1.e-10))
  print(label,'hecho',flush=True)
 a=pd.DataFrame(out,columns='respuesta base agregar n rmse0 rmse mejora p pmax'.split())
 a['q']=bh(a.p)
 save(a,'memoria_pred')
 print(a.query("respuesta=='memoria'").round(5).to_string(index=False),flush=True)
if __name__=='__main__':
 t,W=collect()
 assoc(t,W)
 predictive(t)
