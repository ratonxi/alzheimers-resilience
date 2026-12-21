from pv_sub_especifico import *
from scipy.sparse import csr_matrix
def exact_match(Y,sel,labels,B,seed):
 # Cada categoría mantiene el mismo número exacto de proteínas en cada simulación.
 # La extracción incluye los marcadores de origen para favorecer comparaciones conservadoras.
 Z=Y.to_numpy(float);s=np.asarray(sel,bool)
 g=labels.groupby(list(labels),sort=True,dropna=False).indices
 M=int(s.sum());n=len(s)
 est=Z[:,s].mean(axis=1)-Z[:,~s].mean(axis=1)
 counter=0;rows=[]
 rng=np.random.default_rng(seed)
 overlap=0.
 expected=np.zeros(n);strata=0
 for key,v in g.items():
  m=s[v].sum()
  if not m:continue
  expected[v]=m/len(v)
  overlap+=m*m/len(v);strata+=1
  if len(v)==m:t=np.tile(v[None,:],(B,1));counter+=m
  else:
   parts=[]
   for ix in range(0,B,1400):
    z=rng.random((min(B-ix,1400),len(v)))
    parts.append(v[np.argpartition(z,m-1,axis=1)[:,:m]])
   t=np.concatenate(parts,axis=0)
  rows.append(t)
 panels=np.column_stack(rows)
 assert panels.shape==(B,M)and np.min(np.diff(np.sort(panels,axis=1),axis=1))>0
 draws=csr_matrix((np.ones(panels.size),(np.repeat(np.arange(B),M),panels.ravel())),shape=(B,n))
 q=(draws@Z.T)/M
 d=(q-Z.mean(axis=1)[None,:])*n/(n-M)
 z=d.mean(axis=1);avg=est.mean()
 u=z/np.maximum(d.std(axis=1,ddof=1),1.e-10)
 y=avg/np.std(est,ddof=1)
 v0=sum(est>0)
 expect=(Z@expected/M-Z.mean(axis=1))*n/(n-M)
 assert abs(expect.mean()-z.mean())<max(.005,z.std()*.08)
 hits=int(np.sum(z>=avg-1.e-10))
 adj=est-expect
 # Efecto tras extraer la media de cada clase de los genes medidos en ella.
 p=paired(adj) if np.std(adj)>1.e-9 else {}
 return dict(paneles=B,fondo=n,seleccion=M,estratos=strata,fijas=counter,solapamiento=overlap,medido=avg,esperado=expect.mean(),senal=100*np.expm1(avg*np.log(2)),esperada=100*np.expm1(expect.mean()*np.log(2)),residuo=100*np.expm1(adj.mean()*np.log(2)),positivos=int(v0),pos_ajuste=np.sum(adj>0),p_donante=p.get('p',np.nan),p95=np.quantile(z,.95),cola=hits,fraccion=(1+hits)/(B+1),supera_signos=int(np.sum((d>0).sum(axis=1)>=v0)),supera_estandar=np.sum(u>=y-1.e-10))
def run():
 x=tab('pv_sub_ficha').set_index('gen')
 rows=[]
 for yr in YEARS:
  m,u,v=plprep(yr,'placas')
  t=x.loc[x.index.intersection(u.columns)]
  y=(u-v)[t.index]
  for tag,zz in [('serie',t),('comun',t[t.controles])]:
   intensity=(u[zz.index]+v[zz.index]).mean(axis=0)/2.
   cats=zz[['lyso','endo','tm','paas','syn_plus']].copy()
   cats['abundancia']=pd.qcut(intensity,q=4,labels=False)
   cats['acumulada']=zz['endo_lyso']
   cats['purificadas']=np.where(zz.purificadas_Neuron,1,np.where(zz.purificadas_glia,2,0))
   for j,cols in enumerate([['acumulada'],['endo','lyso'],['endo','lyso','tm'],['endo','lyso','abundancia'],['endo','lyso','purificadas'],['endo','lyso','tm','paas','abundancia','purificadas']]):
    seed=123*yr+j*15+int(tag=='serie')
    r=exact_match(y[zz.index],zz.elegida,cats[cols],19999,seed)
    rows.append(dict(serie=yr,ensayo=tag,indice=j,criterio=' '.join(cols),seed=seed,**r))
  print(yr,flush=True)
 a=pd.DataFrame(rows)
 a['holm']=holm(a.p_donante.fillna(1.))
 save(a,'pv_sub_sorteos')
 print(a.query("indice in [1,3,5]")[['serie','ensayo','indice','seleccion','fijas','solapamiento','esperada','residuo','pos_ajuste','cola','supera_estandar','holm']].round(5).to_string(index=False))
if __name__=='__main__':run()
