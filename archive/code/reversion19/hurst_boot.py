from hurst_espejo import *
def vector_corr(a,b):
 x=a-a.mean(axis=-1,keepdims=True)
 y=b-b.mean(axis=-1,keepdims=True)
 return (x*y).sum(axis=-1)/np.sqrt((x*x).sum(axis=-1)*(y*y).sum(axis=-1))
def boot(a,b,rng,n=19999):
 j=rng.integers(len(a),size=(n,len(a)))
 return np.quantile(vector_corr(a[j],b[j]),[.025,.975])
def perm(a,b,block,rng,n=49999):
 true=vector_corr(a,b)
 st=0
 for k in range(0,n,5000):
  m0=min(5000,n-k);v=np.tile(b,(m0,1))
  for l in np.unique(block):
   j=np.flatnonzero(block==l)
   idx=np.argsort(rng.random((m0,len(j))),axis=1)
   v[:,j]=b[j[idx]]
  st+=int(np.sum(abs(vector_corr(a[None,:],v))>=abs(true)-1.e-10))
 return (st+1)/(n+1)
def validation():
 rng=np.random.default_rng(433166)
 d0=anchors()
 rows=[];du=[];cross=[];counts=[]
 for how in MAPAS:
  d=keymap(d0,how)
  v=d[d.uso].copy()
  for f in ['lote','tag']:
   p=v.pivot(index='persona',columns='zona',values=f).dropna()
   v0=p.BA37 if f=='lote' else p.BA37.str[:3]
   v1=p.BA6 if f=='lote' else p.BA6.str[:3]
   counts.append(dict(orden=how,campo=f,n=len(p),mismo=(v0==v1).sum()))
  for method in ['mediana','gis','ninguno']:
   for key in ['ambos','AB','TauSeg']:
    if method=='mediana':v['valor']=std_batch(v[key],v)
    elif method=='gis':v['valor']=v[key]-v.lote.map(d[d.ref].set_index('lote')[key])
    else:v['valor']=v[key]
    p=v.pivot(index='persona',columns='zona',values='valor').dropna()
    a=p.BA37.to_numpy();b=p.BA6.to_numpy()
    lo,hi=boot(a,b,rng)
    rho=stats.spearmanr(a,b).statistic
    r=vector_corr(a,b)
    ld=v.pivot(index='persona',columns='zona',values='lote').loc[p.index]
    cond=ld.BA37.to_numpy()
    pp=perm(a,b,np.zeros(len(a)),rng)
    ss=np.nan;nn=np.nan
    if how=='tubo':
     assert ld.BA37.eq(ld.BA6).all()
     ss=perm(a,b,cond,rng)
     nn=sum(pd.Series(cond).duplicated(keep=False))
    rows.append(dict(orden=how,metodo=method,senal=key,n=len(a),r=r,li=lo,ls=hi,rho=rho,p_perm=pp,p_lote=ss,moviles=nn))
    if method=='mediana' and key=='ambos':
     for zone,a0 in v.groupby('zona'):
      for var in ['marca','dosis']:
       q=regress(a0,var,'valor')
       du.append(dict(orden=how,region=zone,senal=key,contraste=var,**q))
  for zone,g in v.groupby('zona'):
   for xkey,ykey in [('APP6','APP17'),('E23','E23_ox'),('N1a','N2')]:
    a=std_batch(g[xkey],g)
    b=std_batch(g[ykey],g)
    cross.append(dict(orden=how,region=zone,par=xkey+'-'+ykey,n=(a+b).count(),r=a.corr(b),rho=a.corr(b,method='spearman')))
 for t,s in [(rows,'bootstrap'),(du,'gradiente'),(cross,'internas'),(counts,'lotes')]:save(t,'hurst_'+s)
 print(report(pd.DataFrame(rows).query("metodo=='mediana'"),None,4))
 print(report(pd.DataFrame(counts)))
if __name__=='__main__':validation()
