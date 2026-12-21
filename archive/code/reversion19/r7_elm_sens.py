from r7_elm import *
from itertools import combinations
def matrix(m):
 a=np.array(list(combinations(range(len(m)),sum(m))))
 u=np.full((len(a),len(m)),-1/(~m).sum())
 u[np.arange(len(a))[:,None],a]=1/m.sum()
 return u
def residual(y,z):
 return y-z@np.linalg.lstsq(z,y,rcond=None)[0]
def pvalor(x,m,mat):
 v=x[m].mean()-x[~m].mean()
 perm=mat@x
 return (np.abs(perm)>=abs(v)-1e-10).mean()
def run(src,out):
 path=src/'pr5c01160_si_002.zip'
 assert hashlib.md5(path.read_bytes()).hexdigest()=='cdee35ae17405fe98ec597fbb86f5d6b'
 tests=[];corr=[];pops=[]
 for k in [5,6]:
  v=table(path,k)
  z,m=amounts(v,k);z=z.to_numpy();ix={n:i for i,n in enumerate(v.iloc[:,0])}
  d={g:z[ix[a]]for g,a in zip(GENS,ACC)}
  md=np.median(z,axis=0)
  d.update(SCG23=(d['SCG2']+d['SCG3'])/2,SSV5=np.mean([d[g]for g in REF],axis=0),CHGA_B=(d['CHGA']+d['CHGB'])/2,mediana=md)
  mat=matrix(m)
  def pcent(y):return 100*np.expm1(np.log(2)*y)
  a=[]
  for g in ['VGF','RPH3A','RAB3B','SCG23','CHGA_B','SSV5','SCG2','SCG3']:
   for r in ['mediana','SSV5','SCG23','VGF','RPH3A','SCG2','SCG3','CHGA_B',*REF]:
    if g==r:continue
    x=d[g]-d[r]
    t=summarize(x,m)
    ext=[np.delete(x[m],j).mean()-x[~m].mean()for j in range(m.sum())]+[x[m].mean()-np.delete(x[~m],j).mean()for j in range((~m).sum())]
    p=pvalor(x,m,mat)
    tests.append(dict(tabla=f'S{k}',analito=g,ref=r,n_perm=len(mat),p_perm=p,mediana=pcent(np.median(x[m])-np.median(x[~m])),loo_min=pcent(min(ext)),loo_max=pcent(max(ext)),aritmetico=pcent(np.log2(np.exp2(x[m]).mean()/np.exp2(x[~m]).mean())),**t))
  m0=m.astype(float)
  for ag,ar,bg,br in [('VGF','SCG23','RPH3A','SSV5'),('VGF','SCG23','RAB3B','SSV5'),('VGF',None,'RPH3A',None),('RAB3B',None,'RPH3A',None),('RAB3B',None,'VGF',None),('RAB3B','SYP','RPH3A','SYN1')]:
   for tag,extra in [('grupo',[]),('grupo_mediana',[md]),('grupo_mediana_SSV',[md,d['SSV5']])]:
    Z=np.stack([m0,np.ones(len(m)),*extra],axis=1)
    x=d[ag]-(d[ar]if ar else 0);y=d[bg]-(d[br]if br else 0)
    a=residual(x,Z);b=residual(y,Z)
    ext=[]
    for i in range(len(x)):
     use=np.arange(len(x))!=i
     ext.append(stats.pearsonr(residual(x[use],Z[use]),residual(y[use],Z[use])).statistic)
    corr.append(dict(tabla=f'S{k}',g1=ag,r1=ar or 'ninguna',g2=bg,r2=br or 'ninguna',ajuste=tag,r=stats.pearsonr(a,b).statistic,rho_r=stats.spearmanr(a,b).statistic,loo_min=min(ext),loo_max=max(ext)))
  sel=v.iloc[:,0].str.fullmatch(r'[A-Z0-9]{6,10}').fillna(False).to_numpy()
  h=z[sel];lab=v.iloc[sel,0].values
  for r in ['SCG23','SSV5','mediana','CHGA_B']:
   q=h-d[r]
   b=q[:,m].mean(axis=1)-q[:,~m].mean(axis=1)
   t=stats.ttest_ind(q[:,m],q[:,~m],axis=1,equal_var=False)
   pq=t.pvalue*np.sign(t.statistic)
   for g,a in zip(GENS,ACC):
    idx=np.flatnonzero(lab==a)[0]
    pops.append(dict(tabla=f'S{k}',analito=g,ref=r,n_uniprot=len(h),rango_b=(b<=b[idx]).sum(),percentil=(b<=b[idx]).mean()*100,rango_t=(t.statistic<=t.statistic[idx]).sum(),percentil_t=(t.statistic<=t.statistic[idx]).mean()*100,b=b[idx],t=t.statistic[idx]))
 for key,vals in [('sensibilidad',tests),('correlacion',corr),('proteoma',pops)]:
  pd.DataFrame(vals).to_csv(out/('r7_elm_'+key+'.tsv'),sep='\t',index=False)
if __name__=='__main__':
 import sys
 here=Path(__file__).parent
 run(Path(sys.argv[1])if len(sys.argv)>1 else here/'fuentes',Path(sys.argv[2])if len(sys.argv)>2 else here/'res')
