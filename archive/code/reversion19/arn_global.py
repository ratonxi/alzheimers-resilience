from pares_arn import *
import sys
def holm(p):
 r=np.argsort(p)
 return np.minimum(1,np.maximum.accumulate(np.asarray(p)[r]*np.arange(len(p),0,-1))[np.argsort(r)])
def exact_grid(x,g,stratum=None):
 n=x.shape[1];m=g.sum()
 z=all_masks(n,int(m))
 if stratum is not None:z=z[(z@stratum)==(g@np.asarray(stratum,float))]
 obs=np.flatnonzero((z==g).all(1))
 assert len(obs)==1
 keys=['p05','p01','suma_t2'];cur=np.zeros((len(z),len(keys)));nonfinite=0
 for i in range(0,len(x),336):
  t=all_t(x[i:i+336],z)
  for col,alpha in enumerate([.05,.01]):
   # p<alpha iff strictly fewer than ceil(n*alpha) assignments are at least as extreme.
   k=int(np.ceil(alpha*len(z)))
   cut=np.partition(t,len(z)-k,axis=0)[len(z)-k]
   include=(t*(1-2.e-11)-2.e-12>cut)
   assert np.all(include.sum(axis=0)<alpha*len(z))
   cur[:,col]+=include.sum(axis=1)
  finite=np.all(np.isfinite(t),axis=0)
  nonfinite+=int((~finite).sum())
  cur[:,2]+=np.square(t[:,finite]).sum(axis=1)
 out=[]
 for k,x0 in zip(keys,cur.T):
  real=float(x0[obs[0]]);p=(x0>=real-1.e-9).mean()
  out.append(dict(prueba=k,n=len(x),excluidas_suma=nonfinite,asignaciones=len(z),mediana=np.median(x0),Q025=np.quantile(x0,.025),Q975=np.quantile(x0,.975),media=x0.mean(),real=real,p=p))
 r=pd.DataFrame(out);r['holm3']=holm(r.p)
 return r
def validate():
 rng=np.random.default_rng(42)
 for size in [(9,4),(14,8),(14,6)]:
  n,k=size
  g=rng.permutation(np.arange(n))<k
  a=rng.normal(size=(27,n))
  q=exact_grid(a,g)
  for j,m in enumerate([.05,.01]):
   d=all_masks(n,k).astype(bool)
   t=all_t(a,d.astype(float));y=np.array([(t>=v-1.e-9).mean(0) for v in t]) if n<12 else stats.rankdata(-t,axis=0,method='max')/len(t)
   k0=(y<m).sum(axis=1);idx=np.flatnonzero((d==g).all(axis=1))[0]
   assert q.real.iloc[j]==k0[idx] and abs(q.p.iloc[j]-(k0>=k0[idx]).mean())<1.e-9
def main(data,tag,refdir,loo=False):
 a,n,t,w,c,f,h=data
 ok=((n>=10).sum(1)>=9)&((n[:,::2]>=10).sum(1)>=3)&((n[:,1::2]>=10).sum(1)>=3)
 a=a.loc[ok];y=lc(t[ok],.5);x=ratio(y)
 ref=pd.read_csv(refdir/(tag+'_raton.tsv'),sep='\t',keep_default_na=False)
 assert (a.index==ref.ensembl).all()
 pieces=[]
 for norm,u in [('tpm',x),('sexo',x),('mediana',ratio(median_norm(t,ok)[ok])),('total',y[:,::2]),('sinaptica',y[:,1::2]),('codifica',x[a.tipo.eq('protein_coding')])]:
  v=exact_grid(u,c,f if norm=='sexo' else None);pieces.append(v.assign(version=tag,analisis=norm))
  print(tag,norm,list(zip(v.real.round(2),v.p.round(5))),flush=True)
  if norm in ['tpm','sexo']:
   p=ref['perm' if norm=='tpm' else 'sexo_perm']
   assert ((p<.05).sum()==v.real.iloc[0] and (p<.01).sum()==v.real.iloc[1])
 if loo:
  # No release of identifiers or row-level phenotypes. Aggregate deletions only.
  sub=[]
  for j in range(len(c)):
   use=np.arange(len(c))!=j
   u=exact_grid(x[:,use],c[use])
   sub.append(u)
  b=pd.concat(sub).groupby('prueba').agg(real_min=('real','min'),real_max=('real','max'),p_min=('p','min'),p_max=('p','max'),p_mediana=('p','median'),n_signif=('p',lambda x:int((x<.05).sum())))
  write(b.reset_index(),refdir/(tag+'_global_omisiones.tsv'))
 write(pd.concat(pieces),refdir/(tag+'_global.tsv'))
if __name__=='__main__':
 arg=argparse.ArgumentParser(description=__doc__);arg.add_argument('directorio',type=Path);arg.add_argument('--out',type=Path,default=Path('resultados'))
 opt=arg.parse_args();validate()
 for k,tag in [(31,'arn'),(29,'arn29')]:
  a,b,t,w,c,f,h=extract(opt.directorio,k)
  main((a,b.values,t.values,w.values,c,f,h),tag,opt.out,loo=k==31)
