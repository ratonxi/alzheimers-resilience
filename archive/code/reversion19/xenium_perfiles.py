from xenium_tablas import *
from comparar_pares import select,cache_path,FR,CHI,UW
from boston_concordancia import traits,core,stable_genes,normed
from sea_long import meta_l
from scipy import stats
@lru_cache(None)
def mapper():
 p=pd.read_parquet(C/'pep_hurst_desc.parquet',columns=['Accession','Description'])
 h=p.Description.str.extract(r'\bGN=([^ ]+)',expand=False)
 q=pd.Series(h.to_numpy(),index=p.Accession)
 assert q.index.is_unique
 return q.dropna()
def gene_prot(cols,k):
 m=pd.read_parquet(cache_path(k,'a')).set_index('uniprot').gen.reindex(cols)
 y=mapper().reindex(cols)
 ann=y.fillna(m)
 return ann
def group_genes(x,k,keepdup=True):
 v=gene_prot(x.columns,k)
 use=v.notna()
 if not keepdup:use&=~v.duplicated(keep=False)
 return x.loc[:,use].T.groupby(v[use]).mean().T
def make_tissue(k,how):
 d,x,Z,adj=select(k,how)
 u=group_genes(x,k)
 y=d.libre.to_numpy(dtype=float)
 blocks=d.groupby('lote').indices if k not in UW else None
 return y,Z,u,blocks
def make_nuc(stem,centro,reg='ITG'):
 if reg=='ITG':
  d,U,me,cc=traits(stem,centro)
 else:raise KeyError
 Z=matrix(d,cc)
 return d.lesion.to_numpy(),Z,U.loc[:,me.ge(5)],None
def build_unit(y,Z,X):
 H=np.eye(len(y))-Z@np.linalg.pinv(Z)
 E=H@X.values;q=np.linalg.norm(E,axis=0)>1.e-10
 x=pd.DataFrame(normed(E[:,q]),columns=X.columns[q])
 assert not x.columns.hasnans and x.columns.is_unique
 a=H@y
 return H,a,x
def score(v,z,K,rng,B=49999,blocks=None,signed=True):
 # Pearson r of a fixed published profile and study's vector of partial correlations.
 # Allows two-sided tests; no independence assumption across genes.
 H,a=v
 U=K-K.mean(1,keepdims=True)
 R=U@normed(z-z.mean())
 G=U@U.T
 def amp(ar):return ar@R/np.sqrt(((ar@G)*ar).sum(axis=1))
 obs=amp(a[None,:])[0]
 effect=normed(a)@K
 assert np.allclose(obs,np.corrcoef(effect,z)[0,1])
 values=[];m=len(a)
 for start in range(0,B,2000):
  n=min(B-start,2000)
  if blocks is None:res=rng.permuted(np.broadcast_to(a,(n,m)),axis=1)
  else:
   res=np.tile(a,(n,1))
   for g in blocks.values():res[:,g]=rng.permuted(res[:,g],axis=1)
  xr=res@H
  f=amp(xr);values.extend(f)
  if start==0:
   for j in range(4):assert abs(np.corrcoef(xr[j]@K,z)[0,1]-f[j])<1.e-10
 values=np.array(values);p=(1+(abs(values)>=abs(obs)-1.e-11).sum())/(B+1)
 # score by person, held fixed using external weights and gene residual norm
 fixed=H@R
 pc=normed(a)@normed(fixed)
 return dict(n=m,genes=len(z),r=obs,rho=stats.spearmanr(z,effect).statistic,cos=normed(z)@normed(effect),r_puntaje=pc,p=p,p05=np.quantile(values,.05),p95=np.quantile(values,.95),B=B)
def compare(t,data,seed,tag,area,method,primary,wide=False):
 y,Z,U,blocks=data
 H,a,K=build_unit(y,Z,U)
 rows=[]
 fields=['L23','L5','L4','soma','placa_soma','placa_neurita','citado']
 if wide:fields+=['libre_L23','libre_L4','libre_L5','libre_L6']
 for col in fields:
  w=t[col].dropna()
  if col=='citado':w=w[w!=0]
  g=K.columns.intersection(w.index)
  if len(g)<6:continue
  p=col in primary
  m=score((H,a),w[g].to_numpy(dtype=float),K[g].values,np.random.default_rng(seed),B=49999 if p else 9999,blocks=blocks)
  rows.append(dict(capa=col,grupo=tag,area=area,modelo=method,principal=p,semilla=seed,**m))
 return rows
def main():
 t=combined()
 rows=[]
 for j,s in enumerate(['L23-IT','L5-IT','L4-IT']):
  for n,center in enumerate(['S','B']):
   print(s,center,flush=True)
   y=make_nuc(s,center)
   pr=[s.split('-')[0]] if center=='S' and s!='L4-IT' else []
   rows.extend(compare(t,y,1577772+10*j+n,'ARN '+center,s,'tau',pr,True))
 for j,k in enumerate(CHI+UW+FR):
  print(k,flush=True)
  for k0,how in enumerate(['local','pre']):
   pr=['L23','L5'] if k in ['BA37','SMTG'] and how=='local' else []
   y=make_tissue(k,how)
   rows.extend(compare(t,y,57617892+10*j+k0,'proteina',k,how,pr))
 v=pd.DataFrame(rows);assert v.principal.sum()==6
 v['holm']=holm(v.p)
 v.loc[v.principal,'holm6']=holm(v.loc[v.principal,'p'])
 v['q']=bh(v.p)
 save(v,'xenium_transferencia')
 print(report(v[v.principal],'grupo area capa n genes r rho r_puntaje p holm6',5))
 print(report(v.sort_values('p').head(9),'grupo area modelo capa n genes r rho p holm q',5))
if __name__=='__main__':main()
