from auditar_elmkvist import *
from gvb_contraste import external,panels
from gvd_cognicion import accessions
from base import *
from ovillos_tests import scalar
from eef_humano import GENREP
from itertools import combinations
FILE=F/'pr5c01160_si_002.zip'
@lru_cache(None)
def extract(k,mode='ac'):
 t=table(FILE,k)
 z,m=amounts(t,k)
 # Mantener las dos columnas con rótulos repetidos mediante su posición; no alinear entre técnicas.
 labels=[a.split(', ')[-1] for a in z.columns] if k in [3,6] else [str(i) for i in range(len(m))]
 assert len(set(labels))==len(m)
 a=t.iloc[:,0].str.replace(r'-[0-9]+$','',regex=True)
 g=t.iloc[:,1].where(t.iloc[:,1].astype(str).str.fullmatch(r'[A-Za-z0-9._-]+',na=False))
 s=g.where(g.isin(accessions().values))
 def resolved(q):
  vals=accessions().reindex([re.sub('-[0-9]+$','',v) for v in re.split('[;|]',q)])
  if vals.isna().any() or vals.nunique()!=1:return None
  return vals.iloc[0]
 if mode=='ac':
  nm=a.where(a.str.fullmatch('[A-Z0-9]{6,10}',na=False))
  nm=nm.where(~nm.duplicated(keep=False));gen=nm.map(accessions()).fillna(s)
 elif mode=='gen':
  nm=a.map(resolved).fillna(s.where(~a.str.contains('[;|]',na=False)));gen=nm
 else:raise ValueError()
 use=nm.notna()
 z.columns=labels
 x=z[use].groupby(nm[use]).median()
 gene=gen[use].groupby(nm[use]).first().reindex(x.index)
 if mode=='gen':assert x.index.equals(pd.Index(gene.to_numpy()))
 assert x.notna().all().all() and np.isfinite(x.values).all()
 return x,m,gene
@lru_cache(None)
def nulo(n,k):
 a=np.array(list(combinations(range(n),k)))
 z=np.full((len(a),n),-1/(n-k));z[np.arange(len(a))[:,None],a]=1/k
 return z
@lru_cache(None)
def rank_null(rs,k):
 d={j:{} for j in range(k+1)};d[0][0]=1
 for x in rs:
  for j in range(k,0,-1):
   for r,w in d[j-1].items():d[j][r+x]=d[j].get(r+x,0)+w
 key=np.array(sorted(d[k]));w=np.array([d[k][j] for j in key]);s=w.sum()
 return key,(w.cumsum()/s),(w[::-1].cumsum()[::-1]/s)
def exact_u(v,case):
 rank=np.rint(2*stats.rankdata(v,axis=1)).astype(int)
 true=rank[:,case].sum(1);k=case.sum()
 q=[]
 for r,y in zip(rank,true):
  keys,l,u=rank_null(tuple(sorted(r)),k)
  i=keys.searchsorted(y);assert keys[i]==y
  q.append([l[i],u[i]])
 return np.array(q)
def diffmat(x,m,do_u=True):
 a=x[:,m];b=x[:,~m];mu=a.mean(1)-b.mean(1)
 y=stats.ttest_ind(a,b,axis=1,equal_var=False)
 amin=(a.sum(1)-a.max(1))/(a.shape[1]-1)
 amax=(a.sum(1)-a.min(1))/(a.shape[1]-1)
 bmin=(b.sum(1)-b.max(1))/(b.shape[1]-1)
 bmax=(b.sum(1)-b.min(1))/(b.shape[1]-1)
 other=dif(x,m)[1]
 out=dict(b=mu,arit=other,med=np.median(a,1)-np.median(b,1),p=y.pvalue,t=y.statistic,li_omitir=np.minimum(amin-b.mean(1),a.mean(1)-bmax),ls_omitir=np.maximum(amax-b.mean(1),a.mean(1)-bmin),seA=a.std(1,ddof=1)/np.sqrt(a.shape[1]),seC=b.std(1,ddof=1)/np.sqrt(b.shape[1]))
 if do_u:
  z=exact_u(x,m);out['Umenor']=z[:,0];out['Umayor']=z[:,1]
  assert np.min(z)>0
 return pd.DataFrame(out)
def contrast(model):
 raw={k:extract(k,model) for k in ORD}
 sel=sorted(set.intersection(*[set(x.index) for x,_,_ in raw.values()]))
 a=pd.DataFrame(index=pd.Index(sel,name='clave'));v=[]
 for k,(x,m,g) in raw.items():
  d=diffmat(x.values,m)
  d.index=x.index
  d['gen']=g
  a=a.join(d.drop(columns='gen').add_prefix('S'+str(k)+'_'))
  v.append(d.assign(tabla=k).rename_axis('clave').reset_index())
  if k==2:a['gen']=g
 z=pd.concat(v,ignore_index=True);z['q']=bh(z.p.fillna(1))
 save(z[z.gen.isin(GENREP+['SNAP25'])],'elm_panel_'+model)
 def four(f):return np.array([a['S'+str(k)+'_'+f].to_numpy() for k in ORD])
 sign=np.array([-1,1,-1,1])[:,None]
 b=four('b');pp=four('p')
 for name,p in [('welch',np.where(b>0,pp/2,1-pp/2)),('u',four('Umayor'))]:
  left=1-p if name=='welch' else four('Umenor')
  op1=np.where(sign>0,p,left).max(axis=0)
  op2=np.where(sign<0,p,left).max(axis=0)
  pm=np.minimum(1,2*np.minimum(op1,op2));a['p_'+name]=pm;a['q_'+name]=bh(pm);a['bonf_'+name]=np.minimum(1,pm*len(pm))
 a['replica']=np.where((sign*b>0).all(axis=0),1,np.where((sign*b<0).all(axis=0),-1,0))
 a['min_4']=np.min(abs(b),axis=0)
 v=sign*a.replica.to_numpy()
 for name,c in [('estable_arit',four('arit')),('estable_med',four('med')),('estable_omitir',np.where(v>0,four('li_omitir'),four('ls_omitir')))]:
  a[name]=(v*c>0).all(axis=0)
 for tag,(i,j) in [('des',(2,5)),('val',(3,6))]:
  fi,fj='S'+str(i)+'_','S'+str(j)+'_';h=a[fj+'b']-a[fi+'b'];df=min(*N[i],*N[j])-1
  se=np.sqrt((a[fi+'seA']+a[fj+'seA'])**2+(a[fi+'seC']+a[fj+'seC'])**2)
  a['delta_'+tag]=h;a['se_alto_'+tag]=se;a['p_sens_'+tag]=2*stats.t.sf(abs(h/se),df)
 a['p_sens_dos']=np.where(a.delta_des*a.delta_val>0,np.maximum(a.p_sens_des,a.p_sens_val),1)
 a['q_sens']=bh(a.p_sens_dos)
 x,u,gn=raw[3];y,w,hn=raw[6];g=x.columns.intersection(y.columns)
 assert len(g)>=16
 m=pd.Series(u,index=x.columns)[g].values
 assert (pd.Series(w,index=y.columns)[g].values==m).all()
 diff=(y.loc[sel,g]-x.loc[sel,g]).values
 v=diffmat(diff,m)
 p=nulo(len(m),sum(m))
 a['casos']=sum(m);a['controles']=sum(~m)
 for k in ['b','p','li_omitir','ls_omitir']:a['codigo_'+k]=v[k].values
 ph=[]
 for i in range(0,len(a),96):
  obs=a.codigo_b.values[i:i+96]
  ph.extend((np.abs(p@diff[i:i+96].T)>=abs(obs)-1.e-10).mean(axis=0))
 a['p_codigo']=ph;a['q_codigo']=bh(ph)
 a['p_ambos_cond']=np.where(a.delta_des*a.codigo_b>0,np.maximum(a.p_sens_des,a.p_codigo),1.)
 a['q_ambos_cond']=bh(a.p_ambos_cond)
 a=a.sort_values('p_welch').reset_index()
 save(a,'elm_opuestas_'+model)
 return a
if __name__=='__main__':
 for m0 in ['ac','gen']:
  a=contrast(m0)
  print(m0,len(a),a.replica.value_counts().to_dict(),a[['q_welch','q_u','q_codigo','q_ambos_cond','q_sens']].min().to_dict())
  print(a[['clave','gen','S2_b','S5_b','S3_b','S6_b','p_welch','q_welch','q_u','q_codigo']].head(6).round(5).to_string(index=False),flush=True)
