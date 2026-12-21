"""Ajustes por lote y sensibilidad. Las salidas son estadísticas de grupo."""
from vf_pep_persona import *
from vf_tablas import matrix
from vf_proyeccion import basis
import json
TERMS=['alta','baja','interaccion','conjunta']
focus='SST14 SST12 SST14_12 VGF VGF_SCG SST14_SCG VGF_SST_TAC1_resto SST14_VGF SST14_PRE VGF_PRE cinco cuatro cinco_SCG cinco_PRE SST_TAC1_resto'.split()
def own(src,inputs):
 m,x,f,a,b=loadq(src)
 d=matrix(a,b)
 f['n']=f.codigo.map(pd.Series(d.n,index=d.keys))
 ref=json.loads((inputs/'vf_ref.json').read_text(encoding='UTF8'))
 ext=pd.read_csv((inputs/'ct_vectores.tsv') if (inputs/'ct_vectores.tsv').is_file() else inputs/'res'/'ct_vectores.tsv',sep='\t',low_memory=False).set_index('gen')
 return m,x,f,d,ref,ext
def alltests(t):
 t['bh']=t.groupby('term',sort=False).p.transform(bh)
 t['holm']=t.groupby('term',sort=False).p.transform(holm)
 t['bh_todo']=bh(t.p);t['holm_todo']=holm(t.p)
 return t
def addscale(x,f,ext,ref,sc):
 if sc.startswith('completa'):
  g=f.loc[f.unica & f.n.eq(102)].copy()
  w=basis(g.gen)
  X=x.loc[:,g.index]
  if sc=='completa':return X@w
  if sc=='completa_z':return ze(X)@w
  if sc=='completa_mediana':
   Y=X.T.groupby(g.gen).median().T
   U=w.groupby(g.gen).sum()
   return Y@U
  raise ValueError(sc)
 return build(x,f,sc,ext,ref)[0]
def basic(m,x,f,ext,ref):
 d=[]
 for name in ['media','mediana','todos','z_media','z_mediana','completa','completa_z','completa_mediana']:
  g=addscale(x,f,ext,ref,name)
  s=pd.concat([calc(m,g,k).assign(term=k)for k in TERMS],ignore_index=True)
  d.append(alltests(s).assign(escala=name))
 return pd.concat(d,ignore_index=True)
def robustness(m,x,f,g,net,version):
 out=[]
 q=adj(m,x,f,g)
 vv=net[net.columns.intersection(focus)]
 for label in ['sin','base','canal','global','controles','estructura','sinapsis','longitud','calidad','otros','completo','procesado']:
  for k in TERMS:
   s=calc(m,vv,k,label,q)
   out.append(s.assign(ajuste=label,term=k,escala=version))
 return pd.concat(out,ignore_index=True)
def lot(m,g,ver):
 out=[];b=[];c=[]
 for k in TERMS:
  h=g[g.columns.intersection(focus)]
  ix=selection(m,k)
  for lote in sorted(m.lote.unique()):
   z=m.loc[~m.lote.eq(lote)]
   out.append(calc(z,h.loc[z.index],k).assign(quita=lote,term=k,escala=ver))
   f=m.loc[m.lote.eq(lote)&ix]
   v=h.loc[f.index].groupby(f.clase).mean()
   if k in ['alta','baja']:val=v.loc['Resilient']-v.loc['Dementia'] if k=='alta' else v.loc['Control']-v.loc['Frail']
   else:
    a=v.loc['Resilient']-v.loc['Dementia']
    d=v.loc['Control']-v.loc['Frail']
    val=a-d if k=='interaccion'else(a+d)/2.
   b.append(pd.DataFrame(dict(panel=val.index,dif_bruta=val.values,term=k,lote=lote,escala=ver)))
  if k not in ['alta','baja']:continue
  # diferencias de dejar fuera cualquier canal de etiqueta, independiente del lote.
  for canal in sorted(m.canal.unique()):
   z=m.loc[~m.canal.eq(canal)]
   c.append(calc(z,h.loc[z.index],k).assign(quita=canal,term=k,escala=ver))
 return [pd.concat(d,ignore_index=True)for d in [out,b,c]]
def project(X,U):
 return X-U@(U.T@X)
def rowdots(P,Y):
 return (P@Y)
def perm(m,g,term,reps=19999,seed=12061220):
 # Freedman-Lane dentro de lote y estadio. En la interacción el efecto común se retiene.
 idx=selection(m,term);X,A=design(m,term)
 y=g.loc[idx].to_numpy(dtype=float)
 blocks=list(m.loc[idx].groupby(['alta','lote'],sort=True).indices.values())
 U=np.linalg.qr(A,mode='reduced')[0]
 xr=project(X,U);nr=np.linalg.norm(xr);xr=xr/nr
 yr=project(y,U);yr=yr/np.linalg.norm(yr,axis=0)
 observed=abs(xr@yr)
 assert abs(observed-abs(calc(m,g,term).r.values)).max()<1.e-9
 rng=np.random.default_rng(seed+TERMS.index(term));n=len(X);length=256
 fl=np.zeros(len(observed),dtype=int)
 maxfl=fl.copy();ln=fl.copy();maxln=fl.copy()
 for start in range(0,reps,length):
  k=min(reps-start,length);ix=np.broadcast_to(np.arange(n),(k,n)).copy()
  for v in blocks:ix[:,v]=v[np.argsort(rng.random((k,len(v))),axis=1)]
  # Reproyectar después de permutar. ||P R y||²=1 antes de la proyección.
  rev=ix.argsort(axis=1)
  co=(xr[rev]@yr)
  wet=(U[rev].transpose(0,2,1)@yr)
  den=np.sqrt((1.-np.sum(wet**2,axis=1)).clip(min=1e-14))
  val=abs(co/den)
  if start==0:
   z=project(yr[ix[0]],U)
   assert abs(abs(xr@z/np.linalg.norm(z,axis=0))-val[0]).max()<1e-9
  fl+=(val>=observed-1e-12).sum(axis=0)
  maxfl+=(val.max(axis=1)[:,None]>=observed-1e-12).sum(axis=0)
  if term!='interaccion':
   q=project(X[ix].T,U).T
   val2=abs((q/np.linalg.norm(q,axis=1)[:,None])@yr)
   ln+=(val2>=observed-1e-12).sum(axis=0)
   maxln+=(val2.max(axis=1)[:,None]>=observed-1e-12).sum(axis=0)
 def p(a):return (a+1.)/(reps+1.)
 return pd.DataFrame(dict(panel=g.columns,term=term,B=reps,semilla=seed+TERMS.index(term),rabs=observed,p_FL=p(fl),pmax_FL=p(maxfl),p_etiqueta=p(ln) if term!='interaccion'else np.nan,pmax_etiqueta=p(maxln) if term!='interaccion'else np.nan))
def run_rob(src,inputs,out,N=19999):
 m,x,f,d,ref,ext=own(src,inputs)
 ext0=basic(m,x,f,ext,ref)
 save0(ext0,out,'pep_escala')
 cov=[];permutes=[];sub=[];lab=[]
 g0=addscale(x,f,ext,ref,'media')
 for key in ['media','completa']:
  g=addscale(x,f,ext,ref,key)
  cov.append(robustness(m,x,f,g0,g,key))
  sub.append(lot(m,g,key))
  for term in TERMS:permutes.append(perm(m,g,term,N).assign(escala=key))
  print(key,len(g.columns),flush=True)
 for name,group in zip(['sin_lote','por_lote','sin_canal'],zip(*sub)):
  save0(pd.concat(group,ignore_index=True),out,'pep_'+name)
 save0(pd.concat(cov,ignore_index=True),out,'pep_covariables')
 save0(pd.concat(permutes,ignore_index=True),out,'pep_permutacion')
 coverage=f.loc[f.unica].groupby('gen').agg(todas=('gen','size'),usadas=('publicada','sum'),completas=('n',lambda x:x.eq(102).sum())).reset_index()
 save0(coverage,out,'pep_total')
 return ext0
if __name__=='__main__':
 run_rob([Path('fuentes'),Path('../resistencia19/literatura')],Path('.'),Path('res'))
