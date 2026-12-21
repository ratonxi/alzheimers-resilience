"""Asociación de perfiles entre colecciones. Permutación en donantes, sin asumir genes independientes."""
from boston_analizar import *
from mpc_genoma import genome0
from sea_matriz import massfit,mass_num
import time
def normed(x,axis=0):
 s=np.linalg.norm(x,axis=axis,keepdims=True)
 assert np.min(s)>1.e-14
 return x/s
def residual(d,cc):
 z=matrix(d,cc)
 assert np.linalg.matrix_rank(z)==z.shape[1]
 H=np.eye(len(d))-z@np.linalg.pinv(z)
 return H
def core(d,U,x='lesion',cc=C0):
 y=d[x].values
 X=U.values
 H=residual(d,cc)
 a=H@y;K=normed(H@X)
 r=normed(a)@K
 return a,K,H,r
def corrprofile(a,b):
 return (a-a.mean())@(b-b.mean())/(np.linalg.norm(a-a.mean())*np.linalg.norm(b-b.mean()))
def corrtest(src,y,B,rng,how='permuta'):
 a,K,H,r=src
 # For a fixed comparator y, corr(c' K,y) for many donor-residual vectors c.
 # Subtract each person's mean over common genes to center both profiles identically.
 Kc=K-K.mean(axis=1,keepdims=True)
 z=Kc@normed(y-y.mean());G=Kc@Kc.T
 def score(c):
  return (c@z)/np.sqrt(np.sum((c@G)*c,axis=1))
 r0=score(a[None,:])[0]
 assert abs(r0-corrprofile(r,y))<1.e-12
 hits=0;rs=[];n=len(a)
 for start in range(0,B,2500):
  ln=min(2500,B-start)
  if how=='permuta':W=rng.permuted(np.broadcast_to(a,(ln,n)),axis=1)
  elif how=='signos':W=rng.choice([-1.,1.],size=(ln,n))*a
  elif how=='HC2':W=rng.choice([-1.,1.],size=(ln,n))*a/np.sqrt(np.diag(H))
  else:raise KeyError(how)
  rr=score(W@H)
  if start==0:
   for j in range(4):assert abs(rr[j]-corrprofile((W[j]@H)@K,y))<1.e-10
  hits+=int((rr>=r0-1.e-11).sum());rs.extend(rr)
 cert=stats.binomtest(hits,B).proportion_ci(confidence_level=.95,method='exact')
 return dict(r0=r0,superan=hits,p=(hits+1)/(B+1),mc_li=cert.low,mc_ls=cert.high,q05=np.quantile(rs,.05),q50=np.median(rs),q95=np.quantile(rs,.95))
def data(stem,centro,reg='ITG'):
 if centro=='S':
  t,c,g=genome0(stem,reg)
  t=t.copy()
  t['lesion']=t.AT8
  # The Seattle symbol has already been replaced with its accession if duplicated.
  valid=g.simbolo.notna()&~g.simbolo.duplicated(keep=False)&g.Ensembl.notna()
  cols=g.index[valid]
  return t,c[cols].copy()
 if centro=='B':
  t,c=full(MATCH[stem],reg)
  t['lesion']=t.AT180
  return t,c
 raise KeyError(centro)
def levels(counts,d):
 return np.log2(.5+counts.div(d.suma_X,axis=0)*1.e6)
def traits(stem,centro,technical=False,cc0=None,tg='lesion'):
 t,c=data(stem,centro)
 if cc0 is None:cc0=C0
 cc=cc0+((['balance','gex_cel'] if centro=='S' else ['endo','reads_in']) if technical else [])
 d=t.dropna(subset=[tg]+cc).copy();d['lesion']=d[tg]
 y=c.loc[d.index]
 return d,levels(y,d),y.median(axis=0),cc
def stable_genes(u,mincnt):
 d,U,me,cc=u
 hdr=me.index[me.ge(mincnt)]
 X=U[hdr].to_numpy(dtype=float)
 v=np.linalg.norm(residual(d,cc)@X,axis=0)
 return hdr[v>1.e-9]
def profile(P,Q,tag,stem,seed,mincnt=5,B=9999,modes=['permuta','signos'],pool=None,genelist=False):
 sa=stable_genes(P,mincnt);sb=stable_genes(Q,mincnt)
 genes=sa.intersection(sb)
 if pool is not None:genes=genes.intersection(pool)
 if len(genes)<10:return [],None
 A,B0=[core(d,U[genes],cc=cc) for d,U,me,cc in [P,Q]]
 r,z=A[3],B0[3]
 n,m=len(A[0]),len(B0[0])
 out=[]
 summary=dict(clase=stem,prueba=tag,corte=mincnt,nS=n,nB=m,gS=len(sa),gB=len(sb),comunes=len(genes),ccS=','.join(P[3]),ccB=','.join(Q[3]),
    mediaS=r.mean(),mediaB=z.mean(),sdS=r.std(ddof=1),sdB=z.std(ddof=1),r=corrprofile(r,z),coseno=normed(r)@normed(z),rho=stats.spearmanr(r,z).statistic,concordantes=(r*z>0).sum(),nperm=B,semilla=seed)
 for how in modes:
  rng=np.random.default_rng(seed)
  a=corrtest(A,z,B,rng,how);b=corrtest(B0,r,B,rng,how)
  rec=summary|dict(barajado=how,p_conjunta=max(a['p'],b['p']))
  rec.update({k+s:v for s,src in [('S',a),('B',b)] for k,v in src.items()})
  out.append(rec)
 if genelist:
  frames=[]
  for suff,block,ref in [('S',P,r),('B',Q,z)]:
   d,U,me,cc=block
   df=d[['lesion']+cc].join(U[genes])
   if len(d)-len(cc)-2<12:raise ValueError('revisar ajuste con pocos grados')
   x=massfit(df,list(genes),'lesion',cc,True,True).set_index('senal')
   assert x.index.equals(genes) and np.allclose(x.r,ref)
   x['mediana']=me.reindex(x.index)
   x['orden']=x.r.abs().rank(method='first',ascending=False).astype(int)
   x['q']=bh(x.p)
   x['p_ols']=2*stats.t.sf(abs(x.r)*np.sqrt(x.gl/(1-x.r*x.r)),x.gl)
   x['cambio']=100.*(np.exp2((df.lesion.quantile(.75)-df.lesion.quantile(.25))*x.b)-1.)
   frames.append(x[['n','b','se','r','p','li','ls','r_rangos','p_rangos','p_ols','orden','q','mediana','cambio','mejora','mismo_signo','omite_min','omite_max']].add_suffix('_'+suff))
  merged=frames[0].join(frames[1])
  merged['clase']=stem
  merged['coincide']=(merged.r_S*merged.r_B)>0.
  merged['r_comun']=np.minimum(abs(merged.r_S),abs(merged.r_B))*merged.coincide
  merged['p_replica']=np.where(merged.coincide,np.maximum(merged.p_S,merged.p_B),1.)
  merged['p_replica_ols']=np.where(merged.coincide,np.maximum(merged.p_ols_S,merged.p_ols_B),1.)
  merged['mismo_rango']=(merged.r_S*merged.r_rangos_S>0)&(merged.r_B*merged.r_rangos_B>0)&merged.coincide
  merged['sin_inversion']=(merged.mismo_signo_S==merged.n_S)&(merged.mismo_signo_B==merged.n_B)&merged.coincide
  return out,merged.rename_axis('gen').reset_index()
 return out,None
def correct(t):
 rows=[]
 for _,s in t.groupby(['prueba','corte','barajado']):
  n=len(s);assert n<=8
  tmp=s.copy()
  tmp['holm']=holm(list(s.p_conjunta)+[1.]*(8-n))[:n]
  rows.append(tmp)
 return pd.concat(rows,ignore_index=True)
def main():
 allg=[];rows=[]
 for i,stem in enumerate(MATCH):
  print(stem,round(time.monotonic()),flush=True)
  P=traits(stem,'S');Q=traits(stem,'B')
  if any(len(d)<len(cc)+12 for d,_,_,cc in (P,Q)):
   print('límites de muestra',len(P[0]),len(Q[0]));continue
  t,gen=profile(P,Q,'principal',stem,84561282+i,B=49999,modes=['permuta','signos','HC2'],genelist=True)
  print(report(pd.DataFrame(t),'clase barajado nS nB comunes r rho pS pB p_conjunta',6),flush=True)
  rows.extend(t);allg.append(gen)
  t,_=profile(P,Q,'alto',stem,84561282+i,mincnt=20)
  rows.extend(t)
  for tag,kw in [('sin_profundidad',dict(cc0=C0[:-1])),('tecnico',dict(technical=True))]:
   u,v=traits(stem,'S',**kw),traits(stem,'B',**kw)
   if min(len(x[0])-len(x[3])-2 for x in [u,v])>=10:
    t,_=profile(u,v,tag,stem,84561282+i)
    rows.extend(t)
 t=correct(pd.DataFrame(rows))
 save(t,'boston_perfiles')
 g=pd.concat(allg,ignore_index=True)
 g['q_replica']=bh(g.p_replica);g['holm_replica']=holm(g.p_replica)
 g['q_replica_ols']=bh(g.p_replica_ols)
 g=g.sort_values(['p_replica','r_comun'],ascending=[True,False])
 g.to_parquet(BOSTON/'replica.parquet',index=False)
 s=g[g.orden_S<=10].copy()
 assert len(s)<=80
 s['holm_B']=holm(s.p_B.tolist()+[1.]*(80-len(s)))[:len(s)]
 save(s.sort_values(['clase','orden_S']),'boston_80')
 save(g.groupby('clase').head(60),'boston_candidatos')
 p=g[g.gen.isin(PROBES)]
 save(p,'boston_genes_panel')
 print('total',len(g),'BH',int((g.q_replica<.05).sum()),'Holm',int((g.holm_replica<.05).sum()),'80 Holm',((s.holm_B<.05)&s.coincide).sum())
 print(report(g.head(8),'gen clase r_S r_B p_S p_B q_replica',6))
 print(report(s.sort_values('p_B').head(6),'gen clase r_S r_B p_S p_B holm_B',6))
if __name__=='__main__':main()
