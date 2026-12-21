from r7_syp_perfiles import *
from scipy.spatial.distance import cdist
def contrasts0(h,mat,idx,rows,t):
 # Aggregate the paired log abundances and detection proportions with equal weight per person.
 i=pd.Index(idx)
 rank,j=pd.factorize(h.grupo,sort=True)
 num=np.bincount(rank)
 D=sparse.csr_matrix((1./num[rank],(rank,np.arange(len(h)))),shape=(len(j),len(h)))
 def agg(s):
  z=i.get_indexer(s);assert min(z)>=0
  b=mat[z].astype(np.float64)
  vals=b.data.copy()
  b.data=np.ones_like(vals)
  u=(D@b).toarray()
  b.data=np.log1p(vals*1.e4/np.repeat(t.u.to_numpy()[s],np.diff(b.indptr)))
  return (D@b).toarray(),u
 (a,ap),(b,bp)=[agg(k.to_numpy())for k in [h.pos,h.neg]]
 return a,b,(a+b).mean(axis=0)/2.,(ap+bp).mean(axis=0)/2.
def refsby(g,mu,det):
 # Distancia en decibelios relativos de longitud, detección y señal. No interviene el sentido de los cambios.
 valid=g.biotipo.eq('protein_coding')&~g.gen.isin(MARKS)&~g.gen.str.startswith(('MT-','RPS','RPL'))&g.bp.gt(0)&(det>.001)&(mu>0)
 pool=np.flatnonzero(valid)
 Y=np.c_[np.log2(g.bp[pool]),np.log2(det[pool]),np.log2(mu[pool])]
 for gene in MARKS+['ACTB','GAPDH']:
  pos=g.index[g.gen.eq(gene)][0]
  if det[pos]<=0 or mu[pos]<=0 or not g.bp[pos]>0:continue
  t=np.log2([g.bp[pos],det[pos],mu[pos]])
  d=cdist(t[None,:],Y).ravel()
  d[pool==pos]=np.inf
  idx=np.argsort(d)[:200]
  yield gene,pos,pool[idx],d[idx]
def analyze(g,idx,T,M,s,out):
 obs=[];rr=[];cc=[];mn=[]
 for (reg,tech,hi),a in s.groupby(['region','tipo','alta']):
  if a.grupo.nunique()<4:continue
  x,y,mu,d=contrasts0(a,M,idx,g,T)
  if reg=='ITG':
   print(reg,tech,hi,len(x),len(a),flush=True)
  scope=dict(region=reg,tecnica=tech,alta=bool(hi),n=len(x),pares=len(a))
  delta=np.divide(y-x,mu,out=np.zeros_like(x),where=mu>0)
  alpha=delta.mean(axis=0)
  valid=g.biotipo.eq('protein_coding')&~g.gen.isin(MARKS)&g.bp.gt(0)&(d>=.1)
  for low,up in [(0,5000),(5000,20000),(20000,100000),(100000,500000),(500000,np.inf),(0,np.inf)]:
   v=valid&g.bp.gt(low)&g.bp.le(up)
   q=delta[:,v]
   r=np.median(q,axis=1)
   med=np.median(alpha[v])
   cc.append(dict(**scope,desde=low,hasta=up,numero=v.sum(),mediana=med,razon=(2+med)/(2-med),negativos=int((alpha[v]<0).sum()),p_mediana=wilc(r),por_persona=np.median(r),rho_longitud=stats.spearmanr(alpha[v],g.bp[v]).statistic))
  for gene,k,pool,dd in refsby(g,mu,d):
   for j0 in [25,75,200]:
    ix=pool[:j0]
    diff=delta[:,k]-np.mean(delta[:,ix],axis=1)
    pct=np.mean(alpha[ix]);rrv=float((2+pct)/(2-pct))
    ratio=float((2+alpha[k])/(2-alpha[k]))if alpha[k]<2 else np.nan
    w=diff.mean();span=stats.sem(diff)*stats.t.ppf(.975,len(diff)-1)
    obs.append(dict(**scope,gen=gene,bp=g.bp[k],deteccion=d[k],promedio=mu[k],vecinos=j0,distancia=dd[j0-1],longitud_controles=np.median(g.bp[ix]),det_controles=np.median(d[ix]),razon=ratio,control=rrv,vigencia=ratio/rrv if rrv else np.nan,diferencia=w,li=w-span,ls=w+span,puesto_bajo=int((alpha[ix]<alpha[k]).sum())+1,p=wilc(diff)))
    if reg=='ITG'and j0==75 and gene in ['SYP','SYT1','RPH3A','GAD2','SLC32A1']:
     for j in ix:mn.append(dict(**scope,objetivo=gene,ref=g.gen[j],longitud=g.bp[j],prop=d[j],media=mu[j],delta=alpha[j]))
  if reg in ['ITG','MTG','STG'] and len(x)>=8:
   vv=np.flatnonzero(valid|g.gen.isin(MARKS)&(mu>.001))
   r=stats.ttest_1samp(delta[:,vv],0.,axis=0)
   pv=np.nan_to_num(r.pvalue,nan=1.)
   rr.append(pd.DataFrame(dict(**scope,gen=g.gen.to_numpy()[vv],bp=g.bp.to_numpy()[vv],deteccion=d[vv],promedio=mu[vv],cambio=alpha[vv],p=pv,q=bh(pv))))
 z=pd.DataFrame(obs);z['holm']=z.groupby(['region','tecnica','alta','vecinos']).p.transform(holm)
 save(z,'ancho_referencias',out);save(pd.concat(rr,ignore_index=True),'ancho_genes',out);save(cc,'ancho_longitud',out);save(mn,'ancho_vecinos',out)
def qcmat(t,profiles,s,out):
 rows=[]
 den=t.u.to_numpy()
 for sel in ['3_0','3_2','3_1','2_0','1_0']:
  w=s[sel]
  for (r,tech,hi),q in w.groupby(['region','tipo','alta']):
   if q.grupo.nunique()<4:continue
   def g(index):
    a=profiles.loc[index].to_numpy(dtype=float)/den[index,None]*1.e6
    return pd.DataFrame(a).groupby(q.grupo.to_numpy()).mean().to_numpy()
   x=g(q.pos.to_numpy());y=g(q.neg.to_numpy())
   p=np.array([wilc(k)for k in (y-x).T])
   rows.append(pd.DataFrame(dict(region=r,tecnica=tech,alta=bool(hi),estado=sel,n=len(x),pares=len(q),clase=profiles.columns,positivos=x.mean(axis=0),ceros=y.mean(axis=0),razon=taux(y.mean(axis=0),x.mean(axis=0)),p=p,holm=holm(p))))
 save(pd.concat(rows,ignore_index=True),'ancho_clases',out)
if __name__=='__main__':
 from origenes import C,R
 f=C/'r7_auditoria';t=load(f)
 g,v,idx,m=additional(t,f)
 sets={s:pd.read_parquet(f/f'seleccion_syp_{s}_base.parquet')for s in ['3_0','3_2','3_1','2_0','1_0']}
 qcmat(t,v,sets,R)
 analyze(g,idx,t,m,sets['3_0'],R)
