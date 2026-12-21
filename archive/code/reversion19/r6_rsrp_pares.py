from r6_rsrp_splice import *
from r6_somas_repite import small
from scipy.spatial import cKDTree
from scipy.sparse.csgraph import min_weight_full_bipartite_matching,maximum_bipartite_matching
from scipy.special import gammaln
PROT=list(dict.fromkeys(RSET+['NRXN1','NRXN2','VGF','MAP1B','RPH3A','HES4','MID1IP1','MAPT','NUP98','SCG2','SYP','SNAP25','SYT1','RAB3A','STXBP1']+RS))
def material():
 p=NUEVO/'mol_sel.parquet'
 if not p.exists():
  d,g,x=getarr();idx=g.simbolo.isin(PROT)&~g.simbolo.duplicated(keep=False)
  q=pd.DataFrame(x[:,idx.to_numpy()].toarray(),columns=g.simbolo[idx].to_numpy());q.to_parquet(p)
 z=pd.read_parquet(p);t,w=small()
 assert np.array_equal(w[z.columns.intersection(w.columns)].values,z[z.columns.intersection(w.columns)].values)
 assert set(RSET+RS)<=set(z)
 t['n_free']=t.n-z.sum(axis=1);t['g_free']=t.genes-z.gt(0).sum(axis=1)
 t['m_free']=t.mt*t.n/t.n_free.clip(lower=1)
 t['nunca']=(w.SLC17A7.ge(1)&w.GAD1.eq(0)&w.GAD2.eq(0)&w.SLC32A1.eq(0))
 return t,z
def subsets(t):
 for mode in ['qc','si','si_sin_varios','qc_v50','si_v50']:
  ext=mode[2:]
  yield mode,t['qc'if mode.startswith('qc')else mode]&t['cl'+ext].eq(9)
 yield 'qc_sin_mezcla',t.qc&t.cl.eq(9)&t.nunca
 yield 'qc_4_clases',t.qc&t.cl.between(9,12)
 yield 'ninguno',t.qc
def edges(d,c):
 # Máxima cardinalidad antes de minimizar distancias. La columna ficticia de cada fila tiene un coste mayor que la suma de todos los costes reales.
 a=d[d.grupo=='AT8'];b=d[d.grupo=='MAP2']
 if c==0:return a.index.to_numpy(),b.index.to_numpy()
 def coord(h):
  return np.stack((np.log(h.n_free)/np.log1p(c),np.log(h.g_free)/np.log1p(c),h.m_free/(.1*c)),axis=1)
 l=coord(a);r=coord(b)
 u=cKDTree(l).sparse_distance_matrix(cKDTree(r),1.,p=np.inf,output_type='coo_matrix')
 n,m=u.shape
 if not u.nnz:return [],[]
 dist=((l[u.row]-r[u.col])**2).sum(axis=1)
 cost=sparse.csr_matrix((dist+1.e-6,(u.row,u.col)),shape=(n,m))
 z=sparse.hstack([cost,sparse.eye(n,format='csr')*(4.*n+1)],format='csr')
 i,j=min_weight_full_bipartite_matching(z)
 ok=j<m
 assert np.sum(ok)==np.sum(maximum_bipartite_matching(cost,perm_type='row')>=0)
 assert np.max(abs(l[i[ok]]-r[j[ok]]))<=1.+1.e-10
 return a.index.to_numpy()[i[ok]],b.index.to_numpy()[j[ok]]
def detect(n,x,limit):
 # Probabilidad de obtener por lo menos una lectura al extraer sin reemplazo.
 assert np.min(n)>=limit
 r=np.zeros(x.shape,float)
 for j in range(int(x.max())):
  use=x>j
  ratio=limit/np.maximum(limit,n[:,None]-j)
  with np.errstate(divide='ignore'):r+=np.where(use,np.log1p(-ratio),0.)
 return -np.expm1(r)
def metric(t,m,idx,h):
 d=t.loc[idx]
 x=m.loc[idx];n=d.n.to_numpy()
 cnt=x.sum(axis=0)
 out={'cpm':np.log2((cnt+.5)*1e6/(n.sum()+1)),'por_celula':np.log2((cnt+.5)/len(d)),
      'deteccion':(x>0).mean(axis=0)*100,
      'detectadas':np.log2((cnt+.5)/(x.gt(0).sum()+.5)),
      'presencia_log':np.log2((x.gt(0).sum()+.5)/len(d))}
 for limit in [1000,2000]:
  if n.min()>=limit:
   p=detect(n,x.to_numpy(),limit)
   out['det_'+str(limit)]=pd.Series(p.mean(0)*100,index=x.columns)
   out['cpm_'+str(limit)]=np.log2(((x.div(n,axis=0)).sum(axis=0)+.5/limit)*1.e6/len(x))
 # Identidad aditiva de las medias de recuentos por soma.
 assert np.allclose(out['por_celula'],out['detectadas']+out['presencia_log'])
 return pd.DataFrame(out).T
def run():
 d,x=material();d=d[d.grupo.ne('control')]
 out=[];qc=[]
 for mode,mask in subsets(d):
  for tol in ([.1,0.,.05,.2] if mode not in ['qc_4_clases','ninguno']else [0.]):
   for min0 in ([1000,2000] if tol in (0.,.1)else [1000]):
    total=[];ns=[];xs=[]
    for pid,g in d[mask&d.n.ge(min0)].groupby('idp'):
     a,b=edges(g,tol)
     if min(len(a),len(b))<5:continue
     first=metric(d,x,a,min0);last=metric(d,x,b,min0)
     y=first.loc[first.index.intersection(last.index)]-last.loc[first.index.intersection(last.index)]
     total.append(y);ns.append((len(a),len(b)))
     fn=['n','genes','mt','n_free','g_free','m_free']
     xs.append(np.r_[d.loc[a,fn].mean().to_numpy(),d.loc[b,fn].mean().to_numpy()])
    print(mode,tol,min0,len(ns),flush=True)
    if len(ns)<3:continue
    kw=dict(modo=mode,tol=tol,minimo=min0)
    n1,n2=np.sum(ns,axis=0)
    kw.update(somas_a=n1,somas_b=n2)
    xx=np.stack(xs)
    qc0=dict(**kw,n=len(xs),min_n=int(np.min(ns)))
    for j,key in enumerate(fn):
     qc0[key+'_a']=xx[:,j].mean();qc0[key+'_b']=xx[:,j+len(fn)].mean()
    qc.append(qc0)
    common=set.intersection(*(set(y.index)for y in total))
    for typ in sorted(common):
     z=pd.DataFrame([a.loc[typ]for a in total])
     if typ.startswith('cpm')or typ in ['por_celula','presencia_log','detectadas']:
      s=splicing(z)
     else:s=z
     v=calc(s).reset_index(names='senal')
     if typ.startswith('det_')or typ=='deteccion':v['delta']=np.nan
     out.append(v.assign(**kw,unidad=typ))
 a=pd.concat(out,ignore_index=True);a['q_all']=bh(a.p)
 save(a,'r6_rsrp_pares');save(qc,'r6_rsrp_pares_qc')
 print(report(a[a.senal.isin(['RSRP1','NRXN3',RL])&a.modo.isin(['qc','si','qc_v50'])&a.tol.eq(.1)&a.minimo.eq(1000)&a.unidad.isin(['por_celula','cpm','det_1000'])],'senal modo unidad somas_a n delta b p fneg',4))
if __name__=='__main__':run()
