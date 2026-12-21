from r6_rsrp1 import *
from r6_mouse_lee import SPLICE
RS=[k.upper()for k in SPLICE]
RB='RBM25'
def splicing(x):
 z=scores8(x)
 w=x.columns.intersection(RS).tolist()
 for name,drop in [('nueve',[]),('sin_RSRP1',['RSRP1']),('sin_dos',['RSRP1',RB]),('comun',['SRSF2']),('comun6',['SRSF2','RSRP1',RB])]:
  cols=sorted(set(w)-set(drop))
  if len(cols)>=4:z[name]=x[cols].mean(axis=1)
 for g in w:z[g]=x[g]
 if 'RSRP1'in w and 'sin_RSRP1'in z:z['RSRP1_otros']=x.RSRP1-z.sin_RSRP1
 return z
def sp_human():
 rows=[];co=[];pan=[];jointd=[]
 for site in LOCI:
  for path in sorted((NUEVO/'cruce').glob(site+'_*.npz')):
   k=path.stem[len(site)+1:];m,o=get(site,k)
   y=splicing(m);v=calc(y).reset_index(names='senal')
   if k=='rango':v['delta']=np.nan
   pri=k==CORE[LOCI.index(site)]
   n=len(set(m)&set(RS))
   rows.append(v.assign(serie=site,modo=k,principal=pri,genes=n))
   if pri:jointd.append(y)
 t=pd.concat(rows,ignore_index=True);keep=t.principal&t.senal.isin(['RSRP1',RB,'nueve',RL])
 assert keep.sum()==12
 t.loc[keep,'holm12']=holm(t.loc[keep,'p']);t['q_todas']=bh(t.p)
 save(t,'r6_rsrp_procesamiento')
 print(report(t[t.principal&t.senal.isin(['RSRP1',RB,'nueve','comun','sin_dos','comun6','RSRP1_otros'])],'serie senal genes n fneg delta p holm12',4),flush=True)
 a=calibrate(jointd);save(a,'r6_rsrp_procesamiento_signo')
 print(report(a[a.senal.isin(['RSRP1',RB,'nueve','comun','sin_dos','comun6','RSRP1_otros'])],'senal n negativos p_signo p_conj_signos',7))
def matched():
 # emparejar por rango de log media y por fracción detectada (promedios de ambas condiciones)
 from scipy.spatial import cKDTree
 v,q=joint(med=1,chip=0)
 gn=q.index
 genes=set(RS)-{'SRSF2'}
 print('faltan en intersección',genes-set(gn),flush=True)
 m=q[['BA9_abund','STG_abund','EC_abund','BA9_frac','STG_frac']].copy()
 m['BA9_frac']*=.2;m['STG_frac']*=.2
 m[['BA9_abund','STG_abund','EC_abund']]=m[['BA9_abund','STG_abund','EC_abund']].rank(pct=True)
 elig=m.index[~m.index.isin(RS)]
 tree=cKDTree(m.loc[elig].values)
 rng=np.random.default_rng(90758)
 out=[]
 for label,r in [('ocho',genes),('seis',genes-{'RSRP1','RBM25'}),('RSRP1',{'RSRP1'}),('RBM25',{'RBM25'})]:
  r=sorted(set(r)&set(gn))
  if len(r)==0:continue
  dist,ix=tree.query(m.loc[r].values,k=80)
  alt=gn.get_indexer(elig)[ix]
  chosen=np.full((19999,len(r)),-1)
  for j in range(len(r)):
   a=alt[j,rng.integers(80,size=len(chosen))];bad=(a[:,None]==chosen).any(axis=1)
   while bad.any():
    a[bad]=alt[j,rng.integers(80,size=bad.sum())];bad=(a[:,None]==chosen).any(axis=1)
   chosen[:,j]=a
  idx=np.vstack([gn.get_indexer(r),chosen])
  vals=[]
  for s,a in zip(LOCI,v):
   y=a.to_numpy()[:,idx].mean(axis=2)
   vals.append(y)
   for kind,w in [('log2',y.mean(axis=0)),('fraccion_neg',(y<0).mean(axis=0)),('mediana',np.median(y,axis=0))]:
    out.append(dict(panel=label,genes=len(r),lugar=s,metrica=kind,real=w[0],media=np.mean(w[1:]),p025=np.quantile(w[1:],.025),p975=np.quantile(w[1:],.975),cola=np.mean(w>=w[0]-1.e-10)if kind=='fraccion_neg'else np.mean(w<=w[0]+1.e-10)))
  w=(np.vstack(vals)<0).sum(axis=0)
  out.append(dict(panel=label,genes=len(r),lugar='total',metrica='negativos',real=w[0],media=np.mean(w[1:]),p025=np.quantile(w[1:],.025),p975=np.quantile(w[1:],.975),cola=np.mean(w>=w[0]-1.e-10)))
 z=pd.DataFrame(out);print(report(z[z.lugar.eq('total')],'panel genes real media p975 cola',4))
 save(z,'r6_rsrp_procesamiento_alternativos')
if __name__=='__main__':sp_human();matched()
