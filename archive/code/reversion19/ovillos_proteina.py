"""Neurona, neuropilo y ovillo en hipocampo individual. Registro OVILLOS_PROTEINA."""
from ovillos_tests import *
from fuentes_extra import new
from python_calamine import CalamineWorkbook
from dbt_transferir import G1
from collections import Counter
import re
REGS_HIP=['PART','INTER','ADV']
FOUR_HIP=['MAP1B','PRKCG','SCG2','VGF']
MUST_HIP=FOUR_HIP+['firma_BA9','firma_soma']
EXTRA_HIP=sorted(set(G1+TARGET+NEURO+'MLF2 TOMM34 SQSTM1 LANCL1 PURA PPIA CHMP1A TPPP VXN HSPA1A HSPA8 ASYN SNCA ATXN1 SYP NPTX1 NPTX2 SYN1 SYN2 SYT1 SLC17A7 STX1A STXBP1 EIF2S1 RPS6 CAMK2A SLC1A2 GFAP ALDOC S100B ACTB VIM GFAP TUBB3 MAP2 CALB1 SNAP25 SYT7 ATP1A3 ATP1A1 APP'.split()))
SRCSPR='https://static-content.springer.com/esm/art%3A10.1186%2Fs40478-026-02489-3/MediaObjects/40478_2026_2489_MOESM1_ESM.xlsx'
@lru_cache(None)
def sigsets():
 pairs=pd.read_parquet(C/'ovillos_conjunto.parquet').set_index('gen')
 sx=profiles()
 sig={'BA9':pairs.b_BA9,'EC':pairs.b_EC,'t_BA9':pairs.t_BA9,'t_EC':pairs.t_EC}
 sig.update({v:sx[v] for v in ['soma','placa_soma','placa_neurita','L23','L4','L5']})
 sig.update({'placa_neurita_inter':tab('map1b_soma').set_index('gen')['placa_neurita']})
 assert pairs.index.is_unique and sx.index.is_unique
 return {k:v.replace([np.inf,-np.inf],np.nan).dropna() for k,v in sig.items()}
@lru_cache(None)
def part0():
 v=new('13428778',0).get_sheet_by_index(0).to_python()
 t=pd.DataFrame(v[6:],columns=v[5]);assert len(t)==2413
 gn=t['Gene ID'].astype(str);keep=~gn.duplicated(keep=False)&gn.str.fullmatch('[A-Za-z0-9._-]+')
 out={};tests=[]
 for j,grp in enumerate(REGS_HIP):
  w=t.iloc[:,13:];w=w.loc[:,w.columns.str.contains(grp)].copy()
  def cols(id1):
   q=w.loc[:,w.columns.str.contains(id1)].copy()
   q.columns=q.columns.str.extract(r'Case#(\d+)',expand=False)
   assert q.columns.is_unique and not q.columns.hasnans
   assert not ((q.apply(pd.to_numeric,errors='coerce').isna())&q.ne('NaN')).to_numpy().any()
   return q.apply(pd.to_numeric,errors='coerce')
  x=cols(r'\nTangles');y=cols('Non-tangles')
  assert set(y.columns)==set(x.columns) and len(x.columns)==[5,6,6][j]
  y=y[x.columns]
  a=x-y;full=a.notna().all(axis=1)
  b0=pd.to_numeric(t.iloc[:,5+3*j],errors='coerce')
  p0=pd.to_numeric(t.iloc[:,4+3*j],errors='coerce')
  b=a.mean(axis=1);s=a.std(axis=1)/np.sqrt(a.count(axis=1))
  assert len(a[full])>500
  p=-np.log10(2*stats.t.sf(abs(b/s),a.count(axis=1)-1))
  er=(b-b0).abs();ep=(p-p0).abs()
  assert er.dropna().max()<1.e-4 and ep[full].dropna().max()<.001
  tests.append(dict(grupo=grp,filas=len(t),simbolos=keep.sum(),pares=x.shape[1],completas=full.sum(),completas_unicas=(full&keep).sum(),estimables=b0.count(),calibradas=(er<1.e-4).sum(),max_b=er.max(),max_p=ep[full].max(),faltan_ovillo=x.isna().sum().sum(),faltan_fuera=y.isna().sum().sum()))
  out[grp]=tuple(u.loc[keep].set_axis(gn[keep],axis=0).T.reset_index(drop=True) for u in (x,y))
 out['AD']=tuple(pd.concat([out[g][j] for g in ['INTER','ADV']],ignore_index=True) for j in [0,1])
 return out,pd.DataFrame(tests)
def proj(mat,w,cov=None):
 genes=mat.columns.intersection(w.index)
 genes=genes[mat[genes].notna().all(axis=0)]
 z=w.loc[genes].to_numpy(dtype=float)
 V=mat[genes].to_numpy(dtype=float)
 if cov is not None:
  H=cov.reindex(genes).astype(float);ok=H.notna().all(axis=1)
  W=np.c_[np.ones(ok.sum()),st(H.loc[ok].values)]
  K=np.linalg.pinv(W)
  z=z[ok];z=z-W@(K@z)
  V=V[:,ok];V=V-(V@K.T)@W.T;genes=genes[ok]
 z=z-z.mean()
 assert len(z)>=4 and np.isfinite(z).all() and np.linalg.norm(z)>0
 v=z/np.linalg.norm(z)
 r=np.corrcoef(z,V.mean(0))[0,1]
 score=V@v
 return score,dict(genes=len(genes),r=r,rho=stats.spearmanr(z,V.mean(0)).statistic,max_peso=max(abs(v)))
def results(v,nmin=3):
 val=np.asarray(v,dtype=float);val=val[np.isfinite(val)]
 if len(val)<nmin:return dict(n=len(val),apto=False)
 z=scalar(val);return z|dict(apto=True)|scale(z,np.log(2.))
def calc_part(grp,x,y):
 z=x-y
 avail=[g for g in NEURO if g in z and z[g].notna().all()]
 assert len(avail)>=4
 ref=z[avail].mean(axis=1)
 for gen in sorted(set(EXTRA_HIP+FOUR_HIP)):
  if gen not in z:continue
  for modo in ['simple','neuronal']:
   den=[g for g in avail if g!=gen] if modo=='neuronal' else []
   if modo=='neuronal' and len(den)<4:continue
   v=z[gen] if not den else z[gen]-z[den].mean(axis=1)
   ok=v.notna()
   yield dict(gen=gen,modelo=modo,n_ref=len(den),referencias=' '.join(den),genes=1,media_at=x.loc[ok,gen].mean(),media_nt=y.loc[ok,gen].mean(),**results(v,6 if grp=='AD' else 3))
 for name in ['VGF/SCG2','PRKCG/MAP1B','DBT/PAFAH1B3','NDUFS8/GRHPR','MAP1B/MAP2','MAP1B/TUBB3','VGF/PRKCG']:
  a,b=name.split('/')
  if a in z and b in z:yield dict(gen=name,modelo='cociente',genes=2,**results(z[a]-z[b],6 if grp=='AD' else 3))
 for tag,w in sigsets().items():
  for modo,exclude in [('simple',[]),('sin4',FOUR_HIP),('sin_marcadores',EXTRA_HIP)]:
   v,j=proj(z,w.drop(exclude,errors='ignore'))
   s=results(v)
   for k in ['cambio','cambio_li','cambio_ls']:s.pop(k,None)
   yield dict(gen='firma_'+tag,modelo=modo,**s,**j)
def allpairs(grp,mat):
 n=len(mat);key=[]
 # Pares completos por proteína, no reemplazar cantidades ausentes.
 counts=mat.count(axis=0)
 for k in np.unique(counts):
  if k<3:continue
  sub=mat.loc[:,counts==k]
  valid=sub.notna().to_numpy().T
  a=sub.to_numpy().T[valid].reshape(len(sub.columns),k).T
  b=a.mean(axis=0);se=a.std(axis=0,ddof=1)/np.sqrt(k)
  assert np.allclose(b,sub.mean())
  p=(abs(signs(k)@a/k)>=abs(b)-1.e-10).mean(axis=0)
  pt=2*stats.t.sf(abs(b/se),k-1)
  dt=stats.t.ppf(.975,k-1)*se
  t=pd.DataFrame(dict(n=k,b=b,se=se,li=b-dt,ls=b+dt,pt=pt,p=p,positivos=(a>0).sum(axis=0)),index=sub.columns)
  t['completo']=n==k
  key.append(t)
 h=pd.concat(key)
 h['q']=bh(h.p);h['qt']=bh(h.pt)
 h.loc[h.completo,'q_completo']=bh(h.loc[h.completo,'p'])
 h.index.name='gen'
 return h
def run():
 v,checks=part0();save(checks,'hipo_lectura')
 rows=[];stats0=[]
 for grp,(x,y) in v.items():
  for rec in calc_part(grp,x,y):rows.append(rec|{'grupo':grp})
  h=allpairs(grp,x-y)
  stats0.append(h.reset_index().assign(grupo=grp))
 q=pd.DataFrame(rows);q['q_expl']=bh(q.p.fillna(1.))
 first=q[q.grupo.eq('AD')&q.modelo.eq('simple')&q.gen.isin(MUST_HIP)].copy().set_index('gen').reindex(MUST_HIP).reset_index()
 first['holm6']=holm(first.p.fillna(1.))
 save(first,'hipo_principal');save(q,'hipo_pares');save(pd.concat(stats0),'hipo_genoma')
 print(report(checks))
 print(report(first,'gen n genes b cambio cambio_li cambio_ls positivos r p holm6',5))
 print(report(q[q.modelo.eq('simple')&q.gen.isin(MUST_HIP)&~q.grupo.eq('AD')],'gen grupo n genes b cambio positivos r p',4))
if __name__=='__main__':run()
