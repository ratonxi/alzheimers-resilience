from receptores import *
import warnings
from itertools import product
def ref19():
 return np.array([mat(19,2)[i][:3] for i in [3,4,5,9,10,11,14,15,16]]).reshape(3,3,3).transpose(1,0,2).reshape(3,9)
def summary(q):
 m=q.clip(lower=0)
 e=m[EGENES].sum(axis=1);i=m[IGENES].sum(axis=1)
 return np.c_[e,i,e/i,m.SLC17A7,m.SLC6A1,m.SLC17A7/m.SLC6A1,m.DLG4,m.GPHN,m.DLG4/m.GPHN]
def proteinas():
 data=mat(6);z=pd.DataFrame(data[1:],columns=data[0]).set_index(data[0][0]).T
 q=z.apply(pd.to_numeric,errors='coerce').dropna(how='all').copy()
 assert q.shape==(16,2902) and q.notna().all().all()
 return q
def grupos(q,emit=False):
 v=summary(q)[:,3:5]
 ref=ref19()[:,3:5]
 ix=[];check=[]
 for j in range(3):
  errs=[];sets=[]
  for n in range(3,8):
   comb=np.array(list(combinations(range(16),n)))
   err=np.abs(v[comb].mean(axis=1)/ref[j]-1).max(axis=1)
   errs.extend(err.tolist())
   sets.extend(comb[err<0.0005].tolist())
  assert len(sets)==1
  ix.append(np.array(sets[0],int))
  errs.sort()
  check.append(dict(grupo=G[j],n=len(ix[-1]),evaluados=len(errs),bajo_limite=len(sets),error_pct=100*errs[0],segundo_pct=100*errs[1]))
 assert [len(u) for u in ix]==[4,6,5] and len(set(np.concatenate(ix)))==15
 if emit:save(check,'uci_busqueda')
 return ix

def autoaudit():
 q=proteinas();ix=grupos(q,True)
 d,t,h,b,p,qq,a=datasets()
 assert q.index.equals(qq.index)
 put=[np.where(p.Dx==k)[0] for k in G]
 labels=['AMPA','GABA','AMPA/GABA','vGLUT1','GAT1','vGLUT1/GAT1','PSD95','gefirina','PSD95/gefirina']
 ref=ref19()
 W=summary(q)
 rows=[]
 for state,groups in [('nominal',put),('solo_grupos',ix)]:
  for j,idx in enumerate(groups):
   for r,var in enumerate(labels):
    obs=W[idx,r].mean()
    rows.append(dict(enlace=state,grupo=G[j],n=len(idx),medida=var,seleccion=r in [3,4],observado=obs,publicado=ref[j,r],error_pct=100*(obs/ref[j,r]-1)))
 save(rows,'uci_medias')
 print(pd.DataFrame(rows).groupby('enlace').error_pct.agg(['min','max']))
 # An independent check that doesn't use any marker in the panel.
 f=mat(7);f=pd.DataFrame(f[1:],columns=f[0]).set_index(f[0][1])
 assert f.Count.eq(15).all()
 print('genes',len(f),f.index.isin(q.columns).sum())
 f=f.loc[f.index.isin(q.columns)]
 u=mat(7,1);u=pd.DataFrame(u[1:],columns=u[0]).set_index('Protein').iloc[:,:3].apply(pd.to_numeric,errors='coerce')
 z=mat(7,2);z=pd.DataFrame(z[1:],columns=z[0]).set_index('Protein').iloc[:,1:4].apply(pd.to_numeric,errors='coerce')
 w=pd.concat([u,z]).dropna(how='all')
 w=w.loc[w.index.isin(q.columns)]
 w=w.loc[~w.index.duplicated(keep='first')]
 print('parejas',len(w))
 qa=[];qp=[]
 for state,groups in [('nominal',put),('solo_grupos',ix)]:
  for treat,r in [('original',q),('cero',q.clip(lower=0)),('log1p',np.log1p(q.clip(lower=0)))]:
   qq=r[f.index].to_numpy()
   pv=stats.f_oneway(*[qq[idx] for idx in groups]).pvalue
   for i,key in enumerate(f.index):
    qa.append(dict(enlace=state,tratamiento=treat,proteina=key,p_informe=f.PValue.iat[i],p_estimado=pv[i],
     error_abs=abs(f.PValue.iat[i]-pv[i]),completa=bool((q[key].iloc[np.concatenate(groups)]>0).all())))
  for pair,(j,j2) in enumerate([(0,1),(0,2),(1,2)]):
   v=q[w.index].to_numpy()
   y=stats.mannwhitneyu(v[groups[j]],v[groups[j2]],axis=0,alternative='two-sided',method='asymptotic',use_continuity=True)
   for i,key in enumerate(w.index):
    ref=w.iloc[i,pair]
    if np.isfinite(ref):
     qp.append(dict(enlace=state,proteina=key,contraste=G[j]+'-'+G[j2],p_informe=ref,p_estimado=y.pvalue[i],error_abs=abs(ref-y.pvalue[i])))
 qa=pd.DataFrame(qa);qp=pd.DataFrame(qp)
 save(qa,'uci_anova');save(qp,'uci_wilcoxon')
 print(qa.groupby(['enlace','tratamiento']).error_abs.agg(['min','median','max',lambda t:(t<=.00005).sum()]))
 print(qp.groupby('enlace').error_abs.agg(['min','median','max',lambda t:(t<=.00005).sum(),'count']))
 test=[]
 for literal in [False,True]:
  u,v=curves(d,literal)
  for g,fs in [('H',[3.71,1.78,.91,1.09]),('T',[4.08,.46,.66,4.58])]:
   for k,f0 in zip(['rmp','e','i','rel'],fs):
    w=u[g];m=stats.f_oneway(*[y[k] for _,y in w.groupby('Dx')])
    test.append(dict(lectura='literal' if literal else 'resumen',zona=g,medida=k,n=len(w),F=m.statistic,publicada=f0,error_abs=abs(m.statistic-f0),p=m.pvalue))
 assert all(z['error_abs']<.005 for z in test[:8])
 save(test,'uci_figura1')
 # Number read directly from figure legend vs printed spreadsheet counts.
 save([dict(origen=label,CTRL=nt[0],MCI=nt[1],AD=nt[2],n=n) for label,nt,n in [
  ('Corrientes temporales 4+1',[6,6,6],18),('Códigos 6+1',list(map(len,put)),len(q)),('Figura 3a',[4,6,6],16),('Suplemento 7',[None]*3,15),('Medias de 19',list(map(len,ix)),15)]],'uci_recuentos')
 # The published electrophysiological correlation is not a calibration target.
 repro=[]
 for tag,a,c,r2 in [('AMPA vs GRIA',p.e,np.exp(p.pE),.67),('AMPA vs DLG4',p.e,q.DLG4,.313),('AMPA vs SLC17A7',p.e,q.SLC17A7,.166),('GABA vs GABR',p.i,np.exp(p.pI),.149),('GABA vs SLC6A1',p.i,q.SLC6A1,.258),('GABA vs GPHN',p.i,q.GPHN,.043)]:
  repro.append(dict(contraste=tag,r2_nominal=a.corr(c)**2,r2_publicado=r2))
 save(repro,'uci_concordancia')
if __name__=='__main__':autoaudit()
