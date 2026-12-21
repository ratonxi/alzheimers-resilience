from reservas import *
from ocultos import paired
from scipy.special import expit
from scipy.optimize import minimize
def logit(X,y,z,lamb=7.):
 def obj(b):
  s=X@b[:-1]+b[-1]
  r=expit(s)-y
  loss=np.logaddexp(0,s).sum()-s@y+.5*lamb*(b[:-1]@b[:-1])
  grad=np.r_[X.T@r+lamb*b[:-1],r.sum()]
  return loss,grad
 fit=minimize(obj,np.zeros(X.shape[1]+1),jac=True,method='L-BFGS-B',options={'ftol':1.e-8,'maxiter':250})
 if not fit.success:print('aviso optimizador',fit.message,fit.nit)
 return expit(z@fit.x[:-1]+fit.x[-1])
def main():
 h,pos=get();p=paired()
 assert np.array_equal(p.aidx,np.arange(len(p)))
 coord=pd.read_parquet(DATA/'hg38.parquet').set_index('gen')
 rn=[]
 for name in ['SST','PVALB','VIP','LHX6','GAD1','GAD2','SLC17A7','SLC32A1']:
  row=coord.loc[name];ii=np.flatnonzero((pos.chrom==row.chrom)&pos.pos.between(row.start-50000,row.end+50000))
  assert len(ii)>0
  g=h[:,ii].sum(axis=1).A1
  p[name]=g
  rn.append((name,len(ii),row.chrom,row.start,row.end))
 save(pd.DataFrame(rn,columns=['gen','picos','chr','desde','hasta']),'reservas_loci')
 p['GAD']=p.GAD1+p.GAD2
 # El tamaño de la región accesible se normaliza con todo el panel de 3106 picos reservados.
 depth=h.sum(axis=1).A1.astype(float)
 p['deep']=depth
 X=sparse.diags(1./np.sqrt(np.maximum(depth/200,.15)))@h.astype(np.float32)
 X=X.tocsr();print('matriz',X.shape,X.nnz,flush=True)
 f=p.fold.to_numpy();r=p.refR.to_numpy();ok=(p.aok&p.rok&(p.peakReal>=2500)).to_numpy()
 s=np.zeros(len(p));t=s.copy()
 for j in range(7):
  test=np.where(f==j)[0];train=np.where((f!=j)&ok)[0]
  # Sst contra perfiles de todas las clases. El otro contraste está restringido a inhibidoras.
  s[test]=logit(X[train],(r[train]==0).astype(float),X[test])
  sub=train[(r[train]>=0)&(r[train]<9)]
  t[test]=logit(X[sub],(r[sub]==0).astype(float),X[test])
  print('test',j,'n',len(test),flush=True)
 p['reserva']=s;p['inhibidor']=t
 p[['aidx','reserva','inhibidor','SST','PVALB','VIP','GAD','LHX6','SLC17A7','deep']].to_parquet(DATA/'separado.parquet',index=False)
 evaluate_reserved(p)
def evaluate_reserved(p):
 rng=np.random.default_rng(9988)
 rows=[];sec=[];det=[];qc=[]
 for name,group in [('ambas',p.aok&p.rok),('sin_ATAC',~p.aok&p.rok),('sin_ARN',p.aok&~p.rok),('ninguna',p.libre)]:
  anchor=p.refR if name in ['sin_ATAC','ambas'] else p.refA
  for rule,high in [('lector_A',p.altaA&(p.cA==0)),('lector_B',p.reserva>=.5),('combinacion',p.altaA&(p.cA==0)&(p.reserva>=.5)),('ambos90',p.altaA&(p.cA==0)&(p.reserva>=.9)),('ambos90_filtro',p.altaA&(p.cA==0)&(p.reserva>=.9)&(p.db<.1)&(p.mito<.01)&p.n.between(2000,60000))]:
   st=p[group&high];known=anchor[group&high];known=known[known>=0]
   nz=len(known);correct=(known==0).sum()
   ci=stats.binomtest(correct,nz).proportion_ci(method='wilson') if nz else [np.nan,np.nan]
   # Intervalo al remuestrear personas completas.
   tab=pd.DataFrame({'id':p.id[group],'pred':high[group]&(anchor[group]>=0),'hit':high[group]&(anchor[group]==0)}).groupby('id').sum()
   boots=rng.integers(len(tab),size=(4999,len(tab)))
   d=tab.pred.to_numpy()[boots].sum(axis=1);num=tab.hit.to_numpy()[boots].sum(axis=1)
   iv=np.quantile(num[d>0]/d[d>0],[.025,.975]) if d.max() else [np.nan,np.nan]
   refs=((anchor==0)&group).sum()
   rows.append([name,rule,len(st),st.id.nunique(),nz,correct,correct/nz if nz else np.nan,*ci,*iv,refs,correct/refs if refs else np.nan,st.n.median(),st.peakReal.median()])
  q=p[group&p.altaA&(p.cA<9)].copy()
  q['log_depth']=np.log(q.peakReal)
  # Comparación dentro del donante con los otros perfiles clasificados como inhibidores.
  for col in ['SST','GAD','PVALB','VIP','LHX6','SLC17A7','reserva']:
   if col=='reserva':q['score']=q[col]
   else:q['score']=q[col]/q.peakReal*10000
   r0=q[q.cA==0].groupby('id').score.agg(['mean','size']);r1=q[q.cA!=0].groupby('id').score.agg(['mean','size'])
   tab=r0.join(r1,suffixes=('','_r')).dropna()
   tab=tab[(tab['size']>=3)&(tab.size_r>=10)]
   if len(tab)<3:continue
   diff=tab['mean']-tab.mean_r
   boot=np.quantile(rng.choice(diff,(5999,len(diff))).mean(axis=1),[.025,.975])
   sec.append([name,col,len(diff),tab['size'].sum(),tab.size_r.sum(),tab['mean'].mean(),tab.mean_r.mean(),diff.mean(),*boot,(diff>0).sum(),stats.wilcoxon(diff).pvalue])
   if col=='SST':
    for k,j in tab.iterrows():det.append([name,k,j['size'],j.size_r,j['mean'],j.mean_r])
  q0=p[group]
  for high,lo in [('a',q0.altaA&(q0.cA==0)),('ab',q0.altaA&(q0.cA==0)&(q0.reserva>=.9))]:
   sub=q0[lo]
   qc.append([name,high,len(sub),sub.id.nunique(),sub.SST.gt(0).mean(),sub.GAD.gt(0).mean(),sub.SLC17A7.gt(0).mean(),sub.n.median(),sub.db.median(),sub.mito.median()])
 z=pd.DataFrame(rows,columns=['grupo','regla','n','dn','con_ref','aciertos','vpp','wilson_li','wilson_ls','boot_li','boot_ls','ref_positiva','sens','umi','picos'])
 save(z,'segunda_lectura')
 c=pd.DataFrame(sec,columns=['grupo','locus','n','candidatos','comparador','valor1','valor0','dif','li','ls','mas','p']);c['q']=bh(c.p);save(c,'reservas_marcadores')
 save(pd.DataFrame(det,columns=['grupo','id','n1','n0','valor1','valor0']),'reservas_SST')
 save(pd.DataFrame(qc,columns=['grupo','regla','n','dn','SST','GAD','SLC17A7','umi','db','mito']),'reservas_calidad')
 print(z[z.grupo.isin(['sin_ATAC','ninguna'])].round(4).to_string(index=False))
 print(c[c.locus=='SST'].round(4).to_string(index=False))
if __name__=='__main__':main()
