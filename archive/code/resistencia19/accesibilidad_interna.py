from accesibilidad import *
from identidad import raw,rare
def cells():
 pairs=pd.read_parquet(DATA/'pares_orden.parquet')
 p=pd.read_parquet(DATA/'pred_atac.parquet')
 d=pd.read_parquet(DATA/'atac_deep.parquet')
 r=pd.read_parquet(DATA/'rna_final.parquet')
 b=pd.read_parquet(DATA/'pred_rna.parquet')
 t=pairs[pairs.rok].reset_index(drop=True)
 i=t.aidx.to_numpy();j=t.rf.to_numpy()
 assert np.array_equal(d.id.to_numpy()[i],r.id.to_numpy()[j])
 assert (i<281382).all() and len(np.unique(i))==len(i)
 X,pos=get();gg=panel(pos)
 a=d.iloc[i].reset_index(drop=True)
 a['rna']=r.n.to_numpy()[j];a['rnaType']=b.clase_full.to_numpy()[j];a['rnaOK']=b.acepta_full.to_numpy()[j]
 a['rnaSup']=r.sup.to_numpy()[j];a['rnaSub']=r['sub'].to_numpy()[j]
 a['atacType']=p.identidad.to_numpy()[i];a['atacOK']=p.acepta.to_numpy()[i]
 a['score']=p.prob.to_numpy()[i]
 rn=raw()
 for k in ['SST','VIP','PVALB','GAD1','GAD2']:
  a[k]=rn[k].to_numpy(dtype=float)[j]
  a[k+'_a']=np.asarray(X[:,gg[k]].sum(axis=1)).ravel()[i].astype(float)
  a[k+'_det']=rare(a.rna.to_numpy(),a[k].to_numpy(),4000)
  if k+'_TSS' in gg:a[k+'_tss']=np.asarray(X[:,gg[k+'_TSS']].sum(axis=1)).ravel()[i].astype(float)
 a.to_parquet(DATA/'pareadas_marca.parquet',index=False)
 return a
def fit(t,atac,rna,kind,ctr):
 # Diferencia en probabilidad. El efecto se estima con personas como unidades independientes.
 outcome=t[rna+'_det'].to_numpy() if kind=='4k' else (t[rna].to_numpy()>0).astype(float)
 x=(t[atac].to_numpy()>0).astype(float)
 ok=np.isfinite(outcome)
 u=t[ok].reset_index(drop=True);x=x[ok];y=outcome[ok]
 sizes=pd.DataFrame({'id':u.id,'x':x}).groupby('id').agg(nt=('x','size'),na1=('x','sum'))
 use=sizes[(sizes.nt>=20)&(sizes.na1>=3)&(sizes.nt-sizes.na1>=3)].index
 ike=u.id.isin(use).to_numpy();u=u[ike].reset_index(drop=True);x=x[ike];y=y[ike]
 if len(use)<8:return None
 controls=np.c_[np.log1p(u.rna),np.log1p(u.leidos),np.log1p(u.frag),u.nuc]
 controls=np.nan_to_num(controls,nan=0.)
 z=stats.zscore(controls,axis=0,nan_policy='omit');z=np.nan_to_num(z)
 if ctr=='ninguno':z=z[:,:0]
 else:
  z=np.c_[z,z**2]
  if ctr in ['subtipo','subtipo_dentro']:
   if ctr=='subtipo':z=np.c_[z,pd.get_dummies(u.rnaSup,dtype=float)]
 block=u.id if ctr!='subtipo_dentro' else u.id.astype(str)+'_'+u.rnaSup.astype(str)
 M=pd.DataFrame(np.c_[x,y,z]);M=M-M.groupby(block).transform('mean')
 g,ix,n=np.unique(u.id,return_inverse=True,return_counts=True)
 M=M.to_numpy()/np.sqrt(n[ix,None])
 assert np.isfinite(M).all()
 a=M[:,:2];b=M[:,2:]
 fit=a-b@(np.linalg.pinv(b)@a)
 xx,yy=fit.T
 if np.linalg.norm(xx)<1e-8 or np.linalg.norm(yy)<1e-8:return None
 cov=xx@yy;var=xx@xx
 beta=cov/var;r=cov/np.sqrt(var*(yy@yy))
 # Concentración de la asociación y sensibilidad de omitir personas, sin reestimar los ajustes comunes.
 cov_i=np.bincount(ix,weights=xx*yy);var_i=np.bincount(ix,weights=xx**2)
 rng=np.random.default_rng(6254)
 perms=rng.choice([-1.,1.],size=(19999,len(g)))@cov_i
 p=(1+(abs(perms)>=abs(cov)-1.e-12).sum())/20000
 mat=rng.multinomial(len(g),[1/len(g)]*len(g),9999)
 b0=(mat@cov_i)/(mat@var_i)
 lo,hi=np.quantile(b0,[.025,.975])
 raw=np.mean([y[(ix==j)&(x>0)].mean()-y[(ix==j)&(x==0)].mean() for j in range(len(g))])
 leave=(cov-cov_i)/(var-var_i)
 return [len(g),len(u),x.sum(),int((y>0).sum()),raw,beta,lo,hi,r,p,(cov_i>0).sum(),leave.min(),leave.max()]
def main():
 a=cells() if 'nuevo' in sys.argv else pd.read_parquet(DATA/'pareadas_marca.parquet')
 rows=[]
 for t,marker in [('Sst','SST'),('Vip','VIP'),('Pvalb','PVALB')]:
  target=CLASSES.index(t)
  v1=(a.atacType==target)&a.atacOK
  v2=(a.rnaType==target)&a.rnaOK
  for source,ix in [('ATAC',v1),('ARN',v2),('acuerdo',v1&v2),('atlas',a.rnaSub==t)]:
   w=a[ix]
   print(t,source,len(w),flush=True)
   for ch,gd in [('mismo',marker+'_a'),('tss',marker+'_tss'),('GAD1',marker+'_a'),('GAD2',marker+'_a')]:
    rna=marker if ch in ['mismo','tss'] else ch
    for side in ['4k','bruto']:
     for control in ['ninguno','calidad','subtipo','subtipo_dentro']:
      ans=fit(w,gd,rna,side,control)
      if ans is not None:rows.append([t,source,ch,gd,rna,side,control,*ans])
 df=pd.DataFrame(rows,columns=['tipo','fuente','lectura','sitio','arn','prof','ajuste','n','nuc','abiertos','detectados','cruda','dif','inf','sup','r','p','positivos','min_sin','max_sin'])
 df['q']=bh(df.p)
 save(df,'abierto_interna')
 print(df.query("tipo=='Sst' and fuente=='ATAC' and prof=='4k'")[['lectura','ajuste','n','nuc','abiertos','detectados','dif','inf','sup','p','q','positivos']].round(5).to_string(index=False))
if __name__=='__main__':main()
