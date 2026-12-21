from r6_pan_local import *
from scipy.stats import spearmanr,pearsonr
from r6_geo import component,unit
def split_templates(t):
 p=pd.Index(sorted(t.senal.unique()))
 b=[];c=specs(t)
 for i in [0,1,9]:
  M=np.zeros((len(t),len(p)))
  for k,o in t.iterrows():
   M[k,p.get_loc(o.senal)]=LEX[o.clase].get(i,0)*np.sign(o.z_geo)
  b.append(np.column_stack([M[j].mean(0) for j in c.values()]))
 return p,np.stack(b),list(c)
def halves(z,t,a,b,tech,ids,draws=500):
 p,w,s=split_templates(t)
 rng=np.random.default_rng(3583809)
 out=[]
 for label in [a,b]:
  tot=np.stack([z[k][label,tech][0].loc[ids,'suma_X']for k in CLA.values()]).astype(np.int64)
  m=np.stack([z[k][label,tech][3].loc[ids,p]for k in CLA.values()]).astype(np.int64)
  ignored=tot-m.sum(2);assert ignored.min()>0
  def measure(r,den):
   v=np.log2((r+.5)*1.e6/den[...,None])
   return (v@w).sum(axis=-3)
  orig=measure(m,tot)
  y=[]
  for j in range(0,draws,25):
   i=rng.binomial(m,.5,size=(25,)+m.shape);rest=rng.binomial(ignored,.5,size=(25,)+ignored.shape);d=i.sum(-1)+rest
   y.append(np.stack([measure(i,d),measure(m-i,tot-d)],axis=1))
  out.append((orig,np.concatenate(y,axis=0)))
 return s,out
def reliability(a,b,tech,dd,t,z):
 d,e=dual(dd[1,a,tech],dd[1,b,tech])
 ids=d.index
 labels,out=halves(z,t,a,b,tech,ids)
 ans=[]
 for what,q,factor,sg in [('promedio',d,2,1),('diferencia',e,1,-1)]:
  v=(out[0][0]+sg*out[1][0])/factor
  s=(out[0][1]+sg*out[1][1])/factor
  assert np.allclose(v,q[labels].values,atol=1.e-5)
  cc=(['edad','mujer'] if sg==1 else [])+DP
  for model in ['sin','ajustada']:
   H,df=component(join0(q),cc if model!='sin' else [])
   h0=H@v
   h=H@s
   for j,key in enumerate(labels):
    u=h[:,0,:,j];w=h[:,1,:,j]
    br=np.sum(u*w,axis=1)/np.linalg.norm(u,axis=1)/np.linalg.norm(w,axis=1)
    # Varianza de error que la división binomial atribuiría a la medida completa.
    prop=((u-w)**2).sum(1)/4/np.sum(h0[:,j]**2)
    ans.append(dict(par=a+'-'+b,tecnica=tech,estimacion=what,ajuste=model,panel=key,n=len(q),B=len(s),r=np.median(br),li=np.quantile(br,.025),ls=np.quantile(br,.975),obtenida=1.-prop.mean(),error=prop.mean(),error_li=np.quantile(prop,.025),error_ls=np.quantile(prop,.975)))
 return ans
def same(dd,t):
 d,e=dual(dd[1,'MTG',V3],dd[1,'DFC',V3])
 h,f=dual(dd[1,'MTG',MULTI],dd[1,'DFC',MULTI])
 rows=[]
 for lab,x,y in [('MTG',dd[1,'MTG',V3],dd[1,'MTG',MULTI]),('DFC',dd[1,'DFC',V3],dd[1,'DFC',MULTI]),('promedio',d,h),('diferencia',e,f)]:
  ids=x.index.intersection(y.index)
  for key in specs(t):
   u=x.loc[ids,key];v=y.loc[ids,key]
   g=pearsonr(u,v);r=spearmanr(u,v)
   li,ls=g.confidence_interval()
   o=dict(medida=lab,panel=key,n=len(ids),r=g.statistic,p=g.pvalue,li=li,ls=ls,rho=r.statistic,p_rangos=r.pvalue,sd1=u.std(),sd2=v.std())
   rows.append(o)
 return rows
def check(dd,t):
 a=[]
 for a1,a2,te in PAIR:
  d,e=dual(dd[1,a1,te],dd[1,a2,te])
  for name,q in [('promedio',d),('diferencia',e)]:
   cc=(['edad','mujer']if name=='promedio'else[])+DP
   for target in ['AT8_n','neuronas','am_r','balance','rinlocal','ln']:
    x=join0(q).dropna(subset=['area_ln',target]+cc)
    if len(x)<len(cc)+10 or x[target].std()<1e-10:continue
    try:info=regress(x,'area_ln',target,cc)
    except AssertionError:continue
    a.append(dict(par=a1+'-'+a2,tecnica=te,subtipo=0,tipo=name,respuesta=target,**info))
 return a
def main():
 ds,t,z=coredata();s=[];v=same(ds,t);f=check(ds,t)
 save(v,'r6_pan_metodos');save(f,'r6_pan_control_at8')
 print(report(pd.DataFrame(v).query("panel=='todos'"),'medida n r li ls p rho sd1 sd2',4),flush=True)
 for a,b,tech in PAIR:
  s+=reliability(a,b,tech,ds,t,z);print(a,b,tech,len(s),flush=True)
 save(s,'r6_pan_mitades')
 print(report(pd.DataFrame(s).query("panel=='todos' and ajuste=='ajustada'"),'par tecnica estimacion n r li ls error',5),flush=True)
if __name__=='__main__':main()
