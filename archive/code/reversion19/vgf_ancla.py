from vgf_jensen import *
def anchor(a,b,j,arith=False):
 # x = max T/R per case, y = max R/T per comparator. Scale free.
 x=a.max(axis=1);y=-b.min(axis=1)
 if not arith:
  mx=x.mean(0)
  r=y-y[:,[j]]
  my=y[:,j].mean()+np.log2(np.exp2(r).mean(0))
  sj=y[:,[j]]-y[:,j].mean()+(np.exp2(r)/np.exp2(r).mean(0)-1)/np.log(2)
  si=x-mx
 else:
  mx=np.log2(np.exp2(x).mean(0))
  inv_anc=np.exp2(-y[:,j])
  z=np.exp2(y-2*y[:,[j]])
  my=np.log2(z.mean(0))-2*np.log2(inv_anc.mean())
  si=(np.exp2(x-mx)-1)/np.log(2)
  sj=((z/z.mean(0)-1)-2*(inv_anc[:,None]/inv_anc.mean()-1))/np.log(2)
 sx=si.var(0,ddof=1)/len(a);sy=sj.var(0,ddof=1)/len(b)
 df=(sx+sy)**2/(sx**2/(len(a)-1)+sy**2/(len(b)-1))
 se=np.sqrt(sx+sy)
 p=stats.t.cdf((mx+my)/se,df)
 L=mx+my-stats.t.ppf(.975,df)*se
 U=mx+my+stats.t.ppf(.975,df)*se
 return mx+my,se,p,L,U
def prove(a,b,panel):
 g,h=actual(a,b,np.eye(a.shape[2]))
 out=[]
 for scale,vert in [('geometrica',g),('aritmetica',h)]:
  for j,key in enumerate(panel):
   t,se,p,L,U=anchor(a,b,j,scale=='aritmetica')
   assert np.all(t>=vert-1e-8) and np.isclose(t[j],vert[j])
   out.append(dict(media=scale,ancla=key,referencia=panel[t.argmax()],maximo=p100(vert.max()),cota=p100(t.max()),
    certificado=int(t.max()-vert.max()<1e-10),error=p100(t.max())-p100(vert.max()),
    margen_otra=p100(np.delete(t,j).max()-vert[j]),de_vertice=p100(vert[j]),p_vertice=2*min(p[j],1.-p[j]),
    li_vertice=p100(L[j]),ls_vertice=p100(U[j]),p_limite=min(1.,2*p.max()),ls_limite=p100(U.max())))
 return pd.DataFrame(out)
def artificial():
 gen=np.random.default_rng(2026122014)
 for i in range(30):
  n=5
  a=gen.normal(size=(11,2,n))
  b=gen.normal(size=(15,2,n))
  W=gen.dirichlet(np.full(n,.4),size=2000)
  G,H=actual(a,b,W)
  for j in range(n):
   for ar,z in [(False,G),(True,H)]:
    t=anchor(a,b,j,ar)[0]
    assert z.max()<=t.max()+1e-9
def main():
 artificial()
 out=[]
 for src,d,u,v,h in sources_npt():
  if src=='2022':continue
  for name,g,p,w,med in indep_samples(src,d,u,v):
   for target in ['VGF','NPTXR','TOLLIP']:
    for panel,r in PANELS.items():
     if not set(r)<=set(p.columns) or med[r].isna().any():continue
     a,b=prep(g,p,w,med,target,r)
     if min(len(a),len(b))<9:continue
     tag=dict(fuente=src,contraste=name,senal=target,panel=panel,n_1=len(a),n_0=len(b))
     out.append(prove(a,b,r).assign(**tag))
 t=pd.concat(out,ignore_index=True)
 t['holm']=holm(t.p_limite)
 save(t,'vgf_ancla')
 q=t[t.senal.eq('VGF')&t.panel.isin(['graninas','amplio'])].copy()
 q=q.loc[q.groupby(['contraste','panel','media']).cota.idxmin()]
 save(q,'vgf_ancla_mejor')
 print(report(q[q.panel.eq('graninas')|q.contraste.eq('AD_MCI')],'contraste panel media ancla maximo cota margen_otra p_limite ls_limite holm certificado',5))
if __name__=='__main__':main()
