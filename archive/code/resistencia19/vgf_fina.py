from diez_resumen import *
def joint(n,a,b):
 q=rare(n,a,4000);p=rare(n,b,4000)
 j=q+p-rare(n,a+b,4000)
 assert j.min()>-1.e-6 and np.max(j-np.minimum(q,p))<1.e-6
 return q,p,np.maximum(0,j)
def donor_stat(v,w,j,ix,dn,n):
 # Contraste estandarizado de coaparición. El denominador usa solo grupos con variación en VGF.
 counts=np.bincount(ix);m=np.bincount(ix,weights=v)/counts
 a=m[ix];valid=(counts[ix]>=2)&(a>1e-8)&(a<1-1.e-8)
 denom=a*(1-a)
 score=(j-a*w)
 D=np.bincount(dn,weights=denom*valid,minlength=n)
 N=np.bincount(dn,weights=score*valid,minlength=n)
 used=np.bincount(dn,weights=valid,minlength=n)
 return N/np.maximum(D,1.e-9),D,used
def summaries(t,g,out,name):
 rng=np.random.default_rng(11639)
 dn_names,dn,count=np.unique(t.id,return_inverse=True,return_counts=True)
 depth=np.digitize(t.n,[6000,10000,16000,25000,40000])
 fine=np.digitize(t.mt,[.0001,.001,.005])
 layers={'donante':dn,'subtipo':pd.factorize(pd.MultiIndex.from_arrays([dn,t.subtipo]))[0],
 'tecnico':pd.factorize(pd.MultiIndex.from_arrays([dn,t.subtipo,depth,t.lib]))[0],
 'estricto':pd.factorize(pd.MultiIndex.from_arrays([dn,t.subtipo,depth,t.lib,fine]))[0]}
 sz=len(count)
 for key in ['VGF','NPY','GAD1','GAD2','SYP','SNAP25','SCG2','CHGA','NPTX2','FGF1','CORT']:
  a,b,j=joint(t.n.to_numpy(),g[key].to_numpy(),g.SST.to_numpy())
  freq=np.bincount(dn,weights=a)
  for lab,ix in layers.items():
   val,d,used=donor_stat(a,b,j,ix,dn,sz)
   good=(count>=20)&(freq>=3)&(count-freq>=3)&(d>=1.5)
   v=val[good];k=len(v)
   if k<6:continue
   zz=np.quantile(rng.choice(v,size=(9999,k),replace=True).mean(axis=1),[.025,.975])
   p=(1+(abs(rng.choice([-1.,1.],size=(19999,k))@v)>=abs(v.sum())-1.e-10).sum())/2.e4
   out.append([name,key,lab,k,int(count[good].sum()),int(used[good].sum()),v.mean(),*zz,np.median(v),int((v>0).sum()),p])
def main():
 t=pd.read_parquet(DATA/'diez_sst.parquet')
 v=pd.read_parquet(DATA/'vgf_rna.parquet')
 assert t.SST.equals(v.SST)
 v['GAD2']=t.GAD2
 ok=(t.n>=4000)&t.method.eq(t.region.map(primary).map(METH));out=[]
 for r,d in t[ok].groupby('region'):
  summaries(d,v.loc[d.index],out,r)
  print(r,len(d),flush=True)
 f=pd.DataFrame(out,columns=['region','gen','control','n','nuc','usados','dif','li','ls','mediana','positivos','p'])
 f['q']=bh(f.p);save(f,'vgf_rarefaccion')
 print(f[(f.gen=='VGF')&f.control.eq('tecnico')].round(5).to_string(index=False),flush=True)
if __name__=='__main__':main()
