from vgf_ancla import *
from otra_placa import MEASURE
from vgf_espacio import take
def shelf(rx,ry,a,b,u):
 # patient x reference x protein
 vals=np.maximum(a[:,None,:]-rx[:,:,None],b[:,None,:]-ry[:,:,None])
 valb=np.maximum(rx[:,:,None]-a[:,None,:],ry[:,:,None]-b[:,None,:])
 return vals[u],valb[~u]
def wide(X,Y,j,ar=False):
 if not ar:
  mx=np.nanmean(X,0)
  r=Y-Y[:,[j],:]
  t=np.exp2(r);mu=np.nanmean(t,0)
  my=np.nanmean(Y[:,j,:],0)[None,:]+np.log2(mu)
  si=X-mx;sj=Y[:,[j],:]+(t/mu-1)/np.log(2)
 else:
  mx=np.log2(np.nanmean(np.exp2(X),0))
  yj=Y[:,[j],:];inv=np.exp2(-yj)
  z=np.exp2(Y-2*yj)
  mn=np.nanmean(inv,0);mz=np.nanmean(z,0)
  my=np.log2(mz)-2*np.log2(mn)
  si=(np.exp2(X-mx)-1)/np.log(2)
  sj=((z/mz-1)-2*(inv/mn-1))/np.log(2)
 nx=np.isfinite(si).sum(0);ny=np.isfinite(sj).sum(0)
 sa=np.nanvar(si,axis=0,ddof=1)/nx;sb=np.nanvar(sj,axis=0,ddof=1)/ny
 df=(sa+sb)**2/(sa**2/(nx-1)+sb**2/(ny-1))
 t=mx+my
 prob=stdtr(df,t/np.sqrt(sa+sb))
 return t,prob
def build(t,a,b,g,limit):
 keep=((t.nm>=limit*(~g).sum())&(t.na>=limit*g.sum())).values
 f=t.loc[keep].copy()
 x=a[:,keep];y=b[:,keep]
 mp=x-y
 loc=[]
 for ix in [g,~g]:
  b0,se,p=take(mp[ix])
  loc.append(np.where(b0>0,p/2,1-p/2))
 local=np.maximum(*loc)
 rows=[];counts=[];m=len(f)
 for name in ['graninas','amplio','PRE','liberacion']:
  refs=PANELS[name]
  pos=np.array([(t.index[t.uniprot.eq(MEASURE[r])][0] if r in MEASURE else t.index[t.gen.eq(r)].item()) for r in refs])
  ia=~f.gen.isin(refs).to_numpy()
  M=ia.sum()
  rx=a[:,pos];ry=b[:,pos]
  assert np.isfinite(rx).all() and np.isfinite(ry).all() and f.uniprot.is_unique
  X,Y=shelf(rx,ry,x[:,ia],y[:,ia],g)
  vgf=np.flatnonzero(f[ia].gen.eq('VGF'))[0]
  for ar in [False,True]:
   ap=np.maximum(x[g],y[g]);bp=np.minimum(x[~g],y[~g])
   if ar:ap=np.exp2(ap);bp=np.exp2(bp)
   br,sr,pr=take(ap,bp)
   orig=np.where(br<0,pr/2,1-pr/2)
   for j,anchor0 in enumerate(refs):
    val,p=wide(X,Y,j,ar)
    assert np.isfinite(val).all() and np.isfinite(p).all()
    # Independent check on full rows for the selected protein.
    per=anchor(np.repeat(X[:,None,:,vgf],2,axis=1),np.repeat(-Y[:,None,:,vgf],2,axis=1),j,ar)
    assert np.max(abs(per[0]-val[:,vgf]))<1e-8 and np.max(abs(per[2]-p[:,vgf]))<1e-8
    for enforce in [False,True]:
     comp=np.maximum(p.max(0),local[ia])
     if enforce:comp=np.maximum(comp,orig[ia])
     pv=np.minimum(1,2*comp)
     tag=dict(cobertura=limit,panel=name,ancla=anchor0,escala='lineal' if ar else 'log',ambos=int(enforce),universo=m,validos=M)
     r=f.loc[ia].copy()
     r['cota']=p100(val.max(0));r['p_dos']=pv
     r['p_cota']=np.minimum(1,2*p.max(0));r['p_placas']=np.minimum(1,2*local[ia]);r['p_sin']=np.minimum(1,2*orig[ia])
     r['orden']=stats.rankdata(comp,method='min');r['bh']=bh(pv)
     r['bonf']=np.minimum(1,m*pv);r['por_ancla']=np.minimum(1,m*len(refs)*pv)
     # Bound simultaneous family over two coverages, scales & conditions, all four panels and reference choices.
     r['global']=np.minimum(1,m*(3+5+4+3)*8*pv)
     r=r.assign(**tag)
     v=r.iloc[vgf]
     assert v.gen=='VGF'
     counts.append(dict(**tag,con_bh=(r.bh<.05).sum(),con_bonf=(r.bonf<.05).sum(),con_ref=(r.por_ancla<.05).sum(),lider=r.loc[r.p_dos.idxmin(),'gen'],
               vgf_orden=v.orden,vgf_cota=v.cota,vgf_p=v.p_dos,vgf_bonf=v.bonf,vgf_aj=v.por_ancla,vgf_global=v['global']))
     rows.append(r)
 return pd.concat(rows,ignore_index=True),pd.DataFrame(counts)
def main():
 t,a,b,g=both_space(*inputs()[:4])
 results=[build(t,a,b,g,l) for l in [.8,1.]]
 u,v=[pd.concat(df,ignore_index=True) for df in zip(*results)]
 save(v,'vgf_universo')
 u.to_parquet(C/'vgf_universo.parquet',index=False)
 save(u[(u.orden.le(10)&u.p_dos.lt(1))|u.gen.isin(DEF_KEYS)],'vgf_indices')
 print(report(v[(v.panel=='graninas')&(v.cobertura==.8)],'ancla escala ambos universo con_bonf con_ref lider vgf_orden vgf_cota vgf_p vgf_bonf vgf_aj vgf_global',8))
 print(report(u.query("cobertura==.8 and escala=='log' and ambos==1 and panel=='graninas' and ancla=='SCG2' and orden<=6 and p_dos<1").sort_values('orden'),'gen orden cota p_cota p_placas p_sin p_dos bonf por_ancla global',7))
if __name__=='__main__':main()
