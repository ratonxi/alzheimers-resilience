from gvd_paneles import *
from gvd_cotas import one
def shuffleweights(t,w,m,cn,seed=98642,B=19999):
 # Only a specificity check, conditional on observed proteomes. Not a permutation of donors.
 a,b,c,d=ind(m)
 g=t.columns.intersection(w.index)
 score=t[g].to_numpy(dtype=float)
 strata=cn.loc[g].astype(str)
 blocks=list(strata.reset_index(drop=True).groupby(strata.to_numpy()).indices.values())
 wv=st(w.loc[g].values)/(len(g)-1)
 A1=score[a];B1=score[b];A2=score[c];B2=score[d]
 xx=np.r_[A1,B1,A2,B2]
 M=np.r_[np.ones(5)/10,-np.ones(6)/12,np.ones(6)/12,-np.ones(6)/12]
 z=xx@wv
 obs=z@M
 rng=np.random.default_rng(seed)
 def crosses(z):
  x=(z[:,:5,None]<z[:,None,5:11]).sum(axis=(1,2))
  y=(z[:,11:17,None]<z[:,None,17:23]).sum(axis=(1,2))
  return x+y
 ctr=crosses(z[None,:])[0]
 null=[];ns=[]
 for i in range(0,B,320):
  p=np.tile(wv,(min(320,B-i),1))
  for j in blocks:p[:,j]=rng.permuted(p[:,j],axis=1)
  y=p@xx.T
  null.extend(y@M);ns.extend(crosses(y))
 nv=np.array(null);nr=np.array(ns)
 return dict(genes=len(g),estratos=len(blocks),seed=seed,B=B,observado=obs,cruces=ctr,fraccion=(1+(nv<=obs).sum())/(1+B),fraccion_abs=(1+(abs(nv)>=abs(obs)).sum())/(1+B),cruces_extremos=int((nr>=ctr).sum()),p05=np.quantile(nv,.05),p95=np.quantile(nv,.95),sd=nv.std(ddof=1))
def influence():
 m,e=read_raw();sp=gr().SP.dropna();u=e.dropna(axis=1);g=u.columns.intersection(sp.index)
 x=u.loc[:,g].to_numpy();w=sp.loc[g].to_numpy()
 n=len(g);assert n==797
 # Omit each gene exactly without refitting 797 times.
 N=n-1
 s=w.sum()-w;sd=np.sqrt(((w*w).sum()-w*w-s*s/N)/(N-1))
 y=((x@w)[:,None]-x*w-(x.sum(axis=1)[:,None]-x)*s/N)/(sd*(N-1))
 for j in [0,64,567,796]:
  assert np.allclose(y[:,j],score(u[g.delete(j)],m,sp)[0])
 a,b,c,d=ind(m)
 Y=st(w)@x.T/(n-1)
 z=mass(*(y[i].T for i in [a,b,c,d]))
 pairs=(y[a,None,:]<y[None,b,:]).sum(axis=(0,1))+(y[c,None,:]<y[None,d,:]).sum(axis=(0,1))
 d1=x[a].mean(axis=0)-x[b].mean(axis=0);d2=x[c].mean(axis=0)-x[d].mean(axis=0)
 contribution=st(w)*((d1-d1.mean())+(d2-d2.mean()))/2/(n-1)
 cv=pd.DataFrame(z,index=g)
 cv['cruces']=pairs;cv['contribucion']=contribution;cv['peso']=w
 cv['b1']=d1;cv['b2']=d2;cv['orden']=abs(cv.contribucion).rank(ascending=False)
 save(cv.sort_values('orden').rename_axis('gen').reset_index(),'gvd_influencia')
 print('influencia',cv.cruces.value_counts().to_dict(),cv.b_max.max(),cv.p_max.max(),flush=True)
 rows=[]
 for cut in [1,3,5,10,20,50,100]:
  for key,arr in [('contribucion',contribution),('peso',st(w))]:
   idx=g[np.argsort(-abs(arr))[cut:]]
   _,res=score(u[idx],m,sp)
   rows.append(dict(orden=key,eliminados=cut,**res))
 save(rows,'gvd_recortes')
 ctl=m.type.eq('control')
 z0=pd.DataFrame({'a':u.loc[ctl,g].mean(),'aa':upan().ln_aa.reindex(g),'disp':u.loc[ctl,g].std(),'ab':u[g].mean()})
 out=[]
 for label,nm,bins in [('todos',[],1),('media_control',['a'],10),('media_global',['ab'],15),('media_y_dispersion',['a','disp'],6),('media_y_largo',['a','aa'],6)]:
  split=pd.Series('',index=g)
  for col in nm:split=split+'_'+pd.qcut(z0[col].rank(method='first'),bins,labels=False).fillna(-1).astype(int).astype(str)
  out.append(dict(perfil=label,**shuffleweights(u[g],sp,m,split)))
 save(out,'gvd_permutar_pesos')
 print(report(pd.DataFrame(out),'perfil observado B fraccion_abs cruces_extremos p05 p95'))
def influence2():
 z,g,idx=getsource();s=sigsets()
 parts=[]
 for name,w in (s|refs()).items():
  gs=z.columns.intersection(w.index)
  u=z[gs];w=w[gs]
  mid=u.mean();con=(mid-mid.mean())*(w-w.mean())
  sets={'ninguna':gs,'rbp':gs[~upan().rbp_plus.reindex(gs).eq(True)],'nuc_mem':gs[~upan().reindex(gs)[['mem','nuc']].eq(True).any(axis=1)]}
  for n in [1,3,5,10]:sets['sin'+str(n)]=con.abs().sort_values().index[:-n]
  for tag,k in sets.items():
   for how in (['base','p5','rangos'] if tag=='ninguna' else ['base']):
    w0=w[k]
    x=u[k]
    if how=='rangos':w0=w0.rank();x=x.rank(axis=1)
    if how=='p5':w0=w0.clip(*w0.quantile([.05,.95]))
    a,si=proj(x,w0)
    parts.append(dict(firma=name,omite=tag,metodo=how,**si,**scalar(a)))
 a=pd.DataFrame(parts);a['q']=bh(a.p);save(a,'hipo_robusto')
 print(report(a[a.firma.isin(['soma','L5'])&a.omite.isin(['ninguna','sin1','sin5','sin10'])],'firma omite metodo genes r positivos p'))
if __name__=='__main__':influence();influence2()
