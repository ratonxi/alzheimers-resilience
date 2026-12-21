from boston_concordancia import *
from sea_long import meta_l,score_long
from itertools import permutations
def stacks(center,region0='ITG'):
 blocks=[data(s,center,reg=region0) for s in MATCH]
 ids=blocks[0][0].index
 for d,x in blocks:ids=ids.intersection(d.index)
 keep=['edad','mujer','placas','prof','ln','n','braak','rin','pmi','lesion']
 tech=['balance','gex_cel'] if center=='S' else ['endo','reads_in']
 fields=['tau_bio','siembra'] if center=='B' else []
 d=blocks[0][0].loc[ids,keep+tech+fields].copy()
 for v in ['edad','mujer','placas','braak','lesion']:
  assert all(np.allclose(d[v],j.loc[ids,v],equal_nan=True) for j,x in blocks)
 for col in ['prof','ln']+tech:
  d[col]=np.column_stack([j.loc[ids,col] for j,x in blocks]).mean(1)
 d=d.rename(columns=dict(zip(tech,['fraccion','lecturas'])))
 n=np.column_stack([j.loc[ids,'n'].to_numpy() for j,x in blocks])
 d['n']=n.sum(axis=1)
 for i,key in enumerate(MATCH):d['n_'+key]=n[:,i]
 l=list(MATCH).index('L23-IT')
 d['f8']=n[:,l]/d.n
 d['f4']=n[:,l]/n[:,4:].sum(axis=1)
 d['ln8']=np.log(n[:,l])-np.mean(np.log(np.delete(n,l,axis=1)),axis=1)
 d['ln4']=np.log(n[:,l])-np.mean(np.log(n[:,5:]),axis=1)
 d['IE']=np.log(n[:,:4].sum(axis=1)/n[:,4:].sum(axis=1))
 X=pd.Index(blocks[0][1].columns)
 for u,v in blocks:X=X.intersection(v.columns)
 counts=np.stack([m.loc[ids,X].to_numpy(dtype=float) for u,m in blocks],axis=1)
 reads=np.stack([u.loc[ids,'suma_X'] for u,m in blocks],axis=1)
 # independent molecular cross-check of the two-linked tables, without releasing rows
 Y=['RPS4Y1','DDX3Y','KDM5D','UTY','EIF1AY']
 y=counts[:,:,X.get_indexer(Y)].sum((1,2))/reads.sum(1)
 x=counts[:,:,X.get_loc('XIST')].sum(1)/reads.sum(1)
 assert min(X.get_indexer(Y))>=0
 d['sex_score']=np.log2(1.e6*x+.5)-np.log2(1.e6*y+.5)
 Z=np.log2(.5+counts/reads[:,:,None]*1.e6)
 me=pd.DataFrame(np.median(counts,axis=0),index=list(MATCH),columns=X)
 # Class-standardized depth mean. Independent scores for alternate chromosomes.
 meta=meta_l().reindex(X).copy()
 meta['len2']=np.log2(meta.length)
 meta['par']=pd.to_numeric(meta.chrom.str.extract(r'^chr(\d+)$',expand=False),errors='coerce')%2
 meta['exp']=Z.mean(axis=(0,1))
 ok=meta.len2.notna()&(me.min()>=5)
 xp=pd.DataFrame(Z.mean(axis=1),columns=X,index=ids)
 d['long']=score_long(xp,meta,ok)
 for p in (0,1):d['long'+str(p)]=score_long(xp,meta,ok&(meta.par==p))
 # Use the same genes within each variance check
 d['PC1']=np.linalg.svd(st(xp.loc[:,ok].values),full_matrices=False)[0][:,0]
 if d.PC1.corr(d.long)<0:d['PC1']=-d.PC1
 return d,X,counts,Z,me
def checks(S,center):
 d,X,m,Z,me=S
 se=d.sex_score
 best=np.min([(d.mujer!=(se>q)).sum() for q in se])
 checks=[dict(centro=center,n=len(d),AUC=stats.mannwhitneyu(se[d.mujer==1],se[d.mujer==0]).statistic/((d.mujer==1).sum()*(d.mujer==0).sum()),discordantes_umbral_optimo=best)]
 out=[]
 for x in ['lesion','braak']+(['siembra','tau_bio'] if center=='B' else []):
  for key in ['edad','mujer','placas','prof','ln','rin','pmi','fraccion','lecturas','long','PC1','f8','f4','ln8','ln4','IE']:
   for tag,cc in [('simple',[]),('demo',['edad','mujer']),('amiloide',C0[:-1]),('base',C0)]:
    if key in cc:continue
    a=estimates(d,x,key,cc)
    if a:out.append(dict(centro=center,lesion=x,rasgo=key,ajuste=tag,**a))
 return checks,out
def components0(S,g,cv,ex,subset,pc=False):
 d,X,m,Z,me=S
 d=d.copy()
 d['predictor']=d[ex]
 ix=d.dropna(subset=cv+['predictor']).index
 if subset:ix=ix.intersection(d.dropna(subset=['lesion']+C0).index)
 w=d.loc[ix]
 H=residual(w,cv)
 z=Z[d.index.get_indexer(ix)][:,:,X.get_indexer(g)]
 av=z.mean(axis=1,keepdims=True)
 if pc:
  zz=st(av[:,0,:]);m0=np.linalg.svd(H@zz,full_matrices=False)[0][:,0]
  H=H-np.outer(m0,m0)
 a=H@w.predictor.to_numpy()
 return H,a,av,z-av
def process(H,Z):
 n,m,k=Z.shape
 v=H@Z.reshape(n,-1)
 mu=np.linalg.norm(v,axis=0)
 assert min(mu)>1.e-10
 q=(v/mu).reshape(n,m,k)
 qc=q-q.mean(axis=2,keepdims=True)
 return q,qc.reshape(n,-1)
def leave(H,a,q,v):
 n=len(a)
 E=q.reshape(n,-1)
 r=a@E;sc=np.asarray(v).reshape(-1);sc=normed(sc)
 vals=[]
 for i,h in enumerate(H.diagonal()):
  # From full residuals and partial drop-one identity, recenter the donor-deleted profiles across genes.
  new=(r-a[i]*E[i]/h)/np.sqrt(1.-E[i]**2/h)
  z=new.reshape(q.shape[1:])
  z-=z.mean(axis=1,keepdims=True)
  vals.append(normed(z.ravel())@sc)
 return min(vals),max(vals),int(np.sum(np.asarray(vals)>0))
def testgram(A,V,seed,B=9999,mode='permuta'):
 H,a,Z=A
 z=Z@normed(V)
 G=Z@Z.T
 def score(c):return c@z/np.sqrt(((c@G)*c).sum(axis=1))
 r=score(a[None,:])[0]
 rng=np.random.default_rng(seed);st=[]
 for k in range(0,B,2500):
  n=min(B-k,2500)
  if mode=='permuta':W=rng.permuted(np.broadcast_to(a,(n,len(a))),axis=1)
  elif mode=='signos':W=rng.choice([-1.,1.],size=(n,len(a)))*a
  else:raise KeyError
  pp=score(W@H)
  if k==0:assert abs(pp[0]-normed((W[0]@H)@Z)@normed(V))<1.e-10
  st.extend(pp)
 ar=np.asarray(st)
 return dict(p=(1+(abs(ar)>=abs(r)-1.e-11).sum())/(1+B),r=r,q05=np.quantile(ar,.05),q95=np.quantile(ar,.95))
def classmap(A,B,model):
 a=A.reshape(8,-1);b=B.reshape(8,-1)
 C=a@b.T
 norm=np.linalg.norm(a)*np.linalg.norm(b)
 assert np.allclose(np.trace(C)/norm,normed(A)@normed(B))
 perms=np.array(list(permutations(range(8))))
 rr=C[np.arange(8),perms].sum(axis=1)/norm
 raw=[]
 for j,s in enumerate(MATCH):
  use=np.arange(8)!=j
  other=normed(a[use].ravel())@normed(b[use].ravel())
  for i,t in enumerate(MATCH):raw.append(dict(modelo=model,clase_S=s,clase_B=t,r=C[j,i]/(np.linalg.norm(a[j])*np.linalg.norm(b[i])),r_omitir=other if i==j else np.nan))
 return dict(etiquetas_n=len(rr),etiquetas_p=(rr>=rr[0]-1.e-10).mean(),etiquetas_bilateral=(abs(rr)>=abs(rr[0])-1.e-10).mean(),r_max=rr.max(),r_min=rr.min()),raw
def run():
 S=stacks('S');B0=stacks('B')
 checks0=[];extra=[];details=[];clmap=[];per_row=[]
 for name,s in [('S',S),('B',B0)]:
  c,t=checks(s,name);checks0+=c;extra+=t
 save(checks0,'boston_control_sexo');save(extra,'boston_covariables')
 print(checks0,flush=True)
 def covered(s):
  d,X,c,Z,me=s
  use=d.lesion.notna()&d.placas.notna()
  return X[np.median(c[use],axis=0).min(axis=0)>=5]
 pool=covered(S).intersection(covered(B0))
 print('comunes',len(pool),flush=True)
 parity=pd.to_numeric(meta_l().reindex(pool).chrom.str.extract(r'^chr(\d+)$',expand=False),errors='coerce')%2
 variants=[('simple',[]),('demo',C0[:2]),('amiloide',C0[:-1]),('base',C0),('tecnico',C0+['fraccion','lecturas']),('longitud',C0+['long']),('ambos',C0+['long','fraccion','lecturas']),('long0',C0+['long0']),('long1',C0+['long1']),('pc1',C0)]
 study=[(tag,cc,'lesion','lesion',True) for tag,cc in variants]
 study+=[(tag,cc,'lesion',ex,False) for tag,cc in [('base',C0),('amiloide',C0[:-1]),('tecnico',C0+['fraccion','lecturas']),('longitud',C0+['long'])] for ex in ['tau_bio','siembra','braak']]
 study+=[(tag,cc,'braak','braak',False) for tag,cc in variants if tag in ['base','amiloide','demo','longitud']]
 for pos,(tag,cc,s,b,subset) in enumerate(study):
  g=pool[parity.eq(1-int(tag[-1])).to_numpy()] if tag in ['long0','long1'] else pool
  Q=components0(S,g,cc,s,subset,tag=='pc1')
  W=components0(B0,g,cc,b,subset,tag=='pc1')
  base=tag=='base' and subset
  for i,typ in [(2,'media'),(3,'diferencias')]:
   H,a=Q[:2];J,ab=W[:2]
   X,K=process(H,Q[i]);Y,L=process(J,W[i])
   vs=a@K;vb=ab@L
   r=normed(vs)@normed(vb)
   row=dict(modelo=tag,medida=typ,xS=s,xB=b,nS=len(a),nB=len(ab),m=len(g),r=r,ajuste=','.join(cc) or 'sin',rho=stats.spearmanr(vs,vb).statistic)
   if base:
    for dest,D in [('S',leave(H,a,X,vb)),('B',leave(J,ab,Y,vs))]:row|={dest+id0:v for v,id0 in zip(D,['min','max','positivos'])}
   if i==3 and subset:
    add,cl=classmap(vs,vb,tag)
    clmap+=cl;row|=add
   for mode in ['permuta','signos']:
    seed=7769002+pos
    nperm=49999 if base else 9999
    rs=testgram((H,a,K),vb,seed,nperm,mode)
    rb=testgram((J,ab,L),vs,seed,nperm,mode)
    assert np.allclose([rs['r'],rb['r']],r)
    details.append(row|dict(metodo=mode,semilla=seed,nperm=nperm,pS=rs['p'],pB=rb['p'],p=max(rs['p'],rb['p']),q05S=rs['q05'],q05B=rb['q05'],q95S=rs['q95'],q95B=rb['q95']))
  print(pos,tag,s,b,round(details[-3]['r'],3),round(details[-1]['r'],3),flush=True)
 out=pd.DataFrame(details);out['holm']=holm(out.p);out['q']=bh(out.p)
 save(out,'boston_coincidencia');save(clmap,'boston_clase_mapa')
 print(report(out.query('metodo=="permuta" and xB=="lesion"'),'modelo medida nS nB m r rho pS pB p holm etiquetas_p'))
if __name__=='__main__':run()
