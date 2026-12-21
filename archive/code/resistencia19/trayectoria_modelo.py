from trayectoria_proteica import *
from chicago_predecir import fit_small,trainz,folds
GRP=GR4+SY6+['VGF']
def gradient(X,y,C,blocks,ref,cases=4999):
 # La misma permutación de personas para todas las proteínas.
 H,_=proj(C)
 R=unorm(H@X)
 a=H@y
 W=np.r_[y[None,:],np.tile(a,(cases,1))]
 rng=np.random.default_rng(90716)
 for item in np.unique(blocks):
  j=np.flatnonzero(blocks==item)
  W[1:,j]=rng.permuted(W[1:,j],axis=1)
 sim=unorm(W@H,1)
 B=ref.beta_calculo.to_numpy()
 B0=unorm(stats.rankdata(B)-.5*(len(B)+1.))
 picked=((ref.q_pub_meta<.05)&ref.mismo_signo).to_numpy()
 pos=picked&(B>0);neg=picked&(B<0)
 output=[]
 for batch in range(0,cases+1,250):
  T=sim[batch:batch+250]@R
  x=unorm(stats.rankdata(T,axis=1)-.5*(len(B)+1.),1)@B0
  match=((T[:,picked]*B[picked])>0).mean(axis=1)
  med_pos=np.median(T[:,pos],axis=1);med_neg=np.median(T[:,neg],axis=1)
  output.append(np.c_[x,match,med_pos-med_neg,med_pos,med_neg])
  if batch==0:actual=T[0].copy()
 out=np.vstack(output)
 assert np.isclose(out[0,0],stats.spearmanr(actual,B).statistic)
 assert np.isclose(out[0,1]*picked.sum(),(actual[picked]*B[picked]>0).sum())
 tests=[]
 for i,s in enumerate(['spearman','acuerdo','dif_medianas','positivas','negativas']):
  z=out[:,i];mid=.5 if s=='acuerdo' else 0
  p=np.mean(abs(z-mid)>=abs(z[0]-mid)-1e-10)
  tests.append([s,len(y),len(B),picked.sum(),pos.sum(),neg.sum(),z[0],*np.quantile(z[1:],[.025,.5,.975]),p])
 return tests,actual
def testscore(f,X,weights):
 Y=f.cog.to_numpy();ix=np.arange(len(Y));bt=f.lote.to_numpy()
 A=f[['edad','mujer','educ','pmi','lesion']].to_numpy(float)
 B=pd.get_dummies(f.grupo,dtype=float).to_numpy()
 tested={};nvis=np.zeros(len(Y))
 weights0=np.column_stack(list(weights.values()))
 assert np.isfinite(weights0).all()
 rng=np.random.default_rng(6240)
 for tr,te in folds(bt,ix):
  nvis[te]+=1
  Z=trainz(X,tr)
  scores=Z@weights0
  for base,C in [('media',np.empty((len(Y),0))),('clinica',A),('grupo',B)]:
   for j,name in enumerate(list(weights)+['base']):
    U=C if name=='base' else np.column_stack([C,scores[:,j]])
    assert not set(tr)&set(te)
    pred=fit_small(U,Y,tr,te)
    tested.setdefault((base,name),np.zeros(len(ix)))[te]=pred
 assert (nvis==1).all()
 bs=np.column_stack([rng.choice(ix[bt==u],(4999,(bt==u).sum())) for u in np.unique(bt)])
 baseerr=np.sqrt(np.mean((Y-tested['media','base'])**2))
 out=[]
 M=conf(f)
 for (base,model),pred in tested.items():
  if model=='base':continue
  err=(Y-pred)**2;err0=(Y-tested[base,'base'])**2
  ref=np.sqrt(err0.mean());rm=np.sqrt(err.mean())
  imp=100*(1-np.sqrt(err[bs].mean(axis=1)/err0[bs].mean(axis=1)))
  fav=sum((err[bt==u]-err0[bt==u]).sum()<0 for u in np.unique(bt))
  # Asociación en la dirección externa sin estimar polaridad en las personas de Chicago.
  exact=zscore(zscore(X)@weights[model])
  adj=M if base!='grupo' else conf(f,'grupo')
  if base=='media':adj=pd.DataFrame(index=f.index)
  lc=linear(exact,Y,adj)
  out.append([base,model,len(ix),np.count_nonzero(weights[model]),baseerr,ref,rm,100*(1-rm/ref),100*(1-rm/baseerr),*np.quantile(imp,[.025,.975]),fav,lc[5],lc[4],lc[1],lc[2],lc[3]])
 return out
def schemes(g):
 z=np.clip((g.beta_calculo/g.se_calculo).to_numpy(),-4,4)
 same=(g.mismo_signo&(g.q_pub_meta<.05)).to_numpy()
 w={}
 for sel,mask in [('coherentes',same),('bh',(g.mismo_signo & (g.q_bh<.05)).to_numpy()),('todas',np.ones(len(g),bool))]:
  for excl,ban in [('total',[]),('sin_VGF',['VGF']),('sin_panel',GRP)]:
   keep=mask&~g.gen.isin(ban).to_numpy()
   for val,s in [('signo',np.sign(z)),('z',z)]:w[sel+'_'+excl+'_'+val]=s*keep
 w['VGF']=(g.gen=='VGF').astype(float).to_numpy()
 assert w['VGF'].sum()==1
 return w
def main():
 d,ref,raw=initial()
 tab=read(R/'trayectoria_externa.tsv').query("ajuste=='lesiones'")
 out=[];scores=[];selected=[]
 check=read(R/'trayectoria_cruce.tsv')
 for code,(t,U,good,A) in raw.items():
  g,F=match(tab,t,U,good,code)
  mask=(g.mismo_signo&(g.q_pub_meta<.05)).to_numpy()
  z=schemes(g)
  w=pd.DataFrame(z);w.insert(0,'gen',g.gen);w.insert(0,'fuente',code)
  selected.append(w)
  for sm,f in blocks(d):
   V=F[f.index]
   for tag,base in [('principal','principal'),('grupo','grupo')]:
    M=conf(f,base)
    parts,actual=gradient(V,f.cog.to_numpy(),M,f.lote.to_numpy(),g)
    if base=='principal':
     ref0=check[(check.fuente==code)&(check.muestra==sm)].set_index('gen').loc[g.gen]
     assert np.allclose(actual,ref0.r_Chicago,atol=1.e-7)
    out.extend([[code,sm,tag]+line for line in parts])
   scores.extend([[code,sm]+line for line in testscore(f,V,z)])
   print(code,sm,len(f),int(mask.sum()),flush=True)
 a=pd.DataFrame(out,columns='fuente grupo ajuste contraste n proteinas seleccion positivas negativas valor nulo_li nulo_med nulo_ls p'.split())
 a['q']=bh(a.p)
 b=pd.DataFrame(scores,columns='fuente grupo base modelo n proteinas rmse_media rmse0 rmse mejora mejora_media li ls lotes_mejor r p_hc3 beta beta_li beta_ls'.split())
 b['q']=bh(b.p_hc3)
 save(a,'trayectoria_patron');save(b,'trayectoria_score');save(pd.concat(selected,ignore_index=True),'trayectoria_pesos')
 print(a.query("fuente=='S3' and grupo in ['alta','todas'] and contraste in ['spearman','acuerdo']")[['grupo','ajuste','contraste','valor','p','q']].round(5).to_string(index=False),flush=True)
 print(b.query("fuente=='S3' and grupo=='alta' and modelo in ['coherentes_total_z','coherentes_sin_panel_z','VGF']")[['base','modelo','proteinas','mejora','li','ls','r','p_hc3','q']].round(4).to_string(index=False),flush=True)
if __name__=='__main__':main()
