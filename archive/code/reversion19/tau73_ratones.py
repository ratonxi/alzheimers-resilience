"""Animal effects, decomposition and checks of figures 2, 3 and 4. Mean differences and permutation tests use animals wherever possible."""
from tau73_curvas import *
from scipy.special import comb
WT='WT';mut='APP_PS1_rTg4510'
def two(values,group):
 v=np.array(values,float);g=np.asarray(group,bool)
 ok=np.isfinite(v);x=v[g&ok];y=v[~g&ok];a=len(x);b=len(y)
 if min(a,b)<2:raise ValueError((a,b))
 u=np.r_[x,y];combos=np.array(list(itertools.combinations(range(a+b),a)))
 left=u[combos].sum(1);m=left/a-(u.sum()-left)/b
 rng=np.random.default_rng(27304)
 boot=x[rng.integers(0,a,(49999,a))].mean(1)-y[rng.integers(0,b,(49999,b))].mean(1)
 d=x.mean()-y.mean()
 assert np.isclose(d,m[0])
 dr=np.array([np.delete(x,j).mean()-y.mean()for j in range(a)]+[x.mean()-np.delete(y,j).mean()for j in range(b)])
 ranks=stats.rankdata(u)[combos].mean(1)-((a+b+1)/2)
 return dict(n1=a,n0=b,m1=x.mean(),m0=y.mean(),d=d,li=np.quantile(boot,.025),ls=np.quantile(boot,.975),
  p_t=stats.ttest_ind(x,y,equal_var=True).pvalue,p_welch=stats.ttest_ind(x,y,equal_var=False).pvalue,
  n_ordenes=len(m),p_ex=exact(m),p_rango=exact(ranks),min_loo=dr.min(),max_loo=dr.max())
def byanimal():
 rows=[]
 def add(fig,how,x,g,group,ref,unit='animal'):
  rows.append(dict(figura=fig,medida=how,grupo1=group,grupo0=ref,unidad=unit,**two(x,g)))
 assert get('2C').equals(get('2D'))
 for code in ('2B','2C','2E','2F','2I','2K','S1F','4B','4E','4FG'):
  t=get(code)
  if code=='4FG':
   g=t.Condition.str.contains('Dox').values;group='Dox';ref='Control'
  else:
   if not 'Genotype'in t:continue
   g=t.Genotype.ne(WT).values;ref=WT;group=t.Genotype[g].iloc[0]
  unit='animal_segun_leyenda_sin_id' if code=='4B'else'animal'
  for c,v in t.iloc[:,1:].items():
   if not pd.api.types.is_numeric_dtype(v):continue
   add(code,c,v,g,group,ref,unit)
  if code in ('2C','2F'):
   add(code,'resta_2_1',t.iloc[:,2]-t.iloc[:,1],g,group,ref)
  if code=='2F':
   s,b=np.exp(t.iloc[:,1:].to_numpy()).T
   for m,v in [('individuales_Hz',s),('rafagas_Hz',b),('suma_Hz',s+b),('fraccion',b/(s+b)),('logit',np.log(b/s))]:
    add(code,m,v,g,group,ref)
  if code=='4FG':add(code,'log_cociente_HMW_LMW',np.log(t.PelletHT7/t.SupernatentHT7),g,group,ref)
 for code,group,key,v in [('3B','rTg4510','SubjectID','BurstIndex'),('S1K','PS19','ID','BI')]:
  d=get(code)
  t=d.groupby(['Genotype',key])[v].agg(['mean','median','count']).reset_index()
  for a,b in ([(group,WT),(mut,WT),('APP_PS1',WT),(mut,'APP_PS1'),(group,'APP_PS1')]if code=='3B'else[(group,WT)]):
   q=t[t.Genotype.isin([a,b])]
   for col in ['mean','median']:add(code,col,q[col],q.Genotype.eq(a),a,b)
 x=pd.DataFrame(rows)
 x['holm_figura']=x.groupby('figura').p_ex.transform(holm)
 out(x,'animales')
 print(x[x.medida.isin(['fraccion','individuales_Hz','rafagas_Hz','suma_Hz','mean','NormCAV23','NormCaV23','PelletHT7','BurstIndexRest','BurstIndexLoc','resta_2_1'])][['figura','medida','grupo1','grupo0','n1','n0','m1','m0','d','p_t','p_ex','min_loo','max_loo']].round(5).to_string(index=False),flush=True)
def delta(z,g):
 return z[~g].mean(0)-z[g].mean(0)
def decomposition():
 d=get('2F');g=d.Genotype.ne(WT).to_numpy();s,b=np.exp(d.iloc[:,1:].to_numpy()).T;m=s+b
 e=get('2E');assert d.Genotype.equals(e.Genotype)
 z=np.column_stack([s,b,m,e.iloc[:,1].values])
 diff=delta(z,g)
 rng=np.random.default_rng(9127)
 idx1=rng.integers(0,g.sum(),(99999,g.sum()))
 idx0=rng.integers(0,(~g).sum(),(99999,(~g).sum()))
 boot=z[~g][idx0].mean(1)-z[g][idx1].mean(1)
 assert np.allclose(boot[:,0]+boot[:,1],boot[:,2])
 def metric(y):
  ss,sb,rate,mfr=y.T
  return dict(individual=ss,rafaga=sb,total_2F=rate,total_2E=mfr,individual_menos_rafaga=ss-sb,
       parte_individual=ss/rate,parte_rafagas=sb/rate)
 f=metric(diff);a=metric(boot)
 loo={k:[]for k in f}
 for i in range(len(g)):
  v=np.arange(len(g))!=i
  for k,o in metric(delta(z[v],g[v])).items():loo[k].append(o)
 info=[]
 for k,v in f.items():
  lo,hi=np.quantile(a[k],[.025,.975])
  info.append(dict(medida=k,valor=v,li=lo,ls=hi,min_sin_uno=np.min(loo[k]),max_sin_uno=np.max(loo[k]),p_replicas_no_positivas=(a[k]<=0).mean(),boot_total_no_positivo=(boot[:,2]<=0).mean()))
 out(info,'aportaciones')
 print(pd.DataFrame(info).round(5).to_string(index=False))
 return g,s,b,z[:,3]
def reference(pred,g):
 return pred/pred[~g].mean()
def ols(x,y):
 b=np.linalg.lstsq(x,y,rcond=None)[0];r=y-x@b
 return b,r
def predict(x,y,train):
 X=np.column_stack([np.ones(len(x)),x])
 b,e=ols(X[train],y[train])
 return X@b
def leaveout(x,y):
 p=np.empty(len(y))
 for j in range(len(x)):
  r=np.arange(len(x))!=j;p[j]=predict(x,y,r)[j]
 return p
def metrics(y,p,idx):
 v=y[idx];q=p[idx]
 err=v-q
 return dict(n=len(v),real=v.mean(),pred=q.mean(),me=np.mean(err),mae=np.mean(abs(err)),rmse=np.sqrt(np.mean(err*err)),r=np.corrcoef(v,q)[0,1]if np.ptp(q)>1.e-10 else np.nan,
      r2=1-(err@err)/np.sum((v-v.mean())**2))
def model(x,y):
 b,r=ols(x,y)
 v=np.linalg.inv(x.T@x)
 n=len(x);df=n-x.shape[1];mse=(r@r)/df
 se=np.sqrt(v[1,1]*mse)
 u=x@v[:,1];h=np.sum((x@v)*x,axis=1)
 hc3=np.linalg.norm(u*r/(1-h))
 loo=b[1]-u*r/(1-h)
 return dict(b=b[1],se=se,se3=hc3,t=b[1]/se,p=2*stats.t.sf(abs(b[1]/se),df),
    p_hc3=2*stats.t.sf(abs(b[1]/hc3),df),gl=df,min_b=loo.min(),max_b=loo.max(),max_h=h.max(),cambio=np.expm1(b[1]))
def permutation_alignment(g,mfr,b):
 # Conditional sensitivity, all 5! x 6! within-group orderings. Not 86400 independent samples.
 a,b0=np.where(g)[0],np.where(~g)[0]
 n=len(g);alls=np.arange(n)
 A=np.array(list(itertools.permutations(a)))
 B=np.array(list(itertools.permutations(b0)))
 C=np.repeat(alls[None,:],len(A)*len(B),axis=0)
 C[:,a]=np.repeat(A,len(B),axis=0);C[:,b0]=np.tile(B,(len(A),1))
 assert np.array_equal(C[0],alls)
 pred=np.log(mfr)[C]
 groups=np.broadcast_to(g.astype(float),pred.shape)
 X=np.stack([np.ones_like(pred),groups,pred],axis=2)
 y=np.log(b)
 inv=np.linalg.inv(X.transpose(0,2,1)@X);beta=inv@(X.transpose(0,2,1)@y)[...,None]
 res=y-(X@beta).squeeze(-1)
 se=np.sqrt(inv[:,1,1]*(res**2).sum(1)/(n-3))
 p=2*stats.t.sf(abs(beta[:,1,0]/se),n-3)
 return C,dict(ordenes=len(p),b_original=beta[0,1,0],min_b=beta[:,1,0].min(),max_b=beta[:,1,0].max(),p_original=p[0],min_p=p.min(),mediana_p=np.median(p),max_p=p.max(),
  prop_p05=np.mean(p<.05),prop_menor=np.mean(beta[:,1,0]<0))
def control_g(g,s,b,mfr):
 n=len(b);y=np.log(b);u=np.ones(n);table=[]
 P=get('2G').iloc[:,1].to_numpy()
 for name,z in [('2E',mfr),('suma_2F',s+b),('unicos_2F',s),('sin_ajuste',None)]:
  X=np.c_[u,g]if z is None else np.c_[u,g,np.log(z)]
  co,r=ols(X,y);fit=X@co
  v=model(X,y)
  # A single observation per random-intercept level only identifies the sum of variances.
  se_ml=v['se']*np.sqrt(v['gl']/n)
  v.update(se_ml=se_ml,t_ml=v['b']/se_ml,p_ml=2*stats.t.sf(abs(v['b']/se_ml),v['gl']))
  info=dict(ajuste=name,**v)
  if name=='2E':
   h=(r@(np.log(P)-fit))/(r@r)
   d=np.max(abs(np.exp(fit+h*r)-P))
   info.update(proporcion_residuo=h,dif_max=d,mse=(r@r)/n,errores_mayores_1pc=np.sum(abs((s+b)/mfr-1)>.01),
     errores_mayores_10pc=np.sum(abs((s+b)/mfr-1)>.1),max_abs=np.max(abs(s+b-mfr)))
  table.append(info)
 x=pd.DataFrame(table)
 print(x.round(6).to_string(index=False),flush=True);out(x,'modelo2g')
 C,check=permutation_alignment(g,mfr,b)
 assert np.isclose(check['b_original'],x.b.iloc[0]) and np.isclose(check['p_original'],x.p.iloc[0])
 check['coinciden_grupos']=True
 print(check,flush=True)
 out([check],'orden2g')
 return C
def control_h(g,s,b,C):
 m=s+b
 n=len(s);mask=np.ones(n,bool)
 rows=[];obs=get('2H')
 for how,y,x in [('rafaga_total',m,b),('individual_total',m,s),('rafaga_individual',s,b),('individual_rafaga',b,s)]:
  full=predict(x,y,mask)
  if how=='rafaga_total':
   assert np.allclose(reference(y,g)[g],obs.Data,atol=1.e-8)
   assert np.allclose(reference(full,g)[g],obs.BurstPredicted,atol=1.e-8)
   print('Discrepancias 2H',np.max(abs(reference(y,g)[g]-obs.Data)),np.max(abs(reference(full,g)[g]-obs.BurstPredicted)),flush=True)
  loo=leaveout(x,y)
  for tag,vals,idx in [('misma',full,mask),('misma_mut',full,g),('misma_wt',full,~g),('sin_uno',loo,mask),('sin_uno_mut',loo,g),('sin_uno_wt',loo,~g),
        ('wt_a_mut',predict(x,y,~g),g),('mut_a_wt',predict(x,y,g),~g)]:
   rows.append(dict(pregunta=how,prueba=tag,**metrics(y,vals,idx)))
 vals=np.array(s[C]);total=vals+b[None,:]
 by=std(b)
 def calc(y,label):
  r=std(y,axis=1)@by
  return dict(prueba=label,ordenes=len(r),r=r[0],r2=r[0]**2,li_r=np.quantile(r,.025),ls_r=np.quantile(r,.975),media_r=r.mean(),p_bilateral=exact(r),p_superior=(r>=r[0]-1.e-11).mean())
 tests=[calc(total,'total'),calc(vals,'parte_no_incluida')]
 gx=np.column_stack([np.ones(n),g])
 for label,d in [('total',total),('parte',vals)]:
  x=d.T
  t=x-gx@np.linalg.lstsq(gx,x,rcond=None)[0]
  r=std(t).T@std(ols(gx,b)[1])
  tests.append(dict(prueba=label+'_dentro_grupo',ordenes=len(r),r=r[0],r2=r[0]**2,li_r=np.quantile(r,.025),ls_r=np.quantile(r,.975),media_r=r.mean(),p_bilateral=exact(r),p_superior=(r>=r[0]-1.e-11).mean()))
 out(tests,'permutacion2h');out(rows,'modelo2h')
 print(pd.DataFrame(tests).round(5).to_string(index=False))
 print(pd.DataFrame(rows).query("prueba in ['misma','sin_uno','wt_a_mut'] and pregunta in ['rafaga_total','individual_total','rafaga_individual']").round(5).to_string(index=False))
def run():
 byanimal();g,s,b,z=decomposition()
 C=control_g(g,s,b,z);control_h(g,s,b,C)
if __name__=='__main__':run()
