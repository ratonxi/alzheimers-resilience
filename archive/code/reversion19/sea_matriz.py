from sea_panel2 import *
def mass_num(X,y,H,hdiag,invert=False):
 # Standard regressions with the same adjustment set. If invert=True, y is the new (common) predictor.
 n,p=X.shape
 ry=H@y;rk=H@X
 ss=np.sum(ry*ry);s2=np.sum(rk*rk,axis=0)
 num=ry@rk
 with np.errstate(divide='ignore',invalid='ignore'):
  if invert:
   b=num/ss
   e=rk-ry[:,None]*b
   w=ry[:,None]/ss
   lev=hdiag[:,None]+w*ry[:,None]
   loo0=rk/(1.-hdiag[:,None])
  else:
   b=num/s2
   e=ry[:,None]-rk*b
   w=rk/s2
   lev=hdiag[:,None]+w*rk
   loo0=ry[:,None]/(1.-hdiag[:,None])
  loo=e/(1.-lev)
  v=w*loo
  omitted=b-v
  stderr=np.linalg.norm(v,axis=0)
  denom=np.linalg.norm(loo0,axis=0)
  err=np.linalg.norm(loo,axis=0)
  partial=num/np.sqrt(ss*s2)
  hi=lev.max(axis=0)
  exists=(hi<=.999)&(s2>1.e-19)&(ss>1.e-19)&(stderr>1.e-19)&(abs(partial)<1.-1.e-12)
  t=abs(b)/stderr
  return dict(b=b,se=stderr,omite_min=np.min(omitted,axis=0),omite_max=np.max(omitted,axis=0),mismo_signo=np.sum(omitted*b>0,axis=0),
   r=partial,palanca=np.broadcast_to(hi,p),rmse0=np.broadcast_to(denom/(n**.5),p),rmse=err/(n**.5),mejora=100*(1.-err/denom),favor=np.sum(abs(loo)<abs(loo0),axis=0),t=t,existe=exists)
def massfit(data,names,y,cc,invert=False,ranks=True):
 d=data.dropna(subset=[y]+cc)
 n=len(d);k=len(cc)+2
 if n<12+k:return pd.DataFrame()
 X=d[names].values.astype(float)
 if not np.isfinite(X).all():return pd.DataFrame()
 a=d[y].values.astype(float)
 def solve(w,x,y):
  if w.shape[1]>0 and (np.ptp(w,axis=0)==0).any():return None
  z=np.c_[np.ones(n),st(w)] if w.shape[1] else np.ones((n,1))
  if np.linalg.matrix_rank(z)<len(cc)+1:return None
  h=z@np.linalg.pinv(z);H=np.eye(n)-h
  if np.diag(h).max()>.999:return None
  return mass_num(x,y,H,np.diag(h),invert)
 Z=d[cc].values.astype(float)
 t=solve(Z,X,a)
 if t is None:return pd.DataFrame()
 s=pd.DataFrame(t)
 s['senal']=names
 s['n']=n;s['k']=k;s['gl']=n-k
 s['p']=2*stats.t.sf(s.t,n-k)
 c=stats.t.ppf(.975,n-k)*s.se
 s['li']=s.b-c;s['ls']=s.b+c
 s['sdx']=a.std(ddof=1) if invert else X.std(axis=0,ddof=1)
 s['sdy']=X.std(axis=0,ddof=1) if invert else a.std(ddof=1)
 s['tip']=s.b*s.sdx/s.sdy
 if ranks:
  tg=solve(stats.rankdata(Z,axis=0),stats.rankdata(X,axis=0),stats.rankdata(a))
  if tg is not None:
   s['r_rangos']=np.where(tg['existe'],tg['r'],np.nan)
   s['p_rangos']=np.where(tg['existe'],2*stats.t.sf(tg['t'],n-k),np.nan)
 s['controles']=','.join(cc)
 return s[s.existe].drop(columns=['existe','t']).copy()
def planned(d,z,how,method):
 dif='-' in z
 mem=d.loc[d.con_mri]
 inside=RATIO if 'ITG' in z else ANAT
 a=['placas','prof'] if dif else ['placas','edad','mujer','prof']
 tasks=[('memoria',mem,'principal',inside),('AT8',d,'local',a)]
 if how=='todos':
  tasks+=[('memoria',mem,'relativo',RATIO if inside==ANAT else ANAT),('memoria',mem,'tecnico',inside+['prof','ln']),('memoria',mem,'otras',inside+COP_SEA),
   ('memoria',mem,'calidad',inside+['rin','pmi','prof']),('memoria',mem,'histologia',inside+['placas','AT8','NeuN']),('memoria',mem,'basico',BASE_SEA),
   ('AT8',d,'densidad',a+['NeuN']),('AT8',d,'calidad',a+['rin','pmi','ln','NeuN']),
   ('AT8',d,'anatomia',a+['derecho','rel_itg','NeuN']),('AT8',d,'clinico',a+['derecho','rel_itg','NeuN','demencia']),
   ('AT8',d,'otras',a+COP_SEA+['NeuN'])]
  if 'ITG' in z:tasks+=[('memoria',mem,'local_reducido',BASE_SEA+['placas','AT8'])]
 return tasks
def benchmark(u,cc,s,inv,y):
 keys=['b','se','r','omite_min','omite_max','p','li','ls','mejora','palanca','rmse0','rmse','r_rangos','p_rangos']
 ok=0
 for a in list(s.itertuples())[:2]:
  fit=tested(u,y,a.senal,cc) if inv else tested(u,a.senal,y,cc)
  assert fit is not None
  ok+=1
  for k in keys:
   if k in fit:assert np.isclose(fit[k],getattr(a,k),rtol=1.e-6,atol=1.e-7),(a.senal,k,fit[k],getattr(a,k))
 return ok
def profile(u,names):
 g=u.filter(regex='^c_')
 ct=g.median()
 miss=(g==0).sum(axis=0)
 out=[]
 for s in names:
  key=['c_'+k for k in (s.split('/') if s not in ['R_PRE','PRE'] else (NREF+['NRN1'] if s=='R_PRE' else NREF))]
  out.append([s,ct[key].min(),miss[key].max(),g[key].eq(0).any(axis=1).sum()])
 return pd.DataFrame(out,columns=['senal','minimo','faltantes_max','algun_cero'])
def run():
 names=list(dict.fromkeys(list(TRANSFER)+SIGNALS+['PRE']+shortpanel+pairs))
 tests=[];types=[];checks=[];cv=[];om=[]
 n_tested=0
 for stem in CLASSES:
  zt,ct=generates(stem)
  types.append(ct)
  print(stem,len(zt),flush=True)
  for (region,method,how),z in zt.items():
   if len(z)==0:continue
   d=join0(z)
   ct0=dict(clase=stem,region=region,metodo=method,mezcla=how,supertipos=int(d.ntipos.iloc[0]))
   cov={}
   for y,u,model,cc in planned(d,region,how,method):
    v=u.dropna(subset=cc+[y]);n=len(v);inv=(y=='AT8')
    fit=massfit(v,names,y,cc,invert=inv)
    tag=ct0|dict(resultado=y,modelo=model)
    om.append(tag|dict(n=n,gl=n-2-len(cc),ajustes=','.join(cc),posibles=len(names),estimados=len(fit)))
    if model in ['principal','local'] and n:
     gg=profile(v,names)
     cv.append(gg.assign(n=n,**tag))
     cov[y]=gg
    if fit.empty:continue
    if stem in ['L23-IT','Sst'] and model in ['principal','local'] and how in ['todos','fijos']:
     ok=benchmark(v,cc,fit,inv,y);n_tested+=ok
    tests.append(fit.assign(**tag))
 print('comprobados',n_tested,flush=True)
 save(pd.concat(types,ignore_index=True),'sea_mezcla')
 save(pd.DataFrame(om),'sea_estimable')
 coverage=pd.concat(cv,ignore_index=True)
 save(coverage,'sea_pares_cobertura')
 out=pd.concat(tests,ignore_index=True)
 out['q_todo']=bh(out.p)
 out['holm_todo']=holm(out.p)
 print('estimados',len(out),'q_total',out.q_todo.lt(.05).sum(),flush=True)
 key=['clase','region','metodo','mezcla','resultado','senal']
 base=out[out.modelo.isin(['principal','local'])].merge(coverage[key+['minimo','algun_cero']],on=key,validate='one_to_one')
 base['q_base']=bh(base.p)
 focus=list(TRANSFER)+SIGNALS+['GRM3/CLCN3','GRM3','FLT1','PLAA','MAPK8IP3','VAC14','VGF','SCG2','SST','TRAPPC3','ATAD1','TXNRD1','DBT','RPS6KA2','PLCL2','UBA1','TMEM30A','ATP8A1','PLD3','SARM1','WWC1','NMNAT2','NAMPT','SMPD3','PDHA1']
 top=base[base.mezcla.eq('todos')&base.senal.isin(list(TRANSFER)+SIGNALS)]
 top=top.copy();top['q_ocho']=bh(top.p);top['holm_ocho']=holm(top.p)
 pr=tab('sea_cociente_principal')
 key0=top.query("clase=='L23-IT' and region=='MTG' and metodo==@V3 and resultado=='memoria'").set_index('senal')
 assert np.allclose(pr.p,key0.loc[pr.senal,'p'])
 for name,t in [('base',base),('ocho',top),('variante',out[out.senal.isin(focus)|out.q_todo.lt(.2)])]:
  save(t,'sea_pares_'+name)
 out.to_parquet(C/'sea_pares.parquet',index=False)
 for a in [top[top.minimo>=5],base[base.minimo>=5]]:
  print(report(a.nsmallest(6,'p'),'clase region mezcla resultado senal n r p r_rangos mejora q_base q_todo',5),flush=True)
 test0=top.query("clase=='L23-IT' and region=='ITG' and resultado=='memoria'")
 print(report(test0,'senal minimo n r p r_rangos mejora mismo_signo',4))
if __name__=='__main__':run()
