from puente_fraccion import *
from par_placas import recorded,inputs,eo25,eo22,CORE0
from functools import lru_cache
@lru_cache(None)
def sourcepl(year):
 if year==2026:
  base,x,y,p,_=inputs()
  d,qa,qb,_=recorded();assert base.dx.equals(d.dx)
 else:
  z,x,y,p,_=(eo25 if year==2025 else eo22)()
  d=pd.DataFrame(dict(dx=z,alta=z!='Control'))
 assert p.index.equals(x.columns) and p.index.equals(y.columns)
 ids=p.uniprot
 assert ids.is_unique
 q=pd.Series(p.gen.values,index=ids)
 now=ids.set_axis(ids).str.replace(r'-\d+$','',regex=True).map(accessions()).fillna(q.astype('str'))
 a=x.set_axis(ids,axis=1);b=y.set_axis(ids,axis=1)
 return d.copy(),a,b,now
def plprep(year,group):
 d,a,b,names=sourcepl(year)
 sel=d.index[d.alta] if group=='placas' else d.index[d.dx.isin(group)]
 x,y=a.loc[sel],b.loc[sel];n=len(x)
 t=pd.concat([x,y],ignore_index=True) if group=='placas' else y.reset_index(drop=True)
 zz=geneview(t,names)
 if group=='placas':
  u=zz.iloc[:n].set_axis(sel,axis=0);v=zz.iloc[n:].set_axis(sel,axis=0)
  return d.loc[sel],u,v
 return d.loc[sel],None,zz.set_axis(sel,axis=0)
def tp(v):
 k=len(v);mn=np.mean(v);se=stats.sem(v)
 ci=stats.t.ppf(.975,k-1)*se
 r=dict(n=k,b=mn,se=se,li=mn-ci,ls=mn+ci,p=2*stats.t.sf(abs(mn/se),k-1),positivos=int((v>0).sum()),p_signo=stats.binomtest((v>0).sum(),k).pvalue)
 return r|scale(r,np.log(2))
def allplaques():
 checks=[];pairs=[];gd=[];weights=[]
 targets=later().query('once')
 for year in [2026,2025,2022]:
  d,x,y=plprep(year,'placas')
  t,a,b,m=sourcepl(year)
  for ac,r0 in targets.iterrows():
   tag=r0.etiqueta;acc=m.index[m.eq(tag)]
   checks.append(dict(serie=year,gen=tag,disponible=tag in x,n_gen=len(acc),placa=int(a.loc[d.index,acc].notna().any(axis=1).sum()),vecina=int(b.loc[d.index,acc].notna().any(axis=1).sum()),n=len(x)))
  for k in ['base','propia']:
   p,v,w=cv_all(x,k);q,vg,ww=cv_all(y,k)
   assert v==vg and w==ww
   weights.extend(dict(serie=year,panel=k,**h) for h in w)
   z=p-q
   for group in ['TODAS']+list(d.dx.unique()):
    ix=d.index[d.dx.eq(group)] if group!='TODAS' else d.index
    for g in z:pairs.append(dict(serie=year,grupo=group,panel=k,senal=g,**v[g],**tp(z.loc[ix,g].to_numpy())))
   if year!=2026:continue
   j=d.assign(libre=d.dx.eq('MCI').astype(float))
   for material,bg in [('media',(p+q)/2),('placa',p),('vecina',q),('diferencia',z)]:
    controls={'sin':[],'basico':CORE0,'tau':CORE0+['braak'],'tau_cerad':CORE0+['braak','cerad'],'otras':CORE0+['braak','cerad','educ','lewy','tdp','arteriolas','macro','micro']}
    for how,c in controls.items():
     for row in dofit(j,bg,v,c,lot=False):gd.append(dict(serie=year,contraste='MCI_AD',material=material,panel=k,modelo=how,**row))
  regions=['AD','MCI'] if year==2026 else ['LOAD','EOAD','DS'] if year==2025 else []
  for region in regions:
   i,_,b=plprep(year,[region,'Control'])
   for k in ['base','propia']:
    q,v,w=cv_all(b,k)
    i=i.assign(libre=i.dx.eq('Control').astype(float))
    for how,c in [('sin',[])]+([('basico',CORE0),('tau',CORE0+['braak'])] if year==2026 else []):
     for row in dofit(i,q,v,c,lot=False):gd.append(dict(serie=year,contraste='control_'+region,material='vecina',panel=k,modelo=how,**row))
  print(year,len(x),len(x.columns),len(p.columns),flush=True)
 g=pd.DataFrame(gd);w=pd.DataFrame(pairs)
 for dd in [g,w]:
  dd['q']=bh(dd.p.fillna(1))
 save(w,'puente_placas');save(g,'puente_placas_grupo');save(weights,'puente_placas_pesos');save(checks,'puente_placas_cob')
 print(report(w.query("grupo=='TODAS' and senal=='I_IV_V'"),'serie panel n1prot n0prot n cambio p positivos',5))
 print(report(g.query("material in ['media','diferencia'] and senal=='I_IV_V' and panel=='base'"),'serie material modelo n frac cambio cambio_li cambio_ls r p',4))
 print(report(g.query("contraste!='MCI_AD' and senal=='I_IV_V' and panel=='base' and modelo=='sin'"),'serie contraste n cambio r p',4))
if __name__=='__main__':allplaques()
