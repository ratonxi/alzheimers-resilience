from pv_sub_pesos import *
from puente_placas import plprep,sourcepl
from par_placas import diag,CORE0
from origenes import C,F,R,D
from base import save,tab
YEARS=[2026,2025,2022]
SIGNALS=['media_50','perfil_local','accion','salud_6','accion_ortogonal','lista45']
def readprofiles():
 x=tab('pv_sub_union_genes').set_index('gen').sort_index()
 assert x.index.is_unique and (x.pmax<.05).sum()==50
 db,o,q,raw=read()
 idx,X=clean(db);g=profile(idx,X,o)
 return x,g
def panels_all():
 x,g=readprofiles()
 keys=set(x.index[x.pmax<.05])|set(BASEV+GR+PRE+sum(FAMILIAS.values(),[])+EXTRAS+['ATG9A','PSAP','CTSD','CTSB','LAMP1','LAMP2','TMEM30A','ATP8A1','PLD3','TOLLIP','SCG5','CHGA','CHGB','RAB39B','TFEB','SLC2A13'])
 return x,g,sorted(keys)
def paired(v):
 x=np.asarray(v,float);n=len(x)
 assert np.isfinite(x).all()and n>=5
 z=x.mean();se=x.std(ddof=1)/np.sqrt(n)
 if se<1.e-12:raise ValueError((n,se))
 c=stats.t.ppf(.975,n-1)*se
 k=(x>0).sum();j=(x<0).sum()
 loo=(n*z-x)/(n-1)
 return dict(n=n,b=z,li=z-c,ls=z+c,mediana=np.median(x),se=se,p=2*stats.t.sf(abs(z)/se,n-1),positivos=int(k),negativos=int(j),p_signo=stats.binomtest(k,n=k+j).pvalue,p_w=stats.wilcoxon(x).pvalue,uno_min=loo.min(),uno_max=loo.max())
def perc(r):
 for c in ['b','li','ls']:r['cambio_'+c]=100*np.expm1(r[c]*np.log(2.))
 return r
def labels(d,t,mode):
 if mode=='cruda':return t.copy()
 a=t.to_numpy()
 if mode=='cuantil':
  m=np.sort(a,axis=1).mean(axis=0)
  # Cuantiles con valor medio por empates.
  out=np.zeros_like(a)
  for j,ar in enumerate(a):
   _,idx,n=np.unique(ar,return_inverse=True,return_counts=True)
   out[j]=(np.add.reduceat(m,np.cumsum(n)-n)/n)[idx]
 elif mode=='z':out=(a-a.mean(axis=1,keepdims=True))/a.std(axis=1,keepdims=True)
 elif mode=='rango':out=(rankdata(a,axis=1)-.5)/a.shape[1]-.5
 elif mode=='resta_abundancia':
  r=a.mean(axis=0)[None,:]
  v=r-r.mean();out=a-((a@v.T)/np.sum(v*v))*v
 else:raise KeyError(mode)
 return t.copy().set_axis(t.columns,axis=1)*0.+out
def weightmap(x,g,names,sens):
 out=[]
 for label,w in [('local',x),('sub',g)]:
  inter=names.index.intersection(w.index);p=w.loc[inter]
  if sens=='sin50':p=p[~p.index.isin(x.index[x.pmax<.05])]
  if sens=='recorte':
   col=p.b if label=='local'else p.pv
   p=p.drop(index=col.abs().nlargest(math.ceil(len(p)*.01)).index)
  if label=='local':
   m=p.pmax.to_numpy()<.05
   weights={'perfil_local':normalized(p.b)}
   if m.any():weights['media_50']=m/m.sum()-(~m)/(~m).sum()
   frame=pd.DataFrame(weights,index=p.index)
  else:
   frame=main_weights(p,False)
  for measure in frame:
   if measure not in SIGNALS:continue
   wt=frame[measure];use=wt.abs()>1.e-10
   assert abs(wt.sum())<1.e-8
   out.append((measure,wt,names.loc[wt.index],int((p.pmax<.05).sum()) if measure=='media_50'else int(use.sum())))
 return out
def locald(d,Z,measure,role):
 vals=[]
 assert len(Z)==len(d)and Z.index.equals(d.index)
 if 'dem'not in d:return []
 t=d.copy()
 assert t.dem.eq(t.dx.eq('AD')).all()
 for lab,cc in [('base',CORE0),('sin_ajustes',[]),('otras',CORE0+['tdp','lewy','macro','micro','caa'])]:
  if not set(cc)<=set(t):continue
  val=diag(t,Z,'dem',cc)
  if not val:continue
  vals.append(dict(panel=measure,tejido=role,ajuste=lab,**{j:val[j]for j in ['n','n1','r','r_rangos','b','li','ls','p','mismo_signo','mejora']}))
 return vals
def clinical(d,A,B,key):
 terms=[]
 for role,z in [('placa',A),('vecina',B),('diferencia',A-B)]:terms+=locald(d,z,key,role)
 return terms
def fit():
 x,g,panel=panels_all()
 hom=homology()
 profiles=[];individual=[];clin=[];status=[];contr=[];extra=[];strict=[]
 for year in YEARS:
  d,A,B=plprep(year,'placas')
  assert d.index.equals(A.index)and d.index.equals(B.index)and A.columns.equals(B.columns)
  assert len(d)=={2026:89,2025:60,2022:10}[year]
  print(year,len(d),d.dx.value_counts().to_dict(),flush=True)
  den=len(A.columns)
  source=pd.concat([A,B],ignore_index=True)
  assert np.isfinite(source.values).all()and source.columns.is_unique
  for method,mp in [('MGI',hom),('simbolo',pd.Series(source.columns,index=source.columns))]:
   names=mp.loc[mp[mp.isin(A.columns)].index]
   assert names.is_unique and names.index.is_unique
   for sens in ['base','recorte','sin50']:
    if method=='simbolo'and sens!='base':continue
    specs=weightmap(x,g,names,sens)
    for mode in ['cruda','cuantil','z','rango','resta_abundancia'] if method=='MGI'and sens=='base'else ['cruda']:
     m=labels(d,source,mode)
     for name,wt,cov,count in specs:
      zm=m[cov.to_list()].to_numpy();eff=zm[:len(A)]-zm[len(A):]
      z=zm@wt.to_numpy();a=pd.Series(z[:len(A)],index=d.index);b=pd.Series(z[len(A):],index=d.index)
      assert np.allclose(a-b,eff@wt.to_numpy())
      pr=paired(a-b)
      if name=='media_50'and mode in ['cruda','cuantil']:pr=perc(pr)
      delta=eff.mean(axis=0)
      ref=dict(serie=year,mapa=method,metodo=mode,calculo=sens,panel=name,n_genes=len(wt),marcadores=count)
      profiles.append(dict(**ref,**pr,r_efecto=np.corrcoef(wt,delta)[0,1],rho=stats.spearmanr(wt,delta).statistic))
      if method!='MGI'or sens!='base'or mode!='cruda':continue
      contrib=(delta-delta.mean())*wt.values
      assert np.isclose(contrib.sum(),pr['b'])
      contr.append(pd.DataFrame(dict(serie=year,panel=name,gen=cov.to_numpy(),raton=wt.index,aporte=contrib,cambio=delta,peso=wt.values)))
      if year==2026:clin+=clinical(d,a,b,name)
      for dx,h in d.groupby('dx'):
       extra.append(dict(serie=year,panel=name,dx=dx,**paired((a-b).loc[h.index])))
  for gene in panel:
   name=hom.get(gene,'-')
   measure={'serie':year,'gen':gene,'humano':name,'grupo50':gene in x.index and x.at[gene,'pmax']<.05,'en_fuente':name in source.columns,'por_nombre':gene in source.columns}
   status.append(measure)
   if name not in A:continue
   a=A[name];b=B[name]
   individual.append(dict(**measure,**perc(paired(a-b))))
   if year==2026:clin+=clinical(d,a,b,gene)
 df=pd.DataFrame(profiles);ix=(df.mapa=='MGI')&(df.metodo=='cruda')&(df.calculo=='base')
 assert ix.sum()==18
 df.loc[ix,'holm18']=holm(df.loc[ix,'p']);df.loc[ix,'signo18']=holm(df.loc[ix,'p_signo'])
 df['holm_todo']=holm(df.p)
 m=pd.DataFrame(individual);m['holm_familia']=holm(m.p)
 q=m[m.grupo50];m.loc[q.index,'holm150']=holm(np.r_[q.p,np.ones(150-len(q))])[:len(q)]
 for study,u in q.groupby('serie'):m.loc[u.index,'holm50']=holm(np.r_[u.p,np.ones(50-len(u))])[:len(u)]
 cl=pd.DataFrame(clin);cl['holm_pantalla']=holm(cl.p)
 j=cl.panel.isin(SIGNALS)&cl.ajuste.eq('base')
 if j.sum():
  assert j.sum()==18,j.sum()
  cl.loc[j,'holm18']=holm(cl.loc[j,'p'])
 for name,frame in dict(perfiles=df,genes=m,lista=pd.DataFrame(status),clinica=cl,aporte=pd.concat(contr,ignore_index=True),subgrupos=pd.DataFrame(extra)).items():save(frame,'pv_sub_placas_'+name)
 print(df.loc[ix,['serie','panel','n_genes','marcadores','b','positivos','p','holm18','signo18','r_efecto']].round(5).to_string(index=False),flush=True)
 print(q.groupby('serie').size().to_dict(),flush=True)
 if j.sum():print(cl.loc[j].nsmallest(4,'p')[['panel','tejido','n','r','p','holm18']].round(6).to_string(index=False),flush=True)
if __name__=='__main__':fit()
