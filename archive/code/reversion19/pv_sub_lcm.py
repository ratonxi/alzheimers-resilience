from pv_sub_pesos import *
def observations(db):
 for lab,(x,d)in db.items():
  for (model,age),u in d[d.area!='W'].groupby(['tipo','etapa']):
   # Emparejamiento solo dentro de la combinación clase, método, genotipo, edad y ratón.
   h=u[u.area=='P'];b=u[u.area=='D'];m=d[(d.area=='W')&(d.etapa==age)]
   w=b.id.isin(h.id)
   paired=b[w];u=h.reset_index().set_index('id').loc[paired.id]
   assert np.array_equal(u.index,paired.id) and (u.Sex.to_numpy()==paired.Sex.to_numpy()).all()
   pidx=u.Sample_ID.to_list()
   allset=x.loc[list(h.index)+list(b.index)+list(m.index)].dropna(axis=1).columns
   for test,hi,lo in [('P_D',pidx,paired.index),('D_WT',b.index,m.index),('P_WT',h.index,m.index)]:
    xx=x.loc[list(hi)+list(lo)]
    assert len(hi)>1 and len(lo)>1 and xx.index.is_unique
    labels=d.loc[xx.index]
    yield dict(clase=lab,modelo=model,mes=int(age),prueba=test),xx,labels,len(hi),allset
def null(labels,n,both):
 N=len(labels)
 if both:
  assert n*2==N
  v=np.array(list(itertools.product([1.,-1.],repeat=n)))/n
  a=np.c_[v,-v];b=a.copy()
 else:
  z=np.array(list(itertools.combinations(range(N),n)))
  a=np.full((len(z),N),-1./(N-n));a[np.arange(len(z))[:,None],z]=1./n
  # Conservar también el número por sexo.
  f=pd.get_dummies(labels.Sex,dtype=float).to_numpy()
  ix=(abs(a@f-a[0:1]@f)<1.e-10).all(axis=1)
  b=a[ix]
 assert np.allclose(a[0],np.r_[np.ones(n)/n,-np.ones(N-n)/(N-n)])
 assert np.allclose(a[0],b[0])
 return a,b
def pval(z):return ((abs(z)>=abs(z[0:1])-1e-10).sum(axis=0)/len(z))
def build(db,prof):
 rows=[];sens=[];lost=[];items=[];coverage=[]
 for call,X,d,n,allset in observations(db):
  a,b=null(d,n,call['prueba']=='P_D')
  names=X.columns.intersection(prof.index)
  top=X.loc[:,names].iloc[:n];bottom=X.loc[:,names].iloc[n:]
  lost.append(dict(**call,n1=n,n0=len(X)-n,solapan=len(names),completos=X[names].notna().all(axis=0).sum(),solo_primero=(top.notna().any(axis=0)&~bottom.notna().any(axis=0)).sum(),solo_segundo=(bottom.notna().any(axis=0)&~top.notna().any(axis=0)).sum(),primero=top.notna().to_numpy().mean(),segundo=bottom.notna().to_numpy().mean(),permutaciones=len(a),por_sexo=len(b)))
  for tag,nm in [('todas',X.dropna(axis=1).columns),('comunes',allset)]:
   gs=prof.loc[prof.index.intersection(nm)]
   if len(gs)<20:raise ValueError((call,tag,len(gs)))
   for mode in ['directa','sin_APP_APOE','sin_extremos']:
    if tag=='comunes'and mode!='directa':continue
    g,ww=weights_block(gs,mode,{})
    ix=ww.index;u=X[ix].values
    score=u@ww.to_numpy();r=a@score;rs=b@score
    assert np.allclose(r[0],(a[0]@u)@ww.to_numpy(),atol=1.e-8)
    pv=pval(r);pv2=pval(rs)
    effect=a[0]@u
    for j,key in enumerate(ww):
     wt=ww[key].to_numpy()
     if key.startswith(('par','omite','perm')):continue
     comp=wt*effect
     q=ix[np.argmax(abs(comp))]
     line=dict(**call,panel=tag,metodo=mode,perfil=key,n1=n,n0=len(u)-n,genes=len(ix),peso=int((abs(wt)>1.e-10).sum()),b=r[0,j],p=pv[j],p_sexo=pv2[j],r=np.corrcoef(wt,effect)[0,1],rho=stats.spearmanr(wt,effect).statistic,principal=q,aporte=comp[ix.get_loc(q)])
     if key in ['G','S','V','VGF_ref','RPH3A_pre','GABA_ref','procesa_ref','SLC32_GAD','GAD2_GAD1','SST_ref']:line['cambio']=100.*np.expm1(r[0,j]*np.log(2.))
     rows.append(line)
    if mode=='directa'and tag=='todas':
     for nm in ['par','omite','perm']:
      z=r[0,ww.columns.str.startswith(nm)]
      sens.append(dict(**call,metodo=nm,n=len(z),minimo=z.min(),maximo=z.max(),negativos=int(np.sum(z<0)),p=np.mean(abs(z)>=abs(r[0,ww.columns.get_loc('accion')])-1.e-9)if nm=='perm'else np.nan))
     for gene in set(GR+BASEV+PRE+FAMILIAS['GABA_sintesis_envase']+['SST','PVALB','APOE','APP','RPH3A','SGK1','NRXN3','SCG5','PCSK2','CPE','PTPRN2']):
      m=[call[k] for k in ['clase','modelo','mes','prueba']]
      if gene not in X:coverage.append(dict(**call,gen=gene,n1=n,n0=len(X)-n,presencia=0,leidas_1=0,leidas_0=0));continue
      col=X[gene]
      coverage.append(dict(**call,gen=gene,n1=n,n0=len(X)-n,presencia=1,leidas_1=col.iloc[:n].notna().sum(),leidas_0=col.iloc[n:].notna().sum()))
      if not np.isfinite(col).all():continue
      w=col.to_numpy()-np.median(u,axis=1)
      vals=a@w
      items.append(dict(**call,gen=gene,n1=n,n0=len(w)-n,b=vals[0],cambio=100*np.expm1(vals[0]*np.log(2)),p=pval(vals[:,None])[0]))
 t=pd.DataFrame(rows)
 main=t.clase.eq('Neuron') & t.perfil.isin(['accion','salud_6']) & t.prueba.isin(['P_D','D_WT']) & t.metodo.eq('directa')&t.panel.eq('todas')
 assert main.sum()==16
 t.loc[main,'holm16']=holm(t.loc[main,'p'])
 t.loc[main,'holm16_sexo']=holm(t.loc[main,'p_sexo'])
 complete=t.metodo.eq('directa')&t.panel.eq('todas')
 t.loc[complete,'holm_total']=holm(t.loc[complete,'p'])
 m=pd.DataFrame(items);m['holm']=holm(m.p)
 return dict(efectos=t,sens=pd.DataFrame(sens),cobertura=pd.DataFrame(lost),presencia=pd.DataFrame(coverage).sort_values(['clase','modelo','mes','prueba','gen']),marcadores=m.sort_values(['clase','modelo','mes','prueba','gen']))
def main():
 ds,a= lcm()
 db,o,c,raw=read()
 idx,x=clean(db);g=profile(idx,x,o)
 out=build(ds,g)
 for k,t in out.items():t.to_csv(Path('res')/('pv_sub_lcm_'+k+'.tsv'),sep='\t',index=False,lineterminator='\n',float_format='%.12g')
 t=out['efectos'];print(t[t.holm16.notna()][['modelo','mes','prueba','perfil','n1','n0','genes','r','rho','p','p_sexo','holm16']].round(5).to_string(index=False),flush=True)
if __name__=='__main__':main()
