from cv_tecnica import *
def read_case(year):
 d,x,y=plprep(year,'placas')
 t,a,b,m=sourcepl(year)
 # Controls only have non-plaque samples; require all samples measured in their group.
 s=pd.concat([a.loc[d.index],b],ignore_index=True)
 labels=geneview(s,m)
 j=labels.iloc[:len(d)].set_axis(d.index,axis=0);k=labels.iloc[len(d):].set_axis(t.index,axis=0)
 return t,j,k
def extract_material(w):
 return w[['senal','normada','corregida','sd','cuantiles','bins10','bins30','rango','mediana_centrada']]
def describe(w,serie,mode,material):
 info=['media','disp','iqr','pendiente','senal','sigma','mito','pre','post']
 return [dict(serie=serie,panel=mode,material=material,unidad=i,n=len(w),min=w[i].min(),p05=w[i].quantile(.05),med=w[i].median(),p95=w[i].quantile(.95),max=w[i].max(),r=w[i].corr(w.senal) if w[i].std()>1.e-10 else np.nan) for i in info]
def specific():
 pairs=[];dx=[];desc=[];omit=[];wsel=[]
 for yr in [2026,2025,2022]:
  d,x,y=read_case(yr)
  for mode in ['base','propia']:
   mix=pd.concat([x,y],ignore_index=True)
   A,B=chosen(mix,mode)
   mat=details(mix,A,B)
   p=mat.iloc[:len(x)].set_axis(x.index,axis=0);q=mat.iloc[len(x):].set_axis(y.index,axis=0)
   assert p.index.equals(d[d.alta].index)
   desc+=describe(p,yr,mode,'placa')+describe(q,yr,mode,'fuera')
   for group in d.dx.unique():
    ix=d.index[d.dx.eq(group)]
    desc+=describe(q.loc[ix],yr,mode,'vecina_'+group)
   for g in extract_material(p):
    for group in ['TODAS']+list(d.dx[d.alta].unique()):
     ix=x.index if group=='TODAS' else d.index[d.dx.eq(group)]
     v=(p.loc[ix,g]-q.loc[ix,g]).to_numpy()
     out=tp(v)
     if g in ['rango','sd','normada']:
      for k0 in ['cambio','cambio_li','cambio_ls']:out[k0]=np.nan
     pairs.append(dict(serie=yr,panel=mode,n1prot=len(A),n0prot=len(B),grupo=group,senal=g,**out))
   tasks=[]
   if yr==2026:
    tasks=[('MCI','AD','media'),('MCI','AD','diferencia'),('MCI','AD','placa'),('MCI','AD','vecina'),('Control','AD','vecina'),('Control','MCI','vecina')]
   elif yr==2025:tasks=[('Control',g,'vecina') for g in ['LOAD','EOAD','DS']]
   for f,z,material in tasks:
    j=d[d.dx.isin([f,z])].copy()
    j['libre']=j.dx.eq(f).astype(float)
    choose=lambda a,b: b.loc[j.index] if material=='vecina' else (a if material=='placa' else ((a+b.loc[a.index])/2 if material=='media' else a-b.loc[a.index]))
    m=choose(p,q)
    z0=choose(x,y)
    assert m.index.equals(j.index)
    controls={'sin':[]}
    if yr==2026:
     controls.update(basico=CORE0,tau=CORE0+['braak'],lesion=CORE0+['braak','cerad'])
    for how,c in controls.items():
     h=cleanfit(j,c,lot=False)
     if h is None:continue
     dd,W,fr=h;v=dd.libre.values
     sig=extract_material(m.loc[dd.index])
     r=run_matrix(sig.values,v,W)
     a=dict(serie=yr,panel=mode,material=material,contraste=f+'_'+z,n=len(dd),modelo=how,n1prot=len(A),n0prot=len(B),frac=fr)
     for i,g in enumerate(sig):
      u=routine(r.iloc[i],None)
      if g in ['rango','sd','normada']:
       for k0 in ['cambio','cambio_li','cambio_ls']:u[k0]=np.nan
      dx.append(dict(**a,senal=g,**u))
     if how!=('basico' if yr==2026 else 'sin'):continue
     if material not in ['media','vecina']:continue
     xb=z0.loc[dd.index];w=run_matrix(xb[A+B].to_numpy(),v,W)
     for i,g in enumerate(A+B):
      prv='I-IV' if g in A else 'V'
      wsel.append(dict(**a,grupo=prv,gen=g,media=xb[g].mean(),**routine(w.iloc[i],None)))
      rep=score(xb,[h for h in A if h!=g],[h for h in B if h!=g])
      test=run_matrix(rep.to_numpy()[:,None],v,W).iloc[0]
      omit.append(dict(**a,grupo=prv,gen=g,**routine(test,None)))
   print(yr,mode,len(A),len(B),flush=True)
 a,z=syn_data()
 for mode in ['base','propia']:
  A,B=chosen(z,mode);m=details(z,A,B)
  desc+=describe(m,2021,mode,'p2')
 for vals,k in [(pairs,'dentro'),(dx,'entre'),(desc,'datos'),(wsel,'proteinas'),(omit,'omite')]:save(vals,'cv_placa_'+k)
 g=pd.DataFrame(dx).query("panel=='base' and ((material=='media' and modelo=='basico') or (material=='vecina' and modelo=='sin' and contraste.str.startswith('Control')))",engine='python')
 print(g.pivot(index='senal',columns='contraste',values='r').round(3).to_string())
 print(pd.DataFrame(pairs).query("grupo=='TODAS' and panel=='base'").pivot(index='senal',columns='serie',values='positivos').to_string())
 print(report(pd.DataFrame(desc).query("panel=='base' and unidad=='pendiente'"),'serie material n min med max r',4))
if __name__=='__main__':specific()
