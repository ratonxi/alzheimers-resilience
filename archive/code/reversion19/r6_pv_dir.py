from r6_pv import *
TRIAL={'Aumento':(3,['1e','1g','1h'],[5,8]),'Disminucion':(9,['ED2h','ED2j','ED2k'],[7,7]),'Control':(8,['ED1e','ED1g','ED1h'],[3,3]),'VGF':(16,['ED9i','ED9k','ED9l'],[4,4])}
EX='log_EI log_frecuencias log_carga'.split()
def obs(i,s,j):
 a=array(i,s)
 return [r[4*j:4*j+3]for r in a if type(r[4*j+1]) in [float,int]]
def read(trial,j):
 i,names,k=TRIAL[trial]
 e,u,c=[obs(i,s,j) for s in names]
 CE,CI,R=np.array(c,float).T
 assert np.allclose(CE/(CE+CI),R,atol=1.e-12)
 def idx(rows):
  a=[re.search(r'(20\d\d_\d\d_\d\d)_(\d{4})',r[0]) for r in rows]
  return np.array([v[1] for v in a]),np.array([int(v[2]) for v in a])
 dt,a=idx(e);rt,b=idx(u)
 assert np.array_equal(dt,rt) and np.array_equal(dt,np.sort(dt)) and len(dt)==len(CE)
 fe,fi=[np.array([v[2]for v in z])for z in [e,u]]
 d=pd.DataFrame(dict(prop_E=R,EI=CE/CI,log_EI=np.log(CE/CI),log_frecuencias=np.log(fe/fi),log_carga=np.log((CE/fe)/(CI/fi)),log_E=np.log(CE),log_I=np.log(CI),log_fE=np.log(fe),log_fI=np.log(fi),log_cE=np.log(CE/fe),log_cI=np.log(CI/fi),fE=fe,fI=fi))
 assert np.allclose(d.log_EI,d.log_frecuencias+d.log_carga)
 assert all(len(set(a[dt==z]))==len(a[dt==z]) for z in set(dt))
 assert all(len(set(b[dt==z]))==len(b[dt==z]) for z in set(dt))
 if trial!='VGF':assert len(set(dt))==k[j]
 return dt,d,k[j]
def mat(w,dd,k,mode):
 if mode=='filas':return w[None,:]
 if k==len(set(dd)):
  return np.stack([w[dd==x].mean(axis=0) for x in sorted(set(dd))],axis=0)[None,:,:]
 pp=parts(len(dd));keep=np.ones(len(pp),bool)
 for ix,x in enumerate(dd):keep&=(pp[:,dd!=x]!=pp[:,ix,None]).all(axis=1)
 if mode=='contigua':keep&=np.all(np.diff(pp,axis=1)>=0,axis=1)
 pp=pp[keep]
 return np.stack([(m@w)/m.sum(axis=1)[:,None] for m in [pp==z for z in range(k)]],axis=1)
def analyze(a,b,e=None,f=None):
 # a y b son respectivamente prueba y control en cada reparto.
 # Si se aportan e y f, restar la diferencia propia de la segunda serie.
 aa=a.mean(axis=1)[:,None,:];bb=b.mean(axis=1)[None,:,:];delta=aa-bb
 v1=a.var(axis=1,ddof=1)[:,None,:]/a.shape[1];v2=b.var(axis=1,ddof=1)[None,:,:]/b.shape[1]
 den=v1**2/(a.shape[1]-1)+v2**2/(b.shape[1]-1);s=v1+v2
 if e is not None:
  assert len(e)==len(f)==1
  delta-=e[0].mean(axis=0)-f[0].mean(axis=0)
  for z in [e[0],f[0]]:
   v=z.var(axis=0,ddof=1)/len(z)
   s+=v;den+=v**2/(len(z)-1)
 df=s*s/den;se=np.sqrt(s);p=stats.t.sf(abs(delta/se),df)*2
 m=stats.t.ppf(.975,df)*se
 assert np.allclose(delta[:,:,2],delta[:,:,3]+delta[:,:,4])
 return dict(efecto=delta,p=p,li=delta-m,ls=delta+m)
def bounds(t,mode,cols,a,b,extra=None):
 v=analyze(a,b,*(extra or ()))
 sel=np.array([cols.index(k) for k in EX])
 H=np.apply_along_axis(holm,2,v['p'][:,:,sel])
 rows=[]
 for j,g in enumerate(cols):
  m=dict(serie=t,modo=mode,medida=g,n1=a.shape[1],n0=b.shape[1],repartos=len(a)*len(b))
  if g in EX:
   q=H[:,:,EX.index(g)]
   m.update(holm_min=q.min(),holm_max=q.max())
  for k,o in v.items():m[k+'_min']=o[:,:,j].min();m[k+'_max']=o[:,:,j].max()
  if g.startswith('log_'):m['pct_min']=100*np.expm1(m['efecto_min']);m['pct_max']=100*np.expm1(m['efecto_max'])
  rows.append(m)
 return rows
def run():
 rows=[];free=[];links=[]
 for mode in ['filas','fecha','contigua']:
  mats={}
  for trial in TRIAL:
   for j in [0,1]:
    dd,d,k=read(trial,j);cols=list(d)
    m=mat(d.to_numpy(),dd,k,mode)
    mats[trial,j]=m
    if mode=='filas':
     for g in d:
      x=d[g].to_numpy()
      lo,hi=minmean(x,k)
      if len(x) in [7,9] and k==4:
       u=assign(x,dd,'libre').mean(axis=1)
       assert np.allclose([lo,hi],[u.min(),u.max()])
      free.append(dict(serie=trial,brazo=j,medida=g,n=len(x),fechas=len(set(dd)),animales=k,media=x.mean(),minimo=lo,maximo=hi))
    if mode=='fecha':
     # Puede cambiar el emparejamiento entre registros compatibles con la misma fecha.
     for v,w,g in [('log_fE','log_fI','log_frecuencias'),('log_E','log_I','log_EI')]:
      # Cota exterior que incluso admite repartos diferentes de E e I por fecha.
      r=m.mean(axis=1);x=r[:,cols.index(v)];y=r[:,cols.index(w)]
      links.append(dict(serie=trial,brazo=j,medida=g,minimo=min(x)-max(y),maximo=max(x)-min(y)))
   a,b=mats[trial,1],mats[trial,0]
   rows.extend(bounds(trial,mode,cols,a,b))
  for j in ['VGF','Disminucion','Control']:
   rows.extend(bounds(j+'-Aumento',mode,cols,mats[j,1],mats[j,0],(mats['Aumento',1],mats['Aumento',0])))
 o=write(rows,'r6_pv_direccion')
 def extrema(x):
  d=pd.DataFrame(x).set_index(['serie','brazo','medida'])
  a=d.xs(1,level=1);b=d.xs(0,level=1)
  m=pd.DataFrame(dict(dif_min=a.minimo-b.maximo,dif_max=a.maximo-b.minimo))
  for g in m.loc['VGF'].index:
   z=m.loc[('VGF',g)]
   base=m.loc[('Aumento',g)]
   m.loc[('VGF-Aumento',g),:]=[z.dif_min-base.dif_max,z.dif_max-base.dif_min]
  return m.reset_index()
 ex=write(extrema(free),'r6_pv_direccion_libre')
 ext=write(extrema(links),'r6_pv_direccion_separada')
 z=o[(o.modo=='fecha')&o.medida.isin(EX+['prop_E'])&o.serie.isin(['VGF','Aumento','Disminucion','Control','VGF-Aumento'])]
 print(z['serie medida repartos efecto_min efecto_max li_min ls_max p_min p_max holm_max'.split()].round(5).to_string(index=False),flush=True)
 print(ext.round(5).to_string(index=False),flush=True)
if __name__=='__main__':run()
