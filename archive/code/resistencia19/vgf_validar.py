from vgf_humano import *
from itertools import combinations,permutations
def permutations_blocked(x,y,cov,groups,seed=217,num=19999):
 # Permutar residuos del desenlace dentro de los lotes. Defensas complementarias a los intervalos HC3.
 h,_=proj(cov);a=h@x;b=h@y
 s=abs(unorm(a)@unorm(b));rng=np.random.default_rng(seed)
 aidx=[np.where(groups==g)[0] for g in np.unique(groups)]
 exceed=0
 for j in range(0,num,1000):
  perm=np.broadcast_to(b,(min(num-j,1000),len(b))).copy()
  for k in aidx:perm[:,k]=rng.permuted(perm[:,k],axis=1)
  exceed+=int((np.abs(unorm(perm@h,1)@unorm(a))>=s-1.e-10).sum())
 return (1+exceed)/(1+num)
def replication(t,X):
 # El contraste de las medias de grupo puede cambiar con las covariables. Comparar directamente con los coeficientes publicados.
 f=sheet(13).iloc[10:]
 a=pd.read_csv(D/'literatura/41598_2024_57104_MOESM4_ESM.csv')
 a=a[a.contrasts.str.endswith('Resilient_Dementia')].set_index('FullPeptide')
 print('articulo',a.shape,flush=True)
 assert len(a)==3696
 w=f.A.isin(a.index)
 X0=X.loc[:,w].to_numpy();target=a.loc[f.A[w],'estimate'].to_numpy()
 assert np.isfinite(target).all()
 res=[]
 for controls,col in [('sin',[]),('edad',['edad']),('edad_sexo',['edad','mujer']),('lote',['lote']),('completo',['edad','mujer','lote'])]:
  z=pd.get_dummies(t.grupo,dtype=float)
  if col:z=pd.concat([z,pd.get_dummies(t[col],drop_first=True,dtype=float)],axis=1)
  beta=(np.linalg.pinv(z)@X0)
  diff=beta[list(z.columns).index('Resilient')]-beta[list(z.columns).index('Dementia')]
  # La escala de otras publicaciones puede ser estandarizada.
  for scale,value in [('original',diff),('tipificada',diff/X0.std(axis=0,ddof=1))]:
   res.append([controls,scale,len(diff),np.corrcoef(value,target)[0,1],(value*target>0).mean(),np.median(abs(value-target)),max(abs(value-target))])
 df=pd.DataFrame(res,columns=['control','escala','n','r','igual_signo','mediana_error','max_error']);save(df,'vgf_cotejo');print(df.nlargest(2,'r').to_string(index=False),flush=True)
def robustness(t,F,X,genes):
 checks=[];scores=[];pos=[]
 for name,w in [('total',t.index>=0),('patologia',t.lesion==1),('sin_patologia',t.lesion==0)]+[(s,t.grupo==s) for s in t.grupo.unique()]:
  z=t[w].reset_index(drop=True);v=F[w].reset_index(drop=True)
  c=covars(z,[],True)
  for ctrl in ['cruda','grupo','sinapsis','completo','rangos']:
   cv=c if ctrl!='cruda' else np.empty((len(c),0))
   if ctrl=='sinapsis':cv=cv.assign(sinapsis=z.sinapsis)
   if ctrl=='completo':cv=cv.assign(sinapsis=z.sinapsis,estructura=z.estructura,graninas=z.graninas)
   x=z.SST14.rank().to_numpy() if ctrl=='rangos' else z.SST14.to_numpy()
   y=v.rank() if ctrl=='rangos' else v
   h,_=proj(cv)
   cor=unorm(h@x)@unorm(h@y.to_numpy())
   k=v.columns.get_loc('VGF')
   beta=linear(x,y.VGF.to_numpy(),cv)
   num=19999 if name in ['total','patologia'] else 4999
   pp=permutations_blocked(x,y.VGF.to_numpy(),cv,z.lote.to_numpy(),num=num)
   checks.append([name,ctrl,*beta,pp,int(1+(cor>cor[k]+1.e-12).sum()),int(1+(abs(cor)>abs(cor[k])+1.e-12).sum())])
  if name!='total':continue
  mat=X.loc[:,genes=='VGF']
  h,_=proj(c)
  v1=unorm(h@x)
  for code,ix in [('azul',np.arange(0,37,2)),('verde',np.arange(1,37,2))]:
   ss=index(mat.iloc[:,ix])
   scores.append([code,*linear(t.SST14,ss,c)])
  # Especificidad respecto de otros fragmentos y de subconjuntos de igual tamaño.
  f=sheet(13).iloc[10:]
  ids=np.array([hashlib.sha256(z.encode('utf8')).hexdigest()[:16] for z in f.A])
  for mode,conf in [('grupo',c),('sinapsis',c.assign(sinapsis=t.sinapsis)),('graninas',c.assign(graninas=t.graninas))]:
   h,df=proj(conf);r=unorm(h@t.SST14.to_numpy())@unorm(h@X.to_numpy())
   ix=genes!='SST'
   p=2*stats.t.sf(abs(r)*np.sqrt((df-1)/np.maximum(1.-r*r,1e-14)),df-1)
   q=pd.DataFrame({'gen':genes[ix].to_numpy(),'id':ids[ix],'r':r[ix],'p':p[ix],'q':bh(p[ix]),'ajuste':mode})
   q['orden']=q.r.rank(ascending=False,method='min').astype(int);pos.append(q)
 out=pd.DataFrame(checks,columns=['grupo','control']+fields+['p_lote','orden','orden_abs'])
 out['q']=bh(out.p_lote);save(out,'vgf_robusto')
 save(pd.DataFrame(scores,columns=['mitad']+fields),'vgf_mitades')
 p=pd.concat(pos);save(p,'vgf_individual')
 print(out[out.control.isin(['grupo','rangos'])][['grupo','control','n','r','p_lote','orden','orden_abs']].round(5).to_string(index=False),flush=True)
 print(p[p.gen=='VGF'].groupby('ajuste').agg(n=('id','size'),positivos=('r',lambda y:(y>0).sum()),q05=('q',lambda y:(y<.05).sum()),mediana=('r','median'),minimo=('r','min'),mayor=('r','max'),orden=('orden','min')).to_string())
def group_test(h,f):
 results=[]
 for name,z,cols in [('BA39',h[h.lesion==1].copy(),['VGF','SST14']),('LCR',f[f.grupo.isin(['AD-Resilient','AD_DEM'])].copy(),['VGF','VGF_80'])]:
  x=z.grupo.isin(['AD-Resilient','Resilient']).to_numpy().astype(float)
  for k in cols:
   y=z[k].to_numpy();g=z.lote.to_numpy()
   c=covars(z).to_numpy(float)
   pp=permutations_blocked(x,y,c,g,num=49999)
   out=[]
   for b in np.unique(g):
    rows=g!=b;out.append(linear(x[rows],y[rows],covars(z[rows]))[1])
   results.append([name,k,len(z),pp,min(out),max(out),linear(x,stats.rankdata(y),c)[4]])
 df=pd.DataFrame(results,columns=['fuente','variable','n','p_lote','min_sin_lote','max_sin_lote','p_rango_hc3'])
 save(df,'vgf_lotes');print(df.round(5).to_string(index=False))
if __name__=='__main__':
 t,F,X,genes,kept=prepare();f=csf();replication(t,X);robustness(t,F,X,genes);group_test(t,f)
