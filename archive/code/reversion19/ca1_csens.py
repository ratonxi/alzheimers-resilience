from ca1_contexto import *
from ca1_giro import prueba
from scipy.special import expit
from scipy.optimize import minimize
def model(z,y,areas=1):
 a=st(z)
 a=np.column_stack([np.ones(len(y)),a])
 def e(beta):
  p=a@beta
  loss=np.logaddexp(p,0)-y*p
  return loss.sum()+np.dot(beta[1:],beta[1:])*.5*areas, a.T@(expit(p)-y)+np.r_[0,beta[1:]*areas]
 fit=minimize(e,np.zeros(a.shape[1]),method='L-BFGS-B',jac=True)
 assert fit.success
 return expit(a@fit.x)
def wt(a,b,f):
 n=len(a)
 f=f/np.sum(f)
 x=a-np.sum(f[:,None]*a,axis=0)
 y=b-np.sum(f[:,None]*b,axis=0)
 return np.sum(f*np.einsum('ij,ij->i',x,y))*100/(1-f@f)
def prop(v,m,I):
 evt=coord(m)[1];idx=np.isin(np.arange(v['n']),I)
 var=np.column_stack([np.log(evt+1),np.log(v['snr']+.01),v['ml_keep_probability'],v['area'],v['center_x'],v['center_y']])
 var=np.where(np.isfinite(var),var,np.nanmedian(var,axis=0)[None,:])
 use=var.std(0)>1.e-10
 q=model(var[:,use],idx.astype(float))
 return q[I]
def getexact(w,u,n=999,seed=148):
 rng=np.random.default_rng(seed)
 ms=[cajamap(v,caja(w)) for v in w];p=[prop(v,m,h) for v,m,h in zip(w,ms,u)]
 data=[coord(m) for m in ms]
 a,b=[t[0][i] for t,i in zip(data,u)]
 N=len(a);K=np.arange(N)
 assert abs(wt(a,b,np.ones(N))-sim(a,b))<1e-8
 mscore=sim(a,b);res={}
 for k,y in [('s1',p[0]),('s3',p[1]),('ambos',p[0]*p[1])]:
  f=1/np.maximum(y,.08)
  res[k]=wt(a,b,f)
  res['efectivo_'+k]=np.sum(f)**2/(f@f)
 x=a-a.mean(0);y=b-b.mean(0)
 perm=np.argsort(rng.random((n,N)),axis=1)
 null=100*np.einsum('ij,nij->n',x,y[perm])/(N-1)
 res['p_nulo']=(np.sum(abs(null)>=abs(mscore)-1.e-12)+1)/(n+1)
 res['std_nulo']=np.std(null)
 res['z_mapa']=(mscore-np.mean(null))/res['std_nulo']
 for k in [6,12,20]:
  if N<k:continue
  # Una misma submuestra de k en los dos días, por repetición. Media como chequeo de invariancia.
  ind=perm[:,:k]
  aa=a[ind];bb=b[ind]
  y0=np.sum((aa-aa.mean(1,keepdims=True))*(bb-bb.mean(1,keepdims=True)),axis=(1,2))/(k-1)*100
  res['n'+str(k)]=y0.mean()
  res['n'+str(k)+'_std']=y0.std()
 return res
def modelo_f(d,y='f3'):
 res=[]
 base=['f1','ad','mk','am'];globaladj=base+['fem','edad']
 for k in ['interna1','interna301','interna601','interna1501','amplitud1','media1','activos1','mov1','areas_eff1','roi1','snr1','fepis1','max_area1']:
  for adj in [base,globaladj]:
   if d[k].std()<1e-9:continue
   r=regress(d,k,y,adj)
   res.append(dict(predictor=k,sexo='fem' in adj,**r))
 t=pd.DataFrame(res);t['holm']=holm(t.p)
 save(t,'cp_antes')
def sens():
 d=tab('cp_raton');src=catalogo('CPFE',False)
 res=[];weight=[];agg=[]
 for ii,(animal,td) in enumerate(src.groupby('raton')):
  w=[prep(leer(p)) for p in td.path];u=paired(w)
  rr=getexact(w,u,seed=43527+ii)
  weight.append(dict(raton=animal,**rr))
 save(weight,'cp_pesos')
 d=d.merge(pd.DataFrame(weight),on='raton',validate='one_to_one')
 for key in ['s1','s3','ambos','z_mapa','n6','mapa','tasas']:
  for crit,v in [('todas',d),('n12',d.query("npar>=12")),('n15',d.query("npar>=15")),('n20',d.query("npar>=20")),('n8',d.query("npar>=8"))]:
   agg.extend(dict(modo=crit,**s) for s in contrast(v,key))
   r=regress(v,key,'f3',['f1','ad','mk','am']);res.append(dict(criterio=crit,valor=key,**r))
 for modo,x in tab('cp_variantes').groupby('modo'):
  agg.extend(dict(modo=modo,**s) for s in contrast(x,'mapa'))
  vv=x.merge(d[['raton','f1','f3']],on='raton')
  r=regress(vv,'mapa','f3',['f1','ad','mk','am'])
  res.append(dict(criterio=modo,valor='mapa',**r))
 for kv in [['f1'],['fem','edad'],['npar'],['snr1','snr3'],['media1','media3'],['mov1','mov3'],['areas_eff1','areas_eff3'],['roi1','roi3'],['pareja_pct1','pareja_pct3'],['f1','f3'],['interna1','interna3'],['amplitud1','amplitud3'],['f1','npar','edad','fem','snr1','snr3']]:
  for key in ['mapa','tasas','cambio']:
   r=regress(d,'am',key,['ad','mk']+kv)
   agg.append(dict(modo=','.join(kv),valor=key,grupo='inter',prueba=r['p'],**r))
  if 'f3' not in kv:
   r=regress(d,'mapa','f3',list(dict.fromkeys(['f1','ad','mk','am']+kv)));res.append(dict(criterio=','.join(kv),valor='mapa',**r))
 save(agg,'cp_sensgrupo');save(res,'cp_sensrelacion')
 keep=[]
 s=tab('cp_sesiones')
 for ses,v in s.groupby('ses'):
  for k in ['tasa','snr','prob','area']:
   keep.append(dict(ses=ses,metrica=k,**prueba(v[k+'_pareja']-v[k+'_otra'])))
 g=pd.DataFrame(keep);g['holm8']=holm(g.p_media);save(g,'cp_seleccion')
 modelo_f(d)
def puente():
 d=tab('cp_raton')
 m=tab('ca1_raton').merge(tab('ca1_giros')[['raton','alineado13','alineadocomp','trans','ret_directo','ret']].rename(columns={'ret':'rot'}),on='raton')
 m=m.merge(tab('ca1_tasas').query('par==13')[['raton','rho']],on='raton')
 z=d.merge(m,on='raton',suffixes=['','_of'],validate='one_to_one').copy()
 assert len(z)==19 and (z.mk==z.mk_of).all() and (z.ad==z.ad_of).all() and (z.fem==z.fem_of).all()
 z['delta']=z.dia_of-z.dia-z.dias;assert (z.delta>0).all()
 save(z[['raton','ad','mk','delta']],'cp_orden')
 m=[]
 for x in ['mapa','tasas','cambio','f1','f3','interna1','media1','roi1']:
  for y in ['rho','s13','alineado13','alineadocomp','ret','rot','trans','cel','velocidad1']:
   r=regress(z,x,y,['ad','mk','am'])
   m.append(dict(precedente=x,despues=y,**r))
 t=pd.DataFrame(m);t['holm']=holm(t.p)
 save(t,'cp_comun')
if __name__=='__main__':sens();puente()
