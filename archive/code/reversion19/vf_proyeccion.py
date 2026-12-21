"""Matriz de errores para contrastes de señales completas. Solo productos cruzados.
No se completan sujetos ni factores ausentes en las tablas."""
from vf_tablas import *
from vf_pep_persona import loadq,gr,pre,p5,cg,struct
def suff(Q,Y):
 # Q: diseño público [D,F,R,intercepto,...]. Solo se usa su resumen de productos cruzados.
 inv=np.linalg.inv(Q.T@Q)
 coef=(inv@(Q.T@Y))
 E=Y-Q@coef
 return inv[:3,:3],coef[:3],E
def unit(K0,delta,s,ii):
 """K contiene submatriz en las unidades del diseño, antes de multiplicar por sigma²."""
 U,R,_=np.linalg.svd(delta[:,ii],full_matrices=False)
 assert R[-1]<max(1.,R[0])*1.e-10 and R[1]>R[0]*1.e-5
 n=U[:,-1];a,b,x,y=square(s[:,ii])
 scale=np.median(s[:5,ii]**2/s[:1,ii]**2,axis=1)
 K=np.diag(scale[:3]);K[0,1:]=K[1:,0]=(1.+scale[1:3]-scale[3:])/2.
 K*=float((K0[0]@n)/(K[0]@n))
 k1=(K0-K)[1]@n/n[2];k2=(K0-K)[2]@n/n[1]
 assert abs(k1-k2)<1e-8
 K[1,2]=K[2,1]=(k1+k2)/2.
 ev=np.linalg.eigvalsh(K-K0)
 assert abs(ev[0])<1e-8 and ev[1]>1.e-8
 return K,R
def invert_summaries(K0,simple,E,est,s,other,t,n0,cal):
 # Sin las dos columnas extra. Delta solo contiene 3 x p efectos de clase.
 delta=est[:3]-simple
 K,G=unit(K0,delta,s,cal)
 U=np.linalg.pinv(K-K0,rcond=1e-9,hermitian=True)
 # Cota y verificaciones sobre todos los péptidos, incluyendo la reserva ajena a la calibración.
 errors={}
 errors['tercero']=G[-1]
 errors['correccion_edad']=abs((K-K0)@U@delta-delta).max()
 diag=(E*E).sum(axis=0)-(delta*(U@delta)).sum(axis=0)
 V=np.sqrt(np.diag(L@K@L.T)[:,None]*diag/(n0-8))
 errors['ee_clase']=np.abs(V[:5]-s[:5]).max()
 D_inv=np.linalg.inv(K)
 rest=diag+(est[:3]*(D_inv@est[:3])).sum(axis=0)
 # SSE del modelo con solo las variables de ajuste. Debe coincidir en los dos modelos.
 P=np.c_[other[0]**2,other[1]**2,2*other[0]*other[1],(n0-7)*t[0]**2]
 a,b,c,d=np.linalg.lstsq(P[cal],rest[cal],rcond=None)[0]
 M=np.array([[a,c],[c,b]])
 W=np.linalg.inv(M)
 assert np.linalg.eigvalsh(M)[0]>0
 errors['escala_continua']=abs(W[0,0]*d-1)
 errors['residuo']=np.max(abs((P@np.array([a,b,c,d])-rest)/rest))
 vc=np.sqrt(np.diag(W)[:,None]*(rest-(other*(M@other)).sum(axis=0))/(n0-7))
 errors['ee_continuo']=np.max(abs(vc-t))
 assert max(errors.values())<1.e-7,errors
 return SimpleNamespace(K0=K0,K=K,W=W,M=M,D=D_inv,V=V,errors=errors,delta=delta,U=U,E=E,est=est[:3],other=other,n=n0)
def residues(z,B):
 # B: formas por contrastes de interés. No se estiman covariables por participante.
 e=z.E@B
 delta=z.delta@B
 t=z.est@B
 s=z.other@B
 a=(e*e).sum(axis=0)-(delta*(z.U@delta)).sum(axis=0)
 l=a+(t*(z.D@t)).sum(axis=0)
 b=l-(s*(z.M@s)).sum(axis=0)
 assert np.all(a>0) and np.all(b>0)
 return a,b,t,s
def details(descriptor,B,keys):
 z=descriptor
 a,b,t,s=residues(z,B)
 statsrows=[]
 comp=np.vstack([L,.5*(L[4]-L[1]),L[4]+L[1]])
 names=NAMES+['sana_media','interaccion']
 for tag,C,H,co,ss,df,labels in [('grupos',comp,z.K,t,a,z.n-8,names),('continuo',np.eye(2),z.W,s,b,z.n-7,TERM)]:
  est=C@co
  ee=np.sqrt(np.diag(C@H@C.T)[:,None]*ss/df)
  value=est/ee
  p=2*stats.t.sf(abs(value),df)
  crit=stats.t.ppf(.975,df)
  for j,label in enumerate(labels):
   statsrows.append(pd.DataFrame(dict(panel=keys,modelo=tag,contraste=label,b=est[j],ee=ee[j],li=est[j]-crit*ee[j],ls=est[j]+crit*ee[j],p=p[j],n=z.n,gl=df,holm=holm(p[j]),bh=bh(p[j]))))
 x=pd.concat(statsrows,ignore_index=True)
 x['holm_todo']=holm(x.p)
 x['bh_todo']=bh(x.p)
 return x
def basis(genes):
 groups={'VGF':['VGF'],'SST14':['SST'],'SCG2':['SCG2'],'SCG3':['SCG3'],'TAC1':['TAC1'],'CCK':['CCK'],'NPY':['NPY'],'SCG':cg,'PRE':pre,'estructura':struct,'CHGA':['CHGA'],'CHGB':['CHGB'],'enzimas':['PCSK1','PCSK2'],'cuatro':['SST','CCK','NPY','TAC1'],'graninas':gr}
 w=pd.DataFrame(index=genes.index)
 for key,v in groups.items():
  have=[j for j in v if genes.eq(j).any()]
  assert len(have)
  w[key]=sum((genes==j).astype(float)/genes.eq(j).sum() for j in have)/len(have)
 for p,names in [('VGF',['SCG','SCG2','SCG3','PRE','graninas','estructura']),('SST14',['SCG','SCG2','SCG3','PRE','VGF','estructura']),('TAC1',['SCG','PRE']),('cuatro',['SCG','PRE']),('SCG',['PRE','estructura'])]:
  for s in names:w[p+'_'+s]=w[p]-w[s]
 w['VGF_SST_TAC1_resto']=(w.VGF+w.SST14+w.TAC1)/3.-(w.CCK+w.NPY)/2.
 w['VGF_CCK_NPY_TAC1_SST']=w.VGF-w.cuatro
 assert np.isfinite(w.values).all()
 return w
def group_public(m,x,f,d):
 t=f.set_index('codigo').loc[d.keys]
 assert t.id_pub.tolist()==d.ids.id_pub.tolist()
 full=d.n==102
 genes=t.loc[full,'gen'].where(t.loc[full,'unica'],'*')
 assert len(genes)==1727 and t.loc[full].query("gen=='SST'").id_pub.tolist()==['SST_AGCK_14']
 z=x.copy();z.columns=f.codigo
 Y=z.loc[:,genes.index].to_numpy(dtype=float)
 c=(m.clase.to_numpy()[:,None]==['Dementia','Frail','Resilient']).astype(float)
 Q=np.c_[c,np.ones(len(m)),m.mujer,m.edad-m.edad.mean()]
 # AD manual vs lineal y mínimos cuadrados frente al original.
 K0,simple,E=suff(Q,Y)
 test=np.arange(len(genes))
 coef=d.c[:,full];st=d.s[:,full];bet=d.b[:,full];et=d.e[:,full]
 args=K0,simple,E,coef,st,bet,et,len(m)
 models=[]
 for take in [test[:128],test[-128:],test[::5],test]:
  models.append(invert_summaries(*args,take))
 zr=models[-1]
 for zz in models:
  assert max(abs(zz.K-zr.K).max(),abs(zz.W-zr.W).max())<1.e-9
 return genes,zr,models
def test_synthetic(seed):
 rng=np.random.default_rng(seed);n=102;p=237
 cls=np.repeat([0,1,2,3],[26,25,26,25])
 A=(cls[:,None]==[1,2,3]).astype(float);X=np.c_[A,np.ones(n),rng.normal(size=(n,2))]
 om=rng.normal(size=(n,2))+.4*A[:,1:]
 Ct=rng.normal(size=(n,2))-.6*A[:,0:2]
 Xc=np.c_[A,X[:,3:],om];Xk=np.c_[Ct,X[:,3:],om]
 Y=rng.normal(size=(n,p))+Xc@rng.normal(size=(Xc.shape[1],p))
 V=rng.normal(size=(p,48));V/=np.linalg.norm(V,axis=0)
 def fit(Q,Y,co):
  s=np.linalg.lstsq(Q,Y,rcond=None)[0];res=Y-Q@s
  df=len(Q)-len(s)
  k=np.linalg.inv(Q.T@Q)[:co.shape[1],:co.shape[1]]
  se=np.sqrt(np.diag(co@k@co.T)[:,None]*np.sum(res**2,axis=0)/df)
  return co@s[:co.shape[1]],se,k
 b,s,K=fit(Xc,Y,L);c,e,W=fit(Xk,Y,np.eye(2))
 z=invert_summaries(*suff(X,Y),b[:5],s[:5],c,e,n,np.arange(35))
 st=details(z,V,np.arange(V.shape[1]));err=abs(z.V-s).max()
 assert max(abs(K-z.K).max(),abs(W-z.W).max(),err)<1.e-8
 h,j,_=fit(Xc,Y@V,L)
 q,k,_=fit(Xk,Y@V,np.eye(2))
 def cmp(col):return st[st.contraste.isin(NAMES+TERM)][col].to_numpy()
 bb=abs(cmp('b')-np.r_[h.ravel(),q.ravel()]).max()
 ss=abs(cmp('ee')-np.r_[j.ravel(),k.ravel()]).max()
 assert max(ss,bb)<1.e-7
 return dict(prueba=seed,formas=p,combinaciones=V.shape[1],maximo_coeficiente=bb,maximo_error_estandar=ss,max_ee_formas=err)
def run_project(src,out):
 m,x,f,a,b=loadq(src)
 d=matrix(a,b)
 genes,z,models=group_public(m,x,f,d)
 sl,sh,method,report,diag,er=rebuild(d)
 sr=abs(z.V[5]-sl[d.n==102]).max()
 assert sr<1.e-9
 w=basis(genes)
 u=details(z,w.to_numpy(),w.columns)
 zz=w.copy()
 zz.insert(0,'simbolo',genes.values);zz.insert(0,'id_pub',d.ids.loc[d.n==102,'id_pub'].values)
 ctl=[test_synthetic(k)for k in range(20)]
 save0(pd.DataFrame(ctl),out,'modelos_simulados')
 save0(pd.DataFrame([dict(calibracion=n,**v.errors,entre_metodos=sr)for v,n in zip(models,['primeras128','ultimas128','una_de_cinco','todas'])]),out,'modelos_pruebas')
 save0(zz.loc[w.ne(0).any(axis=1)],out,'modelos_pesos')
 save0(u,out,'modelos_balance')
 return z,w,u,d,genes
if __name__=='__main__':
 z,w,u,d,genes=run_project([Path('fuentes'),Path('../resistencia19/literatura')],Path('res'))
 show=u[u.contraste.isin(['Resilient_Dementia','Frail_Control','interaccion','sana_media','cogn_global_lv','gpath']) & u.panel.isin(['SST14','VGF','SCG','SST14_SCG','VGF_SCG','VGF_PRE','VGF_SST_TAC1_resto'])]
 print(show.pivot(index='panel',columns='contraste',values=['b','p']).round(5).to_string())
