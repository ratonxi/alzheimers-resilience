from pathlib import Path
import numpy as np,pandas as pd,json
from scipy import stats
from statsmodels.stats.multitest import multipletests
from tejido import pre,post
P=Path(__file__).resolve().parent
data=P/'entrada';out=P/'resultados';out.mkdir(exist_ok=True)
def write(t,name):
 pd.DataFrame(t).to_csv(out/(name+'.csv'),encoding='utf-8-sig',decimal=',',sep=';',index=False,float_format='%.10g')
def read(t):return pd.read_csv(data/(t+'.csv'))
def std(x,t):
 v=x[t];m=v.std(axis=0)
 return (x-v.mean(axis=0))/np.where(m>1e-10,m,1)
def des(frame,col):
 return np.column_stack([np.ones(len(frame)),std(frame[col].to_numpy(float),np.arange(len(frame)))])
def resid(X,y):return y-X@(np.linalg.pinv(X)@y)
def partial(y,v,cov):
 c=np.array(cov);df=len(y)-np.linalg.matrix_rank(c)-1
 b=resid(c,np.asarray(v));h=resid(c,np.asarray(y))
 r=h@b/np.sqrt((h@h)*(b*b).sum(axis=0))
 p=2*stats.t.sf(abs(r)*np.sqrt(df/np.maximum(1e-12,1-r**2)),df)
 return r,p
def ci(r,df):return np.tanh(np.arctanh(r)+np.array([-1,1])*1.96/np.sqrt(df-1))
def adjust(ps,how='holm'):return multipletests(ps,method=how)[1]
def matrix(data,kk,fs=None,lam=.1):
 u=data[kk].to_numpy(float);n=len(data);idx=np.arange(n);H=np.zeros((n,n))
 assert np.isfinite(u).all()
 if fs is None:fs=[[j] for j in idx]
 for v in fs:
  t=np.setdiff1d(idx,v)
  X=np.column_stack([np.ones(n),std(u,t)]);C=X[t]
  penalty=np.eye(C.shape[1])*lam*len(t);penalty[0,0]=0
  H[np.ix_(v,t)]=X[v]@np.linalg.solve(C.T@C+penalty,C.T)
 assert np.allclose(H.sum(axis=1),1) and np.allclose(H.diagonal(),0)
 return H
def gain(y,H,F):
 return 1-((y-F@y)**2).sum(axis=0)/((y-H@y)**2).sum(axis=0)
def pperm(y,C,H,F,rng,n=9999):
 R=resid(C,y)
 nv=rng.permuted(np.broadcast_to(R,(n,len(y))),axis=1).T+(y-R)[:,None]
 ng=gain(nv,H,F);obs=gain(y,H,F)
 return (1+sum(ng>=obs-1e-12))/(n+1)

def score(frame,y,v,cov,name,rng=None):
 f=frame[['id',y,v]+cov].dropna().reset_index(drop=True)
 n=len(f);Y=f[y].to_numpy(float);X=f[v].to_numpy(float)
 C=des(f,cov);r,p=partial(Y,X,C)
 df=n-np.linalg.matrix_rank(C)-1
 low,high=ci(r,df)
 R=f.drop(columns=['id']).rank()
 rho=partial(R[y],R[v],des(R,cov))[0]
 H=matrix(f,cov);F=matrix(f,cov+[v]);pred0=H@Y;pred1=F@Y
 omit=[]
 for j in range(n):
  t=np.arange(n)!=j;omit.append(partial(Y[t],X[t],C[t])[0])
 row=dict(test=name,predictor=v,outcome=y,n=n,r=r,lo=low,hi=high,p=p,rho=rho,min_r=min(omit),max_r=max(omit),
         ahorro=100*gain(Y,H,F),rmse0=np.mean((Y-pred0)**2)**.5,rmse=np.mean((Y-pred1)**2)**.5,mae0=np.abs(Y-pred0).mean(),mae=np.abs(Y-pred1).mean(),
         p_perm=pperm(Y,C,H,F,rng) if rng is not None else np.nan,covariables=' '.join(cov))
 points=pd.DataFrame(dict(test=name,id=f.id,x=X,y=Y,x_aj=resid(C,X),y_aj=resid(C,Y),pred0=pred0,pred1=pred1,r_sin_persona=omit))
 return row,points
age=['edad','mujer'];lk=['mht11','mujer','braak','thal'];sl=age+['rapido'];cn=sl+['fp']
def main():
 a=read('eeg');A=a[a.Group=='A'].copy()
 l=read('lothian')
 rng=np.random.default_rng(126031)
 tests=[(l,'mht70','par_t',lk,'Lothian'),(A,'MMSE','rapido',age,'Ritmo'),(A,'MMSE','fp',sl,'Frontal'),(A,'MMSE','tp',cn,'Temporal'),(A,'MMSE','vis',sl,'Visual')]
 rows,pts=zip(*(score(*t,rng) for t in tests))
 r=pd.DataFrame(rows);r['holm']=adjust(r.p);r['holm_perm']=adjust(r.p_perm)
 write(r,'principales');write(pd.concat(pts),'puntos')
 print(r[['test','n','r','lo','hi','p','holm','rho','min_r','max_r','ahorro','rmse0','rmse','p_perm','holm_perm']].round(4).to_string(index=False))
 checks=[];obs=[]
 def check(*args):
  rr,pp=score(*args);checks.append(rr);obs.append(pp)
 for code,sub in [('todas',a),('A+C',a[a.Group!='F']),('F',a[a.Group=='F']),('A',A)]:
  for v,k in [('rapido',age),('fp',sl),('tp',cn),('vis',sl)]:check(sub,'MMSE',v,k,code+'_'+v)
 for k in ['at','alpha','lenta']:check(A,'MMSE',k,age,'A_'+k)
 for k in ['vis15','vis20','falso','neta','fro']:check(A,'MMSE',k,sl,'A_'+k)
 check(A[A.musculo<250],'MMSE','vis',sl,'A_filtrado')
 check(A[(A.ojos15==2)&(A.ojos20==2)],'MMSE','vis',sl,'A_ojos')
 check(A,'MMSE','vis',age,'A_visual_simple')
 check(A,'MMSE','rapido',age+['seg','limpias'],'A_duracion')
 check(A,'MMSE','fp',sl+['frontal','posterior'],'A_potencia')
 A['interaccion']=(A.fp-A.fp.mean())*(A.tp-A.tp.mean())
 check(A,'MMSE','interaccion',cn+['tp'],'A_interaccion')
 for j in ['1','2']:
  for k,cc in [('rapido',age),('fp',age+['rapido'+j]),('tp',age+['rapido'+j,'fp'+j])]:
   check(A,'MMSE',k+j,cc,'A_'+k+j)
 for k in ['par_v','total_t','pre_t','post_t','frac_t']:check(l,'mht70',k,lk,'L_'+k)
 for add in [['total_t'],['ab_t','pt_t'],['edad','pmi'],['par_v']]:check(l,'mht70','par_t',lk+add,'L_mas_'+add[0])
 check(l,'mht70','par_t',['mht11','mujer','ab_t','pt_t'],'L_local')
 check(l[l.dem==0],'mht70','par_t',lk,'L_sin_dem')
 check(l,'g','par_t',lk,'L_g')
 check(l,'mht3','par_t',['mht1','mujer','braak','thal'],'L_76')
 write(checks,'sensibilidad');write(pd.concat(obs),'puntos_secundarios')
 print(pd.DataFrame(checks)[['test','n','r','p','ahorro']].round(3).to_string(index=False))
 val=[]
 for sub,f in [('A',A),('C',a[a.Group=='C']),('F',a[a.Group=='F'])]:
  for key in ['rapido','fp','tp','vis']:
   u,v=(key+'1',key+'2') if key!='vis' else ('vis15','vis20')
   D=f[[u,v]].dropna()
   rr,pp=stats.spearmanr(D[u],D[v])
   val.append(dict(grupo=sub,medida=key,n=len(D),rho=rr,p=pp,media=f[key].mean(),mediana=f[key].median()))
  D=f[['vis','falso','neta']].dropna()
  val.append(dict(grupo=sub,medida='control',n=len(D),rho=np.nan,p=stats.wilcoxon(D.neta).pvalue,media=D.neta.mean(),mediana=D.neta.median(),positivos=(D.neta>0).sum(),real=D.vis.median(),referencia=D.falso.median()))
 write(val,'fiabilidad')
 print(pd.DataFrame(val).head(5).round(3).to_string(index=False))
if __name__=='__main__':main()
