from mibi_leer import *
from scipy import stats
def coarsen(v,w):
 n=(v.shape[0]//w)
 return v[:n*w,:n*w].reshape(n,w,n,w).mean((1,3),dtype=float)
def local(x,y,m,idx,weights):
 k=idx.max()+1;den=np.bincount(idx,minlength=k)
 u=np.bincount(idx,x,minlength=k);v=np.bincount(idx,y,minlength=k)
 exp=np.nansum(u*v/np.maximum(den,1))/x.sum()
 return exp,((den>1)*u).sum()/x.sum()
def het(X,Y):
 if X.sum()==0:return np.nan
 return (X*Y).sum()/X.sum()
def part(X,Y,Q=[]):
 n=len(X)
 A=np.column_stack([np.ones(n)]+list(Q))
 C=np.column_stack([X,Y])
 if Q:
  U=A.T@A
  C=C-A@(np.linalg.pinv(U,hermitian=True)@(A.T@C))
 else:C=C-C.mean(0)
 return (C[:,0]@C[:,1])/(np.linalg.norm(C[:,0])*np.linalg.norm(C[:,1]))
def skip(x,y,m,dist):
 # No torus. Restrict base and shifted location to independently selected windows.
 r=[];r0=[];rn=[]
 for axis in (0,1):
  for sd in (dist,-dist):
   ok=m & np.roll(m,sd,axis=axis)
   idx=np.arange(len(m))-sd
   ok&=((idx>=0)&(idx<len(m))).reshape((-1,1) if axis==0 else (1,-1))
   sel=x[ok];t=y[ok];ty=np.roll(y,sd,axis=axis)[ok]
   if len(sel)>25 and sel.std()>0 and t.std()>0 and ty.std()>0:
    r0.append(part(sel,t));r.append(part(sel,ty));rn.append(len(sel))
 if r:return np.mean(r0),np.mean(r),sum(rn)
 return np.nan,np.nan,0
def qstd(x):
 z=stats.rankdata(x)
 return (z-z.mean())/max(z.std(),1.e-9)
def one(i,w,d,offset='base',keys=['PHF1Tau','TotalTau','ApoE','MAP2','Ar38','S36','Abeta','PanGAD','CD56','VGLUT1','HH3']):
 S,P,X=d['Synaptophysin'],d['PSD95'],d['CD47']
 k=48//w
 ii,jj=np.indices(S.shape)
 bins=ii//k*(jj.max()//k+1)+jj//k
 out=[];sh=[]
 for label,m in [('syp',(S>0)&(P==0)),('con_psd',S>0),('mitad',(S>np.median(S[S>0]))&(P==0)),('todas',np.ones_like(S,bool))]:
  if label!='syp' and offset!='base':continue
  if m.sum()<25 or (X[m]>0).sum()<3:continue
  a=X[m];x=(a>0).astype(float);z=qstd(a)
  sc=qstd(S[m]);tc=qstd(d['TotalTau'][m]);cd=qstd(d['CD56'][m]);pc=qstd(P[m])
  inh=qstd(d['PanGAD'][m]);exc=qstd(d['VGLUT1'][m])
  uni=bins[m]
  strata=uni*4+np.searchsorted(np.quantile(S[m],[.25,.5,.75]),S[m])
  for key in keys:
   if key!='PHF1Tau' and (label!='syp' or offset!='base'):continue
   b=d[key][m];y=(b>0).astype(float);target=qstd(b)
   if target.std()<1.e-8:continue
   both=int(x@y);n=len(x);f=het(x,y);fy=y.mean()
   el,usable=local(x,y,m,uni,None);es,usable2=local(x,y,m,strata,None)
   small=[sc,sc**2,pc,pc**2];rich=small+[t for t,q in [(tc,'TotalTau'),(cd,'CD56'),(inh,'PanGAD'),(exc,'VGLUT1')] if key!=q]
   def corr(Q):return part(z,target,Q)
   r=part(z,target)
   out.append(dict(grupo='PHAD' if i<=6 else 'LowNo',campo=(i-1)%6+1,ventana=w,offset=offset,seleccion=label,canal=key,
    total=S.size,n=n,cobertura=n/S.size,n_cd=x.sum(),n_marca=y.sum(),n_ambas=both,p_cd=x.mean(),marca=fy,marca_cd=f,
    marca_sin=het(1.-x,y),dif=f-fy,local=el,dif_local=f-el,estratos=es,dif_estratos=f-es,util=usable2,media_cd=a.mean(),media_marca=b.mean(),
    r=r,r_lin=part(a,b),r_syp=corr(small),r_aj=corr(rich),r_tau=corr(small+[tc]) if key!='TotalTau' else np.nan))
   if label=='syp' and key in ['PHF1Tau','TotalTau','CD56','Ar38','S36','ApoE'] and offset=='base':
    for dist in [1,2,4,8]:
     r0,r1,ns=skip(X,d[key],m,dist)
     sh.append(dict(grupo='PHAD' if i<=6 else 'LowNo',campo=(i-1)%6+1,ventana=w,canal=key,distancia=dist,pixeles=w*dist,
        pares=ns,r0=r0,r1=r1,dif=r0-r1))
 return out,sh
def main():
 rows=[];sh=[]
 for i in range(1,13):
  a=planes(i)
  for w in [3,6,12,24]:
   y={k:coarsen(v,w) for k,v in a.items()}
   o,s=one(i,w,y);rows+=o;sh+=s
   if w==6:
    for x0,y0 in [(0,3),(3,0),(3,3)]:
     y={k:coarsen(v[x0:x0+1014,y0:y0+1014],w) for k,v in a.items()}
     o,s=one(i,w,y,'o'+str(x0)+str(y0));rows+=o
  print(i,flush=True)
 g=pd.DataFrame(rows);save(g,'mibi_campos');save(sh,'mibi_desplaza')
 u=g.query("seleccion=='syp' and offset=='base' and canal=='PHF1Tau'")
 metrics='cobertura p_cd marca marca_cd dif dif_local dif_estratos util r r_lin r_aj r_syp'.split()
 ss=u.groupby(['grupo','ventana'])[metrics].median().reset_index()
 save(ss,'mibi_escala');print(report(ss))
if __name__=='__main__':main()
