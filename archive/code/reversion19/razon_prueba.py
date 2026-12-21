from razon_teorema import *
from pathlib import Path
import argparse,csv
def fit(y,x,z=None):
 d=np.ones((len(y),1)) if z is None else np.column_stack((np.ones(len(y)),z))
 x=x-np.dot(d,np.linalg.lstsq(d,x,rcond=None)[0])
 y=y-np.dot(d,np.linalg.lstsq(d,y,rcond=None)[0])
 df=len(y)-d.shape[1]-1
 b=(y@x)/(x*x).sum(axis=0)
 e=y[:,None]-x*b[None,:]
 se=np.sqrt((e*e).sum(axis=0)/df/(x*x).sum(axis=0))
 return b,se,x,y,df
def verify(y,x,z,ii,jj):
 b0,s0,x0,y0,df0=fit(y,x);b,s,x1,y1,df=fit(y,x,z)
 v0,c0,d0=components(b0,s0,df0)
 v,c,d=components(b,s,df)
 res=x1-np.outer(y1,c)
 actual=(res[:,ii]*res[:,jj]).sum(0)/(df*(y1@y1)*d[ii]*d[jj])
 t=contrast(c[ii],d[ii],c[jj],d[jj],df,actual)
 ti=contrast(c[ii],d[ii],c[jj],d[jj],df)
 best=contrast(c[ii],d[ii],c[jj],d[jj],df,1.)
 want,sw,_,_,_=fit(y,x[:,ii]-x[:,jj],z)
 true=want/sw
 tol=1.e-7*(1+abs(true))
 assert np.all(abs(t-true)<tol),(abs(t-true).max(),abs(true).max())
 assert np.all(abs(ti)<=abs(true)+tol) and np.all(abs(best)+tol>=abs(true))
 h,hm,rr,q=statistic(np.array([c[ii],c[jj]]),np.array([d[ii],d[jj]]),df,np.array([[1.],[-1.]]))
 assert np.allclose(ti,h) and np.allclose(abs(best),hm)
 assert np.all(np.abs(c-y1@x1/(y1@y1))<2.e-8)
 assert np.all(np.abs(v-(x1*x1).sum(axis=0)/(y1@y1))<1.e-6*(1+v))
 s_true=(y1@y1)/(y0@y0)
 lim=s_limit(v0,c0,v,c)
 bb0=box(b0,s0,df0);bb=box(b,s,df)
 lmax=s_box_strict(bb0,bb)
 assert np.all(lim+1.e-7>=s_true) and np.all(lmax+2.e-8>=lim)
 tc=interval(bb[2][ii],bb[3][ii],bb[5][ii],bb[2][jj],bb[3][jj],bb[5][jj])
 assert np.all((abs(tc)<=abs(ti)+1.e-11)&(tc*ti>=0))
 return [len(x),len(ii),np.abs(t-true).max(),np.max(np.abs(t-true)/(1+np.abs(true))),np.sum(abs(tc)>abs(true)+1.e-8),s_true,lim.min(),lmax.min()]
def simulation():
 gen=np.random.default_rng(2834616)
 out=[]
 for k in range(165):
  n=gen.integers(17,145);r=gen.integers(5,70)
  z=gen.normal(size=(n,2))
  y=z@gen.normal(size=2)+gen.normal(size=n)
  x=gen.normal(size=(n,r))+np.outer(y,gen.normal(size=r))+z@gen.normal(size=(2,r))
  x=x*10**gen.uniform(-2,2,size=r)
  ii,jj=np.triu_indices(r,k=1)
  row=verify(y,x,z,ii,jj);out.append(row)
 # Test sharpness at both ends of unknown cosine.
 U,_=np.linalg.qr(np.column_stack([np.ones(54),gen.normal(size=(54,5))]))
 y=U[:,1]+.5*U[:,3]
 for r in [-1,1]:
  x=np.column_stack([.6*U[:,1]+2.4*U[:,2]+1.5*U[:,3],-.2*U[:,1]+1.5*r*U[:,2]+U[:,4]])
  z=U[:,3:5];ii=np.array([0]);jj=np.array([1])
  out.append(verify(y,x,z,ii,jj))
  b,s,a,y2,df=fit(y,x,z);v,c,d=components(b,s,df)
  t=contrast(c[0],d[0],c[1],d[1],df,r)
  u,w,_,_,_=fit(y,(x[:,0]-x[:,1])[:,None],z)
  assert abs(u[0]/w[0]-t)<1.e-10
 return out
if __name__=='__main__':
 out=np.array(simulation())
 print('familias',len(out),'contrastes',int(out[:,1].sum()),'error estandarizado max',out[:,3].max(),'violaciones',int(out[:,4].sum()))
