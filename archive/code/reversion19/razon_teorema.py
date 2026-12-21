"""Bounds on the association of a contrast with a shared outcome from separate ordinary least squares regressions.
Only applicable with a common sample, covariates, response, scaling and conventional OLS errors.
"""
import numpy as np
from scipy import stats,special
def components(b,se,df):
 # Squared size of x per squared size of y, signed projection onto y, residual norm divided by sqrt(df)
 v=1./(b*b+df*se*se)
 return v,b*v,se*v
def precision(z):
 a=np.abs(z)
 k=np.floor(np.log10(np.maximum(a,1.e-30)))
 return np.where((a<.001)&(a>0),.50001*10**(k-2),np.maximum(1,a)*1.e-10)
def box(b,se,df):
 eb=precision(b);ee=precision(se);bl=b-eb;bu=b+eb;sl=se-ee;su=se+ee
 assert np.min(sl)>0
 vl=1./(np.maximum(bl*bl,bu*bu)+df*su*su)
 vu=1./(np.maximum(0,np.maximum(bl,-bu))**2+df*sl*sl)
 return vl,vu,np.minimum(bl*vl,bl*vu),np.maximum(bu*vl,bu*vu),sl*vl,su*vu
def minabs(x,y):
 return np.maximum(0.,np.maximum(x,-y))
def statistic(c,d,df,weights):
 # rows = markers, columns = contrasts or replicates
 n=(c*weights).sum(axis=0)
 lengths=np.abs(d*weights)
 maxd=lengths.sum(axis=0)
 mind=np.maximum(2*lengths.max(axis=0)-maxd,0.)
 t=n/maxd
 tmax=np.divide(np.abs(n),mind,out=np.full_like(np.asarray(n,float),np.inf),where=mind>0)
 return t,tmax,t/np.sqrt(t*t+df),2*special.stdtr(df,-abs(t))
def contrast(c1,d1,c2,d2,df,cos=-1.):
 # cos is the cosine between predictor residuals orthogonal to the outcome (after adjustment).
 return (c1-c2)/np.sqrt((d1-d2)**2+2*d1*d2*(1-cos))
def interval(lo1,hi1,dm1,lo2,hi2,dm2):
 # Signed lower bound on |t|, or zero with indeterminate sign.
 a=lo1-hi2;b=hi1-lo2
 return (np.maximum(a,0.)+np.minimum(b,0.))/(dm1+dm2)
def pooled(t1,df1,t2,df2):
 p1=2*special.stdtr(df1,-abs(t1));p2=2*special.stdtr(df2,-abs(t2))
 q1=-special.ndtri(p1/2);q2=-special.ndtri(p2/2)
 agree=t1*t2>0
 z=(np.sqrt(df1)*q1+np.sqrt(df2)*q2)/np.sqrt(df1+df2)
 return np.where(agree,np.maximum(p1,p2),1.),np.where(agree,2*special.ndtr(-z),1.)
def s_limit(v0,c0,v1,c1):
 # Smallest positive root of (1-s)(v0-s*v1)-(c0-s*c1)^2 if a restriction exists.
 a=v1-c1**2;b=v0+v1-2*c0*c1;c=v0-c0**2
 assert np.all(a>0)&np.all(c>0)&np.all(b>0)
 root=2*c/(b+np.sqrt(np.maximum(0.,b*b-4*a*c)))
 return np.minimum.reduce([np.ones_like(v0),v0/v1,root])
def s_box(z0,z1):
 # Outward interval relaxation of the quadratic inequality, therefore an upper bound on s.
 l0,u0,a0,b0,_,_=z0;l1,u1,a1,b1,_,_=z1
 c=u0-minabs(a0,b0)**2
 a=u1-minabs(a1,b1)**2
 b=l0+l1-2*np.maximum.reduce([a0*a1,a0*b1,b0*a1,b0*b1])
 hi=np.minimum(1.,u0/l1)
 # when u0/l1 or 1 lands after the second root, use only simpler constraints.
 ok=a*hi**2-b*hi+c<0
 root=2*c/np.maximum(b+np.sqrt(np.maximum(0.,b*b-4*a*c)),1.e-99)
 return np.where(ok,np.minimum(root,hi),hi)
def s_box_strict(z0,z1):
 # Geometry: inf over parameters of squared projection distance from zero.
 # As a function of s, distance-to-zero of [a0-s*b1,b0-s*a1] is piecewise linear.
 # Bisection with an inner viability test only when the end is infeasible.
 l0,u0,a0,b0,_,_=z0;l1,u1,a1,b1,_,_=z1
 high=np.minimum(1.,u0/l1);low=np.zeros_like(high)
 alt=s_box(z0,z1)
 # On [0,high], sqrt((1-s)*(u0-s*l1)) is concave, disturbance norm convex.
 def feasible(s):
  return minabs(a0-s*b1,b0-s*a1)**2<=(1-s)*(u0-s*l1)
 high=np.where(feasible(high),high,np.minimum(high,alt+1.e-10))
 for k in range(55):
  m=(low+high)*.5
  g=feasible(m);low=np.where(g,m,low);high=np.where(g,high,m)
 return high+3e-13
