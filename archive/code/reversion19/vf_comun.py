from pathlib import Path
import numpy as np,pandas as pd
def holm(p):
 x=np.array(p,float);assert np.isfinite(x).all()
 i=np.argsort(x)
 return np.minimum(1,np.maximum.accumulate(x[i]*np.arange(len(x),0,-1))[np.argsort(i)])
def bh(p,axis=-1):
 x=np.asarray(p,float)
 assert np.isfinite(x).all() and (x>=0).all()and(x<=1.+1e-10).all()
 if axis!=-1:x=np.moveaxis(x,axis,-1)
 i=np.argsort(x,axis=-1)
 n=x.shape[-1]
 v=np.take_along_axis(x,i,axis=-1)*n/np.arange(1,n+1)
 w=np.minimum(1,np.minimum.accumulate(v[...,::-1],axis=-1)[...,::-1])
 q=np.take_along_axis(w,i.argsort(axis=-1),axis=-1)
 return q if axis==-1 else np.moveaxis(q,-1,axis)
def save0(t,root,name):
 k=root/('vf_'+name+'.tsv')
 t.to_csv(k,index=False,sep='\t',float_format='%.12g',lineterminator='\n')
