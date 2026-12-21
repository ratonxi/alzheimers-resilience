"""Reproducir la intersección y la sensibilidad con borrado exhaustivo de columnas."""
from auditar_elmkvist import *
def ids(path,k):
 t=table(path,k)
 x,y=amounts(t,k)
 c=t.iloc[:,0].str.replace(r'-[0-9]+$','',regex=True)
 c=c.where(c.str.fullmatch('[A-Z0-9]{6,10}',na=False))
 unique=c.notna()&~c.duplicated(keep=False)
 x=x[unique].copy();x.index=c.loc[unique]
 return x,y
def orient(fixed,sens,centre):
 def label(v):
  return np.all(v>0,axis=0).astype(int)-np.all(v<0,axis=0).astype(int)
 simple=label(np.stack(fixed))
 stable=label(np.stack(fixed+sens))
 return pd.DataFrame({'centro_simple' if centre else 'replica':simple,'dos_centro' if centre else 'dos':stable})
def profile(path):
 t={k:ids(path,k) for k in ORD}
 keys=sorted(set.intersection(*(set(x.index) for x,q in t.values())))
 assert len(keys)>0
 ans=pd.DataFrame({'clave':keys})
 for cen in [False,True]:
  fixed=[];sens=[]
  for k,(xm,y) in t.items():
   x=xm.loc[keys].to_numpy(dtype=float)
   if cen:x=x-np.median(x,axis=0)
   sign=1 if k in [5,6] else -1
   b,a=dif(x,y)
   fixed.append(b*sign)
   sens.extend([sign*a,sign*(np.median(x[:,y],axis=1)-np.median(x[:,~y],axis=1))])
   for col in range(x.shape[1]):
    sub=np.arange(x.shape[1])!=col
    sens.append(sign*dif(x[:,sub],y[sub])[0])
  ans=ans.join(orient(fixed,sens,cen))
 ans['ambos']=np.where(ans.dos==ans.dos_centro,ans.dos,0)
 return ans
if __name__=='__main__':
 arg=argparse.ArgumentParser(description=__doc__);arg.add_argument('fichero',type=Path);arg.add_argument('--output',type=Path)
 opt=arg.parse_args()
 if hashlib.md5(opt.fichero.read_bytes()).hexdigest()!='cdee35ae17405fe98ec597fbb86f5d6b':raise ValueError('Archivo distinto al depositado')
 b=profile(opt.fichero)
 if opt.output:b.to_csv(opt.output,sep='\t',index=False)
 print(pd.DataFrame({p:b[p].value_counts() for p in b.columns[1:]}))
