"""Freeze the final-state decoder using only seed batch 88000."""
from r74_estado_final import *
import hashlib
PLAN={'juntas':('juntas','todas',None),'directas':('directas','todas',None),'indirectas':('indirectas','todas',None),
    'eficacia':('directas','eficacia',None),'redondeo2':('juntas','todas',2),'redondeo4':('juntas','todas',4)}
BATCH=[90000,91000,92000,93000]
def path_weights(root):return root/'confirmacion'/'pesos.npz'
def hash_array(x):return hashlib.sha256(np.ascontiguousarray(x,dtype='<f8').tobytes()).hexdigest()
def features(z,model):
 zone,part,precision=PLAN[model]
 return vector(contrasts(z,precision),ZONES[zone],KEYS[part] if part!='todas'else E)
def predict(data,weights,k):
 normal=weights[k+'_escala'];base=weights[k+'_x'];alpha=weights[k+'_alfa'];A=weights[k+'_matriz']
 use=normal>=1e-9
 a=np.clip(data[:,:,use]/normal[use],-6.,6.)
 z=gram(a,base)@alpha
 alt=np.einsum('ij,ij->i',a[:,0,:]@A,a[:,1,:])
 assert np.allclose(z,alt,rtol=1.e-10,atol=2.e-12)
 assert np.array_equal(np.sign(z),np.sign(alt))
 return z.reshape(64,4)
def run(root,out):
 z,labels=take(root,88000)
 where=path_weights(root);where.parent.mkdir(parents=True,exist_ok=True)
 report=[];weights={}
 for k in PLAN:
  raw=features(z,k)
  d=np.sqrt(np.mean(raw**2,axis=(0,1)));use=d>=1.e-9
  X=np.clip(raw[:,:,use]/d[use],-6.,6.)
  Y=(1-2*(labels%2)).reshape(-1).astype(float)
  K=gram(X,X);s=np.trace(K)/len(K)
  alpha=np.linalg.solve(K/s+np.eye(len(K)),Y)/s
  W=X[:,0].T@(X[:,1]*alpha[:,None]);A=.5*(W+W.T)
  for key,val in [('escala',d),('x',X),('alfa',alpha),('matriz',A)]:
   weights[k+'_'+key]=val
   report.append(dict(modelo=k,parametro=key,elementos=val.size,sha256=hash_array(val)))
  pred=predict(raw,weights,k)
  direct,_=fit(raw,Y,raw)
  assert np.allclose(pred,direct,atol=2.e-12,rtol=0.)
 if where.is_file():
  with np.load(where,allow_pickle=False)as v:
   for name,t in weights.items():assert np.array_equal(v[name],t)
 else:np.savez_compressed(where,**weights)
 save(out,'estado_congelado',report)
 print('Parámetros bloqueados',len(report),sum(x['elementos']for x in report))
if __name__=='__main__':run(*map(Path,sys.argv[1:]))
