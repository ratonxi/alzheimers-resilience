from ovillos_fuentes import *
from scipy.special import softmax
from programas import CLASSES
from scipy import sparse
import json
FIXED=['L2/3 IT','L4 IT','L5 IT','L6 IT']
FOUR=[CLASSES.index(t) for t in FIXED]
FIVE=['MAP1B','VGF','SCG2','NRN1','PRKCG']
NC=len(CLASSES)
ROOTM=C/'ovillos_ia';ROOTM.mkdir(exist_ok=True)
def panel():
 v=tab('panel',A/'res')
 assert np.array_equal(v.orden,np.arange(len(v)))
 return v
def model():
 return [dict(np.load(OLD/f'modelo_rna_{x}.npz')) for x in range(7)]
def excluded():
 m=model();v=panel()
 exc=set(v.iloc[np.unique(np.concatenate([t['sel'] for t in m]))].simbolo)
 assert not exc.intersection(FIVE)
 return exc
def convert(X,names,ens):
 ref=panel()
 def mapping(a,b):
  lut=pd.Series(np.arange(len(b)),index=b)
  return pd.Series(a).map(lut[~lut.index.duplicated(keep=False)]).fillna(-1).to_numpy(int)
 pos=mapping(ens.str.split('.').str[0],ref.Ensembl)
 alt=mapping(names,ref.simbolo)
 alt[names.duplicated(keep=False)|np.isin(alt,pos)]=-1
 pos[(pos<0)&(alt>=0)]=alt[(pos<0)&(alt>=0)]
 good=np.flatnonzero(pos>=0)
 q=sparse.csr_matrix((np.ones(len(good),np.int32),(good,pos[good])),shape=(len(pos),len(ref)))
 v=(X@q).toarray()
 assert np.min(v)>=0 and np.max(v)<65535
 return v.astype('uint16'),np.unique(pos[good])
def predict(D,models):
 pp=[];det=[]
 for m in models:
  v=D[:,m['sel']]
  z=v.astype('float32');z*=np.float32(1000)/np.maximum(z.sum(axis=1,keepdims=True),1)
  z=(np.sqrt(z)-m['mean'])/m['sd']
  f=np.maximum(z@m['W']+m['b'],0.)@m['U']+m['d']
  pp.append(softmax(f*m['cal'][0]+m['cal'][1:],axis=1));det.append((v>0).sum(axis=1))
 p=np.stack(pp);avg=p.mean(axis=0);pr=avg.argmax(1)
 votes=(p.argmax(axis=2)==pr[None,:]).sum(0)
 prob=avg.max(axis=1)
 mask=(votes>=5)&(np.min(det,axis=0)>=10)&(prob>=.90)
 return pr,prob,votes,mask
def calc(Q,lab,n):
 op=sparse.csr_matrix((np.ones(len(lab),np.int32),(lab,np.arange(len(lab)))),shape=(n,len(lab)))
 return (op@Q).toarray()
def run():
 v,_=meta();prior=pd.read_parquet(DIR/'predicciones.parquet')
 models=model();rows=[];tests=[];other=[];coverage=None
 for i,names,ens,X in units():
  mask,depth,det,bins=gviews(names,X)
  features,cov=convert(X,names,ens)
  if coverage is None:
   coverage=pd.DataFrame([dict(modelo=j,genes=len(m['sel']),disponibles=np.isin(m['sel'],cov).sum(),sha256=digest(OLD/f'modelo_rna_{j}.npz')) for j,m in enumerate(models)])
  idx=(depth>=350)&(det>=200)
  pr,prob,votes,ma=predict(features[idx],models)
  expected=prior.loc[prior.codigo.eq(v.loc[i,'gsm'])].sort_values('celdas')
  if i%2==0:
   assert np.array_equal(expected.celdas,np.flatnonzero(idx))
   t=expected.pred.values
   tests.append(dict(n=len(t),coinciden=int((t==pr).sum()),igual_p=np.isclose(expected.conf.values,prob,atol=.00005).sum(),max_diferencia=np.max(abs(prob-expected.conf.values))))
   assert np.array_equal(t,pr)
  res=pd.DataFrame(index=np.arange(len(depth)))
  pred=np.full(len(depth),-1,dtype=np.int16)
  pred[idx]=pr
  add=~idx
  if add.any():pred[add]=predict(features[add],models)[0]
  best=np.zeros(len(depth),bool);best[idx]=ma
  mt=X[:,names.str.startswith('MT-')].sum(axis=1).A1
  tech=(depth>=1000)&(det>=500)&(mt/np.maximum(depth,1)<.05)
  goal=mask['inicial']
  keep={'principal':goal&tech&best,'calidad':goal&tech,'asignada':goal,'confia':goal&best}
  oth=dict(estado='AT8+' if i%2 else 'AT8-',total=len(goal),filtradas=goal.sum(),tecnico=(goal&tech).sum(),aceptadas=keep['principal'].sum(),excitadoras=(keep['principal']&np.isin(pred,FOUR)).sum())
  other.append(oth)
  for tag,ok in keep.items():
   li=pred[ok];arr=calc(X[ok],li,NC);n=np.bincount(li,minlength=NC)
   assert np.array_equal(X[ok].sum(axis=0).A1,arr.sum(axis=0))
   zdict=dict(n=n,y=arr)
   if tag in ['principal','asignada']:
    use=ok&np.isin(pred,FOUR)
    lab=np.asarray([FOUR.index(s)*13+t for s,t in zip(pred[use],bins[use])])
    sub=calc(X[use],lab,52).reshape(4,13,-1)
    ns=np.bincount(lab,minlength=52).reshape(4,13)
    assert np.array_equal(ns.sum(axis=1),n[FOUR]) and np.array_equal(sub.sum(axis=1),arr[FOUR])
    zdict.update(bins=sub,binn=ns)
   np.savez_compressed(ROOTM/f'{tag}_{i}.npz',**zdict)
  print('procesadas',i+1,flush=True)
 a=pd.DataFrame(other)
 summary=a.groupby('estado').sum().reset_index()
 summary['fraccion_total']=summary.aceptadas/summary.filtradas
 summary['fraccion_qc']=summary.aceptadas/summary.tecnico
 save(coverage,'ovillos_modelo')
 save(summary,'ovillos_aceptadas')
 f=pd.DataFrame(tests);w=pd.DataFrame([dict(archivos=len(f),n=f.n.sum(),coinciden=f.coinciden.sum(),igual_p=f.igual_p.sum(),max_diferencia=f.max_diferencia.max())])
 save(w,'ovillos_modelo_control')
 print(report(w),report(summary),flush=True)
 print('excluidos',len(excluded()))
if __name__=='__main__':run()
