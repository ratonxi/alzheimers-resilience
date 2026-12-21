from vgf_humano import *
from scipy.special import expit
from sklearn.metrics import roc_auc_score
def trainz(x,ii,cols=None):
 a=np.asarray(x,float)
 return (a-a[ii].mean(axis=0))/np.maximum(a[ii].std(axis=0),1e-10)
def ind(x,ii):return trainz(np.median(trainz(x,ii),axis=1),ii)
def logreg(X,y,ii,te,penalty=1):
 t=design(trainz(X,ii));v=t[ii];b=np.zeros(v.shape[1])
 reg=penalty*np.eye(len(b));reg[0,0]=0
 for _ in range(40):
  prob=expit(v@b)
  grad=v.T@(prob-y[ii])+reg@b
  hes=(v.T*(prob*(1-prob)))@v+reg
  step=np.linalg.solve(hes,grad)
  b-=step
  if max(abs(step))<1e-9:break
 assert max(abs(grad))<1.e-6
 return expit(t[te]@b)
def features(t,panel,ref,train):
 p={k:ind(data,train) for k,data in panel.items()}
 base=t[['edad','mujer']].to_numpy(dtype=float)
 if ref=='BA39':
  sin=ind(np.column_stack([p[k] for k in ['SYT1','SYP','SNAP25','STXBP1','SYN1','SYN2']]),train)
  gran=ind(np.column_stack([p[k] for k in ['CHGA','CHGB','SCG2','SCG3']]),train)
  anchors={'base':base,'sinapsis':np.c_[base,sin],'sinapsis_graninas':np.c_[base,sin,gran]}
  genes={'VGF':p['VGF'],'SST14':p['SST14'],'promedio':(p['VGF']+p['SST14'])/2,'ambos':np.c_[p['VGF'],p['SST14']]}
 else:
  anchors={'base':base}
  if t.ptau.notna().all():anchors['biomarcadores']=np.c_[base,t[['ab','ptau']].to_numpy(dtype=float)]
  genes={'VGF':p['VGF']}
 return anchors,genes
def calc(t,panel,ref,contrast):
 t=t.reset_index(drop=True)
 y=t.grupo.isin(['Resilient','Control','AD-Resilient']).to_numpy().astype(int)
 batch=t.lote.to_numpy()
 labels=np.unique(batch)
 result=[]
 for split in ['lote','persona']:
  groups=batch if split=='lote' else np.arange(len(y))
  for penalty in [1,10]:
   pred={};already=np.zeros(len(y))
   for g in np.unique(groups):
    train=np.flatnonzero(groups!=g);test=np.flatnonzero(groups==g)
    assert not set(train)&set(test)
    anchors,genes=features(t,panel,ref,train)
    for k,b in anchors.items():
     mats={'ninguno':b}
     for gene,v in genes.items():mats[gene]=np.c_[b,v]
     for name,V in mats.items():
      f=k,name
      if f not in pred:pred[f]=np.empty(len(y))
      pred[f][test]=logreg(V,y,train,test,penalty)
    already[test]+=1
   assert np.all(already==1)
   for (k,name),p in pred.items():
    loss=(p-y)**2
    bl=pred[k,'ninguno']
    base=(bl-y)**2
    gain=1-loss.mean()/base.mean()
    w=np.array([base[batch==z].mean()-loss[batch==z].mean() for z in labels])
    gi=[1-loss[batch!=b].mean()/base[batch!=b].mean() for b in labels]
    result.append([ref,contrast,split,penalty,k,name,len(y),int(y.sum()),len(labels),int((w>0).sum()),base.mean(),loss.mean(),gain*100,min(gi)*100,max(gi)*100,roc_auc_score(y,bl),roc_auc_score(y,p)])
 return result
def main():
 h,F,X,genes,kept=prepare();f=csf()
 raw=sheet(13).iloc[10:]
 a={k:X.loc[:,genes==k].to_numpy() for k in ['SYT1','SYP','SNAP25','STXBP1','SYN1','SYN2','CHGA','CHGB','SCG2','SCG3','VGF']}
 a['SST14']=X.loc[:,(genes=='SST')&(raw.F.str.len()==14)].to_numpy()
 t=sheet(10)
 s=t.columns[t.iloc[0].str.len()>0][1:]
 j=book(1);j.columns=j.iloc[0];j=j.iloc[1:].set_index('SubjectID')
 keep=t.loc[0,s].reset_index().set_index(0).loc[j.index]['index'].tolist()
 v=t[t.B.eq('GN_VGF')][keep].apply(pd.to_numeric,errors='coerce').dropna().to_numpy().T
 assert v.shape==(165,11) and np.allclose(ind(v,np.arange(len(v))),f.VGF)
 out=[]
 for label,w in [('patologia',h.lesion==1),('sin_patologia',h.lesion==0)]:
  out+=calc(h[w],{k:x[w] for k,x in a.items()},'BA39',label)
 for label,w in [('patologia',f.grupo.isin(['AD-Resilient','AD_DEM'])),('con_ptau',f.grupo.isin(['AD-Resilient','AD_DEM'])&f.ptau.notna())]:
  out+=calc(f[w],{'VGF':v[w]},'LCR',label)
 z=pd.DataFrame(out,columns=['fuente','grupo','excluir','penalizacion','base','anadir','n','n1','lotes','mejores','brier_base','brier','mejora','min_sin','max_sin','auc_base','auc'])
 save(z,'vgf_validacion')
 print(z.query("excluir=='lote' and penalizacion==1 and grupo!='sin_patologia' and anadir in ['VGF','SST14','promedio','ambos']")[['fuente','grupo','base','anadir','n','lotes','mejores','brier_base','brier','mejora','auc_base','auc']].round(4).to_string(index=False),flush=True)
if __name__=='__main__':main()
