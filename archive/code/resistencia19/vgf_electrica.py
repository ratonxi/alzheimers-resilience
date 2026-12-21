from patch_predecir import *
def main():
 t=dict(samples(readpatch()[0]))['revisada'].copy()
 ix=np.load(PDIR/'nombres.npz')
 u=np.memmap(PDIR/'exp.bin',dtype='float32',mode='r',shape=(len(ix['cells']),len(ix['genes'])))
 si=pd.Index(ix['cells']).get_indexer(t.patched_cell_container)
 assert min(si)>=0
 a=['VGF','SST','NPTX2','FGF1','CHGA','SCG2']
 for k in a:
  i=np.flatnonzero(ix['genes']==k)[0]
  if k=='SST':assert np.array_equal(u[si,i],t[k])
  else:t[k]=u[si,i].astype(float)
 print('cobertura',[(k,int((t[k]>0).sum())) for k in a])
 lab=[];links=[]
 for k in ['VGF','NPTX2','FGF1','CHGA','SCG2']:
  for mode in ['cruda','subtipo','rangos','persona','extenso']:
   y=t.copy();y.SST=t[k];y['fi_fit_slope']=t.SST
   z=test(y,mode).iloc[0].copy();z['gen']=k;z['variable']='SST';links.append(z)
   y=t.copy();y.SST=t[k]
   z=test(y,mode);z['gen']=k;lab.append(z)
 a=pd.concat(lab);a['q_total']=bh(a.p);save(a,'electrica_vgf')
 z=pd.DataFrame(links);z['q_total']=bh(z.p);save(z,'electrica_union')
 print(z.query("gen=='VGF'")[['ajuste','n','r','inf','sup','p','q_total']].round(5).to_string(index=False))
 print(a.query("gen=='VGF' and ajuste=='subtipo'")[['variable','n','r','inf','sup','p','p_max','q_total']].round(5).to_string(index=False))
 X=covars(t,'subtipo');Y=t[FEATURES].to_numpy();grp=np.unique(t.Donor.to_numpy(),return_inverse=True)[1]
 out=[];errors={}
 for name,x in [('base',X),('SST',np.c_[X,t.SST]),('VGF',np.c_[X,t.VGF]),('ambos',np.c_[X,t.SST,t.VGF])]:
  yhat,lam=nested(x,Y,grp)
  err=error(np.square(Y-yhat),np.arange(len(Y)),grp);errors[name]=err
  if name=='base':continue
  for ref in ['base','SST'] if name=='ambos' else ['base']:
   n=err.shape[0];base=errors[ref]
   w=np.random.default_rng(21678).multinomial(n,[1/n]*n,9999)/n
   gain=100*(1-np.sqrt(err.mean(axis=0)/base.mean(axis=0)))
   lo,hi=np.quantile(100*(1-np.sqrt((w@err)/(w@base))),[.025,.975],axis=0)
   for j,key in enumerate(FEATURES):
    out.append([ref,name,key,len(Y),n,gain[j],lo[j],hi[j],int((err[:,j]<base[:,j]).sum())])
 f=pd.DataFrame(out,columns=['base','anadir','variable','nuc','n','mejora','li','ls','mejores'])
 save(f,'electrica_pred')
 print(f[(f.base=='SST')].round(4).to_string(index=False))
if __name__=='__main__':main()
