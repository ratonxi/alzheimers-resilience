from r6_somas import *
from r6_somas_ref import REFCLS
def classify_again():
 d,g,x=getarr()
 r=tab('r6_somas_ref')
 assert 'NRXN3' not in set(r.gen)
 mp=mapper(g)
 sym=g.simbolo
 except3=set('NRXN3 NRXN2 NRXN1 NTRK2 SYT1 SYP RAB3A VGF MAP1B HES4 RPH3A MID1IP1'.split())
 for nm,bad in [('sin_NR',{'NRXN3'}),('sin_varios',except3)]:
  cut=mp.copy().tolil();ix=np.flatnonzero(sym.isin(bad));cut[ix,:]=0
  m=cut.tocsr();m.eliminate_zeros();assert m.nnz<mp.nnz
  p,pr,ok=predict(x,m,d.qc.to_numpy())
  d['cl_'+nm]=p;d['prob_'+nm]=pr;d['si_'+nm]=ok&d.qc
  print(nm,mp.nnz-m.nnz,(d.qc&d.cl.ne(p)).sum(),flush=True)
 codes={'L23-IT':9,'L4-IT':10,'L5-IT':11,'L6-IT':12,'Sst':0,'Pvalb':1,'Vip':2,'Lamp5':3}
 c=pd.Index(sym.drop_duplicates(keep=False))
 for top in [25,50,100]:
  vals=[];tot=[]
  for j,cl in enumerate(REFCLS):
   gs=r[(r.tipo==cl)&r.puesto.le(top)].gen
   assert len(gs)==top and gs.isin(c).all()
   a=x[:,sym.isin(gs).to_numpy()]
   vals.append(np.diff(a.indptr));tot.append(a.sum(axis=1).A1)
  v=np.stack(vals,axis=1);w=np.stack(tot,axis=1)
  for tag,z in [('v',v),('w',w)]:
   nm=tag+str(top)
   r1=np.argsort(z,axis=1)[:,-2:]
   a,b=np.take_along_axis(z,r1,axis=1).T
   d['cl_'+nm]=np.where((a<b)&(b>=2),np.array([codes[w]for w in REFCLS])[r1[:,1]],-9)
   d['si_'+nm]=(b>=3)&(b>=a+2)&d.qc
   d['prob_'+nm]=b/np.maximum(v.sum(axis=1)if tag=='v'else w.sum(axis=1),1)
 d.to_parquet(NUEVO/'retag.parquet')
 gg,_=panels();gg=list(dict.fromkeys(gg+['NRXN1','NRXN2','VAMP2','MAP1B','FOS','GAD2','NEFL','NEFM','SLC32A1','GRIN2B','NTRK2','SLC17A6','PVALB','VIP','LINC00507','SCG2','SYT2','SLC17A7','CUX2','CUX1','RORB','TLE4','RBFOX3','BDNF','SLC1A3','GFAP','NRGN','DLG2','GABRB2','SCG3','SYN1','SYN2','BSN','SHANK2','SHANK3','STX1A']))
 idx=np.flatnonzero(sym.isin(gg)&~sym.duplicated(keep=False))
 z=pd.DataFrame(x[:,idx].toarray(),columns=sym.iloc[idx].to_numpy())
 assert len(z)==len(d)and 'NRXN3'in z
 z.to_parquet(NUEVO/'expr_sel.parquet')
if __name__=='__main__':classify_again()
