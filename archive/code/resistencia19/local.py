from estadistica import *
from programas import *
from scipy.stats import rankdata
G=read(I/'genes.tsv');IX=G.set_index('simbolo').columna_0
genes='SST GAD1 GAD2 SLC32A1 SLC6A1 SLC17A7 LHX6 SOX6 RBFOX1 RBFOX3 ERBB4 NPY RELN PVALB VIP CALB1 SCG3 PCSK1 PCSK2 CPE PENK PDYN GRIA1 GRIA2 NTRK2 NPTX2 NRN1 GPHN WWC1 SARM1 NAMPT NMNAT2 CUX2 RORB'.split()
targets=['Sst','Pvalb','Vip','L2/3 IT','L4 IT']
def read_local():
 dest=DATA/'local.parquet'
 if not dest.exists():
  idx=G.index[G.simbolo.isin(genes)]
  print('faltan genes',set(genes)-set(G.simbolo.iloc[idx]))
  frames=[]
  for t in targets:
   q=L[L.Subclass==t].copy().sort_values('fila_0')
   assert np.array_equal(q.fila_0,np.arange(len(q)))
   fn=B/'sea'/'pseudobulk'/q.archivo.iat[0]
   with h5py.File(fn,'r') as h:
    x=h['X'];print(t,x.shape,x.dtype,x.chunks)
    assert x.shape==(len(q),len(G)) and np.array_equal(h['obs/_index'].asstr()[:],q._index.values)
    a=np.empty((len(q),len(idx)),np.int64)
    for i in range(0,len(q),512):
     b=x[i:i+512];assert np.allclose(b.sum(1),q.suma_X.values[i:i+512]);a[i:i+512]=b[:,idx]
   for j,col in enumerate(G.simbolo.iloc[idx]):q['g_'+col]=a[:,j]
   frames.append(q)
  tb=pd.concat(frames,ignore_index=True);tb.to_parquet(dest,index=False)
 return pd.read_parquet(dest)
def detail():
 tb=read_local()
 names={'Sst':'SST','Pvalb':'PVALB','Vip':'VIP','L2/3 IT':'CUX2','L4 IT':'RORB'}
 all0=[];test=[];records=[]
 for typ in targets:
  gene='g_'+names[typ]
  for mode in ('10Xv3.1','todo'):
   for reg in ['MTG','DFC','STG','HIP']:
    if mode=='10Xv3.1' and reg not in ('MTG','DFC'):continue
    a=L[L['Brain Region']==reg]
    if mode!='todo':a=a[a.method==mode]
    den=totals(a)
    q=tb[(tb['Brain Region']==reg)&(tb.Subclass==typ)]
    if mode!='todo':q=q[q.method==mode]
    b=q.groupby('id')[['n','suma_X']+['g_'+g for g in genes if ('g_'+g) in q]].sum()
    if b.empty:continue
    assert np.array_equal(b.n,den.loc[b.index,typ])
    b=b[b.n>=20].copy()
    b['log_frac']=np.log(b.n/den.loc[b.index,'N'])
    b['log_umi']=np.log(b.suma_X/b.n)
    b['log_gene']=np.log(1.e6*(b[gene]+.5)/(b.suma_X+1))
    b['log_ref']=np.log((b[gene]+.5)/(b.g_GAD1+b.g_GAD2+b.g_SLC32A1+1.5)) if typ in INH else np.log((b[gene]+.5)/(b.g_SLC17A7+.5))
    b['log_otros']=np.log((b[gene]+.5)/(b.g_NPY+b.g_SCG3+1))
    b['log_7']=np.log((b[gene]+.5)/(b.g_LHX6+b.g_SOX6+b.g_RBFOX1+b.g_RBFOX3+b.g_ERBB4+2.5))
    b['tau']=P.loc[b.index,'tau_'+reg];b['ab']=P.loc[b.index,'ab_'+reg]
    b['rin']=q.groupby('id').RIN.mean();b['tipo']=typ;b['metodo']=mode;b['region']=reg
    b['rango_tau']=b.tau.rank(pct=True)
    b['rango_ab']=b.ab.rank(pct=True)
    all0.append(b.reset_index())
    info_cols=['log_frac','log_gene','log_ref','log_otros','log_7','log_umi']
    if b.tau.count()>=12:
     tmp=family(b.rango_tau,b[info_cols],P.loc[b.index,AGE],4999)
     tmp=tmp.rename(columns={'tipo':'medida'}).assign(tipo=typ,metodo=mode,region=reg)
     test.append(tmp)
    if typ=='Sst':
     mat=np.log((b[['g_'+j for j in genes if ('g_'+j) in b]]+.5).div(b.suma_X+1,axis=0)*1.e6)
     if b.tau.count()>=12:
      tmp=family(b.rango_tau,mat,P.loc[b.index,AGE],9999)
      tmp=tmp.rename(columns={'tipo':'gen'}).assign(tipo=typ,metodo=mode,region=reg)
      records.append(tmp)
 y=pd.concat(all0,ignore_index=True);save(y,'local_valores')
 save(pd.concat(test),'local_regiones');save(pd.concat(records),'local_otros_genes')
 print('estudios regionales',pd.concat(test).query('tipo=="Sst" and medida=="log_gene"')[['region','metodo','n','r','p_perm']].round(4).to_string(index=False))
 r=[]
 for (typ,mode),g in y.groupby(['tipo','metodo']):
  for r1,r2 in [('MTG','DFC'),('MTG','STG'),('STG','DFC'),('MTG','HIP')]:
   a=g[g.region==r1].set_index('id');b=g[g.region==r2].set_index('id')
   shared=a.index.intersection(b.index)
   if len(shared)<20:continue
   a,b=a.loc[shared],b.loc[shared];diff=a[info_cols]-b[info_cols]
   aux=pd.DataFrame({'logTau':np.log(a.tau+.01)-np.log(b.tau+.01),'logAb':np.log(a.ab+.01)-np.log(b.ab+.01),'dif_rango':a.rango_tau-b.rango_tau,'rendimiento':a.log_umi-b.log_umi,'rin':a.rin-b.rin,'media_tau':.5*(a.rango_tau+b.rango_tau)})
   for name,cov in [('logTau',[]),('dif_rango',[]),('logTau',['logAb','rendimiento','media_tau']),('logAb',[])]:
    z=family(aux[name],diff,aux[cov],9999)
    z=z.rename(columns={'tipo':'medida'}).assign(tipo=typ,metodo=mode,par=r1+'_'+r2,x=name,ajuste='extra' if cov else 'base')
    r.append(z)
 z=pd.concat(r)
 z['q_general']=bh(z.p_perm)
 save(z,'local_pareado')
 print(z.query('tipo=="Sst" and par=="MTG_DFC" and metodo=="10Xv3.1" and medida in ["log_frac","log_gene","log_ref"]').round(4)[['n','x','medida','r','p_perm','ajuste']].to_string(index=False))
if __name__=='__main__':detail()
