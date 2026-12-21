from r6_somas import *
import io
META=['NRXN3','VGF','RPH3A','cociente']
def data():
 f=P/'GSE4757_series_matrix.txt.gz'
 assert f.exists() and digest(f)==pd.read_csv(str(f)+'.origen.tsv',sep='\t').sha256.iat[0]
 s=gzip.open(f,'rt').read()
 def meta(key):return next(l for l in s.splitlines()if l.startswith('!Sample_'+key+'\t')).replace('"','').split('\t')[1:]
 ids=meta('title');c=np.array([re.sub('[^0-9]','',w.split('_')[0])for w in ids])
 u=pd.factorize(c)[0]
 assert np.array_equal(u,np.repeat(np.arange(10),2))
 assert ['normal'in a.lower() for a in ids]==[True,False]*10 and ['tangle'in a.lower() for a in ids]==[False,True]*10
 a=pd.read_csv(io.StringIO(s[s.index('!series_matrix_table_begin'):]),sep='\t',comment='!',index_col=0)
 assert list(a)==meta('geo_accession') and a.index.is_unique and a.shape==(54675,20)and(a>0).all().all()
 a.columns=np.arange(20)
 path=F/'GPL570.annot.gz'
 assert digest(path)=='d7cd44352127b1e34f3a720ebea86093ef255a38f1612a85a2962b71bde8f394'
 s=gzip.open(path,'rt').read()
 g=pd.read_csv(io.StringIO(s[s.index('!platform_table_begin'):]),sep='\t',comment='!',usecols=['ID','Gene symbol','Gene ID','GenBank Accession'],index_col=0,quoting=3,keep_default_na=False,dtype=str)
 assert g.index.is_unique
 g=g.reindex(a.index)
 g['unico']=g['Gene symbol'].str.fullmatch(r'[A-Za-z0-9][A-Za-z0-9.\\-]*',na=False)
 return a,g.rename(columns={'Gene symbol':'gen'})
def normal(z,key):
 if key=='log':return z
 if key=='centro':return z-z.median()
 if key=='rango':return z.rank(pct=True)
 assert key=='cuantil'
 v=z.to_numpy()
 ref=np.sort(v,axis=0).mean(axis=1)
 ans=[]
 for j in range(v.shape[1]):
  _,idx,rc=np.unique(v[:,j],return_inverse=True,return_counts=True)
  labs=np.repeat(np.arange(len(rc)),rc)
  ans.append((np.bincount(labs,weights=ref)/rc)[idx])
 x=pd.DataFrame(np.stack(ans,axis=1),index=z.index,columns=z.columns)
 assert np.array_equal(x.rank().values,z.rank().values)
 return x
def paired(a):
 left=a.T.iloc[1::2].reset_index(drop=True);right=a.T.iloc[::2].reset_index(drop=True)
 return left,right
def make4757():
 x,g=data()
 z=np.log2(x);ok=g.unico
 gg,pp=panels();w0=set(gg)|set(v for w in pp.values()for v in w.index)
 print(len(x),int(ok.sum()),g.loc[ok,'gen'].nunique(),{w:int((g.gen==w).sum()) for w in TRIO+META[:2]},flush=True)
 out=[];probes=[];coverage=[];full=[]
 for mode in ['cuantil','log','centro','rango']:
  a=normal(z,mode);b=a[ok].groupby(g.loc[ok,'gen']).median()
  r=b[b.index.isin(w0)].T
  for key,l in pp.items():
   j=l.index.intersection(b.index)
   r[key]=r[j]@l.loc[j]/len(j)
   if mode=='cuantil':coverage.append(dict(senal=key,total=len(l),medidos=len(j)))
  if set(TRIO)<=set(r):
   w=trio(r);r['media']=w['media'];r['cociente']=w.cociente
  if set(['RAB3A','SYT1','SNAP25','STXBP1','SYP'])<=set(r):
   r['pre_sin']=r[['RAB3A','SYT1','SNAP25','STXBP1','SYP']].mean(axis=1);r['RPH3A_pre']=r.RPH3A-r.pre_sin
  pair=cmp(*paired(r.T),True);pair['modo']=mode
  mask=pair.senal.isin(META)
  pair.loc[mask,'holm4']=holm(np.r_[pair.loc[mask,'p'],np.ones(4-int(mask.sum()))])[:int(mask.sum())]
  pair['q_corr']=bh(pair.p)
  t=cmp(*paired(a[ok&g.gen.isin(gg)]),True).rename(columns={'senal':'sonda'})
  t['modo']=mode;t['gen']=g.gen.loc[t.sonda].to_numpy()
  t['mediana']=x.loc[t.sonda].median(axis=1).to_numpy()
  t['q_sondas']=bh(t.p)
  t['GeneID']=g.loc[t.sonda,'Gene ID'].to_numpy()
  t['acceso']=g.loc[t.sonda,'GenBank Accession'].to_numpy()
  if mode=='rango':t['delta']=np.nan;pair['delta']=np.nan
  else:
   v=cmp(*paired(b),True);v['q_global']=bh(v.p);v['modo']=mode
   v['sondas']=g[ok].gen.value_counts().loc[v.senal].to_numpy()
   v['intensidad']=x[ok].groupby(g.loc[ok,'gen']).median().median(axis=1).to_numpy()
   full.append(v)
  out.append(pair);probes.append(t)
 y=pd.concat(out,ignore_index=True);d=pd.concat(probes,ignore_index=True)
 save(y,'r6_somas_4757');save(d,'r6_somas_4757_sondas');save(pd.DataFrame(coverage),'r6_somas_4757_cobertura');save(pd.concat(full,ignore_index=True),'r6_somas_4757_genes')
 print(report(y[y.senal.isin(META+['externo','externo_neg','externo_pos','SNAP25','pre_sin','HES4','MID1IP1'])&y.modo.eq('cuantil')],'senal n b li ls delta pos p holm4',4))
 print(report(d[d.modo.eq('cuantil')&d.gen.isin(META+TRIO)],'gen sonda mediana b delta pos p',5))
if __name__=='__main__':make4757()
