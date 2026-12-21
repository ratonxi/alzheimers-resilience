from r6_somas_4757 import META,normal
from r6_somas import *
from r6_somas_repite import aug
from fuentes_extra import new
from sea_extrae import genes as symbols
AREAS=['tangle','plaque','close','far']
NEUR='RBFOX3 MAP2 TUBB3 ENO2 NEFL NEFM STMN2 CAMK2A SLC17A7 GAD1 GAD2'.split()
PRE='SNAP25 SYT1 SYP RAB3A STXBP1'.split()
def files():
 p=P/'GSE226901_counts.txt.gz'
 if not p.exists():
  from r6_nuevas_fuentes import fetch_geo,getgeo
  getgeo('226901');fetch_geo(p.name)
 assert digest(p)==pd.read_csv(str(p)+'.origen.tsv',sep='\t').sha256.iat[0]
 m=gzip.open(P/'GSE226901_series_matrix.txt.gz','rt').read()
 def meta(q):
  return next(l for l in m.splitlines()if l.startswith('!Sample_'+q)).replace('"','').split('\t')[1:]
 u=pd.DataFrame(index=meta('title'))
 for ln in [l for l in m.splitlines()if l.startswith('!Sample_characteristics_')]:
  k,*values=ln.replace('"','').split('\t')
  k=values[0].split(': ')[0];u[k]=[r.split(': ')[1]for r in values]
 u['area']=u['sample type'].map({'GM_close':'close','GM_plaque':'plaque','GM_tangle':'tangle','GM_far':'far','reference':'ref','GM':'ctrl'})
 u['idp']=u.index.str.split('_').str[0]
 assert u.area.notna().all() and (u[u.area.isin(AREAS)].groupby('idp').area.nunique()==4).all() and u[u.area.isin(AREAS)].groupby('idp').size().eq(4).all()
 t=pd.read_csv(p,sep='\t',index_col=0)
 assert set(t.columns)==set(u.index)and t.shape==(26998,58) and t.index.is_unique
 w=new(10055287,1)
 i=w.get_sheet_by_index(0).to_python()
 g=pd.Series([v[1]for v in i[1:]],index=[v[0]for v in i[1:]],name='sim').reindex(t.index)
 assert g.index.is_unique
 meta=symbols()
 h=pd.Series(meta.simbolo.to_numpy(),index=meta.Ensembl).reindex(t.index.str.split('.').str[0])
 h.index=t.index
 g=g.mask(g.eq(''));pr=g.notna()&h.notna()
 print('mapeados',int(pr.sum()),'idénticos',int((g[pr]==h[pr]).sum()),flush=True)
 g=g.combine_first(h)
 obs=(~g.duplicated(keep=False))&g.notna()&~t.index.str.contains('_PAR_Y')
 v=t[obs].copy();v.index=g[obs]
 assert set(TRIO+META[:2]+NEUR+PRE)<=set(v.index)
 return t.T, u.loc[t.columns],v.T,g
def scales(x,u,y):
 exp=x.loc[u.area.ne('ref')];a=exp.loc[:,exp.min()>0]
 ratio=x[a.columns]/np.exp(np.log(a).mean(axis=0))
 meds=ratio.median(axis=1)
 assert len(meds)==58 and (meds>0).all()
 pairs={'mediana':np.log2((y+.5).div(meds,axis=0)),'cpm':np.log2((y+.5).div(x.sum(axis=1),axis=0)*1.e6)}
 pairs['cuantil']=normal(np.log2(y+.5).T,'cuantil').T
 pairs['neuronas']=pairs['mediana'].sub(pairs['mediana'][NEUR].mean(axis=1),axis=0)
 pairs['pre']=pairs['mediana'].sub(pairs['mediana'][PRE].mean(axis=1),axis=0)
 return pairs
def paper(x,u,v,g):
 w=new(10055287,1)
 out=[];diff=[];qc=[]
 for ix,k in enumerate(['plaque','close','tangle','far']):
  a=w.get_sheet_by_index(ix).to_python()
  b=pd.DataFrame([i[:10]for i in a[1:]],columns=a[0][:10]).set_index('ensembl_id')
  r=b[b.symbol.isin(TRIO+META[:2]+NEUR+PRE+['MAP1B'])][['symbol','logFC','CI.L','CI.R','t','P.Value','adj.P.Val']]
  out.append(r.reset_index().assign(area=k))
  ex=np.array([i[12:30]for i in a[1:]],float)
  # Validar grupos y emparejamiento mediante la concordancia de los perfiles de expresión relativa.
  h=(u.area.eq(k)|u.area.eq('ctrl'))
  j=x.loc[h,b.index];raw=np.log2(j.to_numpy().T+.5)
  raw-=raw.mean(axis=1,keepdims=True)
  cor=np.corrcoef(ex.T,raw.T)[:18,18:]
  match=np.argmax(cor,axis=1)
  valid=len(np.unique(match))==18 and np.array_equal(u.loc[j.index[match]].area.to_numpy(),['ctrl']*8+[k]*10)
  qc.append(dict(area=k,n=18,coherente=int(valid),min_cor=cor.max(axis=1).min(),mediana=cor.max(axis=1).mean()))
  if valid:
   rel=pd.DataFrame(ex.T,index=j.index[match],columns=b.index)
   rel=rel.loc[:,rel.columns.intersection(g[~g.duplicated(keep=False)&g.notna()].index)]
   rel.columns=g.loc[rel.columns]
   diff.append(rel.loc[u[u.area.eq(k)].index,TRIO+META[:2]+PRE])
 save(pd.concat(out,ignore_index=True),'r6_somas_226901_autores')
 save(qc,'r6_somas_226901_cruce')
 print(qc,flush=True)
def take(u,v,area):
 h=u[u.area.eq(area)];z=v.loc[h.index].copy();z.index=h.idp
 return z.sort_index()
def analyse():
 x,u,y,g=files();s=scales(x,u,y)
 paper(x,u,y,g)
 gg,pan=panels();ss=set(gg+NEUR+PRE+['MAP1B','NRXN1','NRXN2','VGF','GFAP','CX3CR1','AIF1','MBP','SLC1A3','SLC1A2','AQP4','SST','PVALB','GAD1','MAPT','NPTX2','DLG4','SHANK2'])
 rr=[];d=[];c=[]
 for method,z in s.items():
  zz=aug(z[z.columns.intersection(sorted(ss))])
  for key,f in pan.items():
   j=f.index.intersection(z.columns)
   zz[key]=(z[j]@f.loc[j])/len(j)
   if method=='mediana':print(key,len(j),flush=True)
  for a,b in [('tangle','far'),('plaque','far'),('close','far'),('plaque','tangle'),('plaque','close'),('far','ctrl'),('tangle','ctrl')]:
   v=cmp(take(u,zz,a),take(u,zz,b),b!='ctrl')
   m=v.senal.isin(META)
   v.loc[m,'holm4']=holm(v.loc[m,'p'])
   v['escala']=method;v['a']=a;v['ref']=b
   v['principal']=m&(a=='tangle')&(b=='far')&(method=='mediana')
   rr.append(v)
   if a=='tangle'and b=='far':
    q=cmp(take(u,z,a),take(u,z,b),True)
    base=take(u,y,b)
    q['mediana']=base.median().to_numpy();q['q']=bh(q.p);q['escala']=method
    d.append(q)
  z0=take(u,zz,'ref')
  for f in zz:
   c.append(dict(escala=method,senal=f,n=len(z0),sd=z0[f].std(),minimo=z0[f].min(),maximo=z0[f].max(),rango=z0[f].max()-z0[f].min()))
 t=pd.concat(rr,ignore_index=True);t['q_todas']=bh(t.p)
 save(t,'r6_somas_226901');save(pd.concat(d,ignore_index=True),'r6_somas_226901_genes');save(c,'r6_somas_226901_tecnica')
 print(report(t[t.a.eq('tangle')&t.ref.eq('far')&((t.escala.eq('mediana')&t.senal.isin(META+['MAP1B','pre_sin','externo','NRXN3_pre','NRXN3_otras']))|t.senal.eq('NRXN3'))],'senal escala n delta b li ls p pos holm4'))
 print(report(t[t.senal.eq('NRXN3')&t.escala.eq('mediana')],'a ref b delta p pos'))
if __name__=='__main__':analyse()
