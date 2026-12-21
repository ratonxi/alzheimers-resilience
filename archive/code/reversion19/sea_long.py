from sea_extreg import *
@lru_cache(None)
def meta_l():
 return pd.read_parquet(OLD/'hg38.parquet').set_index('gen')
AGEQ=['placas','edad','mujer','prof']
GEX=['balance','gex_cel','gex_read','ln']
LONGC=['long5','robusta','long20','pares','impares']
def info(x,m):
 meta=meta_l().reindex(m.columns)
 meta['len2']=np.log2(meta.length)
 meta['cuentas']=m.median(axis=0)
 meta['exp']=x.mean(axis=0)
 meta['sd']=x.std()
 meta['deteccion']=m.gt(0).mean(axis=0)
 meta['par']=pd.to_numeric(meta.chrom.str.extract(r'^chr(\d+)$',expand=False),errors='coerce')%2
 meta['medida']=(meta.sd>1.e-10)&meta.len2.notna()&~meta.index.isin(SKIP)
 return meta
def score_long(x,meta,mask,rank=False):
 data=meta.loc[mask,['len2','exp']].copy()
 assert len(data)>=40,len(data)
 x0=x[data.index].values
 l=data.len2
 if rank:l=l.rank(pct=True)
 cuts=pd.qcut(data.exp.rank(method='first'),10,labels=False)
 u=(l-l.groupby(cuts).transform('mean')).values
 if rank:x0=stats.rankdata(x0,axis=0)/(len(x)+1)
 z=(x0-x0.mean(axis=0))@u/np.sum(u*u)
 return z
def inp_l(d,m):
 x=np.log2(m.div(d.suma_X,axis=0)*1.e6+.5)
 meta=info(x,m)
 q=d.copy()
 include=meta.medida&meta.cuentas.ge(5)
 for s in LONGC:
  mask=include.copy()
  if s=='long20':mask&=meta.cuentas.ge(20)
  if s in ['pares','impares']:mask&=meta.par.eq(int(s=='impares'))
  if mask.sum()>40:q[s]=score_long(x,meta,mask,s=='robusta')
  else:q[s]=np.nan
 q['contraste']=x.loc[:,include&meta.length.gt(150000)].mean(axis=1)-x.loc[:,include&meta.length.lt(30000)].mean(axis=1)
 for s in SKIP:q[s]=x[s]
 q['PLCL2/UBA1']=q.PLCL2-q.UBA1
 return q,meta,x
def measured_s(q,tag):
 for s,cc in [('media',AGEQ),('sinprof',AGEQ[:-1]),('calidad',AGEQ+['rinlocal','pmi','ln']),('lecturas',AGEQ+GEX),('todas',AGEQ+GEX+['rinlocal','pmi']),('extra',AGEQ+['rel_itg','derecho','NeuN']),('ley',AGEQ+['long5']),('ley_qc',AGEQ+['long5']+GEX),('ley2',AGEQ+['robusta'])]:
  names=[tag]
  if s in ['media','sinprof','calidad','lecturas','todas','extra']:names+=LONGC+['contraste']
  if tag=='PLCL2/UBA1':names+=['PLCL2','UBA1']
  fit=massfit(q,names,'AT8',cc,True)
  if len(fit):yield fit.assign(modelo=s)
def matching(q,meta,x,tag):
 mask=meta.medida&meta.cuentas.ge(5)
 names=meta.index[mask].tolist()
 signals=x[names]
 u=pd.concat([q,signals],axis=1)
 u0=u.dropna(subset=['AT8']+AGEQ)
 if len(u0)<18:return [],pd.DataFrame()
 sc=pd.DataFrame({'mu':meta.exp,'lsd':np.log2(meta.sd+.0001)/.6,'ll':meta.len2/2,'det':meta.deteccion/.25})
 rows=[];genes=tag.split('/')
 distances=[]
 for gene in genes:
  dif=sc.loc[names].sub(sc.loc[gene])
  dist=(dif*dif).sum(axis=1).pow(.5).sort_values()
  distances.append(dist.iloc[:100])
 maps=[]
 for model,cc in [('media',AGEQ),('ley',AGEQ+['long5'])]:
  all0=massfit(u,names+genes,'AT8',cc,True,False)
  if all0.empty:continue
  t=all0.set_index('senal')
  mstat=meta.loc[names,['len2','exp','cuentas','sd']].join(t[['r','b','p']]).dropna()
  rho=stats.spearmanr(mstat.len2,mstat.r).statistic
  for s in ['r','p']:mstat[s+'_order']=stats.rankdata(-abs(mstat[s]) if s=='r' else mstat[s])
  fit=massfit(q,[tag],'AT8',cc,True)
  if fit.empty:continue
  x0=fit.r.iloc[0];y0=fit.p.iloc[0]
  controls=distances[0].index
  if len(genes)==2:
   g=x[controls].values;ref=x[distances[1].index].values
   prep=pd.DataFrame((g[:,:,None]-ref[:,None,:]).reshape(len(g),-1),index=x.index,columns=['C'+str(i) for i in range(10000)])
   match=massfit(pd.concat([q,prep],axis=1),prep.columns.to_list(),'AT8',cc,True,False)
   rank0,nall=np.nan,np.nan
  else:
   match=t.loc[t.index.isin(controls)]
   nall=len(mstat)
   rank0=1+(mstat.r.abs()>abs(x0)).sum()
  rows.append(dict(modelo=model,senal=tag,n=fit.n.iloc[0],n_gene=len(mstat),r_len=rho,r=x0,p=y0,
     orden_abs=rank0,m_total=nall,equivalentes=len(match),superan_r=(match.r.abs()>abs(x0)).sum(),superan_p=(match.p<y0).sum(),r_medio=match.r.median(),
     med_dist=max(np.median(j) for j in distances),max_dist=max(np.max(j) for j in distances),r_gene=mstat.r.median()))
  maps.append(mstat.nsmallest(20,'p').reset_index().rename(columns={'index':'gen'}).assign(modelo=model))
 return rows,pd.concat(maps,ignore_index=True) if maps else pd.DataFrame()
def run():
 ts=[];ms=[];ex=[];mi=[];qa=[]
 measures={};dist={}
 for stem,area,tag,_ in FOCI:
  print(stem,area,flush=True)
  d,m=row_e(stem,area)
  q,meta,x=inp_l(d,m)
  rs=measured_s(q,tag)
  for s in rs:ts.append(s.assign(clase=stem,region=area,candidato=tag))
  k,t=matching(q,meta,x,tag)
  ms.extend([v|dict(clase=stem,region=area) for v in k]);ex.append(t.assign(clase=stem,region=area))
  for gene in tag.split('/'):
   read0=meta.loc[gene]
   mi.append(dict(clase=stem,region=area,gen=gene,longitud=read0.length,cuentas=read0.cuentas,sd=read0.sd,exp=read0.exp))
  for s in ['long5',tag,'AT8']:
   for ctrl in ['prof','ln','balance','gene_cnt','gex_cel','gex_read','rinlocal','pmi','placas','NeuN','AT8','long5','pares']:
    qa.append(dict(clase=stem,region=area,medida=s,variable=ctrl,n=q[[s,ctrl]].dropna().shape[0],r=q[s].corr(q[ctrl]),rho=q[s].corr(q[ctrl],method='spearman')))
 z=pd.concat(ts,ignore_index=True)
 z['q']=bh(z.p)
 save(z,'long_especifico');save(ms,'long_comparables');save(pd.concat(ex,ignore_index=True),'long_otros');save(mi,'long_meta');save(qa,'long_depende')
 print(report(pd.DataFrame(ms),'senal modelo n_gene r_len r p orden_abs equivalentes superan_r superan_p r_medio',5))
 print(report(z[(z.senal==z.candidato)&z.modelo.isin(['media','ley','lecturas','ley_qc'])|z.senal.eq('long5')&z.modelo.isin(['media','lecturas'])],'clase senal modelo n r p r_rangos mejora',5))
if __name__=='__main__':run()
