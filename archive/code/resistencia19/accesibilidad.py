from accesibilidad_extraer import *
from estadistica import *
def panel(pos):
 g=pd.read_parquet(DATA/'hg38.parquet')
 ix={};coords=[]
 for y in g[g.gen.isin(DROP)].itertuples():
  match=pos[(pos.chrom==y.chrom)&pos.pos.between(y.start-50000,y.end+50000)]
  cols=match.local.to_numpy()
  if len(cols):ix[y.gen]=cols
  if y.gen in ['SST','PVALB','VIP']:
   prom=match[abs(match.pos-y.tss)<=2000].local.to_numpy()
   if len(prom):ix[y.gen+'_TSS']=prom
   for i,x in enumerate(match.itertuples()):
    k=y.gen+'_'+str(i+1);ix[k]=np.array([x.local])
    coords.append([k,x.name,x.pos-y.tss,x.local in prom])
 assert len(ix['SST'])==7 and len(ix['SST_TSS'])==1
 save(pd.DataFrame(coords,columns=['medida','pico','dist_inicio','promotor']),'abierto_coordenadas')
 return ix
def aggregate(assay):
 m=pd.read_parquet(DATA/'atac_deep.parquet')
 p=pd.read_parquet(DATA/'pred_atac.parquet')
 X,pos=(get_simple() if assay=='ATAC' else get())
 sel=m.multi.eq(assay=='multi')
 m=m[sel].reset_index(drop=True);p=p[sel].reset_index(drop=True)
 assert X.shape[0]==len(m)==len(p)
 groups=panel(pos)
 out=[]
 for typ,marker in [('Sst','SST'),('Vip','VIP'),('Pvalb','PVALB')]:
  label=m['sub']==typ
  pred=(p.identidad==CLASSES.index(typ))&p.acepta
  for source,flag in [('red',pred),('red_qc',pred&m.ok),('atlas',label&m.ok),('acuerdo',label&m.ok&pred)]:
   c=m[flag].copy()
   count=c.groupby('id').agg(nt=('id','size'),peak=('leidos','median'),frag=('frag','median'),nuc=('nuc','median'),db=('db','median'),atac_ok=('ok','mean'))
   codes=count.index.get_indexer(c.id)
   rows=np.arange(len(c))
   C=sparse.csr_matrix((10000/(c.leidos.to_numpy()*count.nt.to_numpy()[codes]),(codes,rows)),shape=(len(count),len(c)))
   Z=X[flag.to_numpy()]
   mat=(C@Z).toarray()
   vals={}
   for k,j in groups.items():vals[k]=mat[:,j].sum(axis=1)
   for k in ['SST','VIP','PVALB']:
    hits=np.asarray(Z[:,groups[k]].sum(axis=1)).ravel()
    vals[k+'_cualquiera']=np.bincount(codes,weights=(hits>0))/count.nt.to_numpy()
   vals['reserva']=mat.sum(axis=1)
   vals['r_sin_SST']=vals['reserva']-vals['SST']
   vals['rel_SST']=vals['SST']/np.maximum(vals['r_sin_SST'],1.e-10)
   f=pd.concat([count.reset_index(),pd.DataFrame(vals)],axis=1)
   f['modalidad']=assay;f['origen']=source;f['tipo']=typ
   out.append(f)
   if source=='red':print(assay,typ,len(c),len(count),int((count.nt>=20).sum()),flush=True)
 del X
 res=pd.concat(out);res.to_parquet(DATA/('abierto_'+assay+'.parquet'),index=False)
 return res
def tests():
 df=pd.concat([pd.read_parquet(DATA/('abierto_'+j+'.parquet')) for j in ['ATAC','multi']])
 ru=read(R/'partes_valores_ARN.tsv')
 pos=pd.read_parquet(DATA/'coords_reserva.parquet')
 groups=panel(pos)
 whole=[k for k in groups if '_' not in k]
 print('genes',len(whole),flush=True)
 out=[];large=[];nucs=[]
 for (assay,typ,source),z in df.groupby(['modalidad','tipo','origen']):
  sym={'Sst':'SST','Pvalb':'PVALB','Vip':'VIP'}[typ]
  a=z[z.nt>=20].set_index('id')
  r=ru[(ru.grupo=='RNA_pred')&(ru.tipo==typ)].set_index('id')
  test=[sym]+[k for k in groups if k.startswith(sym+'_')]+[sym+'_cualquiera']
  if typ=='Sst':test+=['rel_SST','r_sin_SST']
  if len(a)<10:continue
  ph=P.loc[a.index]
  quality=pd.concat([ph[AGE+Q],np.log(a[['peak','frag']]),a[['nuc']]],axis=1)
  t=ph.tau_MTG.rank(pct=True)
  c=ph[AGE]
  tasks=[('tau',t,c),('tau_rangos',t,c),('calidad',t,quality),('otras',t,ph[AGE+CO]),('ARN',np.log(r.detection.reindex(a.index)),c),('ARN_tau',np.log(r.detection.reindex(a.index)),c.assign(tau=t)),('cognicion',ph.casi.where(a.index.isin(ids)),ph[BASE])]
  nucs.append([assay,typ,source,len(a),a.nt.sum(),a.nt.median(),a[sym].median(),a[sym+'_cualquiera'].median(),a.atac_ok.mean()])
  for lab,y,cov in tasks:
   rows=y.notna()&cov.notna().all(axis=1)
   if rows.sum()<max(15,cov.shape[1]+6):continue
   if lab=='tau' and source=='red':
    x=a[whole].loc[rows];x=x.loc[:,x.nunique()>1]
    f=family(y[rows],x,cov[rows],9999,439)
    f['clase']=typ;f['medida']=assay;large.append(f)
   x=a[test].loc[rows]
   if lab=='tau_rangos':x=x.rank()
   x=x.loc[:,x.nunique()>1]
   f=family(y[rows],x,cov[rows],19999 if typ=='Sst' and source=='red' else 4999,439)
   f['modalidad']=assay;f['origen']=source;f['clase']=typ;f['contraste']=lab
   out.append(f)
 v=pd.concat(out);v['q_global']=bh(v.p_perm)
 u=pd.concat(large);u['q_global']=bh(u.p_perm)
 save(v,'abierto_resultados');save(u,'abierto_genes')
 save(pd.DataFrame(nucs,columns=['modalidad','tipo','origen','personas','nucleos','n_med','media_por10k_med','deteccion_med','qc_proporcion']),'abierto_soporte')
 print(v[(v.clase=='Sst')&(v.origen=='red')&v.tipo.isin(['SST','SST_TSS'])][['modalidad','tipo','contraste','n','r','inf','sup','p_perm','p_max','q_global']].round(5).to_string(index=False),flush=True)
if __name__=='__main__':
 for assay in sys.argv[1:]:
  if assay in ['multi','ATAC']:aggregate(assay)
  if assay=='unir':tests()
