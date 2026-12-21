from sst_prepara import SAVE
from sst_genoma import *
def weights_out(u,y,depth=None):
 # Leave the person out when estimating the other donors' subtype profile.
 f=u.copy()
 if depth is None:
  f['den']=f.n;f['num']=f[y]*1.e6
 else:
  f=f[f.n>=depth].copy()
  f['den']=1;f['num']=f[y]
 g=f.groupby(['id','subtipo'],observed=True)[['num','den']].sum()
 t=g.groupby(level=1).transform('sum')-g
 assert t.den.gt(0).all()
 g['pred']=g.den*(t.num/t.den)
 h=g.groupby(level=0).sum()
 obs=h.num/h.den;mod=h.pred/h.den
 if depth is None:
  obs=np.log2(obs+.5);mod=np.log2(mod+.5)
 else:
  obs=obs.where(h.den>=30);mod=mod.where(h.den>=30)
 return pd.DataFrame({'observado':obs,'mezcla':mod,'interno':obs-mod,'base':h.den})
def metrics_lib(file='Sst'):
 block=individual(file)[0].copy()
 with h5py.File(SEA/'pseudobulk'/(file+'.h5ad')) as f:
  for code,k in [('intron','Reads_mapped_confidently_to_intronic_regions'),('exon','Reads_mapped_confidently_to_exonic_regions'),
   ('antisense','Reads_mapped_antisense_to_gene'),('capture','Fraction_of_transcriptomic_reads_in_cells'),
   ('med_genes','Median_genes_per_cell'),('satur','sequencing_saturation')]:
   block[code]=pd.to_numeric(readcol(f['obs'],'GEX_'+k),errors='coerce')
 block['r_intr']=np.log(block.intron/block.exon)
 return block
def library_controls(blk,region,method):
 v=blk[(blk['Brain Region']==region)&(blk.method==method)&~blk.experiment_component_failed]
 t=v[['intron','exon','antisense','capture','med_genes','satur','r_intr']].copy()
 w=v.suma_X
 return t.mul(w,axis=0).groupby(v.id).sum(min_count=1)/t.notna().astype(float).mul(w,axis=0).groupby(v.id).sum().replace(0,np.nan)
def signal_other(reg,method,stem='Sst'):
 rows=[]
 total=L.loc[(L['Brain Region']==reg)&(L.method==method)&~L.experiment_component_failed].copy()
 for src in L.archivo.unique():
  if src==stem+'.h5ad':continue
  name=src.split('.')[0]
  q,m=counts(name,reg,method)
  if len(q)==0:continue
  c=q[['suma_X','n']].copy();c['myo']=m.MYO5B;c['src']=name
  rows.append(c)
 e=pd.concat(rows)
 z=e.groupby(level=0).sum(numeric_only=True)
 q=pd.DataFrame(index=z.index)
 q['resto_MYO5B']=np.log2(1.e6*z.myo/z.suma_X+.5)
 for label,eg in [('Pvalb','Pvalb'),('L23','L23-IT'),('Oligo','Oligodendrocyte')]:
  u=e[e.src.eq(eg)]
  q['MYO5B_'+label]=np.log2(1.e6*u.myo/u.suma_X+.5)
 ig=total[total.Class.eq('Neuronal: GABAergic')].groupby('id').n.sum()
 ss=total[total.Subclass.eq('Sst')].groupby('id').n.sum()
 q['fr_Sst']=np.log((ss+.5)/(ig-ss+.5))
 return q
def comp(reg,method,blk,cells):
 d=data('Sst',reg,method)
 cov=library_controls(blk,reg,method)
 if d is None:return
 w=cells.loc[(cells.method==method)&cells.region.eq(reg)&~cells.fail].copy()
 assert w.groupby('id').size().loc[d.index].eq(d.n).all()
 idx=d.index
 d=d.join(cov).join(signal_other(reg,method))
 q=weights_out(w,'MYO5B')
 assert np.allclose(st(q.observado.loc[d.index]),d.MYO5B)
 d=d.join(q.add_prefix('cpm_'))
 for dep in [2000,4000,8000]:
  q=weights_out(w,'MYO5B_'+str(dep),dep)
  d=d.join(q.add_prefix('d'+str(dep)+'_'))
 q=w.loc[w.MYO5B>0]
 p=q.groupby('id').agg(positive=('MYO5B','size'),intensidad=('MYO5B','mean'))
 p['intensidad_cpm']=np.log2(1.e6*q.groupby('id').MYO5B.sum()/q.groupby('id').n.sum()+.5)
 d=d.join(p.where(p.positive>=15)).copy()
 d['fr_positivo']=w.MYO5B.gt(0).groupby(w.id).mean()
 d['db']=w.groupby('id').db.mean()
 d['mt']=w.groupby('id').mt.mean()
 d['genes']=np.log(w.groupby('id').g.mean())
 d['excl_db']=weights_out(w.loc[(w.db<=w.db.quantile(.9))&w.PVALB.eq(0)],'MYO5B').interno
 # Avoid using very sparsely represented subtypes in equal-weight check.
 raw=w.groupby(['id','subtipo'],observed=True)[['MYO5B','n']].sum()
 n=w.groupby(['id','subtipo'],observed=True).size()
 l=np.log2(raw.MYO5B*1.e6/raw.n+.5).where(n>=5).unstack()
 keep=l.notna().sum()>=int(np.ceil(len(l)*.75))
 h=l.loc[:,keep]
 if h.shape[1]>=2:
  z=(h-h.mean())/h.std()
  d['igual']=z.mean(axis=1).where(h.notna().sum(axis=1)>=np.ceil(h.shape[1]*.70))
 d['num_subtipos']=h.shape[1]
 if method==V3 and reg in ['MTG','DFC']:
  a,Y=byregion(reg)
  g=genes();sel=g.simbolo.str.contains(r'^(?:AC|AL)\d|\-AS\d+$',na=False)&((Y>0).sum(axis=0)>=int(np.ceil(len(a)*.70)))
  b=np.log2(Y[:,sel]/a.suma_X.to_numpy()[:,None]*1e6+.5)
  control=np.median(st(b),axis=1)
  d['ARN_comun']=pd.Series(control,index=a.index)
  d['n_comun']=b.shape[1]
 return d,w
def check(d,x,y,ad,reg,method,model='base'):
 f=d[[x,y]+ad].dropna()
 if len(f)<max(18,len(ad)+6) or f.std().min()<1.e-9:return
 h=regress(f,x,y,ad)
 return dict(region=reg,metodo=method,senal=x,resultado=y,ajuste=model,rho=f[x].corr(f[y],method='spearman'),**h)
def main():
 blk=metrics_lib();cells=pd.read_parquet(SAVE)
 out=[];delta=[];typ=[];ref=[];details=[];ctrl=[]
 for reg,method in [('MTG',V3),('DFC',V3),('MTG',MULTI),('DFC',MULTI),('ITG',HT),('STG',HT),('V1C',HT)]:
  d,w=comp(reg,method,blk,cells)
  y='NeuN_'+reg
  details.append(dict(region=reg,metodo=method,n=len(d),class_n=d.n.sum(),subtipos_igual=d.num_subtipos.iat[0],genes_comun=d.n_comun.iat[0] if 'n_comun' in d else None))
  for typ0,h in w.groupby('subtipo',observed=True):
   a=dict(region=reg,metodo=method,subtipo=typ0,n_celulas=len(h),n_personas=h.id.nunique(),MYO5B_cpm=h.MYO5B.sum()/h.n.sum()*1.e6,detectado=h.MYO5B.gt(0).mean(),d4000=h.MYO5B_4000.mean())
   typ.append(a)
   u=h.groupby('id')[['MYO5B','n']].sum()
   z=d.copy()
   z['expr']=np.log2(u.MYO5B/u.n*1e6+.5).where(h.groupby('id').size().ge(8))
   z['composicion']=np.log((u.n.fillna(0).reindex(d.index,fill_value=0)+.5)/d.suma_X)
   for k in ['expr','composicion']:
    r=check(z,k,y,ADJ,reg,method)
    if r:ref.append(dict(subtipo=typ0,**r))
  for tag in ['cpm','d2000','d4000','d8000']:
   vals={}
   for part in ['observado','mezcla','interno']:
    k=tag+'_'+part;r=check(d,y,k,ADJ,reg,method)
    if r:vals[part]=r['b']
   if len(vals)==3:
    assert abs(vals['observado']-vals['mezcla']-vals['interno'])<1.e-8
    delta.append(dict(region=reg,metodo=method,unidad=tag,n=r['n'],**vals))
  adjs={'base':[],'nucleos':['ln'],'Sst':['fr_Sst'],'otras_clases':['resto_MYO5B'],'Pvalb':['MYO5B_Pvalb'],'oligo':['MYO5B_Oligo'],'lesion':['AT8_'+reg,'placas_'+reg],
   'intrones':['r_intr'],'captura':['capture'],'antisense':['antisense'],'calidad_lecturas':['r_intr','antisense','capture'],
   'calidad_celular':['db','mt','genes'],'comun':['ARN_comun'],'mezcla':['cpm_mezcla'],'modelo_extenso':['cpm_mezcla','r_intr','capture','ln','fr_Sst','AT8_'+reg,'placas_'+reg]}
  for x in ['MYO5B','cpm_observado','cpm_mezcla','cpm_interno','d2000_observado','d2000_interno','d4000_observado','d4000_mezcla','d4000_interno','d8000_observado','d8000_interno',
    'fr_positivo','intensidad','intensidad_cpm','excl_db','igual','r_intr','intron','exon','antisense','capture','med_genes','satur','ARN_comun','MYO5B_Pvalb','MYO5B_Oligo','MYO5B_L23','resto_MYO5B','fr_Sst']:
   if x not in d:continue
   for mode,add in adjs.items():
    if mode!='base' and x not in ['MYO5B','d4000_interno','cpm_interno']:continue
    if mode=='mezcla' and x!='MYO5B':continue
    if mode=='modelo_extenso' and x!='MYO5B':continue
    if not set(add)<=set(d.columns):continue
    r=check(d,x,y,ADJ+add,reg,method,mode)
    if r:out.append(r)
   if x not in ['MYO5B','cpm_observado','cpm_mezcla','cpm_interno','d4000_observado','d4000_interno','r_intr','capture','antisense']:continue
   if x!='MYO5B':
    r=check(d,x,'MYO5B',ADJ,reg,method)
    if r:ctrl.append(r)
  print(reg,method,len(d),flush=True)
 a=pd.DataFrame(out);a['q_global']=bh(a.p)
 f=pd.DataFrame(ref);f['q_global']=bh(f.p)
 save(a,'sst_separa');save(delta,'sst_descompone');save(typ,'sst_subtipos');save(f,'sst_dentro');save(details,'sst_disponible');save(ctrl,'sst_cruces')
 print(report(a[a.metodo.eq(V3)&a.region.eq('MTG')&((a.senal.eq('MYO5B'))|a.ajuste.eq('base')&a.senal.isin(['cpm_mezcla','cpm_interno','d4000_interno','ARN_comun','igual','r_intr']))],'senal ajuste n r p',4))
if __name__=='__main__':main()
