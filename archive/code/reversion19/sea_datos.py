from sea_extrae import *
LONG=BASE_SEA=['edad','mujer','braak','cerad']
CORT=BASE_SEA+['derecho','cortical']
ANAT=CORT+['inferior']
COP_SEA=['late','lewy','microinfartos','arteriolas','caa']
V3='10Xv3.1';HT='10xV3.1_HT';MULTI='10xMulti'
CLASSES=['L23-IT','L4-IT','L5-IT','L6-IT','Sst','Pvalb','Lamp5','Vip','Astrocyte','Oligodendrocyte','Immune']
LUM=['ab40r','ab42r','tr','pr','ab40g','ab42g','tg','pg']
def remap(t):
 lookup=pd.Series(P.index,index=P['Donor ID'])
 assert t.index.is_unique and t.index.isin(lookup.index).all()
 t.index=t.index.map(lookup)
 return t
def xdata(f,idx=0):
 path=sea_file('tablas/'+f)
 return CalamineWorkbook.from_path(str(path)).get_sheet_by_index(idx).to_python()
@lru_cache(None)
def volumetria():
 r=xdata('sea-ad_cohort_mri_volumetrics.xlsx')
 v=pd.DataFrame(r[1:],columns=r[0]).set_index('Donor ID').apply(pd.to_numeric,errors='coerce')
 assert len(v)==84 and set(v.index)==set(P['Donor ID'])
 def hemi(k):
  q=v.loc[:,v.columns.str.startswith(k+' ')].copy()
  q.columns=q.columns.str.slice(len(k)+1)
  assert q.shape[1]==75 and set(q.notna().sum(axis=1).unique())=={75,0}
  return q
 a,b=hemi('Left'),hemi('Right')
 assert set(a.columns)==set(b.columns) and not (a.notna().any(axis=1)&b.notna().any(axis=1)).any()
 z=a.combine_first(b)
 z['derecho']=b.notna().any(axis=1).astype(int);z=z.dropna()
 assert len(z)==79 and z.derecho.sum()==46
 z=remap(z)
 s={'inferior':'Inferior Temporal Cortex Volume','cortical':'Hemisphere Cortex Volume','medio':'Middle Temporal Cortex Volume','hipocampo':'Hippocampus Volume','superior':'Superior Temporal Cortex Volume'}
 for k,col in s.items():
  assert z[col].gt(0).all(),col
  z[k]=np.log(z[col])
 z['fuera_ITG']=np.log(np.exp(z.cortical)-np.exp(z.inferior))
 return z[list(s)+['derecho','fuera_ITG']]
@lru_cache(None)
def lum():
 r=xdata('sea-ad_cohort_mtg-tissue_extractions-luminex_data.xlsx')
 assert 'RIPA' in r[0][1] and 'GuHCl' in r[0][5] and r[1][1:5]==r[1][5:9]
 assert [k.split()[0] for k in r[1][1:5]]==['ABeta40','ABeta42','tTAU','pTAU']
 t=pd.DataFrame(r[2:],columns=['Donor ID']+LUM).set_index('Donor ID').apply(pd.to_numeric)
 assert len(t)==84 and set(t.index)==set(P['Donor ID']) and (t>0).all().all()
 t=remap(t)
 z=np.log(t)
 z['drg']=z.pr-z.pg;z['dpr']=z.pr-z.tr;z['dpg']=z.pg-z.tg
 z['trg']=z.tr-z.tg
 z['adr']=z.ab42r-z.ab40r;z['adg']=z.ab42g-z.ab40g
 return z
@lru_cache(None)
def qnp():
 r=xdata('sea-ad-quantitative-neuropathology-063026.xlsx',1)
 q=pd.DataFrame(r[1:],columns=r[0])
 assert q['analysis region'].eq('Grey matter').all()
 y={}
 fields={'AT8':'percent AT8 positive area','placas':'percent 6e10 positive area','NeuN':'number of NeuN positive cells per area','nAT8':'number of AT8 positive cells per area'}
 for g,d in q.groupby('brain region'):
  t=remap(d.set_index('Donor ID')[list(fields.values())].rename(columns={s:z for z,s in fields.items()}).apply(pd.to_numeric,errors='coerce'))
  assert t.notna().any().any()
  y[g]=t
 return y
@lru_cache(None)
def clin():
 d=P.copy()
 d=d.join(volumetria()).join(lum())
 for k,u in qnp().items():
  z=u.copy()
  for name in z:
   if z[name].count():
    assert z[name].dropna().min()>=0
    z[name]=np.log1p(z[name]*(100 if name in ['placas','AT8'] else 1))
  d=d.join(z.add_suffix('_'+k))
 assert len(d)==84
 d['estudio']=d.index.isin(ids)
 d['con_mri']=d.estudio&d.inferior.notna()
 assert d.estudio.sum()==47 and d.con_mri.sum()==43
 return d
@lru_cache(maxsize=5)
def individual(stem):
 block=L.loc[L.archivo.eq(stem+'.h5ad')].sort_values('fila_0').copy()
 with np.load(C/('sea_'+stem+'.npz'),allow_pickle=False) as t:
  assert DESC.loc['pseudobulk/'+stem+'.h5ad'].sha256==t['source'].item()
  assert np.array_equal(block.suma_X,t['tot']) and np.array_equal(block.fila_0,np.arange(len(block)))
  genes=t['labs'];raw=t['m']
 assert (P.loc[block.id,'Donor ID'].to_numpy()==block['Donor ID'].to_numpy()).all()
 return block.reset_index(drop=True),raw,genes
def counts(stem='L23-IT',region='MTG',method=V3,allrows=False,sel=None):
 block,raw,genes=individual(stem)
 j=block['Brain Region'].eq(region)
 if method is not None:j&=block.method.eq(method)
 if not allrows:j&=~block.experiment_component_failed
 if sel is not None:j&=block.Supertype.isin(sel)
 v=block.loc[j].copy()
 v['mumi']=v.suma_X*v.method.eq(MULTI)
 q=v.groupby('id')[['n','suma_X','mumi']].sum()
 q['fraccion_multi']=q.mumi/q.suma_X;q['prof']=np.log(q.suma_X/q.n)
 q['ln']=np.log(q.n)
 m=pd.DataFrame(raw[j.to_numpy()],columns=genes,index=v.id).groupby(level=0).sum().astype(float)
 assert q.index.equals(m.index)
 return q,m
@lru_cache(maxsize=2)
def weight0():return weights()[0]
def norm(q,m,cutoff=50,add=.5):
 q=q.loc[q.n.ge(cutoff)].copy();m=m.loc[q.index]
 a=np.log2(m.div(q.suma_X,axis=0)*1.e6+add)
 z=(a-a.mean())/a.std(ddof=1).replace(0,np.nan)
 return q,z,a
def score(q,z,w,coverage):
 for name in ['temprana','tardia','temprana_comun','tardia_comun','temprana_sinm','tardia_sinm']:
  weights0=w[name];genes=weights0.index.intersection(z.dropna(axis=1).columns)
  omega=weights0.loc[genes]-weights0.loc[genes].mean()
  coverage[name]=len(genes)
  if len(genes)>15:q[name]=st(z[genes].to_numpy()@omega.to_numpy())
 q['motores']=st(z[['MYO5A','MYH10']].mean(axis=1,skipna=False))
 q['sinapsis']=st(z[SY6].mean(axis=1,skipna=False))
 q['ampas']=st(z[['GRIA1','GRIA2']].mean(axis=1,skipna=False))
 for k in ['MYO5A','MYH10','MYH9','MYO5B','DLG4','SYP','NPTX2','VGF','NADK2','LRP1','NRN1','GPHN','BACE1','WWC1','SARM1','NAMPT','NMNAT2']:
  q[k]=z[k]
 return q
def data(stem='L23-IT',region='MTG',method=V3,cutoff=50,add=.5,allrows=False,sel=None):
 q,m=counts(stem,region,method,allrows,sel);q,z,a=norm(q,m,cutoff,add)
 if len(q)<12:return None
 cov={}
 q=score(q,z,weight0(),cov)
 d=clin().join(q,how='inner')
 d.attrs.update(cov)
 return d
if __name__=='__main__':
 d=data()
 print(d.attrs)
 print(len(d),d.estudio.sum(),d.con_mri.sum())
 print(clin().loc[ids,['AT8_MTG','AT8_ITG','NeuN_ITG','placas_ITG','inferior']].notna().sum().to_dict())
