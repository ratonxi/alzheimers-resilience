from diez import *
METH={'31':'10Xv3.1','HT':'10xV3.1_HT','multi':'10xMulti'}
primary={r:s for s,k in [('31','DFC MEC MTG'),('HT','STG ITG V1C'),('multi','HIP LEC FI AnG')] for r in k.split()}
genes=['SST','KIF26B','RBFOX1','MEF2C','GAD1','GAD2','LHX6','NPY']
def prep():
 x=pd.read_parquet(DATA/'diez_sst.parquet')
 k=x.n.to_numpy()
 for gene in genes:
  z=x[gene].to_numpy()
  x['d_'+gene]=rare(k,z,4000)
 both=x.d_KIF26B+x.d_RBFOX1-rare(k,(x.KIF26B+x.RBFOX1).to_numpy(),4000)
 assert both.min()>=-1.e-6 and np.max(both-np.minimum(x.d_RBFOX1,x.d_KIF26B))<1e-6
 x['d_ambos']=np.maximum(both,0)
 u=x.groupby('grp').agg(n=('id','size'),mol=('SST','sum'),tot_umi=('n','sum'),mediana=('n','median'),n4=('d_SST','count'),mito=('mt','median'),dbl=('db','median'),rin=('rin','median'),clases=('subtipo','nunique'))
 v=x.groupby('grp')[['d_'+s for s in genes+['ambos']]].sum()
 q=pd.read_parquet(DATA/'diez_grupos.parquet')
 assert np.array_equal(q.n4,u.n4) and np.array_equal(q.nsst,u.n)
 q=q.merge(pd.concat([u.drop(columns='n4'),v],axis=1).reset_index(),on='grp',validate='one_to_one')
 q=q.merge(countn(),on=['id','region','method','nsst'],validate='one_to_one')
 assert len(q)==len(u)
 q=q.merge(neuro(),on=['id','region'],how='left',validate='m:1')
 q['lg_t']=np.log(q.tau+.01);q['lg_a']=np.log(q.ab+.01)
 q['lg_prof']=np.log(q.mediana);q['fraccion']=np.log(q.nsst/q.tot)
 q['SSTpm']=np.log(1.e6*(q.mol+.5)/(q.tot_umi+1))
 for name in genes+['ambos']:
  q['p_'+name]=np.log((q['d_'+name]+.5)/(q.n4+1))
 q['deteccion']=q.p_SST
 q['ambos_n']=q.p_ambos+q.fraccion
 q['ok']=(q.n>=20)&(q.n4>=15)
 q['main']=q.method.eq(q.region.map(primary).map(METH))
 q['act']=q.id.isin(S)
 q['grupo']=q.method.map({v:k for k,v in METH.items()})
 u=read(R/'zona_individual.tsv');u=u[(u.ajuste=='atlas')&(u.tipo=='Sst')].copy()
 z=u.merge(q,on=['region','method','id'],validate='1:1',suffixes=['_ant','_new'])
 assert len(z)==len(u)
 for a,b in [('n4_ant','n4_new'),('nt','nsst'),('mol_ant','mol_new'),('tot_ant','tot_umi'),('neuronas','tot_new'),('deteccion_ant','deteccion_new'),('fraccion_ant','fraccion_new')]:
  print(a,b,'error max',abs(z[a]-z[b]).max(),len(z),flush=True)
  assert np.allclose(z[a],z[b])
 q.to_parquet(DATA/'diez_resumen.parquet',index=False)
 support=q.groupby(['region','method','main']).agg(personas=('id','size'),celulas=('nsst','sum'),profundas=('n4','sum'),utiles=('ok','sum'),con_tau=('tau','count'),act=('act','sum')).reset_index()
 print(support.to_string(index=False),flush=True);save(support,'diez_soporte')
 return q
def regions(q):
 rows=[]
 for reg,t0 in q[q.main&q.ok].groupby('region'):
  t=t0.set_index('id');h=P.loc[t.index];cols=['fraccion','deteccion','SSTpm']
  contrast=['p_ambos','ambos_n','p_RBFOX1','p_KIF26B','p_MEF2C']
  for name,y,conf in [('tau',t.tau.rank(pct=True),h[AGE]),('tau_calidad',t.tau.rank(pct=True),h[AGE+Q]),('tau_prof',t.tau.rank(pct=True),pd.concat([h[AGE+Q],t[['lg_prof','mito','dbl']]],axis=1)),('casi',h.casi.where(t.act),h[BASE]),('casi_fraccion',h.casi.where(t.act),h[BASE].assign(fraccion=t.fraccion))]:
   ok=y.notna()&conf.notna().all(axis=1)
   if ok.sum()<=max(11,conf.shape[1]+6):continue
   for family_name,keys in [('SST',cols),('Chicago',contrast)]:
    features=[x for x in keys if x not in conf and t.loc[ok,x].nunique()>1]
    sub=family(y[ok],t.loc[ok,features],conf[ok],19999 if reg in ['DFC','MTG','MEC'] else 9999,656)
    sub['region']=reg;sub['contraste']=name;sub['familia']=family_name
    sub['cambio']=100*np.expm1(sub.b/2) if name.startswith('tau') else np.nan
    rows.append(sub)
 out=pd.concat(rows)
 out['q_global']=bh(out.p_perm)
 out['q_regiones']=out.groupby(['familia','contraste']).p_perm.transform(bh)
 save(out,'diez_regiones')
 print(out[(out.tipo=='deteccion')&(out.contraste=='tau')][['region','n','r','cambio','p_perm','q','q_regiones']].round(4).to_string(index=False))
 print(out[(out.familia=='Chicago')&(out.region=='DFC')&out.contraste.str.startswith('casi')][['contraste','tipo','n','r','inf','sup','p_perm','p_max']].round(4).to_string(index=False))
if __name__=='__main__':regions(prep())
