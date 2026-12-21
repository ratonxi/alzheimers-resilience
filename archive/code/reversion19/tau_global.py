from hurst_local import *
from uw_nerve import merged,USYN
def common(how):
 d,x,z=table_fragments(how)
 out,keys,aux=series(d,x,z,how)
 for sig,fields in [('TauN2',['M6','M25']),('TauC2',['M386','M396']),('APPext4',['A439','A451','A569','A586'])]:
  out[sig]=x[fields].mean(axis=1,skipna=False)
 out['ABx']=x['A688']-out.APPext4
 out['Tx']=x['M354']-out.TauN2
 out['Tc']=x['M354']-out.TauC2
 return out
def sources():
 d=common('Chicago')
 a,b,h=pairs(d)
 d0,m,p,Y,V,G,core=design()
 def setup(q):
  y=G.loc[(d.alta)&(d.zona==q)].copy()
  y.index=d.loc[y.index].persona
  return y.loc[h.index]
 u=setup('BA37');v=setup('BA6')
 mm=m.set_index('uniprot')['gen']
 for name,x,t in [('BA37',u,a),('BA6',v,b),('BA37-BA6',u-v,h)]:
  assert np.allclose(t.NRN1,x[HNR])
  yield 'Chicago',name,t,x,mm,True
 for area in REGIONS:
  d=common(area)
  f,x,m=merged(area)
  assert d.index.equals(x.index)
  d['NRN1']=x.NRN1
  d['R_PRE']=d.NRN1-d.PRE
  d['libre']=d.rad
  d['slot']=d.lote
  meta=m.set_index('nombre').uniprot
  x=x.rename(columns=meta.to_dict())
  annot=pd.Series(meta.index.values,index=meta.values)
  yield 'Washington',area,d[d.alta].copy(),x.loc[d.alta],annot,False
def models(lot):
 base=[] if lot else ['edad','mujer']
 yield 'dx0','libre',[]
 yield 'dx','libre',base+['APPdentro','tau354']
 yield 'dx_comun','libre',base+['APP17solo','tau354']
 yield 'dx_rel','libre',base+['ABx','Tx']
 yield 'tau','tau354',base+['libre','APPdentro']
 yield 'tau_comun','tau354',base+['libre','APP17solo']
 yield 'tau_rel','Tx',base+['libre','ABx']
 yield 'abeta','APP17solo',base+['libre','tau354']
 yield 'tau_control','Tc',base+['libre','ABx']
 if lot:
  yield 'tau_nucleo','tau_cor',['libre','ab_rel']
  yield 'tau_resto','tau_neg',['libre','ab_rel']
 else:
  yield 'tau_simple','tau354',['libre','APP17solo']
  yield 'dx_lesion','libre',base+['APP17solo','tau354','bcat','cerad']
def run_aggregate():
 allrows=[];summ=[]
 for source,region,d,x,genes,lot in sources():
  nr=HNR if lot else NR
  for model,key,adj in models(lot):
   for how in ['tejido','resta','ajusta']:
    feats=adj+(['PRE'] if how=='ajusta' else [])
    # Retain exactly the same high-pathology people in competing models wherever measured.
    frame=mix(d) if lot else d
    q=cleanfit(frame,feats,key,lot)
    if q is None:continue
    a,W,f=q
    A=x.loc[a.index]
    A=A.loc[:,A.notna().all(axis=0)]
    A=A.loc[:,A.std(axis=0).gt(1e-8)]
    if how!='tejido':
     ls=REFC['PRE'] if lot else USYN
     A=A.loc[:,~genes.loc[A.columns].isin(ls).values]
    if how=='resta':A=A.sub(a.PRE,axis=0)
    assert nr in A.columns and A.columns.is_unique
    z=run_matrix(A.to_numpy(dtype=float),a[key].to_numpy(dtype=float),W)
    assert np.isfinite(z.p).all()
    z['uniprot']=A.columns
    z['gen']=genes.loc[A.columns].values
    z['fuente']=source;z['zona']=region;z['modelo']=model;z['modo']=how;z['variable']=key
    z['q']=bh(z.p)
    z['puesto']=stats.rankdata((-1. if key=='libre' else 1.)*z.r,method='min')
    z['puesto_p']=stats.rankdata(z.p,method='min')
    z['m']=len(z)
    z['info']=f
    z['es_nr']=z.uniprot.eq(nr)
    u=regress(a.assign(resp=A[nr]),key,'resp',feats+[ ] if not lot else []) if not lot else None
    if u is not None:
     assert abs(u['b']-z.loc[z.es_nr,'b'].item())<1.e-7
    allrows.append(z)
    summ.append(dict(fuente=source,zona=region,modelo=model,modo=how,variable=key,n=len(a),m=len(z),negativos=int((z.b<0).sum()),q05=int((z.q<.05).sum()),min_q=z.q.min()))
  print(source,region,len(summ),flush=True)
 g=pd.concat(allrows,ignore_index=True)
 g.to_parquet(C/'tau_comparaciones.parquet',index=False)
 save(summ,'tau_universo');save(g[g.es_nr],'tau_nr')
 sel=g.modelo.isin(['dx0','dx_comun','tau_comun','tau_rel','tau_nucleo'])&((g.puesto<=10)|(g.puesto_p<=3))
 save(g[sel],'tau_primeras')
 pr=g[g.es_nr&g.modo.eq('resta')&g.modelo.isin(['dx0','dx_comun','tau_comun','tau_rel'])]
 print(report(pr,'zona modelo n m r b p q puesto puesto_p',4))
 return g
if __name__=='__main__':run_aggregate()
