from dos_mapas import *
N8='O00217';N4='O43181';HR='O43390';GR='Q9UBQ7'
CAND=['S8_HR','S8_GR','S8_S4','S8_CI','NDUFS8']
@lru_cache(None)
def nduids():
 meta=tab('mapas_proteinas');common=meta[meta.gen.str.match(r'^NDUF[ABCSV]\d+$')]
 assert len(common)==27 and common.gen.is_unique and common.ac.is_unique
 return common.set_index('gen').ac.to_dict()
def shortids():
 return {k:v for k,v in nduids().items() if k not in ['NDUFV1','NDUFV2','NDUFV3']}
def idsmain():return dict(HNRNPR=HR,GRHPR=GR)|nduids()
def n_measures(x,full=False,allow=False):
 chosen=nduids() if full else shortids()
 groups=[g for g,v in chosen.items() if v in x and g!='NDUFS8' and (not allow or x[v].notna().all())]
 z=pd.DataFrame(index=x.index)
 for name,ac in idsmain().items():
  if ac in x:z[name]=x[ac]
 if not allow:
  assert (len(groups)==26 if full else len(groups)==23),groups
 for tag,keys in [('CI',groups),('CI23',[s for s in groups if s in shortids()]),('Q3',['NDUFS2','NDUFS3','NDUFS7']),('N3',['NDUFS1','NDUFV1','NDUFV2']),('restoQ',[s for s in groups if s not in ['NDUFS2','NDUFS3','NDUFS7']])]:
  if tag.startswith('CI') and len(keys)<12:continue
  if set(keys)<=set(z) and len(keys)>0:z[tag]=z[keys].mean(axis=1,skipna=False)
 if 'CI' in z:
  z['CI_ar']=np.log2(np.exp2(z[groups]).mean(axis=1,skipna=False))
  z['CI_ars']=np.log2(np.exp2(z[groups]-z[groups].median()).mean(axis=1,skipna=False))
  z['CI_med']=z[groups].median(axis=1,skipna=False)
 if 'NDUFS8' in z:
  for k,key in [('HR','HNRNPR'),('GR','GRHPR'),('S4','NDUFS4'),('CI','CI'),('CI23','CI23'),('QA','Q3'),('N','N3'),('ar','CI_ar'),('ars','CI_ars'),('med','CI_med')]:
   if key in z:z['S8_'+k]=z.NDUFS8-z[key]
  for k in groups:z['S8vs_'+k]=z.NDUFS8-z[k]
 if set(['Q3','NDUFS8','restoQ'])<=set(z):
  z['Q4']=(z.NDUFS8+3*z.Q3)/4
  z['Q4_vs']=z.Q4-z.restoQ
  z['Q3_vs']=z.Q3-z.restoQ
 return z,groups
def n_diagnosis():
 rows=[];diag=[];set0=[];versions=[]
 for base,d,t,src in measured(FR+CHI+UW,plus=True):
  print(base,flush=True)
  full,g=n_measures(t)
  assert len(g)==23 and not full[CAND].isna().any().any()
  extras=full.dropna(axis=1).copy()
  for name in ['PRE','VGF','NRN1','SCG2']:
   if name in d:extras['S8_'+name]=full.NDUFS8-d[name]
  if base!='BA37-BA6':
   check=tab('par_individual')
   assert d.index.equals(t.index)
  base0=dict(controls(src))
  key=base0['local']
  broad=base0.get('amplio',key+['tau_cor','ab_rel'])
  for model,feat in [('local',key),('minimo',base0['simple']),('completo',broad),('prev',key+['PRE','NRN1','VGF','SCG2']),('balance',key+['CI'])]:
   y=d.copy()
   x=extras.copy()
   if model=='balance':
    y['CI']=extras.CI
    x=x[[s for s in CAND if s!='S8_CI']]
   sets=validfit(y,x,feat,lot=src!='Washington')
   assert len(sets)==len(x.columns),(base,model,feat,len(sets),x.shape)
   for res in sets:
    rows.append(dict(area=base,modelo=model,fuente=src,**res))
    if model=='local' and base!='BA37-BA6' and res['senal'] in CAND:diag.append(rows[-1])
  for name in ['CI','NDUFS8','S8_CI','S8_HR','S8_GR','S8_S4','NDUFS4']:
   for ref in ['PRE','NRN1','VGF','SCG2','CI','Q3','NDUFS8','NDUFS4']:
    a=extras[name];b=extras[ref] if ref in extras else d[ref]
    if name==ref:continue
    ix,Z,_=cleanfit(d,key,lot=src!='Washington')
    M=np.eye(len(ix))-Z@np.linalg.pinv(Z)
    set0.append(dict(area=base,senal=name,ref=ref,n=len(ix),r0=a.corr(b),r=np.corrcoef(M@a.loc[ix.index],M@b.loc[ix.index])[0,1]))
 h=pd.DataFrame(diag);a=pd.DataFrame(rows)
 assert len(h)==40
 h['holm']=holm(h.p);h['q']=bh(h.p)
 a['q']=bh(a.p)
 save(h,'ndu_40');save(a,'ndu_tejidos');save(set0,'ndu_cor')
 print(h.pivot(index='senal',columns='area',values='cambio').round(2).to_string())
 print(report(h.nsmallest(7,'p'),'area senal n cambio cambio_li cambio_ls r p holm',5))
def run():n_diagnosis()
if __name__=='__main__':run()
