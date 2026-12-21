from ndu_panel import *
from fuentes_extra import new
PRIM='NDUFS8 GRHPR HNRNPR ACOT9 PRKCG PDCD6 S100B TMEM163 STMN2 NDUFS4'.split()
BENCH='NRN1 VGF NPTX2 SCG2'.split()
PAIRS=dict(S8_GR=('NDUFS8','GRHPR'),S8_HR=('NDUFS8','HNRNPR'),S8_ACOT9=('NDUFS8','ACOT9'),S8_S4=('NDUFS8','NDUFS4'),
 PRKCG_PDCD6=('PRKCG','PDCD6'),PRKCG_S100B=('PRKCG','S100B'),TMEM163_STMN2=('TMEM163','STMN2'))
def panel():
 u=tab('mapas_proteinas')
 ids=u[u.gen.isin(PRIM+list(nduids()))].set_index('gen').ac.to_dict()|dict(NRN1='Q9NPD7',VGF='O15240',NPTX2='P47972',SCG2='P13521')
 assert len(ids)==len(PRIM)+len(BENCH)+25 and len(set(ids.values()))==len(ids)
 return ids
def keys():
 return pd.DataFrame([dict(gen=k,ac=v,grupo='principal' if k in PRIM else ('referencia' if k in BENCH else 'CI')) for k,v in panel().items()])
def label(df,suffix):
 z=df.copy()
 z['ac']=z.proteina.str.split('|',regex=False).str[1]
 z=z[~z.ac.duplicated(keep=False)].copy()
 return z.rename(columns={'gen':'gen_'+suffix,'proteina':'prot_'+suffix})
def combine():
 t=label(pd.read_parquet(C/'larga_intervalos.parquet').query("rasgo=='cogng_random_slope'"),'ROS')
 rr=t['ac gen_ROS prot_ROS modulo r n menor mayor p_menor q_menor dos'.split()]
 a=tab('trayectoria_externa',A/'res')
 diag=[]
 for adj,obs in a.groupby('ajuste'):
  m=label(obs,'wingo')
  v=m['ac gen_wingo prot_wingo n_Banner n_BLSA beta_Banner beta_BLSA beta_meta p_Banner p_BLSA p_meta q_pub_meta'.split()]
  w=rr.merge(v,on='ac',how='outer',validate='one_to_one')
  w['ajuste']=adj
  for tag,bs,ps in [('trio',['r','beta_Banner','beta_BLSA'],['p_menor','p_Banner','p_BLSA']),('dos',['r','beta_meta'],['p_menor','p_meta'])]:
   agree=w[bs].gt(0).all(axis=1)|w[bs].lt(0).all(axis=1)
   available=w[bs+ps].notna().all(axis=1)
   p=w[ps].max(axis=1)
   w['p_'+tag]=np.where(available,np.where(agree,p,1.),np.nan)
   w['q_'+tag]=np.nan
   w.loc[available,'q_'+tag]=bh(w.loc[available,'p_'+tag])
   w['orden_'+tag]=w['p_'+tag].rank(method='min')
   w['m_'+tag]=int(available.sum())
  diag.append(w)
 both=pd.concat(diag,ignore_index=True)
 both.to_parquet(C/'cognicion_n_codigos.parquet',index=False)
 out=[]
 for a,t in both.groupby('ajuste'):
  z=keys().merge(t,on='ac',how='left',validate='one_to_one')
  z['ajuste']=a
  z['sinmedida']=z.r.isna()|z.beta_meta.isna()
  for g in ['p_menor','p_Banner','p_BLSA','p_meta','p_trio','p_dos']:
   for group in ['principal','CI','referencia']:
    sel=z.grupo.eq(group)
    z.loc[sel,'holm_'+g]=holm(z.loc[sel,g].fillna(1))
  out.append(z)
 return pd.concat(out,ignore_index=True)
def genetic():
 root=D.parent/'neuronas17'/'genetica'
 out=[]
 for name in ['COGRES','COGRES_NC','GLOBALRES','GLOBALRES_NC']:
  t=tab(name,root)
  z=keys().merge(t,how='left',on='gen',validate='one_to_many')
  assert set(z[z.gen.duplicated(keep=False)].gen)=={'NDUFA7','NDUFB8'}
  z['rasgo']=name
  out.append(z)
 g=pd.concat(out,ignore_index=True)
 for name,u in g.groupby('grupo'):
  g.loc[u.index,'holm_dentro_panel']=holm(u.p_bonf_gen.fillna(1))
 return g
def cell():
 books=new('10801874',1)
 allres=[]
 for tag in books.sheet_names:
  z=books.get_sheet_by_name(tag).to_python()
  t=pd.DataFrame(z[1:],columns=['gen','z','p','media3','hit'])
  assert t[t.gen.isin(panel())].gen.is_unique
  t['p']=pd.to_numeric(t.p,errors='coerce')
  t['orden_abs']=t.p.rank(method='min')
  t['universo']=len(t)
  t['q']=bh(t.p.fillna(1))
  d=keys().merge(t[t.gen.isin(panel())],on='gen',how='left',validate='one_to_one')
  d['test']=tag
  allres.append(d)
 return pd.concat(allres,ignore_index=True)
if __name__=='__main__':
 t=combine();save(t,'ndu_curso')
 u=t[t.ajuste.eq('lesiones')&~t.grupo.eq('CI')]
 print(report(u,'gen gen_ROS gen_wingo r q_menor beta_Banner beta_BLSA beta_meta q_pub_meta p_trio q_trio holm_p_dos',5))
 print(report(t[t.ajuste.eq('lesiones')&t.grupo.eq('CI')].sort_values('p_trio').head(4),'gen r beta_Banner beta_BLSA p_trio p_dos',6))
 g=genetic();save(g,'ndu_genetica')
 print(report(g.sort_values('p_bonf_gen').head(6),'gen rasgo n_variantes p_min p_bonf_gen p_bonf_genoma holm_dentro_panel',6))
 f=cell();save(f,'ndu_celulas')
 print(report(f[f.grupo.eq('principal')].sort_values('p').head(6),'gen test z p media3 hit q',4))
