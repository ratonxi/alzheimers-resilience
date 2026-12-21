from fraccion_sinaptica import *
import re
KEEP=['VGF','NPTX2','NRN1','SST','TAC1','SCG2','CHGA','CHGB','SCG3','NPTXR','NPTX1','PCSK1','PCSK2']
def workbook(name):
 f=D/'literatura'/(name+'.xlsx')
 ref=read(R/'sinapsis_fuentes.tsv')
 assert hashlib.sha256(f.read_bytes()).hexdigest()==ref.loc[ref.clave.str.endswith(f.name),'sha256'].item()
 return CalamineWorkbook.from_path(str(f))
def external(k):
 q=workbook('41467_2019_9613_MOESM'+str(k)+'_ESM')
 allz=[]
 for ix in range(3):
  v=q.get_sheet_by_index(ix).to_python()
  i=next(i for i,row in enumerate(v) if row[1] in ['N','Effect_size'])
  t=pd.DataFrame(v[i+1:]);t.columns=['proteina','n','beta','se','p','q_pub'] if ix<2 else ['proteina','beta','se','dir','p','q_pub']
  assert t.proteina.is_unique and len(t)==[3710,3933,2752][ix]
  t['puesto']=t.p.rank(method='min').astype(int)
  if ix<2:print('n',ix,t.n.min(),t.n.max());assert 0<t.n.min()<=t.n.max()<=[104,39][ix]
  allz.append(t.set_index('proteina').add_suffix(['_Banner','_BLSA','_meta'][ix]))
 a,b,m=allz
 assert set(a.index)&set(b.index)==set(m.index)
 x=m.join(a).join(b)
 w1=1./x.se_Banner**2;w2=1./x.se_BLSA**2
 x['beta_calculo']=(w1*x.beta_Banner+w2*x.beta_BLSA)/(w1+w2)
 x['se_calculo']=np.sqrt(1./(w1+w2))
 signs=lambda a:pd.Series(np.where(a>=0,'+','-'),index=a.index)
 direct=signs(x.beta_Banner)+signs(x.beta_BLSA)
 err=(x.beta_calculo-x.beta_meta).abs()
 se_err=(x.se_calculo-x.se_meta).abs()
 print(k,'max errores',err.max(),se_err.max(),'signos',np.sum(direct==x.dir_meta),'orden inverso',np.sum(direct.str[::-1]==x.dir_meta),flush=True)
 x['error_efecto']=err;x['error_se']=se_err
 x['mismo_signo']=x.beta_Banner*x.beta_BLSA>0
 x['q_bh']=bh(x.p_meta)
 x['ajuste']={4:'basico',7:'lesiones'}[k]
 x=x.reset_index();x['gen']=x.proteina.str.split('|',regex=False).str[0]
 x['unico']=x.gen.str.fullmatch('[a-zA-Z0-9.-]+')&(~x.gen.duplicated(keep=False))&(~x.gen.isin(['NA','nan']))
 print(k,'unicos',x.unico.sum(),'originales',((x.q_pub_meta<.05)&x.mismo_signo).sum(),flush=True)
 assert err.max()<=.000051 and se_err.max()<=.000051 and np.array_equal(direct.to_numpy(),x.dir_meta.to_numpy())
 ext=a.join(b,how='outer').reset_index()
 ext['gen']=ext.proteina.str.split('|',regex=False).str[0]
 save(ext,'trayectoria_origen_'+str(k))
 for zz in [a,b]:
  z=zz.index.str.split('|',regex=False).str[0]
  print('dianas que faltan',[g for g in KEEP if g not in set(z)])
 return x
def unique_symbols(t,col='gen'):
 return ~t[col].duplicated(keep=False)&t[col].str.fullmatch('[A-Za-z0-9.-]+').fillna(False)&~t[col].isin(['NA','nan'])
def higg():
 h=workbook('aaz9360_Table_S2')
 rs=[]
 for ix,name,pp,dd in [(5,'tejido',3,6),(7,'liquido',4,7)]:
  raw=h.get_sheet_by_index(ix).to_python()
  i=next(i for i,x in enumerate(raw) if x[pp]=='AsymAD-AD')
  a=pd.DataFrame(raw[i+1:]);assert a[0].is_unique
  assert raw[i][dd]=='AsymAD-AD'
  raw=a[0].str.split('|',regex=False).str[0]
  r=pd.DataFrame({'tejido':name,'proteina':a[0],'gen':raw,'beta_literal':a[dd],'p_tukey':a[pp],'ct_ad_literal':a[dd+1],'ct_asym_literal':a[dd+2]})
  r['error_identidad']=abs(r.ct_ad_literal-r.ct_asym_literal-r.beta_literal)
  print('Higginbotham',name,len(r),r.error_identidad.max())
  r['q']=bh(r.p_tukey);r['unico']=unique_symbols(r)
  rs.append(r)
 v=pd.concat(rs,ignore_index=True);save(v,'comparacion_higginbotham')
 return v
def match(x,t,U,good,code):
 f=t.loc[good].copy()
 f['gen']=f.GeneName
 f=f.loc[unique_symbols(f)].copy();f['idx']=f.index
 a=x[x.unico].merge(f[['gen','idx','UniprotAccession']],on='gen',how='inner',validate='one_to_one')
 a['misma_uniprot']=a.proteina.str.split('|',regex=False).str[-1].str.split('-').str[0]==a.UniprotAccession.str.split('-').str[0]
 A=U[:,a.idx.to_numpy()]
 assert np.isfinite(A).all()
 print('cruce símbolos',code,len(a),'uniprot base',a.misma_uniprot.sum())
 # Exigir coincidencia de acceso base y símbolo unívoco.
 same=a.misma_uniprot.to_numpy()
 return a[same].reset_index(drop=True),A[:,same]
def comparisons(x,d,raw):
 pool=[]
 refs=read(R/'sinaptica_panel.tsv')
 for code,(t,U,good,A) in raw.items():
  g,F=match(x,t,U,good,code)
  for grupo,s in blocks(d):
   x0=refs[(refs.fuente==code)&(refs.muestra==grupo)].copy();x0=x0[unique_symbols(x0,'GeneName')].set_index('GeneName')
   assert x0.index.is_unique
   m=x0.loc[g.gen].reset_index();assert (m.GeneName==g.gen).all() and (m.UniprotAccession==g.UniprotAccession).all()
   a=g[['gen','proteina','UniprotAccession','beta_Banner','p_Banner','beta_BLSA','p_BLSA','beta_meta','p_meta','q_pub_meta','mismo_signo']].copy()
   a['fuente']=code;a['muestra']=grupo;a['n']=len(s);a['r_Chicago']=m.r;a['p_Chicago']=m.p
   a['signos']=a.mismo_signo&(a.beta_Banner*a.r_Chicago>0)
   a['p_dos']=np.where(a.signos,np.maximum(m.p,a.p_meta),1.)
   a['p_tres']=np.where(a.signos,np.maximum(m.p,np.maximum(a.p_Banner,a.p_BLSA)),1.)
   a['q_dos']=bh(a.p_dos);a['q_tres']=bh(a.p_tres)
   pool.append(a)
   print(code,grupo,'qmin',a.q_dos.min(),a.q_tres.min(),'todas',sum(a.signos),'cuántas',sum(a.q_dos<.05))
 w=pd.concat(pool,ignore_index=True);w['q_global']=bh(w.p_dos);save(w,'trayectoria_cruce')
if __name__=='__main__':
 a=pd.concat([external(4),external(7)],ignore_index=True);save(a,'trayectoria_externa')
 v=a[a.ajuste=='lesiones'];print(v[v.gen.isin(KEEP)][['gen','beta_Banner','p_Banner','beta_BLSA','p_BLSA','beta_meta','p_meta','q_pub_meta','puesto_meta']].round(5).to_string(index=False),flush=True)
 higg()
 d,z,raw=initial()
 comparisons(v,d,raw)
