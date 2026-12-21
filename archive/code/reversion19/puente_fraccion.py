from puente_clinico import *
from fuentes_extra import new
def locked():
 z=tab('cv_pesos');j=z.query("variante=='nueva' and cobertura=='comun' and area=='BA37'")
 c={key:set(j.gen[j.grupo.eq(key)]) for key in ROMA}
 assert list(map(len,c.values()))==[33,2,8,10,10]
 return c
def anchor():
 v=tab('mit_pesos');return set(v.gen[v.panel.eq('mc')])
def cv_all(x,k='base'):
 f=locked();own=subgroups(x.columns)
 G={q:(own[q]&f[q] if k=='base' else own[q]) for q in ROMA}
 co=set.intersection(set(x.columns),own['MC'])
 # The reference group consists of mitochondrial proteins other than the tested items.
 A,B,C0,D0,E=[G[q] for q in ROMA]
 extra=own['extra']; pumps=A|C0|D0;rest=pumps|B
 y={};n={};reg=[]
 memo={}
 def val(g):
  g=tuple(sorted(g))
  if g not in memo:memo[g]=x[list(g)].mean(axis=1,skipna=False)
  return memo[g]
 def add(name,g,h,min_g=1,min_h=1,method='media'):
  g,h=set(g),set(h)-set(g)
  if len(g)<min_g or len(h)<min_h:return
  assert g<=set(x) and h<=set(x)
  if method=='media':z=val(g)-val(h)
  elif method=='p75':z=val(g)-x[sorted(h)].quantile(.75,axis=1)
  elif method=='mediana':z=x[sorted(g)].median(axis=1)-x[sorted(h)].median(axis=1)
  else:raise ValueError(method)
  y[name]=z
  reg.append(dict(senal=name,positivo=' '.join(sorted(g)) if len(g)<=100 else 'panel_extenso',negativo=' '.join(sorted(h)) if len(h)<=100 else 'panel_extenso'))
  n[name]=dict(n1prot=len(g),n0prot=len(h))
 for h,v in G.items():
  if h!='V':add('sin_'+h,rest-v,E,8,3)
 for name,xx,yy in [('I_IV_V',rest,E),('I_III_IV_V',pumps,E),('I_III_IV_II_V',pumps,B|E),('estricto',rest,E-{'DMAC2L'}),('amplio',rest,E|own['IF'])]:
  add(name,xx,yy,8,3)
 add('mediana',rest,E,8,3,'mediana')
 add('I_III_IV_II',pumps,B,8,2)
 if all(G[q] for q in ROMA) and len(E)>=3 and len(rest)>=8:
  y['igual']=sum(val(G[q]) for q in ROMA[:-1])/4.-val(E);n['igual']=dict(n1prot=len(rest),n0prot=len(E))
 for key,w in [('V',E),('resp',rest),('ox',rest|E),('MC',co)]:
  add(key+'_extra',w,extra,3,20)
  if key!='MC':add(key+'_mit',w,co-(rest|E),3,10)
 pres=set('SYT1 SYP SNAP25 STXBP1 SYN1 SYN2'.split())&set(x.columns)
 post=set(POSTGEN)&set(x.columns)
 if len(pres)>=2:add('marcador_pre',pres,extra,2,25)
 if len(post)>=2:add('marcador_post',post,extra,2,25)
 p=later();tg=set(p.loc[p.once,'etiqueta'])&set(x.columns)
 for name,g in [(s,{s}) for s in sorted(tg)]+[('once',tg)]:
  if len(g)==0 or name=='once' and len(g)<3:continue
  add(name+'_mito',g,co,1,25)
  add(name+'_extra',g,extra,1,30)
  add(name+'_pre',g,pres,1,3)
  add(name+'_p75',g,co,1,25,'p75')
  add(name+'_comun',g,co&anchor(),1,25)
 return pd.DataFrame(y,index=x.index),n,reg
def synfile(n):
 w=new('8338777',n-1)
 a=w.get_sheet_by_index(0).to_python()
 return pd.DataFrame(a[1:],columns=a[0])
def syn_design():
 m=synfile(1)
 d=pd.DataFrame({'dx':m['Project.diagnosis'],'lote':m.Batch,'mujer':(m.Sex=='F').astype(float)})
 fields={'Education':'educ','Age_at_death':'edad','Post_mortem_interval':'pmi','Global_pathology_score':'lesion','Global_cognition_last_visit':'cog','MMSE':'mmse','Braak_score':'braak','Lewy_bodies_any':'lewy','TDP43_pathology':'tdp','Gross_cerebral_infarcts_any':'macro','Microscopic_cerebral_infarcts_any':'micro'}
 for a,b in fields.items():d[b]=pd.to_numeric(m[a],errors='coerce')
 d['alta']=d.dx.isin(['RES','DEM_AD']).astype(float)
 d['libre']=d.dx.isin(['RES','N']).astype(float)
 d['int']=d.alta*d.libre
 assert (d.alta==(d.braak>4)).all() and (d.dx.value_counts()==25).all() and d.lote.nunique()==10
 return m.Code,d
def gene_syn(code,n):
 t=synfile(n)
 x=t[code].apply(pd.to_numeric,errors='coerce').T
 assert x.min().min()>0
 x=x.reset_index(drop=True)
 a=t.UniprotAccession;g=t.GeneName
 # Establish exact one-to-one accession, then collapse mapped isoforms.
 duplicate=a.duplicated(keep=False)|a.isna()
 x=np.log2(x.loc[:,~duplicate].set_axis(a[~duplicate],axis=1))
 m=pd.Series(g[~duplicate].values,index=x.columns,dtype='str')
 v=x.columns.to_series().str.replace(r'-\d+$','',regex=True).map(accessions()).fillna(m)
 return x,v
def geneview(x,names,i=None):
 t=x if i is None else x.loc[i]
 t=t.dropna(axis=1)
 s=t.loc[:,t.std()>1.e-10]
 return harmonize(s,names.reindex(s.columns),'exacta')[0]
def dofit(d,a,v,adj,k='libre',lot=True):
 dd=d.dropna(subset=[k]+adj)
 if lot and k=='libre':dd=dd[dd.groupby('lote')[k].transform('nunique')>1]
 if not len(dd) or dd[k].nunique()<2:return []
 h=cleanfit(dd,adj,key=k,lot=lot)
 if h is None:return []
 j,W,fr=h;l=j[k].to_numpy(dtype=float)
 b=a.loc[j.index];assert np.isfinite(b).all().all()
 r=run_matrix(b.to_numpy(),l,W)
 out=[]
 for i,s in enumerate(b):
  u=dict(senal=s,n=len(j),n1=int(l.sum()) if k in ['libre','int'] else np.nan,gl=len(j)-W.shape[1]-1,frac=fr,**v[s],**routine(r.iloc[i],None))
  if k not in ['libre','int']:
   for q in ['cambio','cambio_li','cambio_ls']:u[q]=np.nan
  out.append(u)
 return out
def study_syn():
 code,d=syn_design();rows=[];cover=[];regs=[]
 pr=later().query('once')
 for n in [3,5]:
  x,m=gene_syn(code,n)
  for ac,q0 in pr.iterrows():
   lab=q0.etiqueta;ids=m.index[m.eq(lab)]
   cov=x[ids].count(axis=1).gt(0)
   cover.append(dict(tabla=n,gen=lab,entradas=len(ids),ac=' '.join(ids),n=cov.sum(),alta=cov[d.alta==1].sum(),baja=cov[d.alta==0].sum()))
  for stage,b in [('alta',d[d.alta==1]),('baja',d[d.alta==0]),('int',d),('total',d)]:
   for label in ['todos','estrato']:
    if label=='estrato' and len(b)==100:continue
    z=geneview(x,m,None if label=='todos' else b.index)
    for panel in ['base','propia']:
     y,v,w=cv_all(z,panel)
     regs.extend(dict(tabla=n,muestra=stage,cobertura=label,panel=panel,**p) for p in w)
     assert 'I_IV_V' in y and 'marcador_pre' in y
     ad=['edad','mujer','educ','pmi','lesion']
     ext=['lewy','tdp','macro','micro']
     st0=['libre','alta'] if stage=='int' else ['alta'] if stage=='total' else []
     feat=dict(lote=[],basico=ad,mas_tau=ad+['braak'],lesiones=ad+ext,sinapsis=ad+['pre'],ambas=ad+['pre','post'])
     bb=b.assign(pre=y.marcador_pre,post=y.marcador_post if 'marcador_post' in y else np.nan)
     for how,adjust in feat.items():
      if how=='ambas' and 'marcador_post' not in y:continue
      # Keep batches as fixed effects, no interaction-specific subgroup filtering.
      xx=[q for q in y if not (q.startswith('marcador_') and how in ['sinapsis','ambas'])]
      for k in (['int'] if stage=='int' else ['libre','cog']):
       if k=='cog' and how not in ['basico','lesiones']:continue
       for s in dofit(bb,y[xx],v,st0+adjust,k):
        rows.append(dict(tabla=n,muestra=stage,cobertura=label,panel=panel,modelo=how,variable=k,**s))
  print(n,x.shape,flush=True)
 a=pd.DataFrame(rows)
 for key,r in a[a.senal.isin([g+'_mito' for g in pr.etiqueta])].groupby(['tabla','muestra','cobertura','panel','modelo','variable']):
  assert len(r)<=11
  a.loc[r.index,'holm11']=holm(list(r.p)+[1]*(11-len(r)))[:len(r)]
 a['q']=bh(a.p.fillna(1))
 save(a,'puente_sin');save(cover,'puente_sin_cobertura');save(regs,'puente_sin_grupos')
 b=a.query("tabla==3 and panel=='base' and cobertura=='todos' and modelo=='basico' and variable!='cog'")
 print(report(b[b.senal.eq('I_IV_V')|b.muestra.eq('alta')&b.senal.str.endswith('_mito')],'muestra senal n n1prot n0prot r cambio cambio_li cambio_ls p holm11',4))
if __name__=='__main__':study_syn()
