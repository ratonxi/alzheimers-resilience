from clinica_chicago import *
SY6=['SYT1','SYP','SNAP25','STXBP1','SYN1','SYN2']
GR4=['CHGA','CHGB','SCG2','SCG3']
MAIN=['VGF','NRN1','SCG2','NPTX2']
CAND=MAIN+['SST','TAC1','PCSK1','PCSK2','DLG4']
def sftable(k):
 path=D/'literatura'/('NIHMS1697078-supplement-Table_S'+str(k)+'.xlsx')
 ref=read(R/'sinapsis_fuentes.tsv')
 assert hashlib.sha256(path.read_bytes()).hexdigest()==ref.loc[ref.clave.str.endswith(path.name),'sha256'].item()
 v=CalamineWorkbook.from_path(str(path)).get_sheet_by_index(0).to_python()
 t=pd.DataFrame(v[1:],columns=v[0])
 if k==1:return t.drop(columns=['Apoe_genotype','projid'])
 return t
def blocks(s):
 for name,p in [('alta',s.alta),('todas',s.index>=0),('baja',~s.alta)]:yield name,s.loc[p].copy()
def components(A,syn=True):
 z={}
 for k in sorted(set(CAND+SY6+GR4)):
  if k not in A:continue
  t=np.asarray(A[k],float)
  z[k]=zscore(np.nanmedian(zscore(t),axis=1)) if t.shape[1]>1 else zscore(t[:,0])
 if syn:z['sinapsis']=zscore(np.median(np.column_stack([z[k] for k in SY6]),axis=1))
 if set(GR4)<=set(z):z['graninas']=zscore(np.median(np.column_stack([z[k] for k in GR4]),axis=1))
 if 'SST' in z:
  x=A['SST'][:,0];lo=np.nanmin(x)
  z['SST_min']=zscore(np.where(np.isnan(x),lo,x))
  z['SST_leida']=np.isfinite(x).astype(float)
  z['pareja']=zscore((z['SST']+z['VGF'])/2)
  z['pareja_min']=zscore((z['SST_min']+z['VGF'])/2)
 return z
def initial():
 m=sftable(1)
 d=pd.DataFrame({'grupo':m['Project.diagnosis'],'lote':m.Batch,'mujer':(m.Sex=='F').astype(float)})
 fields={'Education':'educ','Age_at_death':'edad','Post_mortem_interval':'pmi','Global_pathology_score':'lesion','Global_cognition_last_visit':'cog','MMSE':'mmse','Braak_score':'braak','Lewy_bodies_any':'lewy','TDP43_pathology':'tdp','Gross_cerebral_infarcts_any':'macro','Microscopic_cerebral_infarcts_any':'micro'}
 for a,b in fields.items():d[b]=pd.to_numeric(m[a],errors='coerce')
 d['alta']=d.grupo.isin(['RES','DEM_AD'])
 d['mejor']=d.grupo.isin(['RES','N']).astype(float)
 assert (d.alta==(d.braak>4)).all() and (d.grupo.value_counts().to_numpy()==25).all() and len(m)==100 and m.Code.nunique()==100
 assert d.lote.nunique()==10 and (d.lote.value_counts()==10).all() and m.Code.str[0].nunique()==10
 assert m.groupby('Batch').Code.apply(lambda x:x.str[0].nunique()).max()==1
 out={};ref={};cov=[]
 for n in [3,5]:
  T=sftable(n);lab='S'+str(n)
  assert len(T)=={3:9560,5:3924}[n] and len(set(T.columns)&set(m.Code))==100
  Y=T[m.Code].apply(pd.to_numeric,errors='coerce').T.to_numpy()
  assert np.nanmin(Y)>0
  raw=np.log2(Y)
  good=np.isfinite(raw).all(axis=0)
  code=T.GeneName.to_numpy()
  A={}
  for k in sorted(set(CAND+SY6+GR4)):
   use=(code==k)&(good if k not in ['SST','TAC1'] else True)
   if use.sum():A[k]=raw[:,use]
   cov.append([lab,k,(code==k).sum(),use.sum(),int(np.isfinite(raw[:,use]).any(axis=1).sum())])
  out[lab]=(T[['GeneName','ProteinID','UniprotAccession']].copy(),raw,good,A)
  ref[lab]=components(A)
  print(lab,'formato',raw.shape,'completas',good.sum(),flush=True)
 g,raw,good,A=out['S3']
 v,T,valid,B=out['S5']
 assert np.array_equal(np.isnan(A['SST'][:,0]).sum(),17)
 idx=g.drop_duplicates('ProteinID').reset_index().set_index('ProteinID').loc[v.ProteinID,'index'].to_numpy()
 assert np.array_equal(np.isnan(raw[:,idx]),np.isnan(T))
 assert np.array_equal(g.GeneName.to_numpy()[idx],v.GeneName)
 chk=[]
 for k in ref['S5']:
  x=ref['S5'][k];y=ref['S3'][k];chk.append([k,len(y),np.corrcoef(x,y)[0,1],stats.spearmanr(x,y).statistic])
 save(pd.DataFrame(chk,columns=['senal','n','r','rho']),'sinaptica_cruce')
 vgf=np.flatnonzero(g.GeneName=='VGF');assert len(vgf)==1
 mask=valid&~v.GeneName.isin(CAND+SY6+GR4).to_numpy()
 U=zscore(T[:,mask]);W=U@U.T;E,P0=np.linalg.eigh(W)
 pc=zscore(P0[:,-1]);pc*=np.sign(np.dot(pc,ref['S3']['sinapsis']))
 d['pc']=pc;d['senial']=zscore(np.median(raw[:,good],axis=1))
 print('PCA',mask.sum(),E[-1]/E.sum(),'S3 vs S5 VGF',next(x for x in chk if x[0]=='VGF'),flush=True)
 norm={k:x-np.median(raw[:,good],axis=1)[:,None] for k,x in A.items()}
 ref['S3_med']=components(norm)
 save(pd.DataFrame(cov,columns='fuente variable disponibles filas personas'.split()),'sinaptica_cobertura')
 return d,ref,out
def conf(d,style='principal',signal=None):
 basic=['edad','mujer','educ','pmi','lesion']
 if style=='union':basic=['edad','mujer']
 if style=='otras':basic+=['lewy','tdp','macro','micro']
 if style=='carga':basic+=['senial']
 if style=='pc':basic+=['pc']
 c=pd.concat([d[basic],pd.get_dummies(d.lote,drop_first=True,dtype=float)],axis=1)
 if style in ['grupo','union']:c=pd.concat([c,pd.get_dummies(d.grupo,drop_first=True,dtype=float)],axis=1)
 if signal is not None:
  for k in signal:c[k]=d[k]
 return c
def evalset(x,y,C,batch,do_perm=True):
 ok=np.all(np.isfinite(np.c_[x,y,C]),axis=1);x,y,C,lot=map(lambda x:np.asarray(x)[ok],(x,y,C,batch))
 h=linear(x,y,C)
 if not np.isfinite(h[1]):return h+[np.nan]
 p=permutations_blocked(x,y,C,lot,seed=197,num=4999) if do_perm else np.nan
 return h+[p]
def evaluate(s,ref):
 a=[];b=[];c=[];e=[]
 for origen,z in ref.items():
  d=s.assign(**z)
  for subset,f in blocks(d):
   for gen in ['VGF','NPTX2','NRN1','SCG2','graninas','sinapsis','SST','pareja','SST_min','pareja_min','TAC1']:
    if gen not in f or (gen=='TAC1' and subset!='todas'):continue
    for adj,base,extra in [('principal','principal',[]),('sinapsis','principal',['sinapsis']),('graninas','principal',['graninas']),('ambas','principal',['sinapsis','graninas']),('grupo','grupo',[]),('pc','pc',[]),('carga','carga',[]),('otras','otras',[]),('mismas','principal',[])]:
     if (set(extra)-set(f.columns)) or gen in extra or ('graninas' in extra and gen=='SCG2'):continue
     if adj in ['grupo','carga','pc','otras','mismas'] and gen not in ['VGF','SST','pareja','NRN1','NPTX2']:continue
     if origen=='S3_med' and (gen not in ['VGF','SST','pareja','NPTX2','NRN1'] or adj not in ['principal','sinapsis']):continue
     g=f if adj!='mismas' else f.dropna(subset=['lewy','tdp','macro','micro'])
     C=conf(g,base,extra)
     todo=[('cog',g[gen],g.cog)]
     if adj in ['principal','sinapsis']:
      todo.append(('mmse',g[gen],g.mmse))
      if subset!='todas':todo.append(('grupo',g.mejor,g[gen]))
     for resp,x,y in todo:
      a.append([origen,subset,gen,adj,resp,*evalset(x,y,C,g.lote,gen in ['VGF','SST','pareja'] and origen=='S3' and resp=='cog')])
  if origen!='S3':continue
  for grupo,f in [('todas',d)]+list(d.groupby('grupo')):
   b.append([grupo,len(f),int(f.SST_leida.sum()),float(f.SST_leida.mean()),f.lote.nunique()])
  for lab,f in blocks(d):
   for variable in ['SST','SST_min','SST_leida']:
    for name,extra in [('base',[]),('sinapsis',['sinapsis']),('graninas',['graninas']),('ambas',['sinapsis','graninas']),('pc',['pc'])]:
     C=conf(f,'union',extra)
     c.append([lab,name,variable,*evalset(f.VGF,f[variable],C,f.lote)])
   for gen in ['VGF','NPTX2','NRN1','sinapsis','graninas']:
    f=f.dropna(subset=['SST'])
    e.append([lab,gen,*evalset(f[gen],f.cog,conf(f),f.lote)])
 y=pd.DataFrame(a,columns=['fuente','muestra','senal','ajuste','respuesta']+fields+['p_lote'])
 y['q_total']=bh(y.p_hc3)
 pri=(y.fuente=='S3')&(y.respuesta=='cog')&(y.muestra=='alta')&(y.senal=='VGF')&y.ajuste.isin(['principal','sinapsis'])
 assert pri.sum()==2
 y.loc[pri,'p_dos']=np.minimum(1,2*y.loc[pri,'p_hc3'])
 v=pd.DataFrame(c,columns=['muestra','ajuste','indicador']+fields+['p_lote']);v['q']=bh(v.p_hc3)
 save(pd.DataFrame(e,columns=['muestra','senal']+fields+['p_lote']),'sinaptica_mismos')
 save(pd.DataFrame(b,columns='grupo n disponible tasa lotes'.split()),'sinaptica_ausentes')
 save(v,'sinaptica_union');save(y,'sinaptica_ajustes')
 print(y.loc[pri].round(5).to_string(index=False),flush=True)
 print(pd.DataFrame(b).to_string(index=False),flush=True)
 print(v.query("muestra=='todas' and (ajuste=='base' or indicador=='SST')")[['ajuste','indicador','n','r','p_hc3','p_lote']].round(5).to_string(index=False),flush=True)
if __name__=='__main__':
 t,ref,raw=initial()
 evaluate(t,ref)
