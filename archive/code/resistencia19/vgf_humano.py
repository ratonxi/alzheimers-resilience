from vgf_crudo import *
def zscore(z):
 return (z-np.nanmean(z,axis=0))/np.nanstd(z,axis=0)
def index(z):
 return zscore(np.nanmedian(zscore(z.to_numpy(float)),axis=1))
def prepare():
 t=sheet(13)
 s=t.columns[t.iloc[0].str.len()>0]
 assert len(s)==102 and t.loc[1,s].nunique()==len(s)
 h=t.loc[:8,s].T.reset_index(drop=True)
 h.columns=['etiqueta','codigo','grupo0','grupo','patologia','declive','sexo','edad','lote']
 h=h.drop(columns=['codigo','etiqueta','grupo0'])
 h['edad']=h.edad.astype(float);h['mujer']=(h.sexo=='f').astype(float)
 h['cognicion']=(h.grupo.isin(['Resilient','Control'])).astype(float)
 h['lesion']=h.grupo.isin(['Resilient','Dementia']).astype(float)
 assert (h.lesion.eq(h.patologia.eq('Positive').astype(float))).all()
 f=t.iloc[10:];assert f.A.is_unique and f.F.is_unique
 X=f[s].T.astype(float).reset_index(drop=True)
 assert np.isfinite(X).all().all()
 a=pd.read_csv(D/'literatura/41598_2024_57104_MOESM5_ESM.csv').drop_duplicates('FullPeptide')
 kept=f.A.isin(a.FullPeptide)
 assert kept.sum()==3696 and (f.A==f.AA).all()
 genes=f.C.str.replace('GN_','',regex=False)
 ok=f.C.str.fullmatch(r'GN_[A-Za-z0-9.-]+')
 sel=genes[ok].value_counts()
 families={k:index(X.loc[:,genes==k]) for k in sel[sel>=3].index}
 F=pd.DataFrame(families)
 w=(genes=='SST')&(f.F.str.len()==14);assert w.sum()==1 and kept[w].all()
 assert a.set_index('FullPeptide').loc[f.A[w].iloc[0],'FullPeptideID']=='SST_AGCK_14'
 h['SST14']=index(X.loc[:,w]);h['SST12']=index(X.loc[:,(genes=='SST')&(f.F.str.len()==12)])
 h['VGF']=F.VGF
 h['VGF32']=index(X.loc[:,(genes=='VGF')&kept])
 assert ((genes=='VGF')&kept).sum()==32
 syn=['SYT1','SYP','SNAP25','STXBP1','SYN1','SYN2']
 Y=pd.DataFrame({k:index(X.loc[:,genes==k]) for k in syn})
 h['sinapsis']=index(Y);h['estructura']=index(F[['MAP2','NEFL']]);h['graninas']=index(F[['CHGA','CHGB','SCG2','SCG3']])
 for k in ['NPY','CHGA','CHGB','SCG2','SCG3']:h[k]=F[k]
 print('BA39',len(h),X.shape,F.shape,kept.sum(),flush=True)
 f0=pd.DataFrame({'gen':sel.index,'mediciones':sel.values})
 f0['comunes']=f0.gen.map(genes[kept].value_counts()).fillna(0).astype(int);save(f0,'vgf_cobertura')
 # Verificación de las estimaciones sin ajuste frente a las anotadas en la tabla de 2023.
 quick=X[h.grupo=='Dementia'].mean()-X[h.grupo=='Resilient'].mean()
 print('mismas direcciones en 4268',((quick*f.I.astype(float))>0).mean(),quick.corr(f.I.astype(float)),flush=True)
 return h,F,X,genes,kept
def csf():
 t=sheet(10)
 s=t.columns[t.iloc[0].str.len()>0][1:]
 h=book(1);h.columns=h.iloc[0];h=h.iloc[1:].set_index('SubjectID')
 keep=t.loc[0,s].reset_index().set_index(0).loc[h.index]['index'].tolist()
 assert h.index.is_unique and len(keep)==165 and len(set(keep))==len(keep)
 assert np.array_equal(t.loc[3,keep].to_numpy(float),h.Age.to_numpy(float))
 assert np.array_equal(t.loc[4,keep].to_numpy(),h.Gender.to_numpy())
 group=t.loc[2,keep].to_numpy()
 f=h.reset_index(drop=True).copy();f.columns=['edad','sexo','grupo','ab','ptau','ttau']
 f[['edad','ab','ptau','ttau']]=f[['edad','ab','ptau','ttau']].apply(pd.to_numeric,errors='coerce')
 f['mujer']=(f.sexo=='f').astype(float)
 f['lote']=t.loc[1,keep].to_numpy()
 f['previo']=group
 print('LCR',len(f),f.grupo.value_counts().to_dict(),(group!=f.grupo).sum())
 save(pd.crosstab(f.grupo,f.previo).reset_index(),'vgf_clasificacion')
 g=t.iloc[8:]
 F=g[keep].apply(pd.to_numeric,errors='coerce').T.reset_index(drop=True)
 report=[]
 for k in ['VGF','CHGA','CHGB','SCG2','SCG3','SCG5']:
  w=(g.B=='GN_'+k);m=F.loc[:,w]
  for limit,label in [(1,k),(.8,k+'_80')]:
   v=m.loc[:,m.notna().mean()>=limit]
   if v.shape[1]:f[label]=index(v)
   report.append([k,limit,m.shape[1],v.shape[1],int(v.notna().sum(axis=1).min())])
 save(pd.DataFrame(report,columns=['gen','umbral','disponibles','incluidos','minimo_por_muestra']),'vgf_cobertura_lcr')
 assert np.isfinite(f[['VGF','VGF_80']]).all().all()
 return f
def covars(t,extra=[],fixed=False):
 out=pd.concat([t[['edad','mujer']],pd.get_dummies(t.lote,dtype=float,drop_first=True)],axis=1)
 if fixed:out=pd.concat([out,pd.get_dummies(t.grupo,dtype=float,drop_first=True)],axis=1)
 if len(extra):out=pd.concat([out,t[list(extra)]],axis=1)
 return out.astype(float)
def linear(x,y,cov):
 g=np.c_[x,y,cov];ok=np.all(np.isfinite(g),axis=1)
 y=np.asarray(y)[ok];x=np.asarray(x)[ok]
 a=np.column_stack([np.ones(len(x)),x,np.asarray(cov)[ok]])
 rank=np.linalg.matrix_rank(a);df=len(a)-rank
 if df<5 or rank<np.linalg.matrix_rank(np.delete(a,1,axis=1))+1:return [len(a),*[np.nan]*8]
 inv=np.linalg.pinv(a);fit=inv@y
 resid=y-a@fit;lev=(a*inv.T).sum(axis=1)
 h=lev>1-1.e-7
 if h.any():
  assert np.max(abs(inv[1,h]))<1.e-7
  lev[h]=0
 se=np.sqrt(np.sum((resid*inv[1]/(1-lev))**2))
 b=fit[1];t=stats.t.ppf(.975,df)*se;p=stats.t.sf(abs(b/se),df)*2
 c=np.asarray(cov)[ok];v=pr(x,y,c,True)
 # Influencia leave-one-out con fórmula de Sherman-Morrison. Los lotes de una sola persona no aportan al contraste.
 alt=b-inv[1]*resid/(1-lev)
 return [len(a),b,b-t,b+t,p,v[1],v[2],min(alt),max(alt)]
def link_peptides(t,F):
 output=[];short=[]
 for name,extra in [('cruda',[]),('grupo',[]),('sinapsis',['sinapsis']),('estructura',['estructura']),('graninas',['graninas']),('completo',['sinapsis','estructura','graninas'])]:
  c=covars(t,extra,True) if name!='cruda' else np.empty((len(t),0))
  res=family(t.SST14,F,c,19999,945)
  res['orden']=res.r.rank(ascending=False,method='min')
  res['control']=name;output.append(res)
  for var in ['VGF','VGF32','SST12','sinapsis','graninas','estructura']:
   if var in extra:continue
   short.append([name,var,*linear(t.SST14,t[var],c)])
 r=pd.concat(output);r['q_total']=bh(r.p_perm);save(r,'vgf_familias')
 z=pd.DataFrame(short,columns=['ajuste','medida']+fields);save(z,'vgf_sst')
 print('familias',len(F.columns),r[r.tipo=='VGF'][['control','n','r','inf','sup','p_perm','p_max','orden','q']].round(5).to_string(index=False),flush=True)
fields=['n','beta','li','ls','p_hc3','r','p_ols','min_sin','max_sin']
def assoc(h,f):
 results=[]
 for name,subset in [('patologia',h.lesion==1),('sin_patologia',h.lesion==0),('interaccion',h.index>=0)]:
  w=h[subset]
  for label,extra in [('base',[]),('sinapsis',['sinapsis']),('estructura',['estructura']),('graninas',['graninas']),('completo',['sinapsis','estructura','graninas'])]:
   c=covars(w,extra);x=w.cognicion
   if name=='interaccion':c=c.assign(grupo1=w.cognicion,grupo2=w.lesion);x=x*w.lesion
   for v in ['VGF','SST14','SST12','VGF32','NPY','sinapsis','estructura','graninas']:
    if v in extra:continue
    results.append(['BA39',name,label,v,int(x.sum()),*linear(x,w[v],c)])
 for a,b in [('AD-Resilient','AD_DEM'),('AD-Resilient','AD_MCI'),('AD-Resilient','HC'),('AD_MCI','AD_DEM'),('HC','AD_DEM')]:
  w=f[f.grupo.isin([a,b])].copy()
  for label,extra in [('base',[]),('lesiones',['ab','ptau'])]:
   z=w.dropna(subset=extra);c=covars(z,extra);x=(z.grupo==a).astype(float)
   for v in ['VGF','VGF_80','CHGA','CHGB','SCG2','SCG3','SCG5']:
    if v not in z or z[v].isna().any():continue
    results.append(['LCR',a+'_'+b,label,v,int(x.sum()),*linear(x,z[v],c)])
 out=pd.DataFrame(results,columns=['fuente','contraste','ajuste','variable','n_1']+fields)
 out['q_global']=bh(out.p_hc3)
 pri=out.ajuste.eq('base')&(((out.fuente=='BA39')&(out.contraste=='patologia')&out.variable.isin(['VGF','SST14']))|((out.fuente=='LCR')&(out.contraste=='AD-Resilient_AD_DEM')&out.variable.eq('VGF')))
 assert pri.sum()==3
 out.loc[pri,'p_bonf3']=np.minimum(1,3*out.loc[pri,'p_hc3'])
 save(out,'vgf_grupos')
 print(out[(out.contraste.isin(['patologia','AD-Resilient_AD_DEM','interaccion']))&out.variable.isin(['SST14','VGF','VGF32','VGF_80'])][['fuente','contraste','ajuste','variable','n','beta','li','ls','p_hc3','q_global','p_bonf3']].round(4).to_string(index=False),flush=True)
if __name__=='__main__':
 t,F,X,genes,kept=prepare();f=csf();link_peptides(t,F);assoc(t,f)
