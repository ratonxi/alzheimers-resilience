from base import *
from receptores import mat
from python_calamine import CalamineWorkbook
from functools import lru_cache
SY6=['SYT1','SYP','SNAP25','STXBP1','SYN1','SYN2']
MOT={'MYO5A':'Q9Y4I1','MYH10':'P35580'}
MAIN=['motores','temprana','tardia']
BASE=['edad','mujer','educ','pmi','lesion']
COPS=['lewy','tdp','macro','micro']
def load_apa(k):
 sheet={1:4,24:5}[k]
 r=mat(sheet,1,'12918473')
 terms=[row[2].split(' (HGNC:')[0].strip() for row in r[2:]]
 assert len(set(terms))=={4:130,5:300}[sheet]
 t=mat(sheet,2,'12918473')
 v=pd.DataFrame(t[4:],columns=['num','gen','fc','p','q','name','de','id_uni','pep'])
 for y in ['fc','p','q','pep']:v[y]=pd.to_numeric(v[y],errors='coerce')
 single=v.gen.str.fullmatch('[A-Za-z0-9._-]+',na=False)
 v['SynGO']=v.gen.isin(terms)
 v['aceptada']=single&v.p.notna()&v.fc.notna()&v.pep.ge(2)
 assert not v.gen[v.aceptada].duplicated().any()
 v['peso']=np.where(v.aceptada,-np.sign(v.fc)*np.minimum(3.,stats.norm.isf(v.p/2)),np.nan)
 v['horas']=k
 return v.drop(columns=['name','de','num'])
def weights():
 one=load_apa(1);day=load_apa(24)
 sets={}
 for z,s in [('temprana',one),('tardia',day)]:
  w=s[s.aceptada].set_index('gen')
  sets[z]=w.loc[w.SynGO,'peso']
  sets[z+'_todas']=w.peso
  sets[z+'_sinm']=sets[z].drop(index=list(MOT),errors='ignore')
 for name in ['temprana','tardia']:
  sets[name+'_comun']=sets[name].loc[sets[name].index.intersection(sets['temprana'].index).intersection(sets['tardia'].index)]
 return sets,pd.concat([one,day],ignore_index=True)
def source(k):
 p=A/'literatura'/('NIHMS1697078-supplement-Table_S'+str(k)+'.xlsx')
 check=tab('sinapsis_fuentes',A/'res')
 assert digest(p)==check.loc[check.clave.str.endswith(p.name),'sha256'].item()
 v=CalamineWorkbook.from_path(str(p)).get_sheet_by_index(0).to_python()
 t=pd.DataFrame(v[1:],columns=v[0])
 if k==1:return t.drop(columns=['Apoe_genotype','projid'])
 return t
def chicago(num):
 m=source(1)
 d=pd.DataFrame({'grupo':m['Project.diagnosis'],'lote':m.Batch,'mujer':(m.Sex=='F').astype(float)})
 fields={'Education':'educ','Age_at_death':'edad','Post_mortem_interval':'pmi','Global_pathology_score':'lesion','Global_cognition_last_visit':'cog','MMSE':'mmse','Braak_score':'braak','Lewy_bodies_any':'lewy','TDP43_pathology':'tdp','Gross_cerebral_infarcts_any':'macro','Microscopic_cerebral_infarcts_any':'micro'}
 for a,b in fields.items():d[b]=pd.to_numeric(m[a],errors='coerce')
 d['alta']=d.grupo.isin(['RES','DEM_AD'])
 assert (d.alta==(d.braak>4)).all() and (d.grupo.value_counts().to_numpy()==25).all() and len(m)==100 and m.Code.nunique()==100
 assert d.lote.nunique()==10 and (d.lote.value_counts()==10).all() and m.groupby('Batch').Code.apply(lambda x:x.str[0].nunique()).max()==1
 c=pd.get_dummies(d.lote,drop_first=True,dtype=float,prefix='lote_')
 h=pd.get_dummies(d.grupo,drop_first=False,dtype=float,prefix='grupo_')
 d=pd.concat([d,c,h],axis=1)
 t=source(num);assert len(t)=={3:9560,5:3924}[num] and len(set(t.columns)&set(m.Code))==100
 matx=t[m.Code].apply(pd.to_numeric,errors='coerce').T.to_numpy()
 assert np.nanmin(matx)>0
 raw=np.log2(matx);good=np.isfinite(raw).all(axis=0)
 raw=raw[:,good];meta=t.loc[good,['GeneName','ProteinID','UniprotAccession']].reset_index(drop=True)
 zz=st(raw)
 ids=meta.GeneName.str.fullmatch('[A-Za-z0-9._-]+',na=False)
 genes=meta.loc[ids,'GeneName']
 vals=pd.DataFrame(zz[:,ids],columns=genes).T.groupby(level=0).mean().T
 assert vals.notna().all().all()
 d['mediana']=st(np.median(raw,axis=1))
 d['sinapsis']=st(np.median(vals[SY6],axis=1))
 for name,uni in MOT.items():
  wh=meta.UniprotAccession.eq(uni)&meta.GeneName.eq(name)
  assert wh.sum()==1
  d[name]=zz[:,wh.to_numpy()][:,0]
 d['motores']=st(d[list(MOT)].mean(axis=1))
 d['motores_iso']=st(vals[list(MOT)].mean(axis=1))
 alt=meta.loc[meta.GeneName.eq('MYH10')&meta.UniprotAccession.ne('P35580')].index
 assert len(alt)==1
 d['MYH10_alt']=zz[:,alt[0]]
 for name in ['MYH9','MYO5B','DLG4','GRIA1','GRIA2','NPTX2','VGF','NADK2','LRP1','NRN1','SYP','SV2A']:
  if name in vals:d[name]=st(vals[name])
 d['ampas']=st(vals[['GRIA1','GRIA2']].mean(axis=1))
 wts,ap=weights();cover=[]
 for z,w in wts.items():
  inter=w.index.intersection(vals.columns)
  omega=w.loc[inter]-w.loc[inter].mean()
  assert len(inter)>15 and np.isfinite(omega).all()
  d[z]=st(vals[inter].to_numpy()@omega.to_numpy())
  d[z+'_media']=st(vals[inter].mean(axis=1))
  cover.extend([dict(fuente='S'+str(num),perfil=z,gen=name,peso=w[name],efectivo=omega.get(name,np.nan),disponible=name in omega) for name in w.index])
 return d,vals,c.columns.tolist(),pd.DataFrame(cover),meta,raw
def adjust(d,batch,mode='principal'):
 b=BASE[:]+[c for c in batch if d[c].std()>0]
 if mode=='otras':b+=COPS
 elif mode=='sinapsis':b+=['sinapsis']
 elif mode=='PSD95':b+=['DLG4']
 elif mode=='sinapsis-PSD95':b+=['sinapsis','DLG4']
 elif mode=='mediana':b+=['mediana']
 elif mode=='grupo':b+=[k for k in d if k.startswith('grupo_') and d[k].sum()>0][1:]
 elif mode=='positivos':b+=['VGF','NPTX2']
 elif mode=='extendido':b+=COPS+['sinapsis','DLG4']
 elif mode=='sin_lesion':b.remove('lesion')
 else:assert mode=='principal'
 return b
def permblocked(d,x,y,adj,N=19999,seed=192026):
 t=d[list(dict.fromkeys([x,y,'lote']+adj))].dropna()
 X=t[x].to_numpy(float);Y=t[y].to_numpy(float)
 W=matrix(t,adj)
 H=np.eye(len(t))-W@np.linalg.pinv(W)
 assert np.linalg.matrix_rank(W)==len(adj)+1
 rx=H@X;ry=H@Y;rx=rx/np.linalg.norm(rx)
 v=rx@ry/np.linalg.norm(ry)
 rng=np.random.default_rng(seed)
 groups=[np.flatnonzero(t.lote.to_numpy()==g) for g in t.lote.unique()]
 count=0
 for h in range(0,N,2048):
  num=min(N-h,2048)
  idx=np.empty((num,len(t)),int)
  for z in groups:idx[:,z]=z[rng.random((num,len(z))).argsort(axis=1)]
  u=ry[idx]@H
  count+=(np.abs(u@rx)>=np.linalg.norm(u,axis=1)*(abs(v)-1.e-11)).sum()
 return (count+1)/(N+1)
if __name__=='__main__':
 w,ap=weights()
 print({k:len(v) for k,v in w.items()})
 d,vals,bb,cover,meta,raw=chicago(3)
 print(len(vals.columns),d.lote.nunique(),d.alta.sum(),cover.groupby('perfil').disponible.sum().to_dict())
