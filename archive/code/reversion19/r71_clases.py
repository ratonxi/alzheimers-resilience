"""Diagnóstico por validación de grupo de dos etiquetas de sustrato.
Ajustes internos. No se asigna a un compuesto sin dato una propiedad medida."""
from r71_transporte import *
from r71_exposicion import bit
from rdkit import Chem,DataStructs
from rdkit.Chem.Scaffolds.MurckoScaffold import MurckoScaffoldSmiles
from rdkit.Chem import rdMolDescriptors,Descriptors
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score,balanced_accuracy_score,brier_score_loss
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.ensemble import ExtraTreesClassifier
from scipy.sparse.csgraph import connected_components
from scipy.sparse import csr_matrix
from scipy.stats import rankdata
def chemical(s):
 mol=Chem.MolFromSmiles(s)
 assert mol is not None
 core=MurckoScaffoldSmiles(mol=mol,includeChirality=False)
 feat=[Descriptors.MolWt(mol),Descriptors.MolLogP(mol),Descriptors.TPSA(mol),Descriptors.NumHDonors(mol),Descriptors.NumHAcceptors(mol),Descriptors.NumRotatableBonds(mol),Descriptors.NumAromaticRings(mol),Descriptors.RingCount(mol),Descriptors.FractionCSP3(mol),Chem.GetFormalCharge(mol)]
 return core,np.array(feat,dtype=float),bit(s)
def versions(v):
 c,features,bits=zip(*[chemical(s)for s in v.SMILES],strict=True)
 Z=np.stack(features)
 fr=np.stack([np.asarray(h,dtype=np.uint8)for h in bits])
 K=np.array([DataStructs.BulkTanimotoSimilarity(f,bits)for f in bits])
 A=(K>=.60)
 # Reunir estereoisómeros o estructuras con la misma conectividad aun si difieren en la carga formal.
 b=v.base.to_numpy(str)
 A|=b[:,None]==b
 labels=connected_components(csr_matrix(A),directed=False)[1]
 assert np.isfinite(Z).all()and np.allclose(K,K.T)
 return Z,fr,K,{'armazon':np.array(c),'vecinas':labels}
def predict(Z,B,K,src,y,t,test):
 import inspect
 def lr(v):return LogisticRegression(max_iter=1500,**({'alpha':1./v}if 'alpha'in inspect.signature(LogisticRegression).parameters else {'C':v}))
 a=make_pipeline(StandardScaler(),lr(.5))
 b=lr(1.)
 c=ExtraTreesClassifier(n_estimators=200,max_features='sqrt',min_samples_leaf=2,n_jobs=1,random_state=2026)
 a.fit(Z[t],y[t]);b.fit(B[t],y[t]);c.fit(np.c_[Z[t],B[t]],y[t])
 d=K[np.ix_(test,t)]
 weights=d**4
 w=((weights@y[t])+0.01*y[t].mean())/(weights.sum(axis=1)+.01)
 srcp=np.array([(np.sum(y[t][src[t]==s])+.5)/(np.sum(src[t]==s)+1.)for s in src[test]])
 return dict(descriptores=a.predict_proba(Z[test])[:,1],huellas=b.predict_proba(B[test])[:,1],
   arboles=c.predict_proba(np.c_[Z[test],B[test]])[:,1],similitud=w,origen=srcp)
def metrics(y,p):
 return dict(n=len(y),n1=int(sum(y)),n0=int(len(y)-sum(y)),auc=roc_auc_score(y,p)if np.unique(y).size==2 else np.nan,
       equilibrio=balanced_accuracy_score(y,p>=.5)if np.unique(y).size==2 else np.nan,
       media=p.mean(),sensibilidad=np.mean(p[y==1]>=.5)if sum(y)else np.nan,
       especificidad=np.mean(p[y==0]<.5)if sum(y==0)else np.nan,brier=brier_score_loss(y,p,pos_label=1))
def run(src,out,local):
 RDLogger.DisableLog('rdApp.*')
 from r71_transporte import source as source_tables
 x,rat=source_tables(src)
 rows=[];ginfo=[];ext=[];counts=[];domain=[]

 for target,source in [('Pgp_substrate','ChEMBL'),('BCRP_substrate','Metrabase')]:
  col=ABC[target]
  z=x.dropna(subset=[target,'clave'])
  v=z[z.hoja.eq('S2')].reset_index(drop=True)
  d=z[z.hoja.eq('S1')&~z.base.isin(v.base)].drop_duplicates('base').reset_index(drop=True)
  assert d[target].eq(1).all()
  assert len(v)==(607 if target=='Pgp_substrate'else 507)
  counts.extend([dict(objetivo=col,fuente=s,n=len(w),positivo=w[target].sum(),negativo=w[target].eq(0).sum())for s,w in v.groupby('fuente')])
  print(col,len(v),len(d),flush=True)
  all0=pd.concat([v,d],ignore_index=True)
  Z,B,K,G=versions(all0)
  y=all0[target].to_numpy(int)
  orig=all0.fuente.to_numpy(str)
  for tag,group in G.items():
   group=group[:len(v)]
   m=pd.DataFrame({'k':group,'base':v.base})
   ginfo.append(dict(objetivo=col,particion=tag,n=len(group),grupos=m.k.nunique(),mayor=m.k.value_counts().max(),bases_en_varios=(m.groupby('base').k.nunique()>1).sum()))
   for seed in [11,23,37,43,59]:
    split=StratifiedGroupKFold(n_splits=5,shuffle=True,random_state=seed)
    pred=[];metas=[];check=[]
    for j,(t,u)in enumerate(split.split(v,y[:len(v)],group)):
     assert not set(group[t])&set(group[u])
     assert not set(v.base.iloc[t])&set(v.base.iloc[u])
     p=predict(Z,B,K,orig,y,t,u)
     if tag=='vecinas':assert K[np.ix_(t,u)].max()<.60
     nearest=K[np.ix_(t,u)].max(axis=0)
     for name,a in p.items():
      for code,mask in [('todas',np.ones(len(u),bool)),('solo_'+source,orig[u]==source)]:
       if mask.sum()==0:continue
       rows.append(dict(objetivo=col,particion=tag,semilla=seed,pliegue=j,grupo=code,modelo=name,
          max_sim=nearest[mask].max(),mediana_sim=np.median(nearest[mask]),**metrics(y[u][mask],a[mask])))
     pred.append(pd.DataFrame(p,index=u));check.extend(u)
    assert sorted(check)==list(range(len(v)))
    vals=pd.concat(pred).sort_index()
    for name in vals:
     for code,mask in [('todas',np.ones(len(v),bool)),('solo_'+source,orig[:len(v)]==source)]:
      rows.append(dict(objetivo=col,particion=tag,semilla=seed,pliegue=-1,grupo=code,modelo=name,
       **metrics(y[:len(v)][mask],vals[name].values[mask])))
  # La hoja S1 solo incluye positivos. No se simulan negativos.
  if len(d):
   p=predict(Z,B,K,orig,y,np.arange(len(v)),np.arange(len(v),len(all0)))
   for name,h in p.items():
    if name!='origen':ext.append(dict(objetivo=col,fuente='S1_sin_base',modelo=name,n=len(d),reconocidas_ge05=(h>=.5).sum(),proporcion=(h>=.5).mean()))
 f=pd.DataFrame(rows);g=pd.DataFrame(ginfo)
 assert (g.bases_en_varios==0).all()
 summary=[]
 for keys,a in f[f.pliegue.eq(-1)].groupby(['objetivo','particion','grupo','modelo']):
  q=f[f.pliegue.ge(0)&f.objetivo.eq(keys[0])&f.particion.eq(keys[1])&f.grupo.eq(keys[2])&f.modelo.eq(keys[3])]
  assert len(a)==5
  summary.append(dict(zip(['objetivo','particion','grupo','modelo'],keys),n=a.n.iloc[0],n1=a.n1.iloc[0],
   auc_median=a.auc.median(),auc_min=a.auc.min(),auc_max=a.auc.max(),auc_media_pliegues=q.auc.mean(),con_auc=q.auc.notna().sum(),
   sensibilidad=a.sensibilidad.median(),especificidad=a.especificidad.median(),brier=a.brier.median(),max_sim=q.max_sim.max()))
 h=pd.DataFrame(summary)
 for name,d in [('control',f),('resumen',h),('grupos',g),('s1',pd.DataFrame(ext)),('origen',pd.DataFrame(counts))]:
  d.to_csv(out/('r71_sustratos_'+name+'.tsv'),sep='\t',index=False)
 print(h.query("particion=='armazon'")[['objetivo','grupo','modelo','n','auc_median','auc_media_pliegues','brier']].round(3).to_string(index=False),flush=True)
if __name__=='__main__':run(*map(Path,sys.argv[1:]))
