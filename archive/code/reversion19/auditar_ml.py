"""Re-estimation of a public retrospective AD/AsymAD discrimination analysis.

Requirements as in auditar_mito.py plus scikit-learn and threadpoolctl.
Run from an isolated output directory. Original data, label strings, fitted models,
and individual predictions are never written to outputs.
"""
from auditar_mito import *
import sys, ast, itertools, warnings
warnings.filterwarnings('ignore',message="The solver 'liblinear' was deprecated",category=FutureWarning)
import sklearn, scipy
from sklearn.feature_selection import RFE,RFECV
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.impute import KNNImputer
from sklearn.model_selection import StratifiedKFold,StratifiedGroupKFold,cross_validate
from sklearn.metrics import roc_auc_score,accuracy_score
from threadpoolctl import threadpool_limits

def load(p,j,k):
 v,mt,mrk,info,m,x,g=articles(p,j,k)
 a=sheet(k,5)
 ids=pd.DataFrame(a[2:],columns=a[1]).replace('',np.nan)
 lists={c:ids[c].dropna().to_list() for c in ids}
 B,s=design(info,g,mrk)
 r=linear(B,g.loc[s]);a,checks=verify_stats(r,v)
 assert max(checks['maxerror'].values())<1.e-7 and a.qEB.lt(.05).sum()==1757
 w=accession_bridge(mt,m,a,v)
 old=sorted(v.index)
 expanded=sorted(set(old)|set(w.loc[w.new_link,'gene']))
 y=info.loc[s,'dx'].eq('AsymAD').astype('int').to_numpy()
 tag=info.study+'_'+info.batch
 ids=info.study+'.'+info.batch+'.'+info.label
 u=dict(v=v,B=B,info=info,ids=ids[s].tolist(),g=g.loc[s].reset_index(drop=True),y=y,allgenes=old,plus=expanded,cohort=info.loc[s,'study'].to_numpy(),tag=tag[s].to_numpy(),lists=lists)
 data=u['g'].loc[:,sorted(v.index[v['adj.P.Val'].lt(.05)])]
 assert data.shape==(382,258) and data.isna().sum().sum()==753
 assert all(set(cols).issubset(data) for cols in lists.values())
 u['global']=data
 return u
def notebook(path,study):
 raw=json.loads(path.read_bytes())
 cells=raw['cells']
 def output(i):
  return '\n'.join(''.join(v.get('text',v.get('data',{}).get('text/plain',[]))) for v in cells[i].get('outputs',[]))
 col=ast.literal_eval(output(4))
 assert study['ids']==col
 assert set(study['lists']['RFE'])==set(re.findall(r"'([A-Z0-9][A-Z0-9-]*)'",output(32)))
 q=output(26)
 z={}
 for nm in ['RandomForest','GradientBoosting','RFE','LassoCV']:
  block=q[q.index("'"+nm+"'"):]
  for score in ['test_auc','train_auc','test_accuracy','train_accuracy']:
   chunk=re.search("'"+score+"': array"+r"\(\[([^\]]*)\]",block)[1]
   a=np.fromstring(chunk,sep=',')
   assert len(a)==10
   z[nm,score]=a
 text=output(25)
 source=''.join(cells[25]['source'])
 assert source.index('rfe.fit(')<source.index('X_rfe = scaler.fit_transform')<source.index('scores_rfe = cross_validate')
 assert int(output(8))==1757 and int(output(16))==753
 x={}
 for nm in ['RandomForest','GradientBoosting','RFE','LassoCV']:
  block=text.split('\n'+nm+':\n',1)[1]
  for k,key in [('Train AUC','train_auc'),('Val AUC','test_auc'),('Val Accuracy','test_accuracy')]:
   x[nm,key]=float(re.search(k+r':\s+([\d.]+)',block)[1])
 return z,x
def clf():
 return LogisticRegression(max_iter=1000,solver='liblinear',random_state=42)
def cv(seed=42):
 return StratifiedKFold(n_splits=10,shuffle=True,random_state=seed)
def select_rfe(X,y,n=None):
 if n is None:
  r=RFECV(estimator=clf(),step=1,cv=cv(),scoring='roc_auc',n_jobs=1)
 else:r=RFE(estimator=clf(),step=1,n_features_to_select=min(n,X.shape[1]))
 if X.shape[1]<2:return np.ones(X.shape[1],dtype=bool)
 r.fit(X,y)
 return r.support_
def raw_scores(X,y,scale,seed=42):
 if scale=='global':X=StandardScaler().fit_transform(X)
 model=clf()
 if scale=='fold':
  from sklearn.pipeline import make_pipeline
  model=make_pipeline(StandardScaler(),model)
 return cross_validate(model,X,y,scoring={'auc':'roc_auc','accuracy':'accuracy'},cv=cv(seed),return_train_score=True,n_jobs=1)
def basic(u,nb=None):
 data=u['global'];y=u['y']
 x=pd.DataFrame(KNNImputer(n_neighbors=5).fit_transform(data),columns=data.columns)
 matches,averages=notebook(nb,u) if nb else ({},{})
 assert x.shape==(382,258) and x.notna().all().all()
 t0=time.time();sel=select_rfe(x,y)
 features=x.columns[sel].tolist()
 summary={'features':len(features),'common_RFE':len(set(features)&set(u['lists']['RFE'])),'same_all_channels':True if nb else None,'sklearn':sklearn.__version__,'scipy':scipy.__version__,'pandas':pd.__version__,'numpy':np.__version__}
 print('RFE',summary,'s',round(time.time()-t0,2),flush=True)
 lines=[]
 for nm,ids in (u['lists']|{'RFE_actual':features,'todas':x.columns.tolist()}).items():
  key=nm.replace(' ','')
  cols=sorted(ids)
  for scale in ['global','raw','fold']:
   z=raw_scores(x[cols],y,scale)
   for met in ['test_auc','train_auc','test_accuracy','train_accuracy']:
    v=z[met]
    out=dict(panel=nm,genes=len(cols),escalado=scale,medida=met,media=v.mean(),dt=v.std(ddof=0),min=v.min(),max=v.max())
    if (key,met) in matches:
     ys=matches[key,met]
     out['salida69']=ys.mean();out['max_dif69']=np.max(np.abs(v-ys))
    if (key,met) in averages:
     out['salida26']=averages[key,met];out['dif26']=v.mean()-out['salida26']
    lines.append(out)
 a=pd.DataFrame(lines)
 print(a[(a.panel=='RFE')&(a.medida!='train_accuracy')].round(6).to_string(index=False),flush=True)
 return a,summary,pd.DataFrame(dict(proteina=features))
def screen(u,it,y=None):
 B=u['B'][it].copy()
 if y is not None:B[:,1]=y[it]
 g=u['g'].iloc[it]
 # All 7,858 hypotheses are screened within training data.
 usable=g.notna().sum()>(B.shape[1]+3)
 g=g.loc[:,usable]
 r=linear(B,g)
 a=bayes(r,*unequal(r.variance.to_numpy(),r.df.to_numpy()))
 return a
def scoring(x,h,y,it,iv,scaled=True):
 if x.shape[1]==0:
  p=np.repeat(np.mean(y[it]),len(iv))
  pt=np.repeat(np.mean(y[it]),len(it))
 else:
  if scaled:
   scale=StandardScaler().fit(x)
   x,h=scale.transform(x),scale.transform(h)
  f=clf().fit(x,y[it])
  p=f.predict_proba(h)[:,1]
  pt=f.predict_proba(x)[:,1]
 met=dict(train=roc_auc_score(y[it],pt),auc=roc_auc_score(y[iv],p),acierto=accuracy_score(y[iv],p>.5),n=len(iv),n1=int(y[iv].sum()),n_fit=len(it))
 return met,p
def split(u,mode,seed=42,y=None):
 if y is None:y=u['y']
 ix=np.arange(len(y))
 if mode=='aleatoria':return list(cv(seed).split(ix,y))
 if mode=='lotes':
  f=StratifiedGroupKFold(n_splits=10,shuffle=True,random_state=seed)
  return list(f.split(ix,y,groups=u['tag']))
 if mode=='externa':return [(ix[u['cohort']!=z],ix[u['cohort']==z]) for z in ['banner','rosmap']]
 raise ValueError(mode)
def run_basic(u,path,nb=None):
 r,s,t=basic(u,nb)
 r.to_csv(path/'ml_reproduce.tsv',sep='\t',index=False,float_format='%.12g')
 t.to_csv(path/'ml_rfe.tsv',sep='\t',index=False)
 (path/'ml_compara.json').write_text(json.dumps(s,indent=2)+'\n',encoding='utf8')

def nested(u,mode,seed=42,panels=('historico','ampliado'),full=True):
 y=u['y'];fold=split(u,mode,seed)
 assert np.array_equal(np.sort(np.concatenate([t[1] for t in fold])),np.arange(len(y)))
 rows=[];pick=[];prob={}
 def add(nm,subset,mask,scale=True):
  select=np.array(cols)[mask].tolist()
  met,p=scoring(train[:,mask],test[:,mask],y,i,j,scale)
  rec=dict(particion=mode,seed=seed,grupo=who,pliegue=k+1,universo=nm,metodo=subset,n_total=len(cols),n_select=len(select),compartidas=len(set(select)&set(u['lists']['RFE'])),de_total=int(a.qEB.lt(.05).sum()),m_total=len(a),faltan_test=int((u['g'].iloc[j][select].isna().all(axis=0)).sum()),**met)
  rows.append(rec)
  if (nm,subset) not in prob:prob[nm,subset]=np.full(len(y),np.nan)
  prob[nm,subset][j]=p
  if subset in ['rfe','rfe43','todas']:
   for g in select:pick.append({k:rec[k] for k in ['particion','seed','grupo','pliegue','universo','metodo']}|dict(gen=g))
 for k,(i,j) in enumerate(fold):
  tic=time.time();who=u['cohort'][j][0] if mode=='externa' else 'conjunto'
  assert not set(i)&set(j)
  if mode!='aleatoria':assert not set(u['tag'][i])&set(u['tag'][j])
  a=screen(u,i)
  for nm in panels:
   names=u['allgenes'] if nm not in ['ampliado','sin_corte_ext'] else u['plus']
   if nm=='filtro_global':names=u['global'].columns
   elif nm=='fijas43':names=u['lists']['RFE']
   elif nm not in ['sin_corte','sin_corte_ext']:names=sorted(set(names)&set(a.index[a.qEB<.05]))
   cols=sorted(set(names)&set(a.index))
   if len(cols):
    h=u['g'].loc[:,cols].to_numpy(dtype=float)
    im=KNNImputer(n_neighbors=5)
    train=im.fit_transform(h[i]);test=im.transform(h[j])
   else:train=np.empty((len(i),0));test=np.empty((len(j),0))
   assert train.shape[1]==test.shape[1]==len(cols)
   mask=np.ones(len(cols),dtype=bool)
   add(nm,'todas',mask)
   if nm in ['sin_corte','sin_corte_ext','fijas43']:continue
   if nm=='filtro_global':
    add(nm,'rfe43',select_rfe(train,y[i],43))
    continue
   sel=select_rfe(train,y[i])
   add(nm,'rfe',sel);add(nm,'rfe_cruda',sel,False)
   if full:
    add(nm,'rfe43',select_rfe(train,y[i],43))
    keep=set(a.loc[cols].nsmallest(43,'pEB').index)
    add(nm,'orden43',np.array([key in keep for key in cols],dtype=bool))
   print('  ',nm,len(cols),int(sel.sum()),round(rows[-(4 if full else 2)]['auc'],5),end='',flush=True)
  print(' ',mode,k+1,who,round(time.time()-tic,1),'s',flush=True)
 df=pd.DataFrame(rows);blocks=[]
 for (nm,sub,group),t in df.groupby(['universo','metodo','grupo']):
  idx=np.arange(len(y)) if mode!='externa' else np.flatnonzero(u['cohort']==group)
  v=prob[nm,sub][idx];assert np.isfinite(v).all()
  if len(t)==1:assert abs(t.auc.mean()-roc_auc_score(y[idx],v))<1.e-10
  blocks.append(dict(particion=mode,seed=seed,grupo=group,universo=nm,metodo=sub,n=len(idx),AUC_media=t.auc.mean(),dt=t.auc.std(ddof=0),min=t.auc.min(),max=t.auc.max(),AUC_global=roc_auc_score(y[idx],v),AUC_train=t.train.mean(),acierto=t.acierto.mean(),mediana=t.n_select.median(),min_genes=t.n_select.min(),max_genes=t.n_select.max(),med_compartidas=t.compartidas.median()))
 return df,pd.DataFrame(blocks),pd.DataFrame(pick)
PANELS=['historico','ampliado','sin_corte','filtro_global','fijas43']
def write_nested(u,path,mode,seed=42,panels=PANELS):
 h=nested(u,mode,seed,panels)
 for s,d in zip(['detalle','resultados','genes'],h):
  fn=path/('ml_'+mode+'_'+s+'_'+str(seed)+'.tsv')
  d.to_csv(fn,sep='\t',index=False,float_format='%.12g')
 print(h[1].query("metodo in ['rfe','rfe43']")[['grupo','universo','metodo','AUC_media','AUC_global','mediana','med_compartidas']].round(5).to_string(index=False),flush=True)

def main():
 parser=argparse.ArgumentParser(description=__doc__)
 parser.add_argument('folder',type=Path)
 parser.add_argument('--download',action='store_true')
 parser.add_argument('--notebook',type=Path,help='Verify printed scores and channel order against the original, as text only')
 parser.add_argument('--out',type=Path,required=True)
 parser.add_argument('--mode',choices=['basic','aleatoria','lotes','externa','all'],default='all')
 parser.add_argument('--seed',type=int,default=42)
 opt=parser.parse_args()
 if not __debug__:raise SystemExit('Run without -O')
 if opt.notebook and sha(opt.notebook)!='d82d721c87f21397c099481a9b42b287f30d409b7f577a1209d33b2948728594':raise ValueError('Check original notebook version')
 dst=opt.out;dst.mkdir(exist_ok=True,parents=True)
 with threadpool_limits(1):
  u=load(*(get(opt.folder,i,opt.download) for i in [0,1,2]))
  if opt.mode in ['basic','all']:run_basic(u,dst,opt.notebook)
  for mode in ['aleatoria','externa','lotes']:
   if opt.mode in [mode,'all']:write_nested(u,dst,mode,opt.seed)
if __name__=='__main__':main()
