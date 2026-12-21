from cotas import *
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score,average_precision_score
from sklearn.preprocessing import StandardScaler
from sklearn.impute import SimpleImputer
from sklearn.pipeline import make_pipeline
def maskperiment():
 p=paired()
 p=p[p.altaA&(p.cA==0)&(p.n>=4000)].copy()
 s=read(R/'partes_valores_ATAC.tsv').query("tipo=='Sst'").set_index('id')
 p=p[p.id.isin(s.index)].reset_index(drop=True)
 p['y']=np.nan
 v=p.rok
 p.loc[v,'y']=rare(p.n[v].to_numpy(),raw().SST.to_numpy()[p.rf[v]],4000)
 assert len(p)==3582 and v.sum()==3232
 assert np.allclose(p.groupby('id').y.mean().loc[s.index],s.detection)
 xs=np.column_stack([np.log1p(p.n),np.log1p(p.g),p.db,np.sqrt(p.mito),np.log1p(p.peaks),np.log1p(p.frag),p.nuc,np.log1p(p.peakReal)])
 assert not np.isinf(xs).any()
 targets=1-v.to_numpy().astype(int)
 dn=p.id.to_numpy();scores={}
 for code in ['arboles','logistica']:
  score=np.empty(len(xs))
  for j,donor in enumerate(s.index):
   train=dn!=donor;test=~train
   if code=='arboles':
    model=HistGradientBoostingClassifier(max_iter=70,max_leaf_nodes=7,min_samples_leaf=25,learning_rate=.07,l2_regularization=2,early_stopping=False,random_state=11383+j)
   else:model=make_pipeline(SimpleImputer(strategy='median',add_indicator=True),StandardScaler(),LogisticRegression(alpha=4.,max_iter=500))
   model.fit(xs[train],targets[train])
   score[test]=model.predict_proba(xs[test])[:,1]
  assert np.all(np.isfinite(score));scores[code]=score
 people=s.index
 weights=np.linalg.pinv(design(np.column_stack([P.loc[people,'tau_MTG'].rank(pct=True),P.loc[people,AGE]])))[1]*.5
 perf=[];stats_rows=[];contrasts=[]
 obs=p[p.rok].groupby('id').y.agg(['size','sum']).loc[people]
 lost=p[~p.rok].groupby('id').size().reindex(people,fill_value=0)
 assert (lost<obs['size']).all()
 for k,a in scores.items():
  auc=[];lo=hi=0;P0=targets.astype(float);r=P0.mean()
  for person in people:
   ii=dn==person
   keep=a[ii&(targets==0)];drop=a[ii&(targets==1)]
   if len(drop)==0:continue
   lo+=(drop<keep.min()).sum();hi+=(drop>keep.max()).sum()
   auc.append(roc_auc_score(targets[ii],a[ii]))
  b0=np.mean((P0-r)**2);b=np.mean((P0-a)**2)
  perf.append([k,len(people),len(a),int(targets.sum()),r,roc_auc_score(targets,a),average_precision_score(targets,a),len(auc),np.mean(auc),np.median(auc),lo,hi,1-(lo+hi)/targets.sum(),b0,b])
 B=9999;gen=np.random.default_rng(998331)
 samples={k:np.zeros((1,len(people))) for k in scores}
 samples['azar']=np.zeros((B,len(people)))
 for i,person in enumerate(people):
  ix=(dn==person)&(targets==0);z=p.y.to_numpy()[ix];m=lost.iloc[i]
  if m==0:continue
  for k,o in scores.items():
   r=np.argsort(-o[ix],kind='stable')
   samples[k][0,i]=z[r[:m]].sum()
  for j in range(0,B,1000):
   sl=slice(j,min(j+1000,B))
   rr=gen.random((sl.stop-j,len(z)))
   samples['azar'][sl,i]=z[np.argpartition(rr,m-1,axis=1)[:,:m]].sum(axis=1)
 nv=obs['size'].to_numpy();ts=obs['sum'].to_numpy();nm=lost.to_numpy()
 for name,z in samples.items():
  rem=nv-nm;rest=ts-z;use=nm>0
  gap=z[:,use]/nm[use]-rest[:,use]/rem[use]
  for scale in ['log','lineal']:
   def effect(raw,n):
    if scale=='log':return np.expm1(np.log((raw+.5)/(n+1))@weights)*100
    return (raw/n)@weights*100
   ref=effect(ts,nv);val=effect(rest,rem)
   contrasts.append([name,scale,nm.sum(),len(val),ref,*np.quantile(val,[.025,.5,.975]),np.mean(val>=0)])
  for metric,v in [('dif_mediana',np.median(gap,axis=1)),('abs_mediana',np.median(abs(gap),axis=1)),('abs_p90',np.quantile(abs(gap),.90,axis=1)),('abs_max',np.max(abs(gap),axis=1))]:
   stats_rows.append([name,metric,use.sum(),*np.quantile(v*100,[.025,.5,.975])])
 for nm,rows,cols in [('filtro_ciego',perf,'modelo personas n ausentes frac roc ap n_roc roc_media roc_mediana debajo encima cubiertos brier_ref brier'),('filtro_efecto',contrasts,'modelo escala ocultados repeticiones ref p025 mediana p975 no_negativo'),('filtro_brecha',stats_rows,'modelo metrica n p025 mediana p975')]:
  a=pd.DataFrame(rows,columns=cols.split())
  if nm=='filtro_efecto':
   a.loc[a.repeticiones==1,['p025','p975','no_negativo']]=np.nan
  if nm=='filtro_brecha':
   a.loc[a.modelo!='azar',['p025','p975']]=np.nan
  save(a,nm);print(a.round(5).to_string(index=False),flush=True)
if __name__=='__main__':maskperiment()
