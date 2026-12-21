"""Reanálisis de las tablas públicas de Nature 2024. Las salidas son estadísticas agregadas."""
from pathlib import Path
import os,sys,hashlib
D=Path(__file__).parent.resolve()
R=D/'res'
R.mkdir(exist_ok=True)
L=Path(os.environ.get('ROSMAP_DIR',str(D/'literatura')))
sys.path.insert(0,os.environ.get('ESTUDIO_CACHE','data/resistencia_20261219')+'/vendor')
from python_calamine import CalamineWorkbook
import pandas as pd,numpy as np
from scipy import stats
INH=['Inh.'+str(i) for i in range(1,17)]
EXC=['Exc.'+str(i) for i in range(1,17)]
SST=['Inh.1','Inh.5','Inh.6','Inh.7']
PV=['Inh.'+str(i) for i in range(13,17)]
Y='cogng_demog_slope'
A=['age_death','msex'];P=['sqrt.amyloid','sqrt.tangles'];B=A+P
LOCAL=['sqrt.amyloid_mf','sqrt.tangles_mf']
Q={'nucleos':['pmi','Total_Genes_Detected','Estimated_Number_of_Cells'],'inferida':['pmi','RIN']}
def out(t,name):
 assert t.columns.is_unique and not set(t.columns).intersection(['individualID','projid','id','sample'])
 t.to_csv(R/('rosmap_'+name+'.tsv'),sep='\t',index=False,float_format='%.11g')
def source():
 files=pd.read_csv(R/'memoria_externa_fuentes.tsv',sep='\t')
 def doc(k):
  p=L/('41586_2024_7871_MOESM'+str(k)+'_ESM.xlsx')
  assert hashlib.sha256(p.read_bytes()).hexdigest()==files.loc[files.archivo.eq(p.name),'sha256'].item()
  return CalamineWorkbook.from_path(str(p))
 def rd(book,j):
  q=book.get_sheet_by_index(j).to_python()
  a=pd.DataFrame(q[1:],columns=q[0])
  assert a.columns.is_unique
  return a
 def clinical(z):
  x=z.set_index('individualID').copy()
  assert x.index.is_unique and x.study.str.strip().isin(['ROS','MAP']).all()
  x['MAP']=x.study.str.strip().eq('MAP').astype(float)
  return x.drop(columns=['study']).apply(pd.to_numeric,errors='coerce')
 d,e=doc(3),doc(5)
 a,b=clinical(rd(d,1)),clinical(rd(d,2))
 q=rd(e,1).query("Final_QC=='Pass'").set_index('individualID')
 q=q[Q['nucleos'][1:]].apply(pd.to_numeric,errors='raise')
 nx=rd(e,2).set_index('individualID')[INH+EXC].astype(float)
 cm=rd(e,3)
 def celmod(label,k):
  return cm[cm.set.eq(label)].pivot(index='individualID',columns='subpopulation',values=k)[INH+EXC].astype(float)
 vx=celmod('validation','prev_mean')
 tx=celmod('test','prev_mean')
 assert q.index.is_unique and nx.index.is_unique
 assert len(nx)==437 and len(vx)==673 and len(tx)==419 and set(tx.index)<=set(nx.index)
 assert set(q.index)==set(nx.index) and set(nx.index)<=set(a.index)
 assert (a.loc[nx.index,'core.donor']==1).all()
 assert not set(nx.index)&set(vx.index) and set(vx.index)==set(b.index)
 for m in [nx,vx,tx]:
  assert np.isfinite(m.to_numpy()).all() and (m.to_numpy()>=0).all()
  for cols in [INH,EXC]:assert np.allclose(m[cols].sum(axis=1),1.,atol=.000001)
  m['SST4']=m[SST].sum(axis=1)
  m['PV4']=m[PV].sum(axis=1)
  assert (m.SST4>0).all()
 t={'nucleos':nx.join(a,validate='one_to_one').join(q,validate='one_to_one'),'inferida':vx.join(b,validate='one_to_one')}
 for name,h in t.items():
  assert h.index.is_unique and h.msex.isin([0,1]).all()
  assert h.loc[h.cogdx.eq(1),Y].mean()>h.loc[h.cogdx.eq(4),Y].mean()
 return t,tx,rd(e,4),rd(e,5),cm
def std(x):
 x=np.asarray(x,float);return (x-x.mean(axis=0))/x.std(axis=0,ddof=1)
def matrix(t,keys):
 return np.column_stack((np.ones(len(t)),std(t[keys]))) if len(keys) else np.ones((len(t),1))
def single(f,x,terms,y=Y):
 # Regresión sin penalización. Intervalo t de HC3. Error dejando un caso fuera mediante PRESS.
 n=len(f);X=std(x);Z=matrix(f,terms);W=np.column_stack([Z,X])
 tar=f[y].to_numpy(float)
 assert np.isfinite(np.c_[W,tar]).all()
 assert np.linalg.matrix_rank(W)==W.shape[1]
 def fit(M):
  inv=np.linalg.pinv(M);b=inv@tar;res=tar-M@b;h=(inv.T*M).sum(axis=1)
  assert h.max()<1-1.e-6
  e=res/(1.-h)
  return b,res,e,inv
 _,r0,e0,inv0=fit(Z)
 b,r,e,inv=fit(W)
 v=X-Z@(inv0@X)
 pc=v@r0/np.sqrt((v@v)*(r0@r0))
 k=n-W.shape[1]
 hcse=np.sqrt(np.sum((inv[-1]*e)**2))
 olse=np.sqrt(np.sum(r*r)/k*np.sum(inv[-1]**2))
 beta=b[-1];delta=stats.t.ppf(.975,k)*hcse
 rm0,rm=np.sqrt(np.mean(e0**2)),np.sqrt(np.mean(e**2))
 assert abs(pc-np.corrcoef(v,r0)[0,1])<1.e-9
 return dict(n=n,r=pc,beta=beta,li=beta-delta,ls=beta+delta,se=hcse,p=2*stats.t.sf(abs(beta)/hcse,k),p_ols=2*stats.t.sf(abs(beta)/olse,k),
   rmse0=rm0,rmse=rm,mejora=100*(1-rm/rm0),fav=int((abs(e)<abs(e0)).sum()),sd_x=np.std(x,ddof=1),coef=beta/np.std(x,ddof=1),
   coef_se=olse/np.std(x,ddof=1),q025=np.quantile(x,.025),q975=np.quantile(x,.975))
def resampling(f,k=4999,seed=713):
 x=std(np.log(f.SST4));Z=matrix(f,B);tar=f[Y].to_numpy(float)
 rng=np.random.default_rng(seed)
 def many(W):
  aux=np.linalg.inv(W.transpose(0,2,1)@W)
  M=aux[:,-2:,-2:]
  return -M[:,0,1]/np.sqrt(M[:,0,0]*M[:,1,1])
 l=[]
 for pos in range(0,k,160):
  ix=rng.integers(0,len(f),size=(min(160,k-pos),len(f)))
  scores=[many(np.column_stack([Z[:,:m],x,tar])[ix]) for m in [3,5]]
  l.append(np.column_stack([*scores,scores[1]-scores[0]]))
 vals=np.concatenate(l,axis=0)
 return np.quantile(vals,[.025,.5,.975],axis=0).T
def cohort(f,name):
 a=f.dropna(subset=B+[Y]).copy()
 x=np.log(a.SST4)
 a['placas2']=std(a[P[0]])**2;a['tau2']=std(a[P[1]])**2
 a['pt']=std(a[P[0]])*std(a[P[1]])
 a['carga']=std(std(a[P[0]])+std(a[P[1]]))
 a['sx']=std(x)
 a['x_carga']=a.sx*a.carga
 base=single(a,x,A);main=single(a,x,B)
 q=resampling(a,4999,713+(name=='inferida'))
 vals=[];pos=[]
 for i,(tag,h) in enumerate([('demografia',base),('lesiones',main)]):
  vals.append({'fuente':name,'modelo':tag,**h,'r_li':q[i,0],'r_ls':q[i,2]})
 pos.append([name,len(f),int(f[Y].notna().sum()),len(a),len(f)-len(a),float(a.SST4.median()),float(a.SST4.quantile(.25)),float(a.SST4.quantile(.75)),main['r']-base['r'],*q[-1]])
 def add(tag,cols,group=a,tr=np.log):
  u=group.dropna(subset=cols)
  vals.append(dict(fuente=name,modelo=tag,**single(u,tr(u.SST4),cols)))
 add('raiz',B,tr=np.sqrt);add('bruta',B,tr=lambda z:z)
 b=a.copy()
 b[[Y,*P,'age_death','SST4']]=b[[Y,*P,'age_death','SST4']].rank()
 add('rangos',B,b,lambda z:z)
 b=a.dropna(subset=Q[name]);add('antes_tecnico',B,b);add('tecnico',B+Q[name],b)
 add('estudio',B+['MAP'])
 b=a.dropna(subset=LOCAL);add('antes_local',B,b);add('local',A+LOCAL,b)
 add('curva',B+['placas2','tau2','pt'])
 add('baja',B,a[a.carga<a.carga.median()])
 add('alta',B,a[a.carga>=a.carga.median()])
 vals.append(dict(fuente=name,modelo='interaccion',**single(a,a.x_carga,B+['sx'])))
 if name=='nucleos':
  g=a[a.niareagansc.isin([1.,2.])];add('nia',B,g)
  add('nia_estadios',A+['braaksc','ceradsc'],g)
  add('estadios',A+['braaksc','ceradsc'])
 results=[]
 for k in INH+EXC+['PV4']:
  results.append(dict(fuente=name,senal=k,**single(a,np.sqrt(a[k]),B)))
 return vals,pos,results

def original(t,cm,tx,pubcorr,assoc):
 c=[]
 a=t['nucleos'].loc[tx.index]
 for k in ['SST4','PV4']+INH+EXC:
  cr=pubcorr[pubcorr.subpopulation.eq(k)]
  pear=stats.pearsonr(a[k].to_numpy(float),tx[k].to_numpy(float));it=pear.confidence_interval()
  c.append([k,len(a),pear.statistic,it.low,it.high,stats.spearmanr(a[k],tx[k]).statistic,cr['corr'].item() if len(cr) else np.nan])
 v=pd.DataFrame(c,columns='senal n r li ls rho publicada'.split());out(v,'concordancia')
 rows=[]
 for name,m in t.items():
  g=m.dropna(subset=[Y]+Q[name])
  cohort={'nucleos':'discovery','inferida':'replication'}[name]
  for k in INH+EXC:
   ref=assoc[(assoc.state==k)&(assoc.trait==Y)&(assoc.cohort==cohort)]
   if len(ref)!=1:continue
   w=ref.iloc[0]
   d=single(g,np.sqrt(g[k]),Q[name])
   rows.append([name,k,int(w.n),len(g),w.beta,d['coef'],w.se,d['coef_se'],w.pval,d['p_ols'],w['adj.pval'],abs(d['coef']-w.beta)])
 vv=pd.DataFrame(rows,columns='fuente senal n_tabla n_completos beta_tabla beta se_tabla se p_tabla p q_tabla diferencia'.split())
 out(vv,'original')
 print(v.iloc[:2].round(5).to_string(index=False),vv.groupby('fuente').diferencia.agg(['max','median']).to_string(),sep='\n')
def holm(p):
 order=np.argsort(p);out=np.empty(len(p))
 out[order]=np.minimum(1.,np.maximum.accumulate(np.asarray(p)[order]*np.arange(len(p),0,-1)))
 return out
def main():
 t,tx,pubcorr,assoc,cm=source()
 rows=[];co=[];sec=[]
 for name,d in t.items():
  p,c,s=cohort(d,name)
  rows.extend(p);co.extend(c);sec.extend(s)
 u=pd.DataFrame(rows)
 select=u.modelo.eq('lesiones')
 u.loc[select,'p_holm']=holm(u.loc[select,'p'].values)
 u.loc[~select,'q_sens']=stats.false_discovery_control(u.loc[~select,'p'].to_numpy())
 out(u,'modelos')
 users=pd.DataFrame(co,columns='fuente originales pendiente completos faltan mediana q25 q75 diferencia dif_li dif_med dif_ls'.split())
 out(users,'cobertura')
 v=pd.DataFrame(sec)
 v['q']=v.groupby('fuente').p.transform(lambda x:stats.false_discovery_control(x.to_numpy()))
 vv=v.pivot(index='senal',columns='fuente',values=['p','r','q','mejora','n'])
 vv.columns=['_'.join(a) for a in vv.columns];vv=vv.reset_index()
 vv['coincide']=(vv.r_nucleos*vv.r_inferida>0)
 vv['p_ambas']=np.where(vv.coincide,np.maximum(vv.p_nucleos,vv.p_inferida),1.)
 vv['q_ambas']=stats.false_discovery_control(vv.p_ambas.to_numpy())
 out(v,'tipos');out(vv,'conjuncion')
 original(t,cm,tx,pubcorr,assoc)
 print(users.round(5).to_string(index=False))
 print(u[['fuente','modelo','n','r','r_li','r_ls','beta','li','ls','p','p_holm','mejora']].round(5).to_string(index=False))
 print(vv.nsmallest(6,'p_ambas')[['senal','r_nucleos','r_inferida','p_nucleos','p_inferida','p_ambas','q_ambas']].round(5).to_string(index=False))
if __name__=='__main__':main()
