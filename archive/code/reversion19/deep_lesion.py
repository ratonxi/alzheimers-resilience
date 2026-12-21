from deep_model import *
from scipy.optimize import linear_sum_assignment
MEAS={'appAB':'A0A0A0MRG2','appTotal':'P05067','mdk':'P21741','smoc':'Q9H4F8','sq':'Q13501',
 'mapt':'P10636','mapt4':'P10636-4','mapt6':'P10636-6','mapt8':'P10636-8'}
GRIDS={'base':[],'app':['appAB'],'APPx2':['appAB','appTotal'],'matriz':['appAB','mdk','smoc'],
  'carga':['appAB','appTotal','mdk','smoc','sq','mapt','mapt4','mapt6','mapt8'],
  'mapa':['appAB','mapt'],'solo_matriz':['mdk','smoc'],'curva':['appAB','app2','app3']}
def get_complete():
 d,x,u,meta,labels=dataset(2)
 for tag,acc in MEAS.items():
  jj=u.index[u.uniprot.eq(acc)]
  assert len(jj)==1 and x[jj[0]].notna().all()
  d[tag]=x[jj[0]]
 d['app2']=d.appAB**2;d['app3']=d.appAB**3
 return d,x,u
def robustness(q,df):
 # Linear sensitivity under a single standardized unobserved scalar confounder.
 # RV0 solves f^2 = rv^2/(1-rv); appropriate to OLS residual confounding, not the HC3 t.
 r=q['r'];f=r*r/(1-r*r)
 return (np.sqrt(f*f+4*f)-f)/2
def cross_menu(z,x,u,r,cohort):
 rows=[];b=[];stats_grid=[]
 for about,lis in GRIDS.items():
  Y=x.loc[z.index].dropna(axis=1)
  for mode in ['tejido','resta','ajusta']:
   cov=lis+(['PRE'] if mode=='ajusta' else [])
   q=cleanfit(z,cov)
   if q is None:continue
   v,W,frac=q
   assert v.index.equals(z.index)
   typical=['NRN1','VGF','NPTX2','GATM','CD47','SNAP25']
   tar=z[typical].copy()
   if mode=='resta':tar=tar.sub(z.PRE,axis=0)
   if mode=='tejido':tar['PRE']=z.PRE
   if mode=='tejido' and not lis:tar[list(MEAS)]=z[list(MEAS)]
   vals=run_matrix(tar,z.libre,W)
   for j,s in enumerate(tar.columns):
    q=vals.iloc[j]
    rows.append(dict(cohorte=cohort,modelo=about,modo=mode,gen=s,n=len(z),asym=int(z.libre.sum()),lotes=z.lote.nunique(),
      info=frac,rv0=robustness(q,len(z)-W.shape[1]-1),**routine(q,s)))
   if about not in ('base','app','matriz','carga'):continue
   excluded=['APP','MDK','SMOC1','MAPT','SQSTM1']+([] if mode=='tejido' else REFC['PRE'])
   data=Y.loc[:,~u.loc[Y.columns].gen.isin(excluded)]
   if mode=='resta':data=data.sub(z.PRE,axis=0)
   big=run_matrix(data,z.libre,W)
   big['registro']=u.loc[data.columns].nombre.values
   big['uniprot']=u.loc[data.columns].uniprot.values
   big['gen']=u.loc[data.columns].gen.values
   big['cohorte']=cohort;big['modo']=mode;big['modelo']=about
   big['m']=len(big);big['puesto']=stats.rankdata(-big.r,method='min')
   big['q']=bh(big.p)
   b.append(big)
   stats_grid.append(dict(cohorte=cohort,modelo=about,modo=mode,m=len(big),n=len(z),neg=(big.r<0).sum(),q05=(big.q<.05).sum()))
 return rows,b,stats_grid
def match(t,cov,maxdist=.2):
 # Coarsened pair search within mass-spec batch. Maximize pair count first.
 mat=t[cov].apply(lambda x:(x-x.mean())/x.std())
 left=[];right=[]
 for k,v in t.groupby('lote'):
  a=v[v.libre.eq(1)].index.to_numpy();b=v[v.libre.eq(0)].index.to_numpy()
  d=mat.loc[a].to_numpy()[:,None,:]-mat.loc[b].to_numpy()[None,:,:]
  dist=np.linalg.norm(d,axis=2)/np.sqrt(len(cov))
  v=dist.copy();v[dist>maxdist]=1.e3
  i,j=linear_sum_assignment(v)
  g=v[i,j]<1.e3
  left.extend(a[i[g]]);right.extend(b[j[g]])
 return left,right
def groups(t,cohort):
 def stats0(values,ix):
  r=np.asarray(values,dtype=float);k,rn=np.unique(ix,return_inverse=True)
  mean=r.mean()
  if len(k)<3:return {}
  loo=np.array([r[rn!=i].mean() for i in range(len(k))])
  se=np.sqrt(((loo-loo.mean())**2).sum()*(len(k)-1)/len(k))
  margin=stats.t.ppf(.975,len(k)-1)*se
  return dict(n=len(r),lotes=len(k),b=mean,se=se,li=mean-margin,ls=mean+margin,p=2*stats.t.sf(abs(mean/se),len(k)-1),
    positivos=(r>0).sum(),min_lote=loo.min(),max_lote=loo.max())
 rows=[];check=[];ranges=[]
 for m in ['app','matriz','carga']:
  for cal in [.20,.35,.50,1.00]:
   k=GRIDS[m]
   a,b=match(t,k,cal)
   if len(a)<4:continue
   assert t.loc[a].libre.eq(1).all() and t.loc[b].libre.eq(0).all() and len(set(a+b))==len(a+b)
   assert np.array_equal(t.loc[a,'lote'].values,t.loc[b,'lote'].values)
   for var in MEAS:
    v=t[var];before=(v[t.libre.eq(1)].mean()-v[t.libre.eq(0)].mean())/v.std()
    after=(v.loc[a].mean()-v.loc[b].mean())/v.std()
    check.append(dict(cohorte=cohort,criterio=m,ancho=cal,variable=var,n_parejas=len(a),seleccion=int(var in k),
        smd_antes=before,smd_despues=after))
   for y in ['R_PRE','NRN1','R_AMPA','PRE','VGF','NPTX2']:
    delta=t.loc[a,y].to_numpy()-t.loc[b,y].to_numpy()
    r=stats0(delta,t.loc[a,'lote'])
    if r:rows.append(dict(cohorte=cohort,criterio=m,ancho=cal,senal=y,**r,**scale(r,np.log(2))))
 for model,feat in [('app',['appAB']),('matriz',['appAB','mdk','smoc'])]:
  low=t.groupby('libre')[feat].min().max(axis=0);high=t.groupby('libre')[feat].max().min(axis=0)
  bc=((t[feat]>=low)&(t[feat]<=high)).all(axis=1)
  for how,q in [('soporte',t[bc]),('alta',t[t.appAB>=t.appAB.median()]),('baja',t[t.appAB<t.appAB.median()])]:
   rr=fit_block(q,feat,['R_PRE','NRN1','PRE'])
   for r in rr:ranges.append(dict(cohorte=cohort,criterio=model,seleccion=how,**r))
 return rows,check,ranges
def intersection(t):
 rows=[]
 for (m,mode),g in t.groupby(['modelo','modo']):
  a=g[g.cohorte.eq('banner')];b=g[g.cohorte.eq('rosmap')]
  q=a.merge(b,on=['registro','gen','uniprot','modo','modelo'],suffixes=('_b','_r'),validate='one_to_one')
  q['r_min']=np.minimum(q.r_b,q.r_r)
  q['p_conj']=np.where((q.b_b*q.b_r)>0,np.maximum(q.p_b,q.p_r),1.)
  q['orden_r']=stats.rankdata(-q.r_min,method='min')
  q['orden_p']=stats.rankdata(q.p_conj,method='min')
  q['q_conj']=bh(q.p_conj);q['bonf_conj']=np.minimum(q.p_conj*len(q),1);q['m_compartidas']=len(q)
  rows.append(q)
 return pd.concat(rows,ignore_index=True)
def main():
 d,x,u=get_complete()
 full=[];allsets=[];ctl=[];pa=[];qc=[];rng=[]
 for cohort,v in d.groupby('estudio'):
  t=lots(v,'AsymAD')
  a,b,s=cross_menu(t,x,u,None,cohort)
  full+=a;allsets+=b;ctl+=s
  a,b,s=groups(t,cohort);pa+=a;qc+=b;rng+=s
 z=pd.DataFrame(full);big=pd.concat(allsets,ignore_index=True)
 pw=intersection(big)
 big.to_parquet(C/'deep_lesion.parquet',index=False)
 pw.to_parquet(C/'deep_doble.parquet',index=False)
 focus=z.query("gen=='NRN1' and modo=='resta' and modelo=='app'").copy()
 focus['holm']=holm(focus.p)
 pa=pd.DataFrame(pa)
 for vals,k in [(focus,'principal'),(z,'ajustes'),(ctl,'cobertura'),(pa,'parejas'),(qc,'equilibrio'),(rng,'soporte'),
    (pw[pw.gen.isin(LITERATURE)|pw.orden_r.le(30)|pw.orden_p.le(10)],'doble')]:
  save(vals,'deep_'+k)
 print(report(z.query("gen=='NRN1' and modo=='resta'"),'cohorte modelo n cambio cambio_li cambio_ls r p rv0 info',5))
 print(report(pa.query("criterio=='app' and senal=='R_PRE'"),'cohorte ancho n lotes cambio cambio_li cambio_ls p',5))
 print(report(pw.query("modo=='resta' and modelo=='app' and orden_r<=8").sort_values('orden_r'),'gen m_compartidas orden_r r_b r_r q_conj bonf_conj',6))
if __name__=='__main__':main()
