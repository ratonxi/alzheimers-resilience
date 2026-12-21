from vgf_humano import *
from vgf_validar import permutations_blocked
from python_calamine import CalamineWorkbook
from scipy.optimize import linear_sum_assignment
import hashlib
BIO=['promedio','VGF','SST14','NAPP19']
ALT=['dlbany','tdp_stage4','cigcyn','cimcyn']
LES=['amyloid','nft']
TECH=['age_death','mujer','educ','pmi','esMAP']
def clinical():
 t,F,X,g,_=prepare()
 path=D/'literatura'/'js2c00341_si_004.xlsx'
 files=read(R/'vgf_fuentes.tsv')
 assert hashlib.sha256(path.read_bytes()).hexdigest()==files.loc[files.clave.str.endswith(path.name),'sha256'].item()
 v=CalamineWorkbook.from_path(str(path)).get_sheet_by_index(0).to_python()
 df=pd.DataFrame(v[1:],columns=v[0]).drop(columns=['apoe_genotype','race'])
 cols=sheet(13);ids=cols.loc[1,cols.iloc[0].str.len()>0]
 df.index=pd.to_numeric(df.projid).astype(int).astype(str)
 assert len(df)==102 and set(ids)==set(df.index)
 d=df.loc[ids].reset_index(drop=True)
 assert np.array_equal(d.class1,t.grupo) and np.array_equal(d.TMTplex_column,t.lote)
 assert np.array_equal(d.gender,t.sexo) and np.array_equal(pd.to_numeric(d.age),t.edad)
 assert np.array_equal(d.msex,1-t.mujer)
 for col in ['age_death','educ','cogn_global_lv','cts_mmse30_lv','pmi','gpath']+ALT+LES:
  t[col]=pd.to_numeric(d[col],errors='coerce')
 t['esMAP']=(d.study=='MAP').astype(float);t['TMT']=d.inTMT=='yes'
 t['promedio']=zscore((t.VGF+t.SST14).to_numpy()/2)
 seq=cols.loc[g.index,'F'];n=(g=='VGF')&seq.str.startswith('NAPP')&(seq.str.len()==19)
 assert n.sum()==1
 t['NAPP19']=index(X.loc[:,n])
 t['mismo']=t[ALT].notna().all(axis=1)
 print('enlace 102, datos para ajustes',pd.crosstab(t.lesion,t.mismo).to_numpy().tolist(),flush=True)
 return t,F,X,g
def systems(t):
 for sm,mask in [('alta',t.lesion==1),('todos',t.index>=0),('baja',t.lesion==0)]:
  yield sm,t.loc[mask].copy()
def configs(d):
 for a,m,extras in [('original',d.index>=0,LES),('global',d.index>=0,['gpath']),('rangos',d.index>=0,LES),('sin_patologia',d.index>=0,[]),('tmt',d.TMT,LES),('completos',d.mismo,LES),('otras',d.mismo,LES+ALT),('sinapsis',d.index>=0,LES+['sinapsis']),('graninas',d.index>=0,LES+['graninas']),('ambas',d.index>=0,LES+['sinapsis','graninas']),('todo',d.mismo,LES+ALT+['sinapsis','graninas'])]:
  z=d.loc[m].copy()
  c=z[TECH+extras].copy()
  if a=='rangos':
   for col in LES:c[col]=c[col].rank()
  c=pd.concat([c,pd.get_dummies(z.lote,drop_first=True,dtype=float)],axis=1)
  assert np.all(np.isfinite(c))
  yield a,z,c
def calc(y,x,c,z):
 df=len(c)-np.linalg.matrix_rank(design(c))-1
 if df<6:return [df]+[np.nan]*(len(fields)+1)
 args=linear(x,y,c)
 pp=permutations_blocked(x.to_numpy(),y.to_numpy(),c,z.lote.to_numpy(),seed=1545,num=9999)
 return [df,*args,pp]
def analysis(t,F):
 out=[];allz=[]
 for subset,df in systems(t):
  for adj,z,c in configs(df):
   for gen in BIO:
    x=z[gen]
    for phen in ['cogn_global_lv','cts_mmse30_lv']:
     out.append([subset,adj,gen,phen,*calc(z[phen],x,c,z)])
    if subset!='todos':out.append([subset,adj,gen,'contraste',*calc(x,z.cognicion,c,z)])
    if subset=='todos':
     alt=c.assign(alta=z.lesion,senal=x)
     out.append([subset,adj,gen,'interaccion',*calc(z.cogn_global_lv,x*z.lesion,alt,z)])
   out.append([subset,adj,'VGF','SST14',*calc(z.SST14,z.VGF,c,z)])
   if adj in ['original','otras']:
    for k in ['VGF','SST14']:
     co=c.assign(segundo=z.SST14 if k=='VGF' else z.VGF)
     out.append([subset,adj+'_mutuo',k,'cogn_global_lv',*calc(z.cogn_global_lv,z[k],co,z)])
   if adj!='original':continue
   U=F.loc[z.index].assign(SST14=z.SST14)
   for gen in U:
    allz.append([subset,gen,*linear(U[gen],z.cogn_global_lv,c)])
 a=pd.DataFrame(out,columns=['muestra','ajuste','senal','respuesta','gl']+fields+['p_lote'])
 i=(a.ajuste=='original')&(a.muestra=='alta')&(a.respuesta=='cogn_global_lv')
 assert i.sum()==4
 a.loc[i,'p_bonf4']=np.minimum(4*a.loc[i,'p_hc3'],1)
 a.loc[i,'p_perm4']=np.minimum(4*a.loc[i,'p_lote'],1)
 a['q_total']=bh(a.p_hc3);a['q_condicion']=a.groupby(['muestra','ajuste','respuesta']).p_hc3.transform(bh)
 save(a,'clinica_ajustes')
 g=pd.DataFrame(allz,columns=['muestra','senal']+fields)
 g['q']=g.groupby('muestra').p_hc3.transform(bh);g['q_global']=bh(g.p_hc3)
 g['puesto']=g.groupby('muestra').p_hc3.rank()
 save(g,'clinica_familias')
 print(a.loc[i].round(5).to_string(index=False),flush=True)
 print(a.query("muestra=='alta' and respuesta=='cogn_global_lv' and senal=='promedio'")[['ajuste','n','gl','beta','li','ls','r','p_hc3','p_lote','q_total']].round(5).to_string(index=False),flush=True)
 print(g.query("muestra=='alta'").nsmallest(6,'p_hc3').round(5).to_string(index=False),flush=True)
def matching(t):
 a=t[t.lesion==1].reset_index(drop=True)
 good=np.where(a.cognicion==1)[0];bad=np.where(a.cognicion==0)[0];out=[];mout=[]
 assert len(good)==len(bad)==25
 X=a[LES].rank(pct=True).to_numpy()
 cost=np.linalg.norm(X[good,None,:]-X[None,bad,:],axis=2)
 i,j=linear_sum_assignment(cost)
 assert len(i)==25
 u=good[i];v=bad[j];dist=cost[i,j]
 gen=np.random.default_rng(9076)
 for k in LES+['gpath','educ','age_death','pmi','cogn_global_lv']+BIO:
  z=a[k].to_numpy(dtype=float);diff=z[u]-z[v]
  bias=np.sqrt((z[u].var(ddof=1)+z[v].var(ddof=1))/2)
  out.append([k,len(u),z[u].mean(),z[v].mean(),diff.mean(),diff.mean()/bias,stats.ttest_ind(z[u],z[v],equal_var=False).pvalue])
  for cut in [1.5,.4,.3,.2,.1]:
   w=dist<=cut
   if w.sum()<6:continue
   d=diff[w]
   boots=gen.choice(d,size=(9999,len(d))).mean(axis=1)
   mout.append([k,cut,w.sum(),dist[w].mean(),dist[w].max(),d.mean(),*np.quantile(boots,[.025,.975]),(d>0).sum(),(d<0).sum()])
 b=pd.DataFrame(out,columns='variable pares mejor peor diferencia estandarizada p_welch'.split());save(b,'clinica_balance')
 m=pd.DataFrame(mout,columns='variable limite pares distancia max_dist diferencia li ls mayor menor'.split());save(m,'clinica_parejas')
 print(b.round(5).to_string(index=False),flush=True)
 print(m[m.variable=='promedio'].round(5).to_string(index=False),flush=True)
if __name__=='__main__':
 t,F,X,g=clinical()
 matching(t);analysis(t,F)
