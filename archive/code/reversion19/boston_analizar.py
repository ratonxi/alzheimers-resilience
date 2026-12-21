from boston_tablas import *
from mpc_local import estimates,C0,region,METAB
from mpc_lotes import distribution
from functools import lru_cache
MATCH={'Lamp5':'LAMP5','Vip':'VIP','Pvalb':'PVALB','Sst':'SST','L23-IT':'L2/3 IT','L4-IT':'L4 IT','L5-IT':'L5 IT','L6-IT':'L6 IT'}
RATIOS=['DBT/PAFAH1B3','PRKCG/S100B','NDUFS8/GRHPR']
SECONDARY=[('VIP','ATP8A1',-1),('PVALB','MYH10',-1),('SST','SARM1',1),('LAMP5','MPC1',-1)]+[(s,t,0) for s in [T0,'LAMP5'] for t in RATIOS]
PROBES=list(dict.fromkeys(METAB+['ATP8A1','MYH10','SARM1','GAD1','GAD2','LAMP5','PVALB','SST','VIP','SLC17A7','CBLN2','LINC00507','LHX6','SYT1','RIMS1','RBFOX3','SYN1','SNAP25']))
@lru_cache(None)
def parts():
 q=pd.read_parquet(BOSTON/'grupos.parquet')
 x=np.load(BOSTON/'suma.npy',mmap_mode='r')
 g=pd.Index((BOSTON/'genes.txt').read_text(encoding='utf-8-sig').splitlines())
 assert x.shape==(len(q),len(g)) and g.is_unique
 q['prof']=np.log(q.suma_X/q.n)
 q['ln']=np.log(q.n)
 q['ln_genes']=np.log(q.ngenes)
 n=pd.read_parquet(BOSTON/'n.parquet')
 d=clinical()
 d['nobs']=n.sum(axis=1)
 d['nexc']=n.drop(columns=INH).sum(axis=1)
 d['ninh']=n[INH].sum(axis=1)
 return q,x,g,d
def full(cell='LAMP5',reg='ITG',minn=50):
 q,x,g,d=parts()
 i=(q.index.get_level_values(2)==cell)&(q.index.get_level_values(1)==reg)&(q.n>=minn)
 t=q[i].droplevel([1,2])
 m=pd.DataFrame(x[i],index=t.index,columns=g)
 t=t.join(d.xs(reg,level=1))
 assert t.edad.notna().all() and t.index.is_unique and np.array_equal(m.sum(axis=1),t.suma_X)
 t['frac']=t.n/t.nobs;t['rel']=np.log(t.n/(t.ninh if cell in INH else t.nexc))
 t['histologia']=t.AT180.notna().astype(int)
 return t,m
def markers(cell='LAMP5',reg='ITG',minn=50):
 d,m=full(cell,reg,minn)
 c=m.div(d.suma_X,axis=0)*1.e6
 l=np.log2(c+.5)
 for s in RATIOS:
  a,b=s.split('/')
  if a in m and b in m:d[s]=l[a]-l[b]
 z=[g for g in PROBES if g in l]
 d=d.join(l[z])
 if 'MPC2' in m:
  d['M_umi']=m.MPC2
  d['M_mpc1']=d.MPC2-d.MPC1
  d['M_rel']=d.MPC2-d[['ACO2','FH','MDH2','VDAC1','VDAC2','DLST','DLD','DLAT']].mean(axis=1)
  d['M_PDHrel']=d.MPC2-d[['PDHA1','PDHB','DLAT']].mean(axis=1)
  d['M_med']=d.MPC2-l.loc[:,(m.median()>=5)&(~m.columns.isin(PROBES))].median(axis=1)
  d['M_cel']=np.log2((m.MPC2+.5)/d.n)
  d['M_otro']=np.log2(c.MPC2+.1)
  d['M_amplio']=np.log2(c.MPC2+2)
  d['M_bruto']=c.MPC2
 return d,m
def fit(d,m,tag,x='AT180',y='MPC2',cc=C0,aux=None):
 info=dict(modelo=tag,exposicion=x,senal=y,ajuste=','.join(cc) or 'sin')|(aux or {})
 if not set([x,y]+cc).issubset(d):return info|dict(estado='ausente',n=0)
 u=d.dropna(subset=[x,y]+cc);n=len(u)
 if m is None:med=u.M_umi.median()
 else:
  marker=y if y in m or '/' in y else 'MPC2'
  med=m.loc[u.index,marker.split('/')].median().min()
 count=n-len(cc)-2
 r=estimates(d,x,y,cc)
 if r is None:return info|dict(estado='sin_ajuste',n=n,mediana=med,gl=count)
 est='evaluable' if med>=5 and count>=10 else 'baja_precision'
 iq=u[x].quantile(.75)-u[x].quantile(.25)
 conv=scale(r,iq*np.log(2.)) if y!='M_bruto' else {}
 return info|dict(estado=est,mediana=med,iq=iq,media=u[y].mean(),q25=u[x].quantile(.25),q75=u[x].quantile(.75))|r|conv
def main():
 ctrl=tab('boston_control').query('region=="ITG" and sobre=="todas" and ajuste=="sin"')
 print(report(ctrl,'lesion n rho r p'))
 if not ctrl.query('lesion in ["crudo","ratio"]').r.lt(0.).all():print('ATENCION. Revisar dirección del control positivo')
 d,m=markers()
 a=fit(d,m,'principal')
 b=fit(region(),None,'Seattle','AT8')
 u=d.dropna(subset=['AT180','MPC2']+C0).copy()
 print('muestra',len(d),len(u),d.n.sum(),flush=True)
 if a['estado']=='evaluable':
  u['lot']=0;u['AT8']=u.AT180
  ps=[]
  rng=np.random.default_rng(128998724)
  for how in ['donante','signo','signo_HC2']:ps.extend(distribution(u,C0,99999,rng,how))
  save(ps,'boston_permutacion')
  print(report(pd.DataFrame(ps),'metodo criterio n r p mc_li mc_ls',6))
  a['p_perm']=ps[1]['p']
  a['cumple']=bool(a['p']<.05 and a['p_perm']<.05 and a['r']<0 and a['r_rangos']<0)
  a['aprox_z_diferencia']=(np.arctanh(a['r'])-np.arctanh(b['r']))/np.sqrt(1./(a['gl']-1)+1./(b['gl']-1))
 for row in [a,b]:
  if row.get('gl',0)>1 and 'r' in row:
   row['r_li'],row['r_ls']=np.tanh(np.arctanh(row['r'])+np.array([-1.,1.])*1.959964/np.sqrt(row['gl']-1))
 v=pd.DataFrame([a,b])
 save(v,'boston_principal')
 print(report(v,'modelo n mediana r r_li r_ls p r_rangos robusta b se cambio cambio_li cambio_ls mejora',6))
 rows=[]
 for cell,g,sign in SECONDARY:
  f,l=markers(cell)
  rows.append(fit(f,l,'secundaria',y=g,aux=dict(clase=cell,direccion=sign)))
 v=pd.DataFrame(rows);v['holm']=holm(v.p.where(v.estado=='evaluable',1.).fillna(1))
 save(v,'boston_secundarias')
 print(report(v,'clase senal estado n mediana r b p p_ols r_rangos holm'))
if __name__=='__main__':main()
