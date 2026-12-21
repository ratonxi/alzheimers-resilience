"""Lectura comunitaria de las anotaciones, sin escribir índices individuales."""
from r7_sstr_contraste import store,pair,holm,TRI
from r7_bw_lector import TRACKS
from pathlib import Path
import numpy as np,pandas as pd
from scipy import stats
AL='AL049651.2'
PR='SSTR4'
NEUR='Chandelier|L2/3 IT|L4 IT|L5/6 NP|L5 ET|L5 IT|L6 CT|L6 IT|L6 IT Car3|L6b|Lamp5|Lamp5 Lhx6|Pax6|Pvalb|Sncg|Sst|Sst Chodl|Vip'.split('|')
def atlas(folder,out):
 data=[]
 for tag in TRACKS:
  with np.load(folder/'catlas'/(tag+'.npz'),allow_pickle=False)as f:
   g=f['genes'];a=f['m'];t=f['tss']
   assert g.size==len(a)and a.shape[1]==10001
   for win in [500,1000,150]:
    x=a[:,5000-win:5001+win]
    r=x.mean(axis=1)
    for i,gen in enumerate(g):
     glob=np.where(np.isin(g,['GAPDH','SNAP25','SSTR4',AL,'AL049651.2_secundario','SSTR4_Ensembl_consulta']),np.nan,r)
     data.append(dict(tipo=tag,gen=gen,tss=t[i],radio=win,media=r[i],maximo=x[i].max(),dist_max=np.argmax(x[i])-win if x[i].max()else np.nan,
      proporcion_panel=r[i]/np.nansum(glob)if np.nansum(glob)>0 else np.nan,
      sobre_GAPDH=r[i]/r[g=='GAPDH'][0]if r[g=='GAPDH'][0]else np.nan,
      sobre_SNAP25=r[i]/r[g=='SNAP25'][0]if r[g=='SNAP25'][0]else np.nan))
 d=pd.DataFrame(data)
 for key in ['media','proporcion_panel','sobre_GAPDH','sobre_SNAP25']:
  d['orden_'+key]=d.groupby(['gen','radio'])[key].rank(ascending=False,method='min')
 store(d,'catlas',out)
def join(folder):
 a,b=[pd.read_parquet(folder/f'mtg_{p}_locus.parquet',filters=[('tipo','=','10xMulti')])for p in ['atac','rna']]
 d=a.merge(b,on='key',suffixes=['_a','_b'],validate='one_to_one')
 assert len(d)==len(b)==144023
 assert all(np.array_equal(d[x+'_a'].values,d[x+'_b'].values)for x in ['grupo','u','falla','tipo'])
 assert (d.loc[d.aceptada_a,'clase_a'].astype(str)==d.loc[d.aceptada_a,'clase_b'].astype(str)).all()
 return d.drop(columns='key')
def avg(d,ys,details):
 a=d.groupby('grupo_b',observed=True)
 sums=a[ys+['u_b','suma_a']].sum();positive=a[ys].agg(lambda v:sum(v>0));n=a.size()
 rows=[]
 for col in ys:
  base='suma_a'if col.startswith('P_')else 'u_b'
  p=sums[col].astype(float)/sums[base]*1e6
  rows.append(dict(**details,medida=col,n=len(n),nucleos=n.sum(),positivos=positive[col].sum(),suma=sums[col].sum(),
    personas_uno=(positive[col]>0).sum(),pct_pooled=positive[col].sum()*100/n.sum(),
    cpm_pooled=sums[col].sum()*1e6/sums[base].sum(),pct=(positive[col]/n).mean()*100,cpm=p.mean()))
 return rows
def residual(y,group,tech):
 # Efectos fijos de persona por subtipo y tendencias cúbicas comunes.
 a=pd.DataFrame(np.column_stack([y,tech])).astype(float)
 x=(a-a.groupby(group).transform('mean')).to_numpy()
 t=x[:,y.shape[1]:];r=x[:,:y.shape[1]]
 return r-t@np.linalg.lstsq(t,r,rcond=None)[0]
def within(d,controls):
 markers=[PR,AL,'SSTR2','SST','LAMP5','VIP','GAD1','SNAP25']
 peaks=['P_'+k for k in markers]
 r=d[markers+peaks].gt(0).to_numpy(float)
 x=np.log1p(d[['u_b','g','frag','distintos_a']].to_numpy(float))
 x=(x-x.mean(axis=0))/x.std(axis=0)
 adj=np.column_stack([x,x*x,x**3,x[:,0]*x[:,-1]])
 lab=pd.factorize(pd.MultiIndex.from_frame(d[['grupo_b','sub_b']]))[0]
 y=residual(r,lab,adj)if controls else r-r.mean(axis=0)
 indiv=d.grupo_b.astype(int).to_numpy()
 uniq=np.unique(indiv)
 rows=[]
 for a,b in [(g,'P_'+g)for g in markers]+[(PR,'P_'+AL),(AL,'P_'+PR),(PR,AL),(PR,'P_SSTR2'),('SSTR2','P_'+PR)]:
  i=markers.index(a);j=(markers+peaks).index(b)
  u=y[:,i];v=y[:,j];w=v@v
  beta=(u@v)/w if w>0 else np.nan
  cov=np.bincount(indiv,weights=v*(u-v*beta))[uniq]
  se=np.sqrt(cov@cov*len(cov)/(len(cov)-1))/w if w>0 else np.nan
  width=stats.t.ppf(.975,len(cov)-1)*se
  p=2*stats.t.sf(abs(beta)/se,len(cov)-1)if se>0 else 1.
  n=int(r[:,i].sum());both=int(r[:,i]@r[:,j])
  rows.append(dict(arn=a,explicativa=b,ajustado=controls,n=len(cov),n_total=len(d),n_arn=n,n_x=int(r[:,j].sum()),ambos=both,
   delta_pp=100*beta,li_pp=100*(beta-width),ls_pp=100*(beta+width),p=p))
 return rows
def run(folder,out):
 atlas(folder,out)
 q=join(folder)
 loc=pd.read_csv(out/'r7_sstr_atac_coordenadas.tsv',sep='\t')
 peaks=loc.sort_values(['gen','contiene','abs_centro'],ascending=[True,False,True]).drop_duplicates('gen').set_index('gen').pico.to_dict()
 genes=[PR,AL,'SSTR2','SST','LAMP5','VIP','GAD1','SNAP25','PVALB','GAD2','LHX6']
 for g in genes:q['P_'+g]=q[peaks[g]]
 cols=genes+['P_'+g for g in genes]
 stats0=[];rows=[];gg=[];checks=[]
 for m in ['validos','todos','umbral']:
  d=q if m=='todos'else q[q.aceptada_a&~q.falla_b]
  if m=='umbral':d=d[d.u_b>=4000]
  checks.append(dict(inclusion=m,filas=len(d),personas=d.grupo_b.nunique(),SSTR4=int(d[PR].sum()),cambio=(d.clase_a.astype(str)!=d.clase_b.astype(str)).sum()))
  neuron=d[d.clase_b.isin(NEUR)]
  A=neuron[neuron.clase_b.isin(TRI)];B=neuron[~neuron.clase_b.isin(TRI)]
  for tag,z in [('tres',A),('resto',B),('neuronas',neuron),*list(d.groupby('clase_b',observed=True))]:
   stats0+=avg(z,cols,dict(inclusion=m,clase=tag))
   if m!='umbral'and tag in ['tres','neuronas','L2/3 IT','resto']:
    for control in [False,True]:
     rows+=[dict(**a,inclusion=m,clase=tag)for a in within(z,control)]
  for g in [PR,AL,'SSTR2','P_SSTR4','P_'+AL,'P_SSTR2']:
   den='suma_a'if g.startswith('P_')else 'u_b'
   for ref in [den,('P_'if g.startswith('P_')else '')+AL]:
    if ref==g:continue
    a,b=[x.groupby('grupo_b')[[g,ref]].sum().astype(float)for x in (A,B)]
    ids=a.index.intersection(b.index)
    a=a.loc[ids];b=b.loc[ids]
    v=a[g]/a[ref].replace(0,np.nan)-b[g]/b[ref].replace(0,np.nan)
    gg.append(dict(inclusion=m,analito=g,denominador=ref,razon=(a[g].sum()/a[ref].sum())/(b[g].sum()/b[ref].sum()),**pair(v,1e6 if ref==den else 1.)))
 for what,t in [('acceso',stats0),('acceso_pares',gg),('acceso_qc',checks),('acceso_dentro',rows)]:
  z=pd.DataFrame(t)
  if what=='acceso_dentro':
   z['holm_panel']=z.groupby(['inclusion','clase','ajustado']).p.transform(holm)
  store(z,what,out)
if __name__=='__main__':
 from origenes import C,R
 run(C/'r7_auditoria',R)
