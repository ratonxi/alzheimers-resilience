from r7_syp_itg import *
DRIVERS='CREB1 NPAS4 BDNF FOS EGR1 FOSB EGR2 NR4A1 ARC JUNB DDIT3 ACTB GAPDH MALAT1 RBFOX3'.split()
TARGETS='VGF SCG2 SCG3 RPH3A SYP SST SYT1 SLC32A1 GAD2 PCSK2 CPE CCK'.split()
def remove(x,ix):
 # Centrado en grupos exactos con pesos por núcleo.
 n=np.bincount(ix);m=np.zeros((len(n),x.shape[1]),float)
 np.add.at(m,ix,x)
 return x-(m/n[:,None])[ix]
def centered(z):
 y=z.astype(float)-z.mean(axis=0)
 return np.divide(y,y.std(axis=0),out=np.zeros_like(y),where=y.std(axis=0)>1.e-10)
def corr0(A,B):
 # Rangos medios en los empates, como en la fórmula de Spearman.
 z=np.linalg.norm(A,axis=0)*np.linalg.norm(B,axis=0)
 return np.divide((A*B).sum(axis=0),z,out=np.full_like(z,np.nan),where=z>1.e-7)
def regressors(x,c,ix):
 w=remove(x,ix)
 q=remove(c,ix)
 return w-q@np.linalg.lstsq(q,w,rcond=1.e-10)[0]
def within(t,profiles=None):
 mats=[]
 genes=DRIVERS+TARGETS
 mask=t.region.isin(['MTG','DFC','ITG','STG'])&t.u.ge(6000)
 if profiles is not None:mask&=~t.falla
 y=t[mask].copy()
 for did,g in y.groupby('grupo'):
  if len(g)<25:continue
  assert g.alta.nunique()==1
  data=g[genes].to_numpy(dtype=float);lib=g.u.to_numpy()
  ix=pd.factorize(pd.MultiIndex.from_frame(g[['region','tipo','sub']]))[0]
  K=len(np.unique(ix))
  x=np.log1p(data*1.e4/lib[:,None]);x2=np.log1p(x*1.e4/lib[:,None])
  h=np.log(g[['u','g']].to_numpy(float));h=centered(h)
  u=np.c_[h,h*h,h[:,0]*h[:,1],centered(g[['mito','doblete']].to_numpy(float))]
  v=stats.rankdata(x,axis=0);raw=stats.rankdata(data,axis=0)
  vars0=dict(doble=stats.rankdata(x2,axis=0),unica=v,cruda=raw,presencia=(data>0).astype(float),
   estratos=remove(v,ix),ajustada=regressors(v,u,ix),presencia_ajustada=regressors((data>0).astype(float),u,ix),cruda_ajustada=regressors(raw,u,ix))
  if profiles is not None:
   m=profiles.loc[g.index,['corto','menor','largo','muy_largo','mito','ribo','lnc']].to_numpy(float)
   cores=centered(np.log((m+1.)/lib[:,None]))
   vars0={'sin_fallos':vars0['ajustada'],'composicion':regressors(v,np.c_[u,cores],ix)}
  ii=np.repeat(np.arange(len(DRIVERS)),len(TARGETS));jj=np.tile(np.arange(len(DRIVERS),len(genes)),len(DRIVERS))
  npos=(data>0).sum(axis=0)
  for name,z in vars0.items():
   hz=z-z.mean(axis=0)
   cor=corr0(hz[:,ii],hz[:,jj])
   ok=np.isfinite(cor)&(npos[ii]>0)&(npos[jj]>0)
   info=dict(persona=did,alta=bool(g.alta.iloc[0]),n=len(g),k=K,escala=name,det_driver=npos[ii],det_objetivo=npos[jj],driver=np.array(genes)[ii],objetivo=np.array(genes)[jj],r=cor)
   mats.append(pd.DataFrame(info)[ok])
 return pd.concat(mats,ignore_index=True)
def summary(df):
 rows=[];dif=[];cmp=[]
 for cutoff in [1,3]:
  q=df[df.det_driver.ge(cutoff)&df.det_objetivo.ge(cutoff)]
  for (name,g),t in q.groupby(['escala','driver']):
   info=dict(escala=name,driver=g,min_deteccion=cutoff)
   z=t.pivot(index=['persona','alta'],columns='objetivo',values='r')
   for k,r in z.items():
    x=r.dropna().to_numpy()
    if len(x)<4:continue
    rows.append(dict(**info,objetivo=k,n=len(x),media=x.mean(),mediana=np.median(x),sd=x.std(),p=stats.ttest_1samp(x,0.).pvalue))
   if 'VGF'not in z:continue
   for ref in ['SCG2','SCG3','SYP','RPH3A','SYT1','CCK']:
    if ref not in z:continue
    a=z[['VGF',ref]].dropna();u=a.VGF-a[ref]
    if len(u)<4:continue
    for status in ['todos','alta','baja']:
     ix=np.ones(len(u),bool)if status=='todos'else u.index.get_level_values('alta')==(status=='alta')
     r=u[ix].to_numpy()
     if len(r)<4:continue
     err=stats.sem(r)*stats.t.ppf(.975,len(r)-1)
     dif.append(dict(**info,ref=ref,estrato=status,n=len(r),mayor=int((r>0).sum()),r_vgf=a.VGF[ix].mean(),r_ref=a[ref][ix].mean(),delta=r.mean(),mediana=np.median(r),li=r.mean()-err,ls=r.mean()+err,p=wilc(r)))
    high=u[u.index.get_level_values('alta')];low=u[~u.index.get_level_values('alta')]
    if min(len(high),len(low))>=4:cmp.append(dict(**info,ref=ref,n_alta=len(high),n_baja=len(low),alta=high.mean(),baja=low.mean(),delta=high.mean()-low.mean(),p=stats.ttest_ind(high,low,equal_var=False).pvalue))
 a=pd.DataFrame(rows);b=pd.DataFrame(dif);d=pd.DataFrame(cmp)
 b['original']=b.driver.isin(DRIVERS[:4])&b.ref.isin(['SCG2','SCG3'])
 b['holm_total']=b.groupby(['min_deteccion','escala','estrato']).p.transform(holm)
 i=b.original
 b.loc[i,'holm_ocho']=b[i].groupby(['min_deteccion','escala','estrato']).p.transform(holm)
 d['holm']=d.groupby(['min_deteccion','escala']).p.transform(holm)
 return a,b,d
def reproduce(a,b,orig):
 v=pd.read_parquet(orig);q=v[v.analysis_section.str.startswith('1B2_Synthesis_Activity_Coupling')].copy()
 x=a[(a.escala=='doble')&(a.min_deteccion==1)].copy()
 x['metric_or_gene']=x.driver+'->'+x.objetivo;x['efecto']=x.media
 z=b[(b.escala=='doble')&(b.min_deteccion==1)&(b.estrato=='todos')].copy()
 z['metric_or_gene']='delta_r_'+z.driver+'_VGF_vs_'+z.ref;z['efecto']=z.delta
 f=q.merge(pd.concat([x,z]),on='metric_or_gene',validate='1:1')
 assert len(f)==28 and (f.n==f.n_donors).all()
 print('Efectos comparados',len(f),'error máximo',np.abs(f.efecto-f.effect_size).max(),'p',np.abs(f.p-f.p_value).max(),flush=True)
 assert np.abs(f.efecto-f.effect_size).max()<.0000051 and np.abs(f.p-f.p_value).max()<1.e-8
 return f[['metric_or_gene','n','efecto','effect_size','p','p_value']]
def main(t,out,orig,profiles=None):
 raw=within(t,profiles)
 a,b,d=summary(raw)
 p='actividad_' if profiles is None else 'actividad_adicional_'
 if profiles is None:save(reproduce(a,b,orig),p+'comprobacion',out)
 save(a,p+'correlaciones',out);save(b,p+'comparacion',out);save(d,p+'interaccion',out)
if __name__=='__main__':
 from origenes import C,R
 import sys
 folder=C/'r7_auditoria';t=load(folder)
 prof=None
 if '--perfiles'in sys.argv:
  with np.load(folder/'perfiles_anchos.npz')as f:prof=pd.DataFrame(f['x'],columns=f['keys'])
 main(t,R,C.parents[1]/'results/vcell_r7/r7_dcv_biogenesis_processing_transport.parquet',prof)
