from r6_base import *
from itertools import product
def gemma():
 x=srctab('vcell','cellgemma_wakeup_screen.csv');y=srctab('vcell','cellgemma_wakeup_screen_raw.parquet')
 assert len(x)==len(y)==216 and x.donor_id.nunique()==8 and x.cell_id.nunique()==9
 assert (x.groupby('cell_id').pert_id.nunique()==24).all() and not x.duplicated(['cell_id','pert_id']).any()
 assert np.array_equal(x.lfc_SST,y.lfc_SST)
 # Verificación del contraste por salida del modelo. Las etiquetas de decoy se usan solo como referencia interna.
 null=x[x.group=='Negative_Decoy'].groupby('cell_context').pure_residual_shift.agg(list)
 obs=x.pure_residual_shift
 p=np.array([(1+np.sum(np.array(null[c])>=v))/(len(null[c])+1) for c,v in zip(x.cell_context,obs)])
 assert abs(p-x.residual_emp_pval).max()<1.e-10 and abs(bh(p)-x.residual_emp_fdr).max()<1.e-10
 rows=[];g=[];sens=[]
 for name,w in x.groupby('cell_context'):
  drug=w[w['mode']=='drug'].copy()
  ref=drug[drug.group=='Negative_Decoy']
  scores=ref.groupby('cell_id').pure_residual_shift.mean()
  assert len(ref)==12 and ref.pert_id.nunique()==4
  rows.append(dict(contexto=name,n=len(w),nuc=w.cell_id.nunique(),personas=w.donor_id.nunique(),predictores=w.pert_id.nunique(),farmacos=len(drug),controles=len(ref),ncontroles=ref.pert_id.nunique(),p_limite=1/(1+len(ref)),min_fdr=w.residual_emp_fdr.min(),min_fdr_farmaco=drug[drug.group=='R5_Candidate'].residual_emp_fdr.min()))
  for gene in x.filter(regex='^lfc_').columns:
   z=drug.groupby('cell_id')[gene]
   g.append(dict(contexto=name,gen=gene[4:],farmacos=len(drug),distintos=drug[gene].nunique(),minimo=drug[gene].min(),maximo=drug[gene].max(),varia=int(z.nunique().gt(1).sum()),nuc=z.ngroups,amplitud_max=(z.max()-z.min()).max(),top15_sube=drug.top15_up.str.split().apply(lambda a:gene[4:] in a).sum(),top15_baja=drug.top15_down.str.split().apply(lambda a:gene[4:] in a).sum()))
  q=drug.pivot(index='pert_id',columns='cell_id',values='pure_residual_shift')
  m=q.mean(axis=1)
  for k,t in drug.groupby('pert_id'):
   diff=q.loc[k]-scores
   other=q.drop(index=k)
   r=q.loc[k]
   l=(q.sum(axis=1).to_numpy()[:,None]-q.to_numpy())/2
   ranks=stats.rankdata(-l,axis=0,method='min')[q.index.get_loc(k)]
   sens.append(dict(contexto=name,nombre=k,tipo=t.group.iat[0],n=len(t),puntuacion=m.loc[k],resta=diff.mean(),superan=int((diff>0).sum()),minimo=diff.min(),maximo=diff.max(),rango=1+int((m>m.loc[k]).sum()),r_min=ranks.min(),r_max=ranks.max(),pmin=t.residual_emp_pval.min(),qmin=t.residual_emp_fdr.min(),lfc_SST=t.lfc_SST.mean(),lfc_VGF=t.lfc_VGF.mean(),lfc_NPAS4=t.lfc_NPAS4.mean()))
 save(rows,'r6_gemma');save(g,'r6_gemma_marcadores');save(sens,'r6_gemma_sensibilidad')
 print(report(pd.DataFrame(rows)))
def spatial():
 tab0=srctab('circuit','spatial_plaque_tangle_proximity.parquet')
 a=tab0.query("record_type=='STARMAP_SUMMARY'")
 assert np.allclose(bh(a.p_paired_t),a.q_bh)
 z=tab0.query("record_type=='MERFISH_LAYER_SUMMARY'")
 assert np.allclose(bh(z.sst_p_tau),z.sst_q_bh)
 save(z[['layer','n_donors','sst_frac_mean','sst_rho_tau','sst_p_tau','sst_q_bh']],'r6_capas')
 p=OLD/'espacial';t=pd.read_parquet(p/'distancias.parquet')
 k=pd.read_parquet(p/'celdas.parquet',columns=['sample','individual','cell_num','cell_class','SST','GAD1','GAD2','FOS','SLC17A7','PVALB','VIP'])
 w=t.merge(k,on=['sample','cell_num'],validate='1:1')
 w['is_inhib']=((w.cell_class=='Inhibitory Neurons')|w.gad).astype(float)
 w['is_excit']=(w.cell_class=='Excitatory Neurons').astype(float)
 w['is_astro']=(w.cell_class=='Astrocytes').astype(float)
 w['is_micro']=(w.cell_class=='Microglia').astype(float)
 w['GAD1_pos']=(w.GAD1>0).astype(float)
 w['SST_pos']=(w.SST>0).astype(float)
 w['asignada']=w.cell_class.ne('NA').astype(float)
 w['GAD12_pos']=w.gad.astype(float)
 w['inhi_tipo']=w.cell_class.eq('Inhibitory Neurons').astype(float)
 assert np.array_equal(w.gad,w.GAD1+w.GAD2>0)
 assert w.groupby('individual')['sample'].nunique().max()==1
 print('espacial',len(w),w.grey.sum(),w.groupby('sample').individual.nunique().max(),w[w.grey].asignada.mean())
 ans=[]
 for (les,um),m in a.groupby(['pathology','threshold_um']):
  for case in ['r6','sin_corte','sin_filtro_gris','completas','anotadas']:
   d=w if case in ['sin_filtro_gris','completas'] else w[w.grey]
   if case not in ['r6','sin_filtro_gris']:d=d[d['sample']!='AD012']
   if case=='anotadas':d=d[d.asignada==1]
   if um==100:d=d[d.is_inhib==1]
   d=d[d[les].notna()].copy();d['a']=d[les]<=um
   for v in m.metric.tolist()+(['GAD1_pos','GAD12_pos','inhi_tipo','SST_pos','asignada'] if um==75 else []):
    means=d.groupby(['individual','a'])[v].mean().unstack().dropna()
    if min(means.shape)<2:continue
    u=means[True];l=means[False];dif=(u-l).values;n=len(dif)
    if n<3:continue
    delta=dif.mean();err=dif.std(ddof=1)/np.sqrt(n)*stats.t.ppf(.975,n-1)
    ptr=stats.ttest_rel(u,l).pvalue if np.std(dif)>0 else 1.
    sig=np.array(list(product([-1.,1.],repeat=n)))
    p0=np.mean(abs(sig@dif)>=abs(dif.sum())-1.e-10)
    if case=='r6' and v in set(m.metric):
     z=m[m.metric==v].iloc[0]
     assert int(z.n_donors)==n and np.allclose([delta,ptr],[z.delta_near_minus_far,z.p_paired_t],rtol=1.e-4,atol=1.e-7),(les,um,v,n,delta,ptr,z.delta_near_minus_far,z.p_paired_t)
    ans.append(dict(pregunta=les,umbral=um,escenario=case,senal=v,n=n,cerca=u.mean(),lejos=l.mean(),cambio=delta,li=delta-err,ls=delta+err,p=ptr,signos=p0,q_R6=m[m.metric==v].q_bh.iat[0] if case=='r6' and v in set(m.metric) else np.nan))
 s=pd.DataFrame(ans);save(s,'r6_espacio')
 print(report(s[(s.escenario=='r6')&(s.umbral==75)&s.senal.isin(['is_inhib','is_excit','SLC17A7','GAD1_pos'])],n=5))
def original():
 t=srctab('circuit','reversibility_phase_diagram.parquet')
 s=t[t.record_type=='SEED_RUN']
 assert len(s)==496
 out=[]
 for (f,k),x in s.groupby(['f_dead','regime']):
  y=t[(t.record_type=='PHASE_SUMMARY')&(t.f_dead==f)&(t.regime==k)].iloc[0]
  assert x.seed.nunique()==len(x)==16
  for cut in [8.,9.,10.,11.,12.]:
   h=(x.uncued_e0_hz>=cut)&(x.uncued_e0_hz>np.maximum(x.other_max_hz*1.35,x.mean_firing_hz+4.))
   a=(x.lure_max_hz>=cut)|(x.lure_bg_hz>=12.)
   lo,hi=stats.binomtest(a.sum(),len(x)).proportion_ci()
   dp=stats.norm.ppf((h.sum()+.5)/17)-stats.norm.ppf((a.sum()+.5)/17)
   if cut==10:
    assert np.array_equal(h,x.hit) and np.array_equal(a,x.false_alarm) and np.allclose(dp,y.d_prime)
   out.append(dict(perdida=f,regimen=k,umbral=cut,n=len(x),aciertos=int(h.sum()),alarmas=int(a.sum()),tasa=a.mean(),li=lo,ls=hi,d=dp,cumple=int(dp>=2 and a.mean()<=.15)))
 save(out,'r6_sim_decision')
if __name__=='__main__':gemma();original();spatial()
