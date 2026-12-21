from r6_geo import *
def verify(u):
 df=srctab('genetics','external_5cohort_dormancy_replication.csv')
 data=df[(df.region!='SFG')&df.depth_regime.isin(['All_QC_DepthAdj','All_QC_Sst_DepthAdj','All_QC_Donor','All_QC_Sst_CP10K'])]
 rows=[]
 for kind in ['F_qc','F_neuronas','R_SST','R_NTRK2','R_GAD1','R_GRIA1','R_GRIA2','R_LHX6']:
  a={'F_qc':'Sst_frac_all_QC','F_neuronas':'Sst_frac_neurons'}
  b={'R_SST':'total_SST','R_NTRK2':'spliced_NTRK2_TrkB','R_GAD1':'spliced_GAD1_identity','R_GRIA1':'spliced_GRIA1_AMPA','R_GRIA2':'spliced_GRIA2_AMPA','R_LHX6':'spliced_LHX6_identity'}
  for serie in SERIES:
   name=a[kind] if kind in a else (b[kind] if serie==A46 else 'within_Sst_'+kind[2:])
   ref=data[(data.cohort==serie)&(data.feature==name)].iloc[0]
   key=('R_sp_'+kind[2:]) if serie==A46 and kind not in [*a,'R_SST'] else kind
   d=u[(u.serie==serie)&(u.medida==key)&(u.modelo=='referencia')].iloc[0]
   assert ref.n_donors==d.n and abs(d.r-ref.partial_spearman_r_depth_adj)<.000051 and abs(d.rho-ref.spearman_r_vs_braak)<.000051,(serie,key,d.r,ref.partial_spearman_r_depth_adj)
   orig=d.p_bruta if kind in a and serie!=A46 else d.p_inicial
   assert abs(orig-ref.p_partial_braak)<1e-6,(serie,key,orig,ref.p_partial_braak)
   rows.append([kind,serie,d.n,d.nucleos,key,d.gl,d.rho,d.r,orig,d.p,ref.pct_change_hi_vs_lo])
 z=pd.DataFrame(rows,columns='variable serie n nucleos version gl bruto parcial p_R6 p_gl porcentaje_R6'.split())
 save(z,'r6_gse_audita')
 out=[]
 for k,s in z.groupby('variable',sort=False):
  for estim,pv,dir0 in [('R6','p_R6','bruto' if k.startswith('F') else 'parcial'),('gl','p_gl','parcial')]:
   w=np.sqrt(s.n)
   a=(-np.sign(s[dir0])*ndtri(s[pv]/2))@w/np.linalg.norm(w)
   out.append([k,estim,s.n.sum(),s.nucleos.sum(),a,2*ndtr(-abs(a))])
 a=pd.DataFrame(out,columns='medida version n nucleos z p'.split())
 save(a,'r6_gse_verifica')
 print(report(a,n=9),flush=True)
def randomcheck(tests,num=99999):
 # Permutación de residuos de rangos del marcador en personas dentro de una serie.
 # La nula supone intercambiabilidad. El recálculo del denominador evita tratar los regresores como fijos fuera del subespacio.
 keep=['R_'+i for i in PRIMARY]+['B_'+i for i in PRIMARY]+['D_SST','D_VGF','D_soloV','D_exc','P_SST','P_VGF','P_soloV','P_exc','F_qc','F_neuronas']
 rng=np.random.default_rng(99203141)
 use=[]
 for mode in ['referencia','segura','BA9','sin_ajuste']:
  count=num if mode=='referencia' else min(num,19999)
  z=np.zeros((count+1,len(keep)));den=np.zeros(len(keep));ok=np.zeros(len(keep),int)
  scores=[]
  for k in SERIES:
   for u,w,R,cols,r in tests[k,mode]:
    sel=[i for i,a in enumerate(cols) if a in keep and np.linalg.norm(w[:,i])>.9]
    if not sel:continue
    ix=[keep.index(cols[i]) for i in sel]
    n=len(u)
    score=np.empty((1+count,len(ix)));score[0]=r[sel]
    for j in range(1,len(score),512):
     i=min(len(score),j+512)
     p=np.argsort(rng.random((i-j,n)),axis=1)
     a=w[:,sel][p];dr=R@a
     b=u@dr
     score[j:i]=b/np.maximum(np.linalg.norm(dr,axis=1),1.e-10)
    wt=np.sqrt(n)
    sd=score[1:].std(0)
    assert np.min(sd)>1e-7
    z[:,ix]+=wt*(score/sd)
    den[ix]+=wt**2;ok[ix]+=1
  z/=np.sqrt(den)
  for i,key in enumerate(keep):
   base=keep[:6] if i<6 else keep[6:12] if i<12 else keep[12:16] if i<16 else keep[16:20] if i<20 else keep[20:22]
   b=np.abs(z[1:,[keep.index(x) for x in base]])
   use.append([mode,key,ok[i],int(round(den[i])),count,z[0,i],(1+np.sum(abs(z[1:,i])>=abs(z[0,i])-1e-10))/(1+count),(1+np.sum(b.max(1)>=abs(z[0,i])-1e-10))/(1+count)])
 return pd.DataFrame(use,columns='modelo medida k n iter z p_mc p_max'.split())
def main():
 rows=[];tests={};sample=[]
 for n in SERIES:
  t=link(n)
  print(n,len(t),t.qc.sum(),t.i.nunique(),flush=True)
  sample.append([n,len(t),t.qc.sum(),t.i.nunique(),t[t.qc].i.nunique(),(t.qc&t.cl.eq(0)).sum(),(t.qc&t.cl.eq(0)&t.sel).sum()])
  for mode in GROUPS:
   if ((mode in ['capa','BA9','autores'] and n!=A46) or (mode=='SFG' and n!='GSE147528')):
    b=a.copy();b['modelo']=mode
    tests[n,mode]=tests[n,'referencia']
   else:
    b,tests[n,mode]=bounds(t,n=n,mode=mode)
    if mode=='referencia':a=b.copy()
   rows.append(b)
 del t
 sample=pd.DataFrame(sample,columns='serie nucleos qc n n_qc sst_qc sst_segura'.split())
 save(sample,'r6_gse_n')
 u=pd.concat(rows,ignore_index=True);save(u,'r6_gse_series');verify(u)
 m=combine(u)
 save(m,'r6_gse_meta')
 print(report(m[(m.modelo=='referencia')&m.medida.isin(['B_SST','B_NTRK2','R_SST','R_NTRK2','R_SLC32A1','P_SST','P_VGF','P_soloV','P_exc'])],'medida n inferior r_neg r_min r_max z p p_peor cuatro seis q_familia',8),flush=True)
 q=randomcheck(tests)
 save(q,'r6_gse_perm')
 print(report(q[q.modelo=='referencia'],n=6))
if __name__=='__main__':main()
