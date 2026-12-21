from r6_inhib_geo import *
CG='SST VGF SCG2 SCG3 GAD1 GAD2 SLC32A1 NPTXR NTRK2 GRIA1 GRIA2 RBFOX3'.split()
def raw(d,k,cl,co):
 d=d[d.groupby('i',observed=True).dx.transform('size')>=10].copy()
 if len(d)==0:return [],[]
 ss=[];re=[]
 t=d.groupby('i',observed=True)
 base=t.agg(x=('dx','first'),nuc=('SST','size'),g=('g','median'),mt=('mt','median'))
 base=base.join(t[['age','sex','v2','v3','pre','vis','rin','pmi']].mean())
 base['age']=base.age.fillna(base.age.median());base['caso']=base.x>=5;base['control']=base.x<=2
 for lab in ['counts','spliced','unspliced']:
  tag='' if lab=='counts' else lab+'_'
  dep=d[tag+'n']
  v=base.copy()
  v['dep']=t[tag+'n'].median()
  v['lib']=t[tag+'n'].sum()
  xx=d[[tag+g for g in CG]].copy();xx.columns=CG
  m1=xx.groupby(d.i,observed=True).sum()
  norm=np.log1p(xx.div(dep.clip(lower=1),axis=0)*1.e4).groupby(d.i,observed=True).mean().add_prefix('R_')
  pb=np.log2((m1+.5).div(v.lib+1,axis=0)*1.e6).add_prefix('B_')
  den=(xx>0).groupby(d.i,observed=True).mean().add_prefix('P_')
  a=v.join(norm).join(den).join(pb)
  assert len(v)==len(m1)
  for g in CG:
   ss.append(dict(clase=cl,serie=co,seleccion=k,capa=lab,gen=g,n=len(v),nuc=len(d),positivos=int((xx[g]>0).sum()),personas=int(m1[g].gt(0).sum()),lecturas=int(m1[g].sum()),p_media=den['P_'+g].mean(),mediana=m1[g].median(),total_capa=v.lib.sum(),lib_nula=int((dep==0).sum()),depth=v.dep.median()))
  if len(a)<8 or not a.caso.any() or not a.control.any():continue
  filt=[g for g in list(norm)+list(den)+list(pb) if a[g].std()>1.e-10]
  for mode in ['referencia','capa','ancho','sin_ajuste']:
   r=metric(a,A46,'exp',mode,filt)
   if r is not None:re.append(r[0].assign(clase=cl,grupo=co,seleccion=k,capa=lab))
 return ss,re
def main():
 t=inputs(A46);rows=[];reg=[];cross=[]
 for k,cond in [('transferido',t.cl.eq(0)),('autores',t.ac.eq(0)),('Pvalb',t.cl.eq(1)),('L23-IT',t.cl.eq(9))]:
  z=t[t.qc & cond]
  for lab,b in [('toda',z),('R6',z[z.n.between(1500,15000)&z.unspliced_n.ge(400)])]:
   groups=[('todas',b)]+list(b.groupby('tc',observed=True))+list(b.groupby('region',observed=True)) if lab=='toda' else [('todas',b)]
   for name,x in groups:
    p,h=raw(x,lab,k,name);rows.extend(p);reg.extend(h)
    for g in CG+['n']:
     v=x[g].to_numpy();s=x['spliced_'+g].to_numpy();u=x['unspliced_'+g].to_numpy()
     cross.append(dict(clase=k,seleccion=lab,grupo=name,gen=g,n=len(x),total=v.sum(),spliced=s.sum(),unspliced=u.sum(),menor=int((v<s+u).sum()),mayor=int((v>s+u).sum()),iguales=int((v==s+u).sum()),ambas=int(((s>0)&(u>0)).sum()),fuera=int(((v>0)&(s+u==0)).sum()),solo_un=int(((s==0)&(u>0)).sum())))
 a=pd.DataFrame(rows);b=pd.concat(reg,ignore_index=True);c=pd.DataFrame(cross)
 u=b[(b.modelo=='referencia')&b.clase.eq('transferido')&b.grupo.eq('todas')&b.medida.eq('R_SST')]
 ref=srctab('genetics','external_5cohort_dormancy_replication.csv')
 for x in u.itertuples():
  name={'spliced':'mature_spliced_SST','unspliced':'nascent_intronic_SST','counts':'total_SST'}[x.capa]
  depth='All_QC_Sst_DepthAdj' if x.seleccion=='toda' else 'DepthMatched_1.5k_15k_UMI'
  o=ref[(ref.cohort==A46)&(ref.feature==name)&ref.depth_regime.eq(depth)].iloc[0]
  assert x.n==o.n_donors and abs(x.r-o.partial_spearman_r_depth_adj)<.000051 and abs(x.p_inicial-o.p_partial_braak)<.00001
 save(a,'r6_intrones');save(b,'r6_intrones_tendencia');save(c,'r6_intrones_suma')
 print(report(a[(a.clase=='transferido')&a.serie.eq('todas')&a.gen.isin(['SST','VGF','SCG2','GAD1'])&a.seleccion.eq('toda')],'capa gen n nuc positivos personas lecturas p_media mediana depth',5))
 print(report(c[c.clase.eq('transferido')&c.grupo.eq('todas')&c.gen.isin(['SST','VGF','SCG2','GAD1','n'])&c.seleccion.eq('toda')],'gen n total spliced unspliced menor mayor iguales ambas fuera solo_un',5))
 print(report(u,'seleccion capa n nucleos media_casos media_controles r p p_inicial',6))
if __name__=='__main__':main()
