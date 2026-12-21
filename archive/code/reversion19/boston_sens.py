from boston_analizar import *
def main():
 d,m=markers()
 rows=[];missing=[];cells=[];regiones=[]
 for t in (10,25,50,100):
  q,v=markers(minn=t)
  rows.append(fit(q,v,'min'+str(t)))
 for tag,cc in [('sin',[]),('sin_prof',C0[:-1]),('densidad',C0+['ncel']),('logNEU',C0+['nlog']),('RIN',C0+['rin']),('PMI',C0+['pmi']),('RIN_PMI',C0+['rin','pmi']),('edad_sexo',['edad','mujer']),('amiloide_prof',['placas','prof']),('n_LAMP5',C0+['ln']),('n_inh',C0+['rel']),('fraccion',C0+['frac']),('identidad',C0+['conf']),('lecturas',C0+['endo','reads_in']),('control',C0+['cont','mit']),('n_genes',C0+['ln_genes']),('braak_global',C0+['braak']),('total_tau',C0+['lnTau'])]:
  rows.append(fit(d,m,tag,cc=cc))
 for t in ['M_mpc1','M_rel','M_PDHrel','M_med','M_cel','M_otro','M_amplio','M_bruto']:
  rows.append(fit(d,m,'referencia',y=t))
 for x in ['crudo','tau_bio','siembra','braak','ratio','siembra0','lnTau','placas','amil0']:
  cc=C0 if x not in ['placas','amil0'] else ['edad','mujer','AT180','prof']
  rows.append(fit(d,m,'otra_medida',x=x,cc=cc))
  if x=='crudo':rows.append(fit(d,m,'crudas',x=x,cc=['edad','mujer','amil0','prof']))
  if x in ['tau_bio','siembra','braak','ratio','siembra0','lnTau','placas']:
   rows.append(fit(d,m,'mismos_donantes',x=x,cc=cc,aux=None) if x=='placas' else fit(d[d.histologia==1],m,'mismos_donantes',x=x,cc=cc))
  if x in ['tau_bio','siembra','braak','placas']:rows.append(fit(d,m,'sin_otra_lesion',x=x,cc=['edad','mujer','prof']))
 for alpha in [.05,.10]:
  u=d.dropna(subset=['AT180']+C0)
  rows.append(fit(u[u.AT180.between(*u.AT180.quantile([alpha,1-alpha]))],m,'sin_colas_'+str(alpha)))
 for flag in ['histologia','completa']:
  d['completa']=(d.AT180.notna()&d.placas.notna()).astype(int)
  for col in ['n','prof','ln_genes','conf','cont','mit','MPC2','M_umi','edad','mujer','pmi','rin','siembra','tau_bio','braak','placas','ncel']:
   u=d.dropna(subset=[col]);a=u.loc[u[flag].eq(1),col];b=u.loc[u[flag].eq(0),col]
   missing.append(dict(control=flag,rasgo=col,disp=len(a),faltan=len(b),media_disp=a.mean(),media_falta=b.mean() if len(b)>=3 else np.nan,dif_std=(a.mean()-b.mean())/u[col].std() if len(b)>=3 else np.nan))
 save(rows,'boston_sensibilidad');save(missing,'boston_faltantes')
 cells=[]
 for cl in sorted(set(parts()[0].index.get_level_values(2))):
  for reg in ['ITG','PFC','V1','V2','EC']:
   z,y=markers(cl,reg)
   if not len(z):continue
   for x in (['AT180','tau_bio','siembra','placas','braak'] if reg=='ITG' else ['tau_bio','siembra','placas','braak']):
    cc=C0 if x!='placas' else ['edad','mujer','tau_bio','prof']
    cells.append(fit(z,y,'regional',x=x,cc=cc,aux=dict(clase=cl,region=reg)))
   if reg=='ITG':continue
   ix=z.index.intersection(d.index)
   # Difference of region-specific log signals within donor. The lesion scales are comparable for ELISA, not AT180.
   w=d.loc[ix].copy()
   cols=['prof','placas','tau_bio','siembra','lnTau','MPC2']
   w[cols]=w[cols]-z.loc[ix,cols]
   mmin=pd.DataFrame({'MPC2':np.minimum(m.loc[ix,'MPC2'],y.loc[ix,'MPC2'])})
   if cl=='LAMP5':
    for avg in [False,True]:
     if avg:
      w[cols]=(d.loc[ix,cols]+z.loc[ix,cols])/2.
     for x in ['AT180','tau_bio','siembra','placas']:
      cc=C0 if x!='placas' else ['edad','mujer','tau_bio','prof']
      regiones.append(fit(w,mmin,'media' if avg else 'diferencia',x=x,cc=cc,aux=dict(par='ITG_'+reg)))
 save(regiones,'boston_region')
 u=pd.DataFrame(cells)
 u['holm']=holm(u.p.where(u.estado=='evaluable',1.).fillna(1))
 save(u,'boston_mapa')
 print(report(pd.DataFrame(rows),'modelo exposicion senal n r r_rangos p',4))
 print(report(u.query('region=="ITG" and exposicion=="AT180"'),'clase estado n mediana r r_rangos p holm',4))
if __name__=='__main__':main()
