from sea_long import *
X3=[k[0] for k in FOCI[:3]]
def fit_z(o,tag,u,a,b,c,key,add):
 g=tested(u,a,b,c)
 n=len(u[[a,b]+c].dropna())
 if g is None:g={'n':n,'p':1.,'r':np.nan}
 o.append(dict(senal=tag,modelo=key,var_x=a,var_y=b,**add,**g))
@lru_cache(maxsize=32)
def region0(stem,area):
 d,m=row_e(stem,area)
 x=inp_l(d,m)[0]
 return x
def focal(stem,area,tag,sgn):
 region=REGION0[area]
 base=region0(stem,area);r=[];a=[];meta=[]
 regs=[g for g in NREG if g!=area]
 for alt in regs:
  other=region0(stem,alt)
  features=[tag,'AT8','long5','prof','ln','placas','balance','gex_cel']
  u=base.join(other[features].add_suffix('_2'),how='inner')
  u['marker']=u[tag];u['alt']=u[tag+'_2']
  for name in ['marker','AT8','placas','prof','long5','ln','balance','gex_cel']:
   x2='alt' if name=='marker' else name+'_2'
   u['dif_'+name]=u[name]-u[x2]
   u['prom_'+name]=(u[name]+u[x2])/2
  conditions=[('par','dif_AT8','dif_marker',['dif_placas','dif_prof']),
     ('par_calidad','dif_AT8','dif_marker',['dif_placas','dif_prof','dif_balance','dif_gex_cel','dif_ln','dif_long5']),
     ('entre','prom_AT8','prom_marker',['prom_placas','prom_prof','edad','mujer']),
     ('propia','AT8','marker',AGEQ),
     ('u_otra','AT8','marker',AGEQ+['AT8_2','placas_2','prof_2','alt']),
     ('u_otra_tau','AT8','marker',AGEQ+['AT8_2']),
     ('tau_otra','AT8_2','marker',AGEQ+['AT8']),
     ('otra','AT8_2','alt',['edad','mujer','placas_2','prof_2']),
     ('otra_aqui','AT8','alt',['edad','mujer','placas','prof_2']),
     ('aqui_otra','AT8_2','marker',['edad','mujer','placas_2','prof'])]
  for name,x,y,c in conditions:
   fit_z(r,tag,u,x,y,c,name,dict(clase=stem,region=area,comparador=alt,mismo_metodo=NREG[area]==NREG[alt],elegida=int(alt==region),signo=sgn))
 for alt in (X3 if stem in X3 else NGLU):
  if alt==stem:continue
  t=region0(alt,area)
  for ex in [False,True]:
   u=base.join(t[[tag,'prof','long5','ln']].add_suffix('_2'),how='inner')
   u['y']=u[tag]-u[tag+'_2']
   u['p_d']=u.prof-u.prof_2;u['l_d']=u.long5-u.long5_2
   fit_z(a,tag,u,'AT8','y',['placas','edad','mujer','p_d']+(['l_d','ln','ln_2'] if ex else []),'amplio' if ex else 'otra',dict(clase=stem,region=area,comparador=alt,signo=sgn))
 others=[region0(g,area)[[tag,'prof','long5','ln']] for g in (X3 if stem in X3 else NGLU) if g!=stem]
 ref=pd.concat(others).groupby(level=0).mean().loc[pd.concat(others).groupby(level=0).size()==len(others)]
 v=base.join(ref.add_suffix('_2'),how='inner')
 v['p_d']=v.prof-v.prof_2;v['l_d']=v.long5-v.long5_2
 v['y']=v[tag]-v[tag+'_2']
 for name,c in [('otras',['placas','edad','mujer','p_d']),('amplio',['placas','edad','mujer','p_d','l_d','ln','ln_2'])]:
  fit_z(a,tag,v,'AT8','y',c,name,dict(clase=stem,region=area,comparador='conjunto',signo=sgn))
 # Check stability across the entire range of AT8 and the subset without atypical observations.
 u=base.dropna(subset=['AT8',tag]+AGEQ).copy()
 for name,z in [('todas',u),('sin_extremos',u[u.AT8.between(*u.AT8.quantile([.05,.95]))]),('Braak_alto',u[u.braak>=5]),('lesion_alta',u[u.adnc>=2]),('act',u[u.act.eq(1)]),('anatomia',u.dropna(subset=['rel_itg']))]:
  for key,c in [('base',AGEQ),('qc',AGEQ+['ln','long5','balance','gex_cel'])]:
   fit_z(meta,tag,z,'AT8',tag,c,key,dict(clase=stem,region=area,grupo=name,signo=sgn))
 return r,a,meta
def run():
 gr=[[],[],[]]
 for focus in FOCI:
  for a,b in zip(gr,focal(*focus)):a.extend(b)
 p,c,v=map(pd.DataFrame,gr)
 for frame,code in [(p,'contraste'),(c,'clase'),(v,'muestra')]:
  frame['holm']=holm(frame.p)
  frame['q']=bh(frame.p)
  save(frame,'foco_'+code)
 for q in [p[(p.elegida==1)&(p.modelo.isin(['par','par_calidad','entre','u_otra']))],c[(c.comparador=='conjunto')&(c.modelo=='otras')],v[v.grupo.isin(['sin_extremos','lesion_alta'])&(v.modelo=='base')]]:
  z=q.copy()
  z['holm4']=z.groupby('modelo').p.transform(lambda x:holm(x)) if 'grupo' not in z else z.groupby('grupo').p.transform(lambda x:holm(x))
  print(report(z,'senal '+('grupo' if 'grupo' in z else 'modelo')+' n r p holm4 r_rangos mejora',4))
if __name__=='__main__':run()
