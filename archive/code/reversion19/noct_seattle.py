from noct_panel import *
from base import holm,bh
GL=['Astrocyte','Immune','Oligodendrocyte']
MA=['E4','I4']
def loadall():
 obs={};coverage=[]
 for cl in STEMS:
  v,m=loadnoct(cl)
  for ar,tech,q,t in grouped(v,m):
   obs[cl,ar,tech]=q,t
   g=t[[n for n in NAMES if n in t]]
   z=g.div(q.suma_X/1.e6,axis=0)
   coverage.append(pd.DataFrame(dict(clase=cl,region=ar,tecnica=tech,gen=g.columns,n=len(q),ceros=(g==0).sum().values,menos5=(g<5).sum().values,
    mediana=g.median().values,mediana_CPM=z.median().values,media_CPM=z.mean().values)))
 save(pd.concat(coverage,ignore_index=True),'noct_sea_cubre')
 return obs
def prepare_all(obs,eps=.5,threshold=50):
 panels0={}
 mt=[g for g in panels()[1] if not g.startswith('MT-')]
 for key,(q,t) in obs.items():
  g=q[q.n>=threshold].copy()
  if len(g)<12:continue
  z=np.log2(t.loc[g.index]+eps).sub(np.log2(g.suma_X/1.e6),axis=0)
  a,_=makepanel(z,mt);assert np.isfinite(a.values).all()
  panels0[key]=g,a
 x=compose(panels0)
 for cl in MA:
  for a,b,tech in [('MTG','DFC',V3),('ITG','STG',HT),('MTG','DFC',MULTI),('ITG','V1C',HT)]:
   u=[]
   for sub in PAIRS[cl]:
    if (sub,a,tech) not in panels0 or (sub,b,tech) not in panels0:continue
    q,y=diffpair(panels0[sub,a,tech],panels0[sub,b,tech])
    pa=panels0[sub,a,tech][0];pb=panels0[sub,b,tech][0]
    q=q.assign(at_ini=pa.AT8,at_ref=pb.AT8,prof_ref=pb.prof,placa_ref=pb.placas,neun_ini=pa.NeuN,neun_ref=pb.NeuN)
    u.append((q,y))
   if len(u)<3:continue
   v,y=aggregate(u,3)
   assert np.allclose(v.at_ini-v.at_ref,v.AT8,equal_nan=True)
   x[cl+'_iguales',a+'-'+b,tech]=v,y
 for cl in GL:
  for a,b,tech in [('ITG','STG',HT),('ITG','V1C',HT)]:
   if (cl,a+'-'+b,tech) not in x:continue
   q,y=x[cl,a+'-'+b,tech]
   pa=x[cl,a,tech][0];pb=x[cl,b,tech][0]
   x[cl+'_iguales',a+'-'+b,tech]=q.assign(at_ini=pa.AT8,at_ref=pb.AT8,prof_ref=pb.prof,placa_ref=pb.placas,neun_ini=pa.NeuN,neun_ref=pb.NeuN),y
 # Compare slopes within a donor in paired neural and glial readouts.
 for a,b in [('E4','Astrocyte'),('I4','Astrocyte'),('E4','Immune'),('I4','Immune'),('E4','I4')]:
  for region,tech,m in [('ITG-STG',HT,'_iguales'),('MTG',V3,''),('ITG',HT,''),('DFC',V3,'')]:
   if (a+m,region,tech) not in x or (b+m,region,tech) not in x:continue
   left=x[a+m,region,tech];right=x[b+m,region,tech]
   _,z=diffpair(left,right)
   q=left[0].loc[z.index].copy()
   q['prof_Otra']=right[0].loc[z.index,'prof']
   assert np.allclose(q.AT8,right[0].loc[z.index,'AT8'],equal_nan=True)
   x[a+'~'+b+m,region,tech]=q,z
 return x
def calc(obs):
 rows=[]
 for eps,thr in [(.5,50),(.1,50),(1.,50),(.5,100),(.5,200)]:
  main=eps==.5 and thr==50
  frame=prepare_all(obs,eps,thr)
  for (cl,ar,tech),(q,z) in frame.items():
   both=cl.endswith('_iguales')
   group=cl.replace('_iguales','')
   diff='~' in cl
   ag=group in MA+GL
   if len(q)<18 or cl=='EI8':continue
   if not main and (not (ag or diff) or (ar,tech) not in [('MTG',V3),('ITG-STG',HT),('ITG',HT)]):continue
   d=join0(q.join(z))
   if both and ar.startswith('ITG'):
    adj=['placas','prof','edad','mujer']
    if diff:adj+=['prof_Otra']
    w=[('AT8',d,'pares',adj)]
    if main and not diff:
     w+=[('AT8',d,'densidad',adj+['NeuN']),('AT8',d,'anatomia',adj+['derecho','rel_itg']),
          ('at_ini',d,'uno',adj+['placa_ref','prof_ref']),('at_ini',d,'dos',adj+['at_ref','placa_ref','prof_ref']),
          ('AT8',d,'otras',adj+COP_SEA),('AT8',d,'calidad',adj+['balance','ln']),('AT8',d,'actividad',adj+['actividad'])]
   else:
    w=tests(d,ar,ag and main and ar in ['MTG','ITG','DFC','STG'])
    if ag and main and ar in ['MTG','ITG']:
     ins=RATIO if 'ITG' in ar else ANAT
     w+=[('memoria',d[d.con_mri],'sin_ITG',[v for v in ins if v not in ('inferior','rel_itg')]),
      ('memoria',d[d.con_mri],'sin_global',BASE_SEA+['derecho','inferior']),
      ('memoria',d[d.con_mri],'tecnico',ins+['rin','pmi','prof']),('memoria',d[d.con_mri],'actividad',ins+['actividad'])]
   for target,h,how,cc in w:
    use=z.columns if how in ['principal','local','pares'] and main else FOCUS
    names=[k for k in use if k not in cc and k in z]
    out=massfit(h,names,target,cc,invert=True)
    if len(out)==0:continue
    check_formula(out)
    rows.append(out.assign(clase=cl,region=ar,tecnica=tech,rasgo=target,modelo=how,eps=eps,min_nuc=thr))
  print(eps,thr,len(rows),flush=True)
 a=pd.concat(rows,ignore_index=True)
 base=a.eps.eq(.5)&a.min_nuc.eq(50)
 x=base&a.region.eq('MTG')&a.tecnica.eq(V3)&a.rasgo.eq('memoria')&a.modelo.eq('principal')
 y=base&a.region.eq('ITG-STG')&a.tecnica.eq(HT)&a.rasgo.eq('AT8')&a.modelo.eq('pares')
 for panel,genes,cl,n in [('NOCT',DIRE,MA,8),('GSH',GLUT,MA+GL[:2],24)]:
  z=((x&a.clase.isin(cl))|(y&a.clase.isin([k+'_iguales' for k in cl])))&a.senal.isin(genes)
  adjust(a,z,panel,n)
  print(a.loc[z,['region','clase','senal','n','r','p',panel+'_p','r_rangos','p_rangos']].round(5).to_string(index=False),flush=True)
 a['q']=bh(a.p.fillna(1))
 keys=['min_nuc','eps','clase','region','tecnica','rasgo','modelo','senal']
 save(a.sort_values(keys),'noct_sea')
if __name__=='__main__':calc(loadall())
