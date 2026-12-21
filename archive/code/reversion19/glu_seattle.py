from sea_mito import *
from base import holm,bh
MARKERS='HOMER1 GRIN1 SHANK2 GRIN2A GRIN2B GRIA1 GRIA2 DLG4 DLG3 SHANK1 SYNGAP1 CAMK2A NRN1 VGF NPTX2'.split()
TARGET=['GRIN1_HOMER1','GRIN1_SHANK2']
POST=['DLG3','DLG4','SHANK1','SYNGAP1']
ACTIV=['ARC','EGR1','FOS','NPAS4']
PRE=['SYN1','SYN2','SYP','SNAP25','STXBP1','SYT1']
def transform(v,m,eps=.5):
 small=m[MARKERS+ACTIV+PRE]
 z=np.log2(small+eps).sub(np.log2(v.suma_X/1.e6),axis=0)
 y={p:z[p] for p in MARKERS}
 y['actividad']=z[ACTIV].mean(axis=1)
 y['pre']=z[PRE].mean(axis=1)
 y['posresto']=z[POST].mean(axis=1)
 for g in MARKERS[:7]:
  for h in ['HOMER1','SHANK2','GRIN2B','GRIA2','posresto','pre']:
   if g!=h:y[g+'_'+h]=y[g]-y[h]
 for h in ACTIV:y[h]=z[h]
 return pd.DataFrame(y)
def gen0():
 rows=[];obs={}
 for c in E4+I4:
  v,m=readraw(c)
  for ar,tech,q,t in grouped(v,m):
   obs[c,ar,tech]=q,t
   for name in MARKERS+ACTIV+PRE:
    y=t[name];rows.append(dict(clase=c,region=ar,tecnica=tech,gen=name,n=len(q),minimo=y.min(),mediana=y.median(),p05=y.quantile(.05),ceros=(y==0).sum(),pocas=(y<5).sum()))
 print('base',len(obs),flush=True)
 save(rows,'glu_sea_cobertura')
 return obs
def groups(obs,eps=.5,threshold=50):
 panels={}
 for (cl,ar,tech),(q,t) in obs.items():
  g=q[q.n>=threshold].copy()
  if len(g)<12:continue
  panels[cl,ar,tech]=g,transform(g,t.loc[g.index],eps)
 x=compose(panels)
 for cl in ['E4','I4']:
  order=PAIRS[cl]
  for a,b,tech in [('MTG','DFC',V3),('ITG','STG',HT),('MTG','DFC',MULTI),('ITG','V1C',HT)]:
   u=[]
   for sub in order:
    if (sub,a,tech) not in panels or (sub,b,tech) not in panels:continue
    q,y=diffpair(panels[sub,a,tech],panels[sub,b,tech])
    pa=panels[sub,a,tech][0];pb=panels[sub,b,tech][0]
    q=q.assign(at_ini=pa.AT8,at_ref=pb.AT8,prof_ref=pb.prof,placa_ref=pb.placas,neun_ini=pa.NeuN,neun_ref=pb.NeuN)
    u.append((q,y))
   if len(u)<3:continue
   v,y=aggregate(u,3)
   assert np.allclose(v.at_ini-v.at_ref,v.AT8,equal_nan=True)
   x[cl+'_iguales',a+'-'+b,tech]=v,y
 return x
def survey(obs):
 rows=[]
 for eps,threshold in [(.5,50),(.1,50),(1.,50),(.5,100),(.5,200)]:
  main=eps==.5 and threshold==50
  frame=groups(obs,eps,threshold)
  for (cl,ar,tech),(q,z) in frame.items():
   ag=cl.startswith(('E4','I4'));both=cl.endswith('_iguales')
   if cl=='EI8':continue
   if len(q)<18 or (not main and not ag):continue
   d=join0(q.join(z));w=[]
   if both and ar.startswith('ITG'):
    adj=['placas','prof','edad','mujer']
    w=[('AT8',d,'pares',adj)]
    if main:
     w.extend([('AT8',d,'densidad',adj+['NeuN']),('AT8',d,'anatomia',adj+['derecho','rel_itg']),
          ('at_ini',d,'uno',adj+['placa_ref','prof_ref']),('at_ini',d,'dos',adj+['at_ref','placa_ref','prof_ref']),('AT8',d,'actividad',adj+['actividad'])])
   elif both or ag or main:
    w=tests(d,ar,ag and main)
    if ag and main:
     w.extend([('memoria',d[d.con_mri],'actividad',(RATIO if 'ITG' in ar else ANAT)+['actividad']),
                  ('AT8',d,'actividad',(['placas','prof'] if '-' in ar else ['placas','edad','mujer','prof'])+['actividad'])])
   for target,h,how,cc in w:
    use=z.columns if how in ['principal','local','pares'] and main else TARGET+['GRIN1','HOMER1','SHANK2','HOMER1_posresto','GRIN1_posresto','GRIN1_GRIN2B']
    names=[k for k in use if k not in cc]
    out=massfit(h,names,target,cc,invert=True)
    if len(out)==0:continue
    if main and 'HOMER1' in use:
     b=out.set_index('senal').b
     assert abs(b.GRIN1-b.HOMER1-b.GRIN1_HOMER1)<1.e-8
    rows.append(out.assign(clase=cl,region=ar,tecnica=tech,rasgo=target,modelo=how,eps=eps,min_nuc=threshold))
  print(eps,threshold,len(rows),flush=True)
 a=pd.concat(rows,ignore_index=True)
 base=a.eps.eq(.5)&a.min_nuc.eq(50)&a.senal.isin(TARGET)
 x=base&a.region.eq('MTG')&a.clase.isin(['E4','I4'])&a.tecnica.eq(V3)&a.rasgo.eq('memoria')&a.modelo.eq('principal')
 y=base&a.region.eq('ITG-STG')&a.clase.isin(['E4_iguales','I4_iguales'])&a.tecnica.eq(HT)&a.rasgo.eq('AT8')&a.modelo.eq('pares')
 print(a.loc[x|y,['clase','region','senal','n','r','p','r_rangos','p_rangos']].round(5).to_string(index=False),flush=True)
 for h in (x,y):
  assert h.sum()==4
  a.loc[h,'holm4']=holm(a.loc[h,'p'])
  a.loc[h,'holm4_rango']=holm(a.loc[h,'p_rangos'])
 a['q']=bh(a.p.fillna(1))
 keys=['min_nuc','eps','clase','region','tecnica','rasgo','modelo','senal']
 save(a.sort_values(keys),'glu_sea')
if __name__=='__main__':survey(gen0())
