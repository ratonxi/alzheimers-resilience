from boston_concordancia import MATCH,data,levels
from boston_control import scores
from mpc_local import estimates
from base import *
P1='EEF1A2';P2='EEF1A1';RAT=P1+'/'+P2
NEU=['MAP2','TUBB3','UCHL1','NEFL','NEFH','ENO2','NCAM1']
H0=[P1,P2,RAT]
H=H0+['A2_abun','A2_neuro','A1_abun','MPC2','VGF','NRN1','ARC','SLC7A5','SLC3A2','ICAM5','NRCAM','NFASC']
def armar():
 qa=scores()
 u=qa.xs('ITG',level=1);ok=u.sg_X.eq(u.mujer)&u.sg_Y.eq(u.mujer)
 keep=~u.discordante;stable=qa.groupby(level=0).sg_delta.nunique().eq(1)&ok
 stages=[]
 for k in ['S','B']:
  frames=[]
  for j,stem in enumerate(MATCH):
   t,c=data(stem,k);x=levels(c,t);mm=c.median()
   v=t[['edad','mujer','placas','prof','pmi','rin','braak','lesion']].copy()
   if k=='B':
    v=v.join(t[['tau_bio','siembra','lnTau','endo','reads_in']])
    v['concorde']=ok;v['sin_discrepa']=keep;v['consistente']=stable
   else:v=v.join(t[['balance','gex_cel','inferior','cortical','rel_itg','nAT8','NeuN']])
   v['clase']=stem;v['tipo']='inhibidora' if j<4 else 'excitadora'
   for g in H:
    if g in x:v[g]=x[g]
   v[RAT]=v[P1]-v[P2]
   for tag,gen in [('A1_abun',P2),('A2_abun',P1)]:
    # Selección por magnitud mediana de la misma clase sin usar ni sexo ni tau.
    a=abs(x.median()-x[gen].median())
    z=a.drop(H+NEU,errors='ignore').nsmallest(100).index;assert len(z)==100
    v[tag]=x[gen]-x[z].median(axis=1)
    stages.append(dict(coleccion=k,clase=stem,gen=gen,mediana=mm[gen],fondo=mm[z].median(),minimo=mm[z].min(),maximo=mm[z].max()))
   v['A2_neuro']=x[P1]-x[x.columns.intersection(NEU)].mean(axis=1)
   frames.append(v)
  yield k,pd.concat(frames)
 save(stages,'eef_exp_tecnica')
def combine(h,k):
 cn=['prof']+(['endo'] if k=='B' else ['balance','gex_cel'])
 # Replicar los rasgos de donante una sola vez. No promediar por duplicado a quienes aportan más núcleos.
 for group,q,thr in [('seis',h,6),('ocho',h,8),('excitadora',h[h.tipo=='excitadora'],4),('inhibidora',h[h.tipo=='inhibidora'],4)]:
  s=q.drop(columns=H+cn+['clase','tipo'],errors='ignore')
  assert s.groupby(level=0).nunique().max().max()<=1
  v=s.groupby(level=0).first()
  a=q[[j for j in H+cn if j in q]]
  z=(a-a.groupby(q.clase).transform('mean')).groupby(level=0).mean()
  cnt=q.groupby(level=0).size()
  y=v.join(z)[cnt>=thr].copy()
  assert np.allclose(y[P1]-y[P2],y[RAT])
  yield group,y
def tests():
 rows=[]
 for k,h in armar():
  for group,y in combine(h,k):
   base=['edad','mujer','placas','prof']
   adj={'simple':[],'edad_sexo':base[:2],'con_placa':base[:3],'principal':base,'calidad':base+['rin','pmi'],'tecnico':base+(['balance','gex_cel'] if k=='S' else ['endo','reads_in'])}
   if k=='S':adj.update(grosor=base+['cortical','inferior'],grosor_rel=base+['rel_itg'],NeuN=base+['NeuN'])
   for cut,w in [('todos',y)]+([(cd,y[y[cd].eq(True)]) for cd in ['concorde','sin_discrepa','consistente']] if k=='B' and group=='seis' else []):
    for lesion in ['lesion','braak']+(['tau_bio','siembra','lnTau'] if k=='B' else ['nAT8']):
     for spec,cc in adj.items():
      if group!='seis' and spec not in ['principal','simple']:continue
      if cut!='todos' and spec not in ['principal','simple','con_placa']:continue
      if lesion!='lesion' and spec not in ['principal','simple','edad_sexo']:continue
      for g in H:
       if g not in H0 and not (group=='seis' and (spec in ['principal','tecnico','con_placa'] or g in ['A2_abun','A2_neuro'])):continue
       if g not in w or len(w)<len(cc)+8:continue
       r=estimates(w,lesion,g,cc)
       if r:rows.append(dict(coleccion=k,clases=group,seleccion=cut,contraste=lesion,modelo=spec,gen=g,**r))
  print(k,len(rows),flush=True)
 a=pd.DataFrame(rows);a['q']=bh(a.p.fillna(1))
 u=(a.clases.eq('seis')&a.contraste.eq('lesion')&a.modelo.eq('principal')&a.seleccion.eq('todos')&a.gen.isin(H0))
 a.loc[u,'holm6']=holm(a.loc[u,'p'])
 save(a,'eef_tecnica')
 return a
if __name__=='__main__':
 t=tests()
 s=t.query("gen=='EEF1A2' and clases=='seis' and contraste=='lesion' and (seleccion=='todos' or modelo=='principal')")
 print(s[['coleccion','seleccion','modelo','n','r','r_rangos','p','q','mismo_signo']].round(4).to_string(index=False))
