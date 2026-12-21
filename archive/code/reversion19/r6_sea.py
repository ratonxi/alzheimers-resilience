from r6_sea_lee import *
from base import holm,bh
from r6_base import OLD
FIVE='SST VGF NPTXR GAD2 SCG3'.split()
PRE=FIVE+['GAD2_GAD1']
REFS='GAD1 SLC32A1 NTRK2 SYT1 SYP NPTX2 NRN1 SCG2 GRIA4 NPTX1 NPY CORT LHX6 PDE4B PDE4D SV2A'.split()
ALL=FIVE+REFS
def calc(y):
 b=y[ALL].copy()
 for v in ['VGF','SST','NPTXR','GAD2','SCG3','SLC32A1','GAD1','NTRK2','SCG2']:
  for j in ['GAD1','SYT1']:
   if j!=v:b[v+'_'+j]=b[v]-b[j]
 b['nuevos']=b[['NPTXR','GAD2','SCG3']].mean(axis=1)
 b['dos']=b[['VGF','SST']].mean(axis=1)
 b['nuevos_pre']=b.nuevos-b[['SYP','SYT1']].mean(axis=1)
 return b
def build(cl):
 v,m=get(cl)
 z={};quality=[]
 for a,t,q,u in grouped(v,m):
  # AT8 del proyecto previo es ln(1 + 100*p). Cambia al log2 del área más 0,01.
  q['tau_r']=q.AT8/np.log(2)-np.log2(100.)
  q['am_r']=q.placas/np.log(2)-np.log2(100.)
  x=u[ALL].copy()
  y=calc(np.log2(x+.5).sub(np.log2(q.suma_X/1.e6),axis=0))
  assert np.allclose(y.GAD2_GAD1,np.log2((x.GAD2+.5)/(x.GAD1+.5)))
  quality.append(pd.DataFrame(dict(clase=cl,region=a,tecnica=t,gen=x.columns,n=len(q),ceros=(x==0).sum(axis=0).values,menos10=(x<10).sum(axis=0).values,mediana=x.median(axis=0).values)))
  z[cl,a,t]=q,y
  if cl=='Sst':
   qc=(v['Brain Region']==a)&(v.method==t)&~v.experiment_component_failed
   s=v[qc]
   # Estandarización indirecta con diferencias observadas menos esperadas bajo la composición de subtipos de cada donante.
   tt=m.loc[qc,ALL]
   per=tt.groupby(s.Supertype).sum().div(s.suma_X.groupby(s.Supertype).sum(),axis=0)
   weight=s.suma_X.groupby([s.id,s.Supertype]).sum().unstack(fill_value=0).loc[q.index]
   ex=weight@per
   assert np.allclose(ex.sum(axis=1), (weight@per.sum(axis=1))) and np.allclose(weight.sum(axis=1),q.suma_X)
   h=calc(np.log2((x+.5)/(ex+.5)))
   z[cl+'_subtipo',a,t]=q,h
 return z,pd.concat(quality,ignore_index=True)
def compose6():
 z={};info=[]
 for cl in E4+I4:
  x,h=build(cl);z.update(x);info.append(h)
 save(pd.concat(info,ignore_index=True),'r6_sea_disponible')
 for a,tec in USES:
  for name,group in [('I3',['Pvalb','Vip','Lamp5']),('E4',E4)]:
   b=[z[cl,a,tec] for cl in group if (cl,a,tec) in z]
   if len(b)>=3:z[name,a,tec]=aggregate(b,3)
 for k in sorted(set(x[0] for x in z)):
  for a,b,tec in [('ITG','STG',HT),('MTG','DFC',V3),('ITG','V1C',HT)]:
   if not ((k,a,tec) in z and (k,b,tec) in z):continue
   p=z[k,a,tec];r=z[k,b,tec]
   u,w=diffpair(p,r)
   u['media_tau']=(p[0].tau_r+r[0].tau_r)/2
   z[k,a+'-'+b,tec]=u,w
 for a,tec in USES+[('ITG-STG',HT),('MTG-DFC',V3)]:
  for cl in ['Pvalb','Vip','Lamp5','I3','L23-IT','E4']:
   if ('Sst',a,tec) not in z or (cl,a,tec) not in z:continue
   left=z['Sst',a,tec];right=z[cl,a,tec]
   _,w=diffpair(left,right);u=left[0].loc[w.index].copy()
   u['comp']=right[0].loc[w.index,'prof']
   z['Sst~'+cl,a,tec]=u,w
 return z
def test(key,u,w):
 cl,reg,tec=key
 a=join0(u.join(w))
 inside=reg.find('-')>=0
 qsel=['prof']+(['comp'] if 'comp' in u else [])
 core=([] if inside else ['edad','mujer'])+qsel
 core2=core+['am_r']
 tasks=[('tau_r',a,'local',core),('tau_r',a,'placas',core2)]
 mem=a.loc[a.con_mri]
 if cl.startswith('Sst') or cl in ['Pvalb','E4','I3','L23-IT']:
  tasks+=[('tau_r',a,'calidad',core+['balance','rinlocal','ln']),('memoria',mem,'volumen',ANAT),('memoria',mem,'anatomia_y_prof',ANAT+qsel)]
 if cl in ['Sst','Sst_subtipo']:
  tasks+=[('memoria',mem,'cog_minima',BASE_SEA),('memoria',mem,'cog_histologia',ANAT+['tau_r','am_r','NeuN']),('memoria',mem,'cog_lesiones',ANAT+COP_SEA),
          ('memoria',mem,'cog_ajustada',ANAT+['balance','rinlocal','ln']+qsel)]
  if inside:tasks.append(('tau_r',a,'global',core2+['media_tau']))
 rows=[]
 for y,t,lab,cc in tasks:
  if len(t)<16:continue
  cc=[c for c in cc if t[c].std()>1e-8]
  vv=massfit(t,list(w),y,cc,invert=y!='memoria')
  if len(vv)==0:continue
  vv['clase']=cl;vv['region']=reg;vv['tecnica']=tec;vv['modelo']=lab;vv['meta']=y
  vv['p_holm6']=np.nan
  i=vv.senal.isin(PRE)
  if i.sum()==6:vv.loc[i,'p_holm6']=holm(vv.loc[i,'p'])
  if y!='memoria':
   for col in ['b','li','ls']:vv['cambio_'+col]=100*np.expm1(np.log(2)*vv[col])
  rows.append(vv)
 return rows
def main():
 b=compose6()
 rows=[]
 for key,(a,x) in b.items():rows.extend(test(key,a,x))
 f=pd.concat(rows,ignore_index=True);save(f,'r6_sea')
 ref=f[(f.clase=='Sst')&f.senal.isin(PRE)&(((f.region.isin(['ITG','ITG-STG']))&(f.modelo=='local'))|((f.region=='MTG')&(f.tecnica==V3)&(f.modelo=='volumen')))]
 print(ref[['region','tecnica','modelo','senal','n','r','b','li','ls','p','p_holm6','mejora']].round(5).to_string(index=False),flush=True)
if __name__=='__main__':main()
