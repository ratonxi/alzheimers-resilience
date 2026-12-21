from r6_sea import *
CL=['Sst','Pvalb','L23-IT']
LABEL=['S','P','E']
PBASE='VGF SCG2 SCG3 SST NPTXR GAD2 GAD1 NPTX2 NRN1 GPHN SYP SYT1 SNAP25 NTRK2 SLC32A1 ERBB4 PDE4B PDE4D SV2A GRIA4 NPY LHX6 CORT CHGA CHGB CPE PCSK1 PCSK2 NPTX1 DLG4 SYN1 SYN2'.split()
def cubes(cl):
 v,m=get(cl)
 z={};gn=list(set(m)&set(PBASE));gn.sort()
 for a,t,q,u in grouped(v,m):
  sel=v['Brain Region'].eq(a)&v.method.eq(t)&~v.experiment_component_failed
  s=v[sel]
  tt=m.loc[sel,gn]
  raw=u[gn]
  total=s.suma_X.groupby(s.Supertype).sum()
  rate=tt.groupby(s.Supertype).sum().div(total,axis=0)
  denom=s.suma_X.groupby([s.id,s.Supertype]).sum().unstack(fill_value=0).loc[q.index]
  ex=denom@rate
  assert np.allclose(ex.sum(axis=1),denom@rate.sum(1)) and np.allclose(denom.sum(1),q.suma_X)
  h=np.log2((raw+.5)/(ex+.5))
  y=np.log2(raw+.5).sub(np.log2(q.suma_X/1.e6),axis=0)
  q['tau_r']=q.AT8/np.log(2)-np.log2(100.)
  q['am_r']=q.placas/np.log(2)-np.log2(100.)
  z[a,t]=(q,y,h,raw)
 return z
def combine(x,c):
 a,b,d=x
 same=a.index.intersection(b.index).intersection(d.index)
 a=a.loc[same,c];b=b.loc[same,c];d=d.loc[same,c]
 return {'I2-E':.5*(a+b)-d,'S-E':a-d,'P-E':b-d,'P-S':b-a,'I2':.5*(a+b),'S':a,'P':b,'E':d}
def stack():
 cl=[cubes(k) for k in CL]
 z={}
 for m in USES:
  if any(m not in x for x in cl):continue
  block=[x[m] for x in cl];q=[v[0] for v in block]
  idx=q[0].index.intersection(q[1].index).intersection(q[2].index)
  if len(idx)<15:continue
  d=q[0].loc[idx].copy()
  for a,w in zip(LABEL,q):
   assert np.allclose(w.loc[idx,'tau_r'],d.tau_r,equal_nan=True)
   d['prof'+a]=w.loc[idx,'prof']
   d['ln'+a]=w.loc[idx,'ln']
  for col in ['rinlocal','balance']:
   d[col]=pd.concat([b.loc[idx,col] for b in q],axis=1).mean(1)
  for k,lab in [(1,'directa'),(2,'subtipo')]:
   g=[b[k] for b in block]
   f=combine(g,g[0].columns)
   parts={}
   for t,y in f.items():
    u=y.copy()
    for r in ['SCG2','SCG3','SYP','SYT1','NPTXR','NRN1','PCSK2']:
     if r in y:u['VGF_'+r]=y.VGF-y[r]
    u['VGFySCG2']=(y.VGF+y.SCG2)/2
    parts[t]=u
   z[m+(lab,)]=d,parts
 for (reg,o,method) in [('ITG','STG',HT),('ITG','V1C',HT),('MTG','DFC',V3)]:
  for lab in ['directa','subtipo']:
   if (reg,method,lab) not in z or (o,method,lab) not in z:continue
   p,w=z[(reg,method,lab)];q,b=z[(o,method,lab)]
   g=p.index.intersection(q.index)
   v=p.loc[g]-q.loc[g]
   v['tau_m']=(p.loc[g,'tau_r']+q.loc[g,'tau_r'])/2
   z[(reg+'-'+o,method,lab)]=v,{label:w[label].loc[g]-b[label].loc[g] for label in w}
 return z
def run():
 z=stack();rows=[];des=[]
 print(list(z.keys())[:5],flush=True)
 cc=['profS','profP','profE']
 for (a,method,lab),(u,P) in z.items():
  local='-' in a
  core=cc+([] if local else ['edad','mujer'])
  tasks=[('tau_r','local',core),('tau_r','simple',[]),('tau_r','placas',core+['am_r']),('tau_r','global',core+['am_r','braak','cerad']),('tau_r','calidad',core+['rinlocal','balance'])]
  if local:tasks.append(('tau_r','referencia',core+['tau_m']))
  tasks.extend([('memoria','resonancia',ANAT),('memoria','vol_prof',ANAT+cc),('memoria','res_min',BASE_SEA)])
  for name,y in P.items():
   d=join0(u.join(y))
   if lab=='directa':des.append(dict(region=a,tecnica=method,clase=name,n=len(d),memoria=d.con_mri.sum(),alta=d.braak.ge(5).sum()))
   for obj,label,ctrl in tasks:
    x=d[d.con_mri] if obj=='memoria' else d
    cov=[k for k in ctrl if x[k].std()>1.e-10]
    v=massfit(x,list(y),obj,cov,invert=obj!='memoria')
    if not len(v):continue
    for s,k in [('clase',name),('escala',lab),('tecnica',method),('region',a),('modelo',label),('variable',obj)]:v[s]=k
    rows.append(v)
 x=pd.concat(rows,ignore_index=True);save(des,'r6_i_sea_region')
 where=~x.region.str.contains('-')
 x.loc[where,'holm_region']=x[where].groupby(['clase','senal','modelo','escala']).p.transform(holm)
 x['q_global']=bh(x.p)
 x['cambio']=100*np.expm1(np.log(2)*x.b.clip(-100,100));x.loc[x.variable.eq('memoria'),'cambio']=np.nan
 save(x,'r6_i_sea')
 print(report(x[(x.clase=='I2-E')&x.senal.eq('VGF')&x.modelo.isin(['local','resonancia'])&x.escala.eq('directa')],'tecnica region modelo n r b li ls p p_rangos holm_region',5))
 print(report(x[(x.senal=='VGF')&x.clase.isin(['P','S','E','P-E','S-E','P-S','I2'])&x.modelo.eq('local')&x.escala.eq('directa')&x.region.isin(['ITG','STG','MTG'])],'tecnica region clase n r b p p_rangos holm_region',4))
if __name__=='__main__':run()
