from r6_pan_sea_lee import *
from r6_pan import LEX,CORES
from base import holm
FOUR={'Sst':'SHC3','Pvalb':'ADCY2','L23-IT':'SLC25A29','I2-E':'FAM171B'}
CLA={0:'Sst',1:'Pvalb',9:'L23-IT'}
def targets():
 d=tab('r6_pan_cuatro')
 s=d[d.q_global.le(.05)].copy()
 assert len(s)==102
 t=s[s.clasificadores.eq(0)&s.acuerdan.eq(4)].sort_values('p').drop_duplicates('clase')
 assert dict(zip(t.clase,t.gen))==FOUR
 return s[['clase','gen','z','p','q_global','clasificadores','acuerdan']].rename(columns=dict(p='p_geo',z='z_geo',q_global='q_geo',gen='senal'))
def prepare(cl,genes):
 v,m=get3(cl)
 z={};gn=sorted(set(m)&set(genes))
 for a,t,q,u in grouped(v,m[gn]):
  s=v[(v['Brain Region']==a)&v.method.eq(t)&~v.experiment_component_failed]
  tt=m.loc[s.index,gn];raw=u[gn]
  total=s.suma_X.groupby(s.Supertype).sum()
  rate=tt.groupby(s.Supertype).sum().div(total,axis=0)
  denom=s.suma_X.groupby([s.id,s.Supertype]).sum().unstack(fill_value=0).loc[q.index]
  ex=denom@rate
  assert np.allclose(ex.sum(axis=1),denom@rate.sum(axis=1)) and np.allclose(denom.sum(axis=1),q.suma_X)
  h=np.log2((raw+.5)/(ex+.5))
  y=np.log2(raw+.5).sub(np.log2(q.suma_X/1.e6),axis=0)
  q['tau_r']=q.AT8/np.log(2)-np.log2(100.)
  q['am_r']=q.placas/np.log(2)-np.log2(100.)
  z[a,t]=(q,y,h,raw)
 return z
def value(z,a,tech,cl,which):
 how=LEX[cl]
 vals=[z[CLA[k]][a,tech] for k in how]
 idx=vals[0][0].index
 for q,*_ in vals[1:]:idx=idx.intersection(q.index)
 q=vals[0][0].loc[idx,['tau_r','am_r','rinlocal','ln','balance']].copy()
 for j in ['ln','rinlocal','balance']:
  q[j]=np.stack([v[0].loc[idx,j].to_numpy() for v in vals]).mean(0)
 for k,b in zip(how,vals):
  q['prof'+str(k)]=b[0].loc[idx,'prof']
  assert np.allclose(b[0].loc[idx,'tau_r'],q.tau_r,equal_nan=True)
 y=sum(v[which].loc[idx]*w for v,w in zip(vals,how.values()))
 return q,y
def scores(y,t):
 w=y.copy()
 for lab,u in [('todos',t),('sin_clasificador',t[t.clasificadores.eq(0)]),('con_clasificador',t[t.clasificadores.gt(0)]),('acuerdo',t[t.acuerdan.eq(4)])]:
  p=u[u.senal.isin(y)]
  if len(p)<2:continue
  # Positivo equivale a mayor parecido con la dirección de la patología en GEO.
  w['firma_'+lab]=y[p.senal].to_numpy()@np.sign(p.z_geo).to_numpy()/len(p)
 return w
def analyse(a,x,u,t,lab):
 d=join0(x.join(u))
 deps=[g for g in x if g.startswith('prof')]
 core=['edad','mujer']+deps
 if a=='ITG-STG':core=deps
 adj=core+['balance','rinlocal','ln']
 if a=='MTG+DFC':
  tests=[('braak','principal',core),('memoria','principal',ANAT),
         ('braak','calidad',adj),('memoria','calidad',ANAT+deps+['balance','rinlocal','ln']),
         ('braak','sin',[]),('memoria','minima',BASE_SEA),('memoria','prof',ANAT+deps)]
 else:
  tests=[('tau_r','principal',core),('tau_r','calidad',adj),('tau_r','sin',[]),('tau_r','placas',core+['am_r'])]
  if a in ['MTG','DFC','STG','ITG']:tests.extend([('memoria','principal',ANAT),('braak','principal',core)])
 rows=[]
 for y,m,cc in tests:
  s=d[d.con_mri] if y=='memoria' else d
  cc=[c for c in cc if s[c].std()>1.e-10]
  r=massfit(s,list(u),y,cc,invert=y!='memoria')
  if len(r):rows.append(r.assign(region=a,tecnica=t,escala=lab,modelo=m,variable=y))
 return rows
def primary(r):
 return (r.region.eq('MTG+DFC')&r.tecnica.eq(V3)&r.variable.isin(['memoria','braak'])) | (r.region.isin(['ITG','ITG-STG'])&r.tecnica.eq(HT)&r.variable.eq('tau_r'))
def adjust(r,t):
 z=r.merge(t,how='left',on=['clase','senal'],validate='m:1')
 z['grupo']=np.where(z.region.eq('MTG+DFC'),'promedio','local')
 z['concordante']=z.b*np.sign(z.z_geo)*np.where(z.variable.eq('memoria'),-1,1)>0
 z.loc[z.z_geo.isna(),'concordante']=False
 z['prevista']=z.senal.eq(z.clase.map(FOUR))
 z['firma']=z.senal.str.startswith('firma_')
 z['principal']=primary(z)&z.modelo.eq('principal')&z.escala.eq('directa')
 z['p_pool']=np.nan
 main=z[z.principal]
 h=main[main.prevista];assert len(h)==16
 z.loc[h.index,'holm8']=h.groupby('grupo').p.transform(holm)
 for k,x in main[main.p_geo.notna()].groupby(['region','variable']):
  assert not x.duplicated(['clase','senal']).any()
  z.loc[x.index,'q102']=bh(np.r_[x.p,np.ones(102-len(x))])[:len(x)]
 pool=main[main.p_geo.notna()]
 z.loc[pool.index,'q408']=bh(np.r_[pool.p,np.ones(408-len(pool))])[:len(pool)]
 f=main[main.firma]
 z.loc[f.index,'holm_firmas']=holm(f.p)
 z.loc[f.index,'p_pool']=f.groupby(['senal','grupo']).p.transform(holm)
 z['q_todas']=bh(z.p)
 return z
def main():
 t=targets()
 genes=sorted(set(t.senal)|set(EXTRA)|set(CORES)|set(FOUR.values()))
 z={cl:prepare(cl,genes) for cl in CLA.values()};rows=[];des=[]
 for cl,dd in z.items():
  for (a,tech),(_q,_,_,raw) in dd.items():
   des.append(pd.DataFrame(dict(clase=cl,region=a,tecnica=tech,gen=raw.columns,n=len(raw),nuc=_q.n.sum(),mediana=raw.median().values,detectan=(raw>0).sum().values,lecturas=raw.sum().values)))
 for cl in FOUR:
  print('probando',cl,flush=True)
  for ix,lab in [(1,'directa'),(2,'subtipo')]:
   d={}
   for a,tech in USES:
    if any((a,tech)not in z[CLA[c]] for c in LEX[cl]):continue
    q,y=value(z,a,tech,cl,ix)
    d[a,tech]=q,scores(y,t[t.clase==cl])
   for a,b,tech,j in [('MTG','DFC',V3,1),('MTG','DFC',MULTI,1),('ITG','STG',HT,-1)]:
    if (a,tech)not in d or (b,tech)not in d:continue
    x,u=d[a,tech];y,w=d[b,tech];ids=x.index.intersection(y.index)
    m=2 if j==1 else 1
    d[a+('+' if j==1 else '-')+b,tech]=(x.loc[ids]+j*y.loc[ids])/m,(u.loc[ids]+j*w.loc[ids])/m
   for (a,tech),(q,y) in d.items():
    rows.extend([v.assign(clase=cl)for v in analyse(a,q,y,tech,lab)])
 r=pd.concat(rows,ignore_index=True)
 v=adjust(r,t)
 save(v,'r6_pan_seattle')
 save(pd.concat(des,ignore_index=True),'r6_pan_seattle_cobertura')
 a=v[v.principal]
 save(a[a.prevista|a.firma|a.p_geo.notna()],'r6_pan_seattle_principal')
 print(a[a.prevista][['clase','senal','region','variable','n','r','p','holm8','p_rangos','mejora']].round(5).to_string(index=False),flush=True)
 print(a[a.p_geo.notna()].groupby(['region','variable']).agg(n=('q102','size'),min_p=('p','min'),min_q=('q102','min'),acuerda=('concordante','sum')))
 print(a[a.firma].nsmallest(5,'p')[['clase','senal','region','variable','n','r','p','holm_firmas']].round(5).to_string(index=False))
if __name__=='__main__':main()
