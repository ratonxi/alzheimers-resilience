from ndu_panel import *
from par_angular import arrays,car,car_models,check_lot,csc
def acquire(j):
 d,_,bb,_,meta,x=car.chicago(j);x=pd.DataFrame(x)
 assert np.array_equal(x.columns,meta.index)
 d0,_,_,_=arrays(j)
 assert d0.index.equals(d.index)
 for a in ['PRE','VGF','NRN1','vg_SC']:d[a]=d0[a]
 res=[];pt={}
 for gene,ac in idsmain().items():
  ix=meta.index[meta.UniprotAccession.eq(ac)]
  others=meta.loc[meta.GeneName.eq(gene),'UniprotAccession']
  res.append(dict(tabla=j,gen=gene,id_p=ac,n=len(ix),alternativas=','.join(others),completa=bool(len(ix)==1 and x[ix[0]].notna().all())))
  if len(ix)==1:pt[ac]=x[ix[0]]
 z,groups=n_measures(pd.DataFrame(pt),allow=True)
 return d.join(z),bb,z,res,groups
def run():
 reports=[];seen=[];hits=[]
 for j in [3,5]:
  d,bb,z,log,groups=acquire(j);seen+=log
  print(j,len(groups),set(CAND)-set(z),flush=True)
  for s in z:
   tile=s in CAND+['GRHPR','HNRNPR','CI','Q3']
   for tag,sub in [('alta',d[d.alta].copy()),('baja',d[~d.alta].copy()),('todos',d.copy())]:
    if not tile and tag!='alta':continue
    base=car.adjust(sub,bb)
    configs={'base':base,'otras':base+car.COPS,'pre':base+['PRE'],'nr':base+['PRE','NRN1'],'VGF':base+['PRE','NRN1','vg_SC'],'total':base+['PRE','NRN1','vg_SC']+car.COPS,'lotes_fuera':car.BASE,'sin_lesion':[c for c in base if c!='lesion']}
    if 'CI' in sub:configs['balance']=base+['CI']
    for label,adj in configs.items():
     if s in adj or (not tile or tag!='alta') and label not in ['base','otras']:continue
     f,cc,n0=car_models.clean_design(sub,s,'cog',adj)
     v=regress(f,s,'cog',cc)
     primary=int(j==3 and tag=='alta' and s in CAND and label in ['base','otras'])
     if tag=='alta' and tile:
      v.update(check_lot(f,s,'cog',cc))
      if primary:v['p_permutar']=csc.blocked(f,s,'cog',cc,49999,2812345)
     reports.append(dict(tabla=j,senal=s,panel=len(groups),muestra=tag,ajuste=label,principal=primary,n0=n0,**v))
 g=pd.DataFrame(reports);t=g[g.principal.eq(1)].copy()
 assert len(t)<=10
 if len(t):
  for name in ['p','p_permutar']:t['holm_'+name]=holm(t[name].to_list()+[1.]*(10-len(t)))[:len(t)]
  save(t,'ndu_angular_10')
  print(report(t,'senal ajuste n r p p_permutar holm_p mejora mejora_entre_lotes',4))
 save(g,'ndu_angular');save(seen,'ndu_angular_mapa')
if __name__=='__main__':run()
