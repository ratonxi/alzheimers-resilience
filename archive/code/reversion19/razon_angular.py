from razon_composicion import *
from par_angular import arrays,car,car_models,check_lot,csc
from seattle_balance import PRIMARY
CANDS=PRIMARY+['MPC2','MPC1','MPC2/MPC1']
def main():
 rows=[];metaout=[]
 for j in [3,5]:
  d,_,bb,_,meta,x=car.chicago(j);x=pd.DataFrame(x)
  assert np.array_equal(x.columns,meta.index)
  d0,_,_,_=arrays(j)
  for a in ['PRE','VGF','NRN1','vg_SC']:d[a]=d0[a]
  requested=names_annot()|dict(MPC2='Q5R3B4',MPC1='Q9Y5U8',DLST='P36957',OGDH='Q02218',BCKDHB='P21953',BCKDHA='P12694')
  w={}
  for name,id0 in requested.items():
   mask=meta.UniprotAccession.eq(id0)
   idx=meta.index[mask];alt=meta.loc[meta.GeneName.eq(name),'UniprotAccession']
   metaout.append(dict(tabla=j,gen=name,ac=id0,dimension=len(idx),alternativas=','.join(map(str,alt)),n=x[idx[0]].count() if len(idx)==1 else 0))
   if len(idx)!=1:continue
   w[name]=x[idx[0]]
  for k in list(dict.fromkeys(TARGET_NAMES+['MPC2/MPC1','PDHA1/PAFAH1B3','DLAT/PAFAH1B3','DLST/PAFAH1B3'])):
   a,b=k.split('/')
   if a in w and b in w:w[k]=w[a]-w[b]
  print(j,'sin',set(CANDS)-set(w),flush=True)
  keep=[k for k in w if '/' in k or k in CANDS or k in 'PDHA1 PAFAH1B3 DBT PRKCG S100B NDUFS8 GRHPR RPH3A ANXA4 DLC1 DLST DLAT DLD PDHB OGDH BCKDHA BCKDHB'.split()]
  for s in keep:
   d['componente']=w[s]
   for tag,sub in [('alta',d[d.alta].copy()),('baja',d[~d.alta].copy()),('todos',d.copy())]:
    base=car.adjust(sub,bb)
    configs={'base':base,'otras':base+car.COPS,'pre':base+['PRE'],'nr':base+['PRE','NRN1'],'VGF':base+['PRE','NRN1','vg_SC'],'total':base+['PRE','NRN1','vg_SC']+car.COPS,'lotes_fuera':car.BASE}
    for label,adj in configs.items():
     if (s not in CANDS or tag!='alta') and label not in ['base','otras']:continue
     try:
      z=car_models.clean_design(sub,'componente','cog',adj)
      if z is None:continue
      f,cc,n0=z
      if len(f)<len(cc)+8:continue
      v=regress(f,'componente','cog',cc)
     except (AssertionError,ValueError,np.linalg.LinAlgError):continue
     primary=int(j==3 and tag=='alta' and s in CANDS and label in ['base','otras'])
     if tag=='alta' and s in CANDS:
      v.update(check_lot(f,'componente','cog',cc))
      if primary:v['p_permutar']=csc.blocked(f,'componente','cog',cc,49999,2812345)
     rows.append(dict(tabla=j,senal=s,muestra=tag,ajuste=label,principal=primary,n0=n0,**v))
 g=pd.DataFrame(rows);t=g[g.principal.eq(1)].copy()
 assert len(t)<=12
 if len(t):
  for name in ['p','p_permutar']:t['holm_'+name]=holm(t[name].to_list()+[1.]*(12-len(t)))[:len(t)]
  save(t,'comp_angular_principal')
  print(report(t,'senal ajuste n r p p_permutar holm_p mejora mejora_entre_lotes',4))
 g['holm']=holm(g.p.fillna(1))
 save(g,'comp_angular');save(metaout,'comp_angular_mapa')
if __name__=='__main__':main()
