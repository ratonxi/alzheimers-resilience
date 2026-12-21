from control_subsst import *
def main():
 t,w,a,names=matrix_all()
 assign=read(R/'subsst_asignacion.tsv');u=read(R/'subsst_asociacion.tsv')
 output=[]
 for region in ['MTG','DFC']:
  d=t[t.area.eq(region)&t.id.isin(ids)]
  k=d.groupby(['id','subtipo']).n.sum().unstack(fill_value=0).reindex(columns=names,fill_value=0)
  counts=totals(L[(L['Brain Region']==region)&L.method.eq('10Xv3.1')]).loc[k.index]
  assert (counts.Sst==k.sum(axis=1)).all()
  f=P.loc[k.index,base+['memoria','casi']].copy()
  f['sst']=np.log(counts.Sst/counts.I)
  for regla,num in [('estricta',3),('completa',5)]:
   chosen=set(assign.loc[assign.regla.eq(regla)&assign.fuera.eq('Inh.6'),'subtipo'])
   ix=np.array(list(itertools.combinations(range(len(names)),num)))
   assert len(chosen)==num
   pos=np.flatnonzero([set(np.array(names)[row])==chosen for row in ix]).item()
   mat=k.to_numpy()[:,ix].sum(axis=2)
   frac=mat.sum(axis=0)/counts.Sst.sum()
   for label,tot,den,terms in [('subgrupo',mat,counts.I,base),('complemento',counts.Sst.to_numpy()[:,None]-mat,counts.I,base),('propia',mat,counts.Sst,base+['sst'])]:
    valid=((tot>0).mean(axis=0)>=.75)&(np.median(tot,axis=0)>=10)
    X=np.sqrt(tot/den.to_numpy()[:,None])
    Q=f[terms].to_numpy();C=np.column_stack([np.ones(len(Q)),Q])
    H=np.eye(len(C))-C@np.linalg.pinv(C);E=H@X
    for y in ['memoria','casi']:
     target=H@f[y].to_numpy()
     cr=(E.T@target)/(np.linalg.norm(E,axis=0)*np.linalg.norm(target))
     assert valid[pos]
     v=single(f,X[:,pos],terms,y)
     assert np.isclose(cr[pos],v['r'])
     if label!='complemento':
      z=u[(u.variable==y)&(u.region==region)&(u.tipo=='Inh.6')&(u.regla==regla)&(u.comparacion==('inh' if label=='subgrupo' else 'SST_aj'))].r.item()
      assert np.isclose(z,cr[pos],atol=1.e-7)
     for mode,pick in [('total',valid),('similar',valid&(abs(frac-frac[pos])<=.05))]:
      q=cr[pick]
      output.append([region,y,regla,num,label,mode,len(f),len(ix),len(q),frac[pos],int(mat[:,pos].sum()),cr[pos],v['mejora'],(q>=cr[pos]-1.e-9).mean(),*np.quantile(q,[0,.025,.5,.975,1])])
 v=pd.DataFrame(output,columns='region variable regla grupos medida modo n total cumplen fraccion nuc r mejora mayores min li mediana ls max'.split())
 save(v,'subsst_complemento')
 print(v.query("region=='MTG' and variable=='memoria'")[['regla','medida','modo','total','cumplen','fraccion','r','mejora','mayores','mediana']].round(5).to_string(index=False))
if __name__=='__main__':main()
