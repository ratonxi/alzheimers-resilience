from vgf_funcion import *
def distribution():
 allrows=[];counts=[];tests=[]
 for src,k,t,x,lab,lot in raw_frames():
  w=pd.read_parquet(C/('gf_'+k+'.parquet'))
  assert np.allclose(t['libre'],w.libre)
  w.index=t.index
  assert np.allclose(w.VGF,x[TARGETS['VGF']],equal_nan=True)
  adj=dict(controls(src))['local']
  j,X,frac=cleanfit(w.dropna(subset=['VGF','SCG2']),adj,lot=lot)
  y=x.loc[j.index].dropna(axis=1)
  assert len(y)==len(j)
  for key,more in [('SCG2',['VGF']),('VGF',['SCG2']),('SCG2_2',['VGF','NRN1','PRE']),('VGF_2',['NRN1','PRE','SCG2'])]:
   for stat in fit_block(w,adj+more,[key.split('_')[0]],lot=lot):tests.append(dict(fuente=src,area=k,modelo=key,**stat))
  for how in ['denominador','tejido','resta','ajusta']:
   z=y.copy()
   features=list(adj)
   if how=='denominador':
    keep=z.columns!=TARGETS['VGF']
    z=-z.loc[:,keep].sub(j.VGF,axis=0)
   if how in ['ajusta','resta']:
    z=z.drop(columns=REF_ACC['PRE'],errors='ignore')
   if how=='resta':z=z.sub(j.PRE,axis=0)
   if how=='ajusta':features.append('PRE')
   z=z.loc[:,z.std(axis=0)>1.e-8]
   X1=cleanfit(j,features,lot=lot)
   if X1 is None:continue
   jj,W,_=X1
   assert jj.index.equals(j.index)
   out=run_matrix(z.values,jj.libre.to_numpy(dtype=float),W)
   multiple=out.p.notna()
   assert multiple.all()
   out['gen']=lab.reindex(z.columns).to_numpy();out['uniprot']=z.columns
   out['area']=k;out['fuente']=src;out['modelo']=how
   out['q']=bh(out.p);out['orden']=stats.rankdata(-out.r,method='min');out['m']=len(out)
   out['orden_p']=stats.rankdata(out.p,method='min')
   out['cambio']=100*np.expm1(out.b*np.log(2))
   allrows.append(out)
   if how=='denominador':
    h=out.loc[out.uniprot.eq('P13521')].iloc[0]
    assert np.isclose(h.r,tab('vgf_funcion').query("modelo=='local' and area==@k and modo=='sola' and senal=='vg_SCG2'").r.item())
    real=fit_block(j,adj,['VGF'],lot=lot)[0]
    counts.append(dict(fuente=src,area=k,m=len(out),n=len(j),r=h.r,orden=h.orden,p=h.p,q=h.q,orden_p=h.orden_p,
      r_VGF=real['r'],mejor=(out.r>real['r']).sum(),peor=(out.r<0).sum(),p05=(out.q<.05).sum()))
  print(src,k,len(j),len(y.columns),flush=True)
 g=pd.concat(allrows,ignore_index=True);u=pd.DataFrame(counts);b=pd.DataFrame(tests)
 b['holm']=holm(b.p)
 save(g[(g.orden<=10)|(g.orden_p<=5)|g.uniprot.isin(TARGETS.values())],'vgf_posiciones')
 save(u,'vgf_denominador');save(b,'vgf_simultaneo')
 g.to_parquet(C/'vgf_rangos.parquet',index=False)
 print(report(u,'area m n r orden orden_p q r_VGF mejor',4))
 print(report(b[b.modelo.eq('SCG2_2')],'area n cambio r p holm',5))
def between():
 f=pd.read_parquet(C/'vgf_rangos.parquet')
 rows=[];entries=[]
 for how,g in f.groupby('modelo'):
  for group,zones in [('frontal',['banner','rosmap']),('chicago',['BA37','BA6']),('washington',['HIPP','SMTG','IPL','CAUD']),('cuatro',['banner','rosmap','BA37','BA6']),('ocho',['banner','rosmap','BA37','BA6','HIPP','SMTG','IPL','CAUD'])]:
   q=g[g.area.isin(zones)].copy()
   t1=q.pivot(index='uniprot',columns='area',values='r').dropna().copy()
   p=q.pivot(index='uniprot',columns='area',values='p').loc[t1.index]
   t=pd.DataFrame(index=t1.index)
   t['min_r']=t1.min(axis=1);t['mediana_r']=t1.median(axis=1)
   t['orden']=t.min_r.rank(ascending=False,method='min')
   t['mediana_orden']=t.mediana_r.rank(ascending=False,method='min')
   t['p']=np.minimum(1.,np.where(t1>0,p,2-p).max(axis=1))
   t['q']=bh(t.p);t['m']=len(t)
   t['gen']=q.drop_duplicates('uniprot').set_index('uniprot').gen.reindex(t.index)
   t['modelo']=how;t['grupo']=group
   s=t.reset_index()
   rows.append(s[s.orden.le(10)|s.uniprot.isin(TARGETS.values())])
   entries.append(dict(grupo=group,modelo=how,m=len(t),positivos=(t.min_r>0).sum(),q05=(t.q<.05).sum(),maximo=t.min_r.max()))
 g=pd.concat(rows,ignore_index=True)
 save(g,'vgf_rango_comun');save(entries,'vgf_rango_grupos')
 print(report(g[(g.modelo=='denominador')&g.uniprot.eq('P13521')],'grupo gen m orden min_r p q',5))
 print(report(g[(g.modelo=='tejido')&g.uniprot.eq('O15240')],'grupo gen m orden min_r p q',5))
if __name__=='__main__':distribution();between()
