from pruebas_edi import *
def lados(v):
 v=v.copy()
 v['B']=v.Dpost-v.Dpre
 v['BF']=v.Fpre-v.Fpost
 v['BP']=v.Ppre-v.Ppost
 assert (v.BF-v.B-v.BP).abs().max()<1.e-10
 return v
def automatic(d,x,keys,par,seed=921272):
 if par:pp=permutacion(d[keys],True,[slice(None)],seed)
 else:pp=comparar(d[keys].to_numpy(float),d[x],False,199999,[slice(None)],seed)
 return pp
def do():
 x,a=rawdata()
 v=lados(features(x,full=True))
 sets=[('fig1',5,v),('radios',3,lados(features(a,r=3))),('radios',5,lados(features(a,r=5)))]
 out=[];extra=[];means=[];heat=[];env=[]
 for serie,r,w in sets:
  keys=[name for name in w.columns if name.startswith(('D','F','P','K','H','X','C','B'))]
  for di,w0 in w.groupby('dx'):
   for name,z in list(w0.groupby('zona'))+[('Todos',w0)]:
    gc=z.groupby('case_ID')[keys].median()
    for col in keys:
     ar=gc[col]
     means.append(dict(origen=serie,nm=r*100,dx=di,campo=name,medida=col,n=len(ar),campos=len(z),media_log=ar.mean(),sd=ar.std(),mediana=np.exp(ar.median()) if not col.startswith('X') else ar.median()))
  for t in TESTS+OTROS:
   z,par=contraste(w,t)
   if len(z)<4:continue
   if serie=='fig1' and t in TESTS:per=automatic(z,'dx',keys,par)
   else:per=None
   for j,name in enumerate(keys):
    rr=estimar(z,par,name)
    row0=dict(serie=serie,nm=r*100,contraste=t,y=name,**rr,**(scale(rr) if not name.startswith('X') else {}))
    if per is not None:row0.update(p_perm=per.p_perm.iat[j],perm_n=per.repeticiones.iat[j],perm_exacta=per.exacta.iat[j])
    out.append(row0)
   if t not in TESTS+['EA_todos','EA_placa_ovillo']:continue
   for stat in ['median','mean']:
    z,par=contraste(w,t,stat)
    for adj in ([] if par else [['age','mujer','PMI','thick'],['age','mujer','PMI','thick','e4']])+[[],['thick']]:
     if adj and (len(z)<=len(adj)+3 or (z[adj].std()<1.e-6).any()):continue
     for y in ['B','Dpre','Dpost','Fpre','Fpost','K','P','Ppre','Ppost','BF','BP']:
      rr=estimar(z,par,y,adj)
      extra.append(dict(serie=serie,nm=100*r,contraste=t,resumen=stat,ajuste=' + '.join(adj) or 'sin',y=y,**rr,**scale(rr)))
    if stat=='mean':
     comp={k:estimar(z,par,k)['b'] for k in ['Dpre','Dpost','K','P','B']}
     assert abs(comp['P']-comp['K']-comp['Dpre']-comp['Dpost'])<1.e-10
     heat.append(dict(serie=serie,nm=100*r,contraste=t,n=len(z),**comp))
   for g in ['E4','sinE4']:
    for y in ['B','Dpre','Dpost','K']:
     row0=row(w,t,y,r,grupo=g,origen=serie)
     if row0:env.append(row0)
 results=pd.DataFrame(out)
 save(results,'edi_variables')
 save(extra,'edi_ajustes');save(heat,'edi_descomponer');save(means,'edi_grupos');save(env,'edi_apoe')
 main=results.loc[results.y.eq('B')&results.serie.eq('fig1')&results.contraste.isin(TESTS)].copy()
 main['holm']=holm(main.p);main['holm_perm']=holm(main.p_perm)
 save(main,'edi_lados')
 print(report(main,'contraste n cambio cambio_li cambio_ls p p_perm holm_perm holm concordantes'))
 print(report(results.loc[results.y.isin(['Dpre','Dpost','P','Fpre','Fpost','K','BF','BP'])&results.serie.eq('fig1')&results.contraste.isin(TESTS)],'contraste y cambio p p_perm',3))
if __name__=='__main__':do()
