from auditar_tamano import *
def both():
 raw=pd.read_parquet(C/'cognicion_larga.parquet')
 ndata=pd.read_parquet(C/'pub_n_cap.parquet')
 z=raw.merge(ndata[['proteina','rasgo','n_compatible','p_limite']],on=['proteina','rasgo'],validate='one_to_one').rename(columns={'n_compatible':'fila'})
 ref=tab('larga_ANOVA4')
 assert len(ref)==51 and z.rasgo.nunique()==51
 z=z.merge(ref[['rasgo','n_compatible']],on='rasgo',validate='many_to_one').rename(columns={'n_compatible':'rasgo_5'})
 z['menor']=np.maximum(3,z.fila+z.rasgo_5-572)
 z['mayor']=np.minimum(z.fila,z.rasgo_5)
 assert (z.menor<=z.mayor).all()
 z['p_mayor']=pt(z.r,z.mayor)
 z['p_menor']=pt(z.r,z.menor)
 z['insuficiente']=(z.fila+z.rasgo_5-572)<3
 z.loc[z.insuficiente,'p_menor']=1.
 keys=['','_limite','_mayor','_menor']
 for k in keys[1:]:
  z['q'+k]=z.groupby('rasgo',sort=False)['p'+k].transform(lambda s:bh(s.values))
 for k,m in zip(keys,keys[1:]):assert (z['p'+k]-z['p'+m]).max()<1.e-10 and (z['q'+k]-z['q'+m]).max()<1.e-10
 z['q_todas']=bh(z.p)
 z['q_todas_limite']=bh(z.p_limite)
 z['q_todas_mayor']=bh(z.p_mayor)
 z['q_todas_menor']=bh(z.p_menor)
 z.to_parquet(C/'larga_intervalos.parquet',index=False)
 out=[];un=[]
 for lab,v in z.groupby('rasgo'):
  tmp=dict(rasgo=lab,n=v.n.iloc[0],nS5=v.rasgo_5.iloc[0],cota_puntual=v.menor.eq(v.mayor).sum(),sin_inf=v.insuficiente.sum(),no_posible=(v.fila>v.n).sum(),n_supera=(v.fila>v.rasgo_5).sum())
  for k in keys:
   for label in ['p','q','q_todas']:
    tmp[label+k]=v[label+k].lt(.05).sum()
  out.append(tmp)
 for level,t in [('todo',z),('13',z[z.rasgo.str.contains('mglia|age_first')]),('ITG',z[z.rasgo.str.endswith('_it')]),('demas',z[~z.rasgo.str.contains('mglia|age_first')])]:
  for key in keys:
   zz=t[t['q'+key].lt(.05)]
   un.append(dict(grupo=level,modelo=key or 'publicado',n=len(t),p_nominal=t['p'+key].lt(.05).sum(),total=len(zz),proteinas=zz.proteina.nunique(),q_familia_bloque=(bh(t['p'+key])<.05).sum(),q_familia51=t['q_todas'+key].lt(.05).sum()))
 save(out,'larga_limites');save(un,'larga_global')
 f=z[z.rasgo.str.endswith('_it')]
 save(z[z.gen.isin(covers())|z.q_mayor.lt(.05)&z.rasgo.str.contains('mglia|age_first')|z.dos.le(10)],'larga_detalle')
 print(report(pd.DataFrame(un).query("grupo!='demas'")))
 print(report(pd.DataFrame(out).query("rasgo in ['cogng_random_slope','mglia123_it','mglia23_it','mglia3_it','age_first_ad_dx']"),'rasgo n nS5 cota_puntual q q_limite q_mayor q_menor'))
 print(f[f.q_mayor.lt(.05)].groupby('rasgo').gen.agg(list).to_dict())
 print(report(f.query('gen in ["NRN1","PAFAH1B3","VGF","TRAPPC3","TMEM30A"]').sort_values("p"),'gen rasgo r fila p q q_limite q_mayor q_menor'))
 return z
def union(z):
 m=tab('trayectoria_externa',A/'res')
 q=z[z.rasgo.eq('cogng_random_slope')]
 counts=[];out=[]
 for a,e in m.groupby('ajuste'):
  d=q.merge(e.drop(columns='gen'),on='proteina',how='inner',validate='one_to_one')
  both=(np.sign(d.r)==np.sign(d.beta_Banner))&(np.sign(d.r)==np.sign(d.beta_BLSA))
  for col in ['p','p_limite','p_mayor','p_menor']:
   u=d[['gen','proteina','r','p_Banner','p_BLSA','beta_meta','q_pub_meta']].copy()
   u['ajuste']=a;u['variante']=col;u['p_R']=d[col]
   u['conj']=np.where(both,np.maximum.reduce([d[col],d.p_Banner,d.p_BLSA]),1)
   u['q_conj']=bh(u.conj);u['orden']=stats.rankdata(u.conj,method='min')
   counts.append(dict(ajuste=a,variante=col,m=len(d),coinciden=both.sum(),p05=(u.conj<.05).sum(),q05=(u.q_conj<.05).sum(),min_q=u.q_conj.min(),primero=u.iloc[u.conj.values.argmin()].gen))
   out.append(u[u.orden.le(20)|u.gen.isin(covers())])
 save(counts,'larga_triple');save(pd.concat(out,ignore_index=True),'larga_triple_datos')
 print(report(pd.DataFrame(counts)))
if __name__=='__main__':union(both())
