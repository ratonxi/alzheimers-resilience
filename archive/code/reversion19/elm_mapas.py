from elm_membrana import *
from par_placas import inputs,eo25,recorded,CORE0
KEYS=list(dict.fromkeys(PRF+['trio_mit','trio_atp5','trio_trans_interna','mit_presin','mit_resto','trio','SLC25_disponibles_mit']+COM))
def all4(x,sens=True):
 u,cv=allscores(x,sens);v,c=flux(x,sens);f,g=membranes(x,sens)
 cv.update(c);cv.update(g)
 d=pd.concat([u,v,f],axis=1)
 assert d.columns.is_unique and np.isfinite(d.values).all() and set(cv)==set(d)
 return d,cv
def testing():
 m,e=read_raw();z=e.dropna(axis=1)
 v,cv=all4(z,False)
 rows=[]
 for q in v:
  rows.append(dict(senal=q,**cv[q],**calc(v[q].values,m)))
 y=pd.DataFrame(rows)
 for val in ['p_signo_max','AT8_p','GVD_p']:
  y['q_'+val]=bh(y[val])
 save(y,'elm_gvd')
 print(report(y[y.senal.isin(KEYS)],'senal b_min b_max p_signo_max AT8_b AT8_p GVD_b GVD_p',4),flush=True)
 x=scoped()
 rows=[]
 for cond in ['t','g']:
  s=x[x.index.get_level_values('group').isin(['c',cond])].dropna(axis=1)
  assert (s.index.get_level_values('group')[0::2]=='c').all()
  z,cv=all4(s,True)
  w=stats_set(z,cond,False).join(pd.DataFrame(cv).T)
  rows.append(w.assign(grupo=cond).rename_axis('senal').reset_index())
 a=pd.concat(rows,ignore_index=True);a['q']=bh(a.p7)
 save(a,'elm_gvb')
 print(report(a[a.senal.isin(KEYS)],'grupo senal b p7 p14 p_sin_parejas q'),flush=True)
@lru_cache(None)
def mapset(year):
 if year==2026:
  raw,a,b,c,h=inputs()
  d,qa,qb,_=recorded()
  assert d.dx.equals(raw.dx)
  valid=d.alta
  d=d[valid].copy()
  sel=d.index;ad=d.dem.eq(1)
  pairs=sel
 elif year==2025:
  m,a,b,c,h=eo25()
  d=pd.DataFrame({'dx':m},index=a.index)
  d=d[d.dx.isin(['LOAD','Control'])].copy()
  sel=d.index;ad=d.dx.eq('LOAD')
  d['dem']=ad.astype(int)
  pairs=d.index[ad]
 else:raise ValueError(year)
 assert a.columns.equals(b.columns) and a.columns.equals(c.index) and a.index.equals(b.index)
 cols=c.index[(~c.gen.duplicated(keep=False))&c.gen.notna()&a.loc[pairs].notna().all()&b.loc[sel].notna().all()]
 x=a.loc[pairs,cols].set_axis(c.gen[cols],axis=1);y=b.loc[sel,cols].set_axis(c.gen[cols],axis=1)
 assert np.isfinite(x.values).all() and np.isfinite(y.values).all() and x.columns.is_unique
 if year==2026:
  for u,v in [(x,qa),(y,qb)]:
   assert np.allclose(u.VGF,v.loc[u.index,'VGF'])
 return d,x,y
def plaquetas():
 rows=[];sens=[];cvall=[]
 for yr in [2026,2025]:
  d,x,y=mapset(yr)
  w,cv=all4(pd.concat([x,y],ignore_index=True),True)
  for k,o in cv.items():cvall.append(dict(serie=yr,senal=k,**o))
  a=w.iloc[:len(x)].set_axis(x.index);b=w.iloc[len(x):].set_axis(y.index)
  pair=a-b.loc[a.index]
  print(yr,x.shape,y.shape,'SLC',x.columns[x.columns.str.startswith('SLC25')].tolist(),flush=True)
  def one(q,tag,main):
   for k in q:
    c=exact_change(q[k])
    rows.append(dict(serie=yr,senal=k,comparacion=tag,principal=main,b=c['b'],n=len(q),li=np.log2(1+c['li']/100),ls=np.log2(1+c['ls']/100),p=c['p'],pt=c['pt'],pr=c['pw'],cambio=c['porc'],pos=c['positivos'],omi_min=c['omit_min'],omi_max=c['omit_max']))
  one(pair,'intra',True)
  if yr==2026:
   for label,idx in d.groupby('dx').groups.items():one(pair.loc[idx],'intra_'+label,False)
  for tag,q in [('placa',a),('entorno',b),('diferencia',pair)]:
   if yr==2025 and tag!='entorno':continue
   assert d.index.equals(q.index)
   for k in q:
    z=d.join(q[k].rename('medida'))
    rr=regress(z,'dem','medida')
    p=q[k][d.dem==1].values;r=q[k][d.dem==0].values
    t=stats.ttest_ind(p,r,equal_var=False)
    assert np.isclose(p.mean()-r.mean(),rr['b'])
    rows.append(dict(serie=yr,senal=k,comparacion=tag,principal=tag!='diferencia',n1=len(p),b=rr['b'],n=rr['n'],li=rr['li'],ls=rr['ls'],p=rr['p'],pt=t.pvalue,pr=stats.mannwhitneyu(p,r).pvalue,cambio=scale(rr,np.log(2))['cambio'],omi_min=rr['omite_min'],omi_max=rr['omite_max']))
    if yr==2026 and k in KEYS+['dos_centro_abajo','dos_centro_arriba','dos_abajo','dos_arriba']:
     for model,adj in [('covars',CORE0),('patologia',CORE0+['braak','cerad']),('otros',CORE0+['lewy','tdp','arteriolas','macro','micro','caa'])]:
      rr=regress(z,'dem','medida',adj)
      sens.append(dict(serie=yr,senal=k,comparacion=tag,modelo=model,**rr,**scale(rr,np.log(2))))
 v=pd.DataFrame(rows)
 for s in [PRF,['trio_mit'],['mit_presin','mit_resto'],['tmem']]:
  i=v.senal.isin(s)&v.principal;n=i.sum()
  assert n<=5*len(s)
  if n:v.loc[i,'holm']=holm(list(v.loc[i,'p'])+[1.]*(len(s)*5-n))[:n]
 v['q']=bh(v.p)
 save(v,'elm_mapas');save(cvall,'elm_mapas_cobertura')
 z=pd.DataFrame(sens);z['q']=bh(z.p);save(z,'elm_mapas_sens')
 print(report(v[v.principal&v.senal.isin(KEYS)],'serie comparacion senal n b p pr holm q'),flush=True)
 return v
if __name__=='__main__':plaquetas();testing()
