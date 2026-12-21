from rosmap_puente import *
from programas import INH,EXC
from rosmap_sst import holm
import itertools
def pull():
 ages=base+conds+['rin','ph','pmi','ab_DFC','ab_MTG','tau_DFC','tau_MTG']
 t=P.loc[ids,ages].copy()
 z={}
 for area,group in L.groupby('Brain Region'):
  method=group.groupby('method').n.sum().idxmax()
  g=totals(group[group.method==method]).reindex(t.index)
  assert len(g)==47
  z[area]=(method,g)
  g=g.loc[(g.N>=1000)&(g.I>=100)]
  t[area]=np.log(g.Sst.mask(g.Sst==0,.5)/g.I)
  t[area+'_n']=np.log(g.N)
  t[area+'_i']=np.log(g.I)
  t[area+'_p']=np.log(g.Pvalb.mask(g.Pvalb==0,.5)/g.I)
 return t,z
def primary(t,z):
 rows=[];sec=[];counts=[];pcount=[]
 rng=np.random.default_rng(411)
 for area,(method,g) in z.items():
  g0=g[(g.N>=1000)&(g.I>=100)]
  counts.append([area,method,g.N.notna().sum(),len(g0),int(g0.N.sum()),int(g0.I.sum()),int(g0.Sst.sum()),int((g0.Sst==0).sum()),g0.I.median()])
  gg=t.loc[g0.index]
  if len(g0)>=12:
   dist=multi(gg,base,[area],conds,B=9999,seed=int(rng.integers(100000)))
   for y in conds:
    h=single(gg,gg[area],base,y)
    arr=dist[area,y]
    u=arr[1:];u=u[np.isfinite(u)]
    assert np.isclose(arr[0],h['r'])
    lo,hi=np.quantile(u,[.025,.975])
    rows.append(dict(region=area,tecnica=method,variable=y,**h,r_li=lo,r_ls=hi,validas=len(u)))
  for k in INH+EXC:
   den='I' if k in INH else 'E'
   v=g[(g.N>=1000)&(g[den]>=100)]
   w=v[k] if k in v else pd.Series(0.,index=v.index)
   use=len(w)>=12 and (w>0).mean()>=.75 and w.median()>=10
   pcount.append([area,method,k,den,len(w),(w>0).sum(),w.median(),use])
   if not use:continue
   x=np.log(w.mask(w==0,.5)/v[den])
   for y in conds:
    h=single(t.loc[v.index],x,base,y)
    sec.append(dict(region=area,tecnica=method,tipo=k,grupo=den,variable=y,**h))
 a=pd.DataFrame(rows);b=pd.DataFrame(sec)
 for s in [a,b]:
  s['p_holm']=holm(s.p.to_numpy())
  s['q']=stats.false_discovery_control(s.p.to_numpy())
  s['puesto']=s.p.rank(method='min').astype(int)
 save(pd.DataFrame(counts,columns='region tecnica disponibles n neuronas inhibidoras sst ceros mediana_i'.split()),'regional_muestra')
 save(pd.DataFrame(pcount,columns='region tecnica tipo grupo disponibles con_senal mediana incluir'.split()),'regional_cobertura')
 save(a,'regional_sst');save(b,'regional_tipos')
 print(a[['region','variable','n','r','r_li','r_ls','p','p_holm','q','mejora']].round(4).to_string(index=False),flush=True)
 print('comparaciones',len(b))
 print(b.nsmallest(10,'p')[['region','tipo','variable','n','r','p','p_holm','q']].round(5).to_string(index=False))
def paired(t,z):
 areas=['MTG','DFC','MEC']
 assert all(z[u][0]=='10Xv3.1' for u in areas)
 g=t.dropna(subset=areas)
 m=multi(g,base,areas,conds,B=39999,seed=620)
 tests=[];pairs=[]
 for a,b in itertools.combinations(areas,2):
  for y in conds:
   u=m[a,y];v=m[b,y];delta=u-v
   bounds=np.quantile(delta[1:],[.025,.975,.025/6,1-.025/6])
   tests.append([a,b,y,len(g),u[0],v[0],delta[0],*bounds])
   for source,ref in [(a,b),(b,a)]:
    k=single(g,g[source],base+[ref],y)
    pairs.append(dict(region=source,otra=ref,variable=y,modelo='mutuo',**k))
   k=single(g,g[a]-g[b],base,y)
   pairs.append(dict(region=a,otra=b,variable=y,modelo='diferencia',**k))
 v=pd.DataFrame(tests,columns='region_a region_b variable n r1 r2 dif li ls li_6 ls_6'.split())
 w=pd.DataFrame(pairs);w['p_holm']=holm(w.p.to_numpy());w['q']=stats.false_discovery_control(w.p.to_numpy())
 save(v,'regional_trio');save(w,'regional_mutuo')
 print(v.round(4).to_string(index=False))
 print(w.query("region=='MTG' and variable=='memoria'")[['region','otra','variable','modelo','n','r','p','p_holm','q','mejora']].round(4).to_string(index=False))
def paired_extra(t):
 g=t.dropna(subset=['MTG','DFC']).copy()
 q=base+['rin','ph','pmi']
 l=['ab_DFC','ab_MTG','tau_DFC','tau_MTG']
 for k in l:g[k]=np.log(g[k]+.01)
 cfg={'base':base,'calidad':q,'locales':base+l,'todo':q+l,'recuentos':base+['MTG_n','MTG_i','DFC_n','DFC_i'],'pvalb':base+['MTG_p','DFC_p']}
 out=[]
 for label,w in cfg.items():
  h=g.dropna(subset=w)
  a=multi(h,w,['MTG','DFC'],conds,B=9999,seed=399)
  for y in conds:
   delta=a['MTG',y]-a['DFC',y]
   diff=single(h,h.MTG-h.DFC,w,y)
   leave=[]
   for ix in range(len(h)):
    u=h.iloc[np.arange(len(h))!=ix]
    mat=matrix(u,w);M=u[['MTG','DFC',y]].to_numpy()
    r=np.corrcoef((M-mat@np.linalg.lstsq(mat,M,rcond=None)[0]).T)
    leave.append(r[0,-1]-r[1,-1])
   lo,hi=np.quantile(delta[1:],[.025,.975])
   out.append([label,y,len(h),a['MTG',y][0],a['DFC',y][0],delta[0],lo,hi,min(leave),max(leave),diff['r'],diff['li'],diff['ls'],diff['p'],diff['mejora']])
 k=pd.DataFrame(out,columns='ajuste variable n r1 r2 dif li ls sin_min sin_max r_contraste beta_li beta_ls p mejora'.split())
 k['q']=stats.false_discovery_control(k.p.to_numpy())
 save(k,'regional_pareado')
 print(k.query("variable=='memoria'").round(4).to_string(index=False))
if __name__=='__main__':
 t,z=pull();primary(t,z);paired(t,z);paired_extra(t)
