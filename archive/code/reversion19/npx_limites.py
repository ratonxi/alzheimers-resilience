from nptxr_datos import *
from vgf_espacio import both_space,link,conjunction,summary
DEF_KEYS=['NPTXR','VGF','TOLLIP','NPTX1','PTPRN','CHGB','SCG2','SCG5','PCSK1N','PLD3','ATG9A','TMEM30A','ATP8A1','GRIA2','CPE']
def bounds(t,x,y,g,linear=False):
 x1,x0=x[g],x[~g];y1,y0=y[g],y[~g]
 xhi=np.maximum(x1,y1);xlo=np.minimum(x0,y0)
 z={}
 i={'en_MCI':x0-y0,'en_AD':x1-y1}
 j={}
 a={'en_MCI':1,'en_AD':1}
 trans=(lambda x:np.exp2(x)) if linear else (lambda x:x)
 for left,A in [('p',x1),('v',y1),('max',xhi)]:
  for right,B in [('p',x0),('v',y0),('min',xlo)]:
   if (left=='max')!=(right=='min'):continue
   tag=left+'_'+right
   ax=trans(A);bx=trans(B)
   a[tag]=-1;i[tag]=ax;j[tag]=bx
   ea,eb=np.nanmean(ax,axis=0),np.nanmean(bx,axis=0)
   z[tag]=ea/eb if linear else np.exp2(ea-eb)
 f=link(t,a,i,j)
 for key,r in z.items():f['decr_'+key]=100*(r-1)
 return f
def search():
 t,x,y,g=both_space(*inputs()[:4])
 results=[];census=[]
 for limit in [.8,1.]:
  keep=(t.nm.ge(limit*(~g).sum())&t.na.ge(limit*g.sum())).to_numpy()
  for linear in [False,True]:
   f=bounds(t[keep].copy(),x[:,keep],y[:,keep],g,linear)
   for label,cc in [('fija',['p_p','v_v','v_p','p_v']),('por_persona',['max_min'])]:
    v=conjunction(f,['en_MCI','en_AD']+cc)
    v['modelo']=label+('_lineal' if linear else '_log');v['cobertura']=limit
    v['extremo']=np.max(v[['decr_'+k for k in cc]],axis=1)
    results.append(v)
    census.append(summary(v,v.modelo.iloc[0],limit))
 w=pd.concat(results,ignore_index=True)
 w.to_parquet(C/'npx_limites.parquet',index=False)
 s=w[(w.orden<=20)|w.gen.isin(DEF_KEYS)]
 save(s,'npx_limites');save(census,'npx_censo')
 print(report(pd.DataFrame(census),'prueba cobertura m pasan_signo p05 q05 bonf lider',5))
 print(report(w.query("modelo=='por_persona_log' and cobertura==.8 and (orden<=10 or gen in ['VGF','NPTXR'])"),'gen orden b_en_MCI b_en_AD extremo p_max_min p_dos q_dos bonf_dos',6))
 print(report(w.query("cobertura==.8 and gen in ['VGF','NPTXR']"),'modelo gen orden extremo p_dos q_dos bonf_dos',6))
def extremes(d,x,y,g,clip=1.):
 # Group 1 can choose the larger observation, group 0 the smaller.
 # clip multiplies all plaque signals before comparing.
 xp=x+np.log2(clip)
 z=np.where(g,np.maximum(xp,y),np.minimum(xp,y))
 return pd.Series(z,index=d.index)
def mm_table():
 rows=[]
 for src,d,u,v,h in sources_npt():
  if src=='2022':continue
  for k in TARGET+['R_flip','lib_flip','PRE','graninas','liberacion','vesiculas','traza','neuronal']:
   if k not in v:continue
   for ref in ['bruto']+([j for j in REFC['PRE']+['RPH3A','SEPT5','STX1A','SCG2','SCG5','CHGB','GRIA2','NPTX1','VGF','NPTXR'] if j!=k and j in u] if k in PRIMARY else []):
    x=u[k] if ref=='bruto' else u[k]-u[ref]
    y=v[k] if ref=='bruto' else v[k]-v[ref]
    for g1,g0 in dg_contrasts(src):
     if src=='2026' and g0=='Control': continue
     jj=d.dx.isin([g0,g1]);z=d[jj].copy()
     z['caso']=z.dx.eq(g1).astype(float)
     z['pla']=x;z['vec']=y
     if g0=='Control':z.loc[z.caso.eq(0),'pla']=z['vec']
     z=z.dropna(subset=['pla','vec'])
     if len(z)<20 or z.caso.nunique()<2:continue
     one=z.caso.eq(1)
     e=extremes(z,z.pla,z.vec,one)
     a=(e-z.vec).abs()
     assert (e[one]>=z.loc[one,'vec']).all() and (e[~one]<=z.loc[~one,'vec']).all()
     for tag,cv in [('simple',[])]+([('ajuste',ADJ)] if src=='2026' else []):
      r=safe_fit(z.assign(y=e),'caso','y',cv)
      if not r:continue
      # In an adjusted regression, negative weights can break the upper bound. Recompute the maximizing endpoints from the FWL weights.
      X=matrix(z.dropna(subset=cv),cv)
      dd=z.dropna(subset=cv)
      c=dd.caso.to_numpy()
      weights=c-X@np.linalg.pinv(X)@c;weights/=weights@c
      best=extremes(dd,dd.pla,dd.vec,weights>0)
      rho=regress(dd.assign(y=best),'caso','y',cv)
      assert np.isclose(weights@best,rho['b']) and rho['b']>=r['b']-1.e-9
      rows.append(dict(fuente=src,contraste=g1+'_'+g0,senal=k,referencia=ref,modelo=tag,
        inversiones=np.sum(((c==1)&(weights<0))|((c==0)&(weights>0))),cota=100*np.expm1(np.log(2)*rho['b']),
        **r,**scale(r,np.log(2))))
 p=pd.DataFrame(rows);save(p,'npx_influencia')
 print(report(p[p.senal.isin(PRIMARY)&p.referencia.eq('bruto')],'fuente senal contraste modelo inversiones cota cambio_li cambio_ls p omite_min omite_max',5))
def main():
 search()
 mm_table()
if __name__=='__main__':main()
