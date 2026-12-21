from comun import P,L,T,S,ids,totals,read,save,R,np,pd,stats
from rosmap_sst import single,matrix
base=['edad','mujer','braak','cerad']
conds=['memoria','casi']
def setup():
 t=P.loc[ids,base+conds+['tau_MTG','ab_MTG','tau_DFC','ab_DFC','rin','pmi','ph']].copy()
 for r in ['MTG','DFC']:
  a=totals(L[(L['Brain Region']==r)&L.method.eq('10Xv3.1')]).reindex(t.index)
  assert (a.Sst.dropna()>0).all()
  for prefix,g in [('atlas',a),('ambos',T[r].reindex(t.index))]:
   for k in ['Sst','I','N','Sst Chodl','Pvalb']:
    t['_'.join([prefix,r,k.replace(' ','')])]=g[k].astype(float)
  for prefix,kind in [('atlas','atlas'),('ambos','ambos'),('chodl','atlas')]:
   k=prefix+'_'+r+'_'
   g=t[[kind+'_'+r+'_'+i for i in ['Sst','I','N','SstChodl','Pvalb']]].copy()
   g.columns=['s','i','n','c','p']
   num=g.s+g.c if prefix=='chodl' else g.s
   t[k+'total']=np.log(num/g.n);t[k+'dentro']=np.log(num/g.i);t[k+'inhibidoras']=np.log(g.i/g.n)
   assert np.allclose(t[k+'total'],t[k+'dentro']+t[k+'inhibidoras'],equal_nan=True)
   t[k+'pv']=np.log(g.p/g.i)
 return t
def multi(t,terms,cols,ys,B=9999,seed=2178):
 n=len(t)
 C=matrix(t,terms);D=np.column_stack([C,t[cols+ys].to_numpy(float)])
 # En cada remuestreo se recalculan los residuos del ajuste por edad, sexo y lesiones.
 k=len(terms)+1;l=len(cols)
 def part(ix):
  a=D[ix];g=a.transpose(0,2,1)@a
  cross=g[:,k:,:k]
  M=g[:,k:,k:]-cross@np.linalg.pinv(g[:,:k,:k],rcond=1e-12)@g[:,:k,k:]
  diag=np.diagonal(M,axis1=1,axis2=2)
  dd=np.sqrt(np.maximum(diag,0))
  prod=dd[:,:l,None]*dd[:,None,l:]
  valid=(dd[:,:l,None]>1.e-6)&(dd[:,None,l:]>1.e-6)
  val=np.divide(M[:,:l,l:],prod,where=valid,out=np.full_like(prod,np.nan))
  # Al repetir una muestra muy pequeña pueden desaparecer grados de libertad.
  # Los remuestreos sin variación residual no admiten una correlación.
  return np.where(np.abs(val)<=1.0000001,np.clip(val,-1.,1.),np.nan)
 rng=np.random.default_rng(seed)
 stacks=[part(np.arange(n)[None,:])]
 for lo in range(0,B,600):
  stacks.append(part(rng.integers(0,n,size=(min(600,B-lo),n))))
 draws=np.concatenate(stacks,axis=0)
 return {(x,y):draws[:,j,i] for i,y in enumerate(ys) for j,x in enumerate(cols)}
def bench(g,tag,expr,terms,rows,deltas):
 f=g.dropna(subset=['atlas_MTG_total','atlas_DFC_total']+terms+conds)
 assert len(f)>=40
 prefixes=['atlas','ambos','chodl'] if tag=='pareadas' else ['atlas']
 keys=[k+'_'+r+'_'+den for k in prefixes for r in ['MTG','DFC'] for den in ['total','dentro','inhibidoras','pv']]
 a=multi(f,terms,keys,conds)
 for k in keys:
  mode,r,d=k.split('_')
  for y in conds:
   v=single(f,f[k],terms,y)
   vec=a[k,y]
   assert abs(vec[0]-v['r'])<1.e-7 and np.all(np.isfinite(vec))
   lo,hi=np.quantile(vec[1:],[.025,.975])
   rows.append(dict(casos=tag,metodo=mode,region=r,medida=d,variable=y,ajuste=expr,**v,r_li=lo,r_ls=hi))
 def pair(comparison,origin,s0,s1):
  delta=a[s0]-a[s1]
  lo,hi=np.quantile(delta[1:],[.025,.975])
  deltas.append([tag,expr,comparison,origin,len(f),s0[0],s0[1],s1[0],s1[1],a[s0][0],a[s1][0],delta[0],lo,hi])
 for r in ['MTG','DFC']:
  for y in conds:
   pair('denominador',r+'_'+y,('atlas_'+r+'_total',y),('atlas_'+r+'_dentro',y))
  for d in ['total','dentro']:
   pair('respuesta',r+'_'+d,('atlas_'+r+'_'+d,'memoria'),('atlas_'+r+'_'+d,'casi'))
 for y in conds:
  for d in ['total','dentro','inhibidoras']:
   pair('region',d+'_'+y,('atlas_MTG_'+d,y),('atlas_DFC_'+d,y))
 pair('conjunto','MTG_total_memoria_menos_DFC_dentro_casi',('atlas_MTG_total','memoria'),('atlas_DFC_dentro','casi'))
def main():
 t=setup();f=t.dropna(subset=['atlas_DFC_total','atlas_MTG_total'])
 out=[];delts=[]
 assert len(f)==44
 bench(f,'pareadas','estadios',base,out,delts)
 bench(f,'calidad','calidad',base+['rin','ph','pmi'],out,delts)
 bench(f,'local','local',base[:2]+['ab_DFC','tau_DFC'],out,delts)
 other=[];part=[]
 for r in ['MTG','DFC']:
  g=t.dropna(subset=['atlas_'+r+'_dentro'])
  for view,w in [('disponibles',g),('pareadas',f)]:
   for y in conds:
    for d in ['total','dentro','inhibidoras']:
     k='atlas_'+r+'_'+d
     other.append(dict(casos=view,region=r,variable=y,medida=d,**single(w,w[k],base,y)))
    for d,e in [('dentro','inhibidoras'),('inhibidoras','dentro')]:
     a='atlas_'+r+'_'+d;b='atlas_'+r+'_'+e
     part.append(dict(casos=view,region=r,variable=y,medida=d,control=e,**single(w,w[a],base+[b],y)))
 m=pd.DataFrame(out)
 auto=m.metodo.eq('atlas')&m.casos.eq('pareadas')&m.medida.isin(['total','dentro','inhibidoras'])
 m.loc[auto,'q']=stats.false_discovery_control(m.loc[auto,'p'].to_numpy())
 m.loc[~auto,'q']=stats.false_discovery_control(m.loc[~auto,'p'].to_numpy())
 save(m,'rosmap_puente')
 v=pd.DataFrame(delts,columns='casos ajuste contraste par n medida_a respuesta_a medida_b respuesta_b r1 r2 dif li ls'.split())
 save(v,'rosmap_pares');save(pd.DataFrame(other),'rosmap_regiones')
 u=pd.DataFrame(part);u['q']=stats.false_discovery_control(u.p.to_numpy())
 save(u,'rosmap_partes')
 print(m[auto][['region','medida','variable','n','r','r_li','r_ls','p','q','mejora']].round(4).to_string(index=False))
 print(v.query("casos=='pareadas'")[['contraste','par','r1','r2','dif','li','ls']].round(4).to_string(index=False))
 print(u.query("casos=='pareadas'")[['region','medida','variable','n','r','p','q','mejora']].round(4).to_string(index=False))
if __name__=='__main__':main()
