from r6_nuevas_paneles import *
from r6_tres_otras import PRIMARY
OMIT=['SST','VGF','NRXN3']
def arrive(d,t,w,uk):
 if uk:v,cc=design(d,[0,1,9],'dx')
 else:v=d.assign(x=d.dx.eq('AD').astype(float),dep_r=d.dep.rank());cc=['dep_r']
 z=w.loc[v.index]
 b,r=coeffs(v,cc,z.values)
 full=regress(v.assign(signal=z.mean(axis=1)),'x','signal',cc)
 assert np.isclose(b.mean(),full['b'])
 return v,cc,z,b,r,full
def other(z,t,idx):
 # Para cada posición, restar la media exacta de sus sustitutos en los 9.999 paneles emparejados.
 out={}
 for i,(k,r)in enumerate(t.iterrows()):
  jj,counts=np.unique(idx[1:,i],return_counts=True)
  mean=sum(w*(z[c].iloc[:,jj].values@counts)/counts.sum() for c,w in W[r.clase].items())
  out[k]=mean*np.sign(r.z)
 return pd.DataFrame(out,index=next(iter(z.values())).index)
def robust(k,tag,t,d,w):
 v,cc,z,b,r,fit=arrive(d,t,w,k=='297004')
 ff=t.copy();ff['b']=b;ff['r']=r
 ff=ff.assign(serie=k,version=tag)
 assert np.array_equal(t.index,z.columns)
 df=[];out=[]
 masks={'todos':np.ones(len(t),bool),'sin_3':~t.gen.isin(OMIT),'sin_modelo':t.clasificadores.eq(0),'abundantes':t.minima.ge(10),'filtro':t.minima.ge(10)&t.clasificadores.eq(0)&~t.gen.isin(OMIT),'sin_3_modelo':t.clasificadores.eq(0)&~t.gen.isin(OMIT)}
 for label,mask in masks.items():
  g=ff[mask];h=g.groupby('gen').b.sum().sort_values(ascending=False)
  if len(g)<3:continue
  # Cada gen contribuye la suma, no el promedio, de sus apariciones y se retira de una vez.
  total=h.sum()
  seq=np.r_[0,h.to_numpy().cumsum()]
  bad=np.flatnonzero(total-seq<=1.e-12)
  j=int(bad[0])if len(bad)else len(h)
  a=regress(v.assign(y=z.loc[:,g.index].mean(axis=1)),'x','y',cc)
  assert np.isclose(a['b'],total/len(g))
  # Recalcular desde datos de partida a ambos lados de la cota.
  for r0 in set([max(0,j-1),j,1,min(3,len(h)-1)]):
   u=g[~g.gen.isin(h.index[:r0])]
   if not len(u):continue
   ctrl=regress(v.assign(y=z.loc[:,u.index].mean(axis=1)),'x','y',cc)
   assert abs(ctrl['b']-(total-seq[r0])/len(u))<1e-8
   if r0==j:assert ctrl['b']<1e-10
   elif j and r0==j-1:assert ctrl['b']>0
   out.append(dict(serie=k,version=tag,grupo=label,quitados=r0,n_genes=u.gen.nunique(),**ctrl))
  df.append(dict(serie=k,version=tag,grupo=label,terminos=len(g),genes=len(h),favor_gen=int((h>0).sum()),primero=h.index[0],maximo=h.iloc[0]/total,por_3=h.head(3).sum()/total,necesarios=j,agotados=int(j==len(h)),orden='|'.join(h.index[:min(j,6)]),**a))
 return df,out,ff
def run0():
 rows=[];sens=[];per=[]
 for k,(a,b,c) in PRIMARY.items():
  q,x=load(k,allg=True);uk=k=='297004'
  d,z,low=rowset(q,x,[0,1,9],a,'autor'if uk else'modelo',10 if uk else 5,[b,c])
  _,t,base=signals(z,low)
  h,idx,ng,nmin=controls(k,x.columns)
  v=t.loc[h.index];u=base[h.index]
  delta=u-other(z,h,idx)
  for key,table,w in [('entero',t,base),('menor',v,u),('resta',v,delta)]:
   l,ls,y=robust(k,key,table,d,w)
   rows+=l;sens+=ls;per.append(y)
  print(k,len(t),len(v),flush=True)
 f=pd.DataFrame(rows);g=pd.DataFrame(sens);q=pd.concat(per,ignore_index=True)
 z=tab('r6_nuevas_paneles');z=z[z.principal].set_index('serie')
 for k,n in [('resta','b'),('menor','b_real')]:
  u=f[f.version.eq(k)&f.grupo.eq('todos')].set_index('serie').loc[z.index]
  assert np.allclose(u.b,z[n])
 f['holm5']=f.groupby(['version','grupo']).p.transform(holm)
 f['q_global']=bh(f.p)
 save(f,'r6_robusto');save(g,'r6_robusto_limite');save(q,'r6_robusto_aporte')
 print(report(f[f.grupo.isin(['todos','filtro'])&f.version.ne('menor')],'serie version grupo genes favor_gen primero maximo necesarios b p holm5',4))
if __name__=='__main__':run0()
