from r6_granulos import *
from itertools import product
from scipy.special import comb
# La pendiente residual es lineal en cada log2 de recuento individual.
def bounds(raw,L,lo,hi,positive):
 z=raw==0
 l=np.log2(np.where(z,lo,raw+positive))
 u=np.log2(np.where(z,hi,raw+positive))
 bot=(np.where(L>=0,l,u)*L).sum()
 top=(np.where(L>=0,u,l)*L).sum()
 assert bot<=top+1.e-10
 if z.sum()<=8:
  scores=[]
  for t in product([lo,hi],repeat=int(z.sum())):
   y=l.copy()
   y[z]=np.log2(t)
   scores.append((L*y).sum())
  assert np.allclose([bot,top],[min(scores),max(scores)],atol=1.e-9)
 return bot,top
def normscore(H,x,v):
 h=x@H/(x@H@x)
 b=h@v
 r=unit(H@stats.rankdata(x))@unit(H@stats.rankdata(v))
 return b,r
def core():
 a=[];b=[];c=[]
 for (group,series),dd in getdata().items():
  for lab in WAYS:
   t=mixture(series,dd,lab)
   if not t:continue
   d,cc,z,meta,(H,r,x)=t
   raw=[];counts=[];coeff=[]
   for i,wi in WAYS[lab].items():
    cnt=dd[i][2].loc[d.index,G+V]
    raw.append(cnt.values)
    counts.append(np.column_stack([cnt[k].sum(axis=1) for k in [G,V]]))
    coeff.extend([wi/len(G)]*len(G)+[-wi/len(V)]*len(V))
   raw=np.hstack(raw);counts=np.hstack(counts)
   h=x@H/(x@H@x)
   L=h[:,None]*np.array(coeff)[None,:]
   rem=raw.min(axis=1)>0
   assert rem.sum()==meta['completas']
   main_b=h@z[BASE]
   assert np.allclose(main_b,(np.log2(raw+.5)*L).sum())
   span=6 if series in SERIES[:2]else 1
   labels=dict(serie=series,bloque=group,clase=lab,rango=span,n=len(d),completas=int(rem.sum()),ceros=int((raw==0).sum()),x0=float((~rem[x==x.min()]).mean()),x1=float((~rem[x==x.max()]).mean()))
   for lo,hi,pc in [(.5,.5,.5),(.1,1,.5),(.1,1.,0),(.01,2.,0),(.0001,2.,0)]:
    bot,top=bounds(raw,L,lo,hi,pc)
    a.append(dict(**labels,lo=lo,hi=hi,pc=pc,b=main_b,menor=bot,mayor=top,signo_forzado=top<0,cambio_max=100*np.expm1(top*np.log(2)*span)))
   sign=np.array([v*j for v in WAYS[lab].values() for j in [1,-1]])
   assert np.allclose(np.log2(counts+.5)@sign,z.suma)
   small=counts.min(axis=1)>0
   for mode,mask,fn in [('principal',np.ones(len(d),bool),lambda m:z[BASE].values[m]),('suma_directa',small,lambda m:np.log2(counts[m])@sign),('miembros',rem,lambda m:np.log2(raw[m])@coeff),('miembros_pc',rem,lambda m:np.log2(raw[m]+.5)@coeff),('solo_ceros',np.ones(len(d),bool),lambda m:(raw[m]==0).sum(axis=1)),('deteccion',np.ones(len(d),bool),lambda m:(raw[m]>0)@coeff)]:
    if mask.sum()<4:continue
    M,df=component(d.loc[mask],cc)
    xc=x[mask]
    if df<1 or np.linalg.norm(M@xc)<1.e-6:continue
    v=fn(mask);s,rr=normscore(M,xc,v)
    p=2*stats.t.sf(abs(rr)*np.sqrt(df/max(1-rr**2,1.e-14)),df)
    b.append(dict(**labels,metodo=mode,usados=int(mask.sum()),df=df,b=s,r=rr,p=p,z=-np.sign(rr)*ndtri(max(1.e-14,p)/2),cambio=100*np.expm1(s*span*np.log(2)) if mode not in ['solo_ceros','deteccion']else np.nan))
   c.append(dict(**labels,menor_suma=int(counts.min()),cero_suma=int((counts==0).sum()),minimo=int(raw.min()),low1=int((raw<=1).sum())))
 a=pd.DataFrame(a);b=pd.DataFrame(b);c=pd.DataFrame(c)
 e=[]
 for (met,lab,g),u in b.groupby(['metodo','clase','bloque']):
  w=np.sqrt(u.usados);t=w@u.z/np.linalg.norm(w)
  e.append(dict(metodo=met,clase=lab,bloque=g,series=len(u),n=u.usados.sum(),neg=(u.r<0).sum(),b_neg=(u.b<0).sum(),z=t,p=2*ndtr(-abs(t))))
 e=pd.DataFrame(e)
 for v,k in zip([a,b,c,e],['limites','detalle','sumas','meta']):save(v,'r6_gran_ceros_'+k)
 print(report(e[e.clase=='S-E'],'metodo bloque series n neg b_neg z p',7))
 print(a[a.clase.eq('S-E')].groupby(['lo','hi','pc']).signo_forzado.sum())
 print(report(c[c.clase=='S-E'],'serie n completas ceros x0 x1 menor_suma cero_suma',3))
if __name__=='__main__':core()
