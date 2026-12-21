"""Independent scalar recheck of all primary within-list cosines and hidden/visible comparisons."""
from pal74_matrices import *
def conventional(q):
 # Separate reference implementation: explicit stage, band, trimmed value and disjoint valid masks
 hi=q['bands'][:,:,3,0].astype(float);later=q['bands'][:,:,4,0].astype(float)
 x=(hi+later)/2.
 valid=(q['flags'][:,:,3]==0)&(q['flags'][:,:,4]==0)&(hi>0)&(later>0)
 n=x.shape[0]//12;m=x.shape[1]
 a=np.log(np.where(valid,x,1.)).reshape(n,12,m)
 valid=valid.reshape(n,12,m);y=np.full_like(a,np.nan)
 keep=np.ones(m,bool)
 for sl in (slice(6),slice(6,None)):
  for k in range(m):
   row=a[:,sl,k];ok=valid[:,sl,k]
   v=row[ok]
   if 10*len(v)<9*row.size:keep[k]=False;continue
   med=np.median(v);sd=np.median(abs(v-med))*1.4826
   if sd==0:sd=np.std(v)
   w=np.clip(v,med-6*sd,med+6*sd)
   if np.std(w)<=1.e-10:keep[k]=False;continue
   y[:,sl,k][ok]=(w-w.mean())/w.std()
 y[:,:,~keep]=np.nan
 return y,keep
def diff(a,b,x,y,eligible,nmin):
 valid=eligible&np.isfinite(a)&np.isfinite(b)&np.isfinite(x)&np.isfinite(y)
 if valid.sum()<max(nmin,.8*eligible.sum()):return np.nan
 v=np.stack([q[valid]for q in (a,b,x,y)])
 norms=np.sqrt((v**2).sum(1))
 if min(norms)<=1.e-9:return np.nan
 u=v/norms[:,None]
 return .5*np.dot(u[0]-u[1],u[2]-u[3])
def run():
 x=here('internas');v=here('cruces')
 records=[]
 for who,indices in groups0('todas').items():
  current={};session={}
  for i in indices:
   e=info(i);q=loaded(e)
   y,m=conventional(q)
   alt,ok=sample(q,'alta')
   assert np.array_equal(ok,m)
   assert np.allclose(alt.reshape(y.shape),y,equal_nan=True,rtol=1.e-10,atol=1.e-10)
   curr=e['sesion']
   current[curr]=(y,m,e);session[curr]=electrode(i)[0]
   w=x[(x.sesion==curr)&x.igual_paridad]
   for tag,area,mn in [('total',np.ones(len(m),bool),8),('ITG',electrode(i)[2]['ITG'],4)]:
    sel=m&area
    n=n1=0;err=0.
    for t in w.itertuples(index=False):
     a=e['z'][t.l]
     def find(k):
      cue=a['words'][k]
      places=[u for u,b in enumerate(a['pairs'])if cue in b]
      assert len(places)==1
      return places[0]
     r,s=find(t.a),find(t.b)
     assert (r,s)==(t.ia,t.ib)
     z=diff(y[t.l,r],y[t.l,s],y[t.l,6+t.a],y[t.l,6+t.b],sel,mn)
     orig=getattr(t,tag+'_alta')
     assert np.isclose(z,orig,equal_nan=True,atol=1.e-10,rtol=1.e-10)
     n+=1
     if np.isfinite(z):n1+=1;err=max(err,abs(z-orig))
    records.append(dict(tipo='misma',zona=tag,n=n,con_soporte=n1,error=err))
  for (a,b),s in v[v.persona==who].groupby(['sesion','referencia']):
   y,k,e=current[a];r,h,f=current[b]
   pairs=sorted(set(session[a])&set(session[b]));assert len(pairs)>=.8*min(len(k),len(h))
   i=np.array([session[a].index(p)for p in pairs]);j=np.array([session[b].index(p)for p in pairs])
   use=k[i]&h[j]
   n=n1=0;er=0.
   for obs in s.itertuples(index=False):
    row=e['z'][obs.l]
    if obs.tipo=='erronea':continue
    targets=row['targets'if obs.tipo=='oculta'else'words']
    allwords=set(row['targets'][q]for q in (obs.a,obs.b))|set(row['words'][q]for q in (obs.a,obs.b))
    for pos,u,c in ((obs.a,obs.ref1,obs.a1),(obs.b,obs.ref2,obs.a2)):
     assert allwords&set(f['z'][u]['pairs'][c])=={targets[pos]}
    z=diff(r[obs.ref1,obs.a1,j],r[obs.ref2,obs.a2,j],y[obs.l,6+obs.a,i],y[obs.l,6+obs.b,i],use,8)
    assert np.isclose(z,obs.total_alta,equal_nan=True,atol=1.e-10,rtol=1.e-10)
    n+=1
    if np.isfinite(z):n1+=1;er=max(er,abs(z-obs.total_alta))
   records.append(dict(tipo='otra',zona='total',n=n,con_soporte=n1,error=er))
 z=pd.DataFrame(records).groupby(['tipo','zona'],as_index=False).agg(comparaciones=('n','sum'),con_soporte=('con_soporte','sum'),error_max=('error','max'))
 assert z.comparaciones.sum()==3040*12+23525+23526
 print(z.to_string(index=False),flush=True);write(z,'segundo_calculo')
if __name__=='__main__':run()
