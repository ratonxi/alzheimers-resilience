"""Control exacto de empates y contraste contrafactual de fuga de información del conjunto de entrenamiento.
La unidad de incertidumbre es la persona. Las imágenes se identifican solo dentro de la sesión."""
from d73_base import *
from d73_verificar_otra import core,key
from d73_controles import contrast
from collections import Counter
def design(n,q):
 seq=[np.sort(s)for s in trains(q)]
 area=areas(q)
 if n=='000004':
  l,r,use,match,truth,items,cat=core(q)
  t=q['stim_on_time']
  pre=rate(seq,t[use],-.4,0)
  return [dict(sitio=area,load=0,train=items[l],z=cat[l],a=np.rint(.6*rate(seq,t[l],.2,.8)).astype('int64'),test=items[use],
              u=cat[use],v=rate(seq,t[use],.2,.6),pre=pre,was=truth[use],yes=q['response_value'][use]>=34,actual=np.arange(len(t))[use])]
 t,g,y,k=eligible(n,q)
 ok=valid(n,q,t);l=q['loads'];old=q['probe_in_out']==1;right=q['response_accuracy']==1
 rows=[]
 for loads,train in [([1],k),([2,3],y)]:
  for load in loads:
   use=ok&(l==load)
   if not use.any():continue
   rows.append(dict(sitio=area,load=load,train=q['A'][train],z=g[train,0],a=np.rint(.6*rate(seq,t['A'][train],.2,.8)).astype('int64'),
     test=q['P'][use],u=g[use,3],v=rate(seq,t['P'][use],.2,.6),pre=rate(seq,t['P'][use],-.4,0),was=old[use],yes=(old==right)[use],actual=np.arange(len(l))[use]))
 return rows
def scores(a,z,cat,rm):
 # Input spikes per cell, stimulus categories, category tested, examples (one per row) to remove.
 assert a.ndim==2 and len(a)==len(z)
 keys=np.arange(1,6)
 ct=np.stack([a[z==j].sum(0)for j in keys])
 nf=np.bincount(z,minlength=6)[1:].astype('int64')
 n=len(a)
 tot=a.sum(0)[None,:];ss=(a*a).sum(0)[None,:]
 if rm is not None:
  assert (z[rm]==cat).all()
  nf[cat-1]-=1;n-=1
  ct=np.broadcast_to(ct[None,:,:],(len(rm),5,a.shape[1])).copy()
  ct[:,cat-1]-=a[rm]
  tot=tot-a[rm];ss=ss-a[rm]**2
 else:ct=ct[None,:,:]
 assert nf.min()>0
 common=math.lcm(*map(int,nf));assert common*max(int(ct.max()),1)<2**60
 score=ct*(common//nf)[None,:,None]
 top=score==score.max(1,keepdims=True)
 unique=top.sum(1)==1
 pref=top[:,cat-1]&unique;other=~top[:,cat-1]&unique
 exact=pref.sum(1)*other.sum(1)>0
 A=pref/np.maximum(pref.sum(1,keepdims=True),1)
 B=other/np.maximum(other.sum(1,keepdims=True),1)
 sd=np.sqrt(np.maximum(0,(ss-tot*tot/n)/n))
 c=score.astype(float)/common
 w=(c[:,cat-1]-c.mean(1))/np.maximum(sd,.6)
 w-=w.mean(1,keepdims=True)
 norm=np.sqrt(np.sum(w*w,axis=1));valid=norm>1.e-10
 w/=np.maximum(norm[:,None],1.e-10)
 return dict(binaria=(A-B,exact),continua=(w,valid),favor=(A,exact),otras=(B,exact))
def single(num,r,ps,area):
 ix=r['sitio']==area
 if not ix.any():return []
 a=r['a'][:,ix];z=r['z'];out=[]
 assert len(z)==len(r['train'])
 clean=num!='000469'
 if clean:assert pd.Index(r['train']).is_unique
 for cat in range(1,6):
  jj=np.flatnonzero(r['u']==cat);train=np.flatnonzero(z==cat)
  if not len(jj):continue
  current=r['v'][jj][:,ix];pre=r['pre'][jj][:,ix]
  full=scores(a,z,cat,None)
  active=clean and len(train)>=2
  if active:
   index=pd.Index(r['train'][train]).get_indexer(r['test'][jj]);hit=index>=0
   scales=scores(a,z,cat,train)
   if num=='001187':assert not (r['was'][jj]&hit).any()
   if num=='000004':assert np.array_equal(hit,r['was'][jj])
  else:hit=np.zeros(len(jj),bool)
  for kind,(w,good)in full.items():
   A0=np.zeros_like(current);A1=np.zeros_like(current)
   if active:
    v,y=scales[kind]
    # all alternative same-class exemplars, keeping identical support for both variants
    ok=np.full(len(jj),y.any(),dtype=bool)
    tot=v[y].sum(0);count=y.sum()
    A0[:]=tot/max(count,1)
    A1[:]=A0
    z0=index[hit]
    ok[hit]=(count>=2)&y[z0]
    A1[hit]=v[z0]
    A0[hit]=(tot-v[z0])/max(count-1,1)
   else:ok=np.full(len(jj),False)
   M=[('entera',np.broadcast_to(w,current.shape),np.full(len(jj),good.item()))]
   if active:
    M += [('misma',A0,ok),('ajena',A1,ok),('diferencia',A1-A0,ok)]
    M += [('original_comun',np.broadcast_to(w,current.shape),ok&good),('sin_ejemplo',np.where(hit[:,None],A1,w),ok&good)]
    if num=='001187':M += [('nunca_vista',np.broadcast_to(w,current.shape),(~hit)&good)]
   for how,weight,m in M:
    if kind in ['favor','otras']and how not in ['entera','ajena','misma']:continue
    for win,mat in [('sonda',current),('antes',pre),('resta',current-pre)]:
     if win!='sonda' and (how not in ['entera','misma','ajena','diferencia'] or kind in ['favor','otras']):continue
     value=(weight*mat).sum(1)
     for b in np.flatnonzero(m):
      j=jj[b]
      out.append((num,ps[0],ps[1],area,kind,how,win,r['load'],cat,int(r['actual'][j]),int(r['was'][j]),int(r['yes'][j]),int(hit[b]),value[b]))
 return out
def stats_session(sh):
 res=[]
 group=['datos','ses','per','region','escala','tipo','tiempo']
 for labs,t in sh.groupby(group,sort=False):
  g=dict(zip(group,labs))
  vals=t.valor.to_numpy()
  x=t.verdad.to_numpy(float);lst=t.carga.to_numpy()*10+t.clase.to_numpy()
  yes=t.respuesta.to_numpy(float);hit=t.coincide.to_numpy(bool)
  for ctrl in ['base']+(['ajustada','eleccion']if g['tipo']in ['entera','ajena']and g['tiempo']=='sonda'and g['escala']in ['binaria','continua']else []):
   b=contrast(vals,x if ctrl!='eleccion'else yes,lst,yes if ctrl=='ajustada'else x if ctrl=='eleccion'else None)
   if b is None:continue
   res.append(dict(**g,control=ctrl,**b,afectadas=int(hit.sum())))
 return res
def summary(t):
 rows=[]
 keys=['datos','region','escala','tipo','tiempo','control']
 for labs,w in t.groupby(keys):
  yy=w.groupby('per').b.mean()
  if len(yy)<2:continue
  rows.append(dict(**dict(zip(keys,labs)),**est(yy.to_numpy()),sesiones=len(w),ensayos=w.n.sum(),afectadas=w.afectadas.sum(),media_sesiones=w.b.mean(),ponderada=np.average(w.b,weights=w.den)))
 d=pd.DataFrame(rows)
 d['holm']=d.groupby(['datos','region','escala']).p.transform(adjust)
 d['holm_total']=d.groupby('datos').p.transform(adjust)
 return d
def census(n,i,h,r):
 ti=pd.Index(r['train'])
 if n=='000469':return []
 m=ti.get_indexer(r['test'])>=0
 return [dict(datos=n,ses=i,per=h,carga=r['load'],pertenece=int(k),n=int(sum(r['was']==k)),comparten=int((m&(r['was']==k)).sum()))for k in [0,1]]
def main():
 rows=[];co=[];raw=[]
 cols='datos ses per region escala tipo tiempo carga clase orden verdad respuesta coincide valor'.split()
 for n in DATA+['000004']:
  temp=[]
  for i,h,q in ids(n):
   for r in design(n,q):
    co.extend(census(n,i,h,r))
    for reg in REG:temp.extend(single(n,r,(i,h),reg))
  d=pd.DataFrame(temp,columns=cols)
  d.to_parquet(C/('solapa_'+n+'.parquet'),index=False)
  rows.extend(stats_session(d));print(n,len(d),len(rows),flush=True)
 counts=pd.DataFrame(co).groupby(['datos','carga','pertenece']).agg(personas=('per','nunique'),sesiones=('ses','nunique'),n=('n','sum'),solapadas=('comparten','sum')).reset_index()
 save(counts,'solapa_n');print(counts.to_string(index=False))
 t=pd.DataFrame(rows);t.to_parquet(C/'solapa_est.parquet',index=False)
 p=t.query('tipo=="misma"').merge(t.query('tipo=="ajena"'),on=['datos','per','ses','region','escala','tiempo','control'],validate='1:1')
 a=p.merge(t.query('tipo=="diferencia"'),on=['datos','per','ses','region','escala','tiempo','control'],validate='1:1')
 assert (a.n_x==a.n_y).all()and np.max(abs(a.b_y-a.b_x-a.b))<1.e-10
 d=summary(t);save(d,'solapa')
 print(d.query("region=='hippocampus' and control=='base'and tiempo=='sonda' and escala in ['binaria','continua']").drop(columns=['control','region','tiempo','sin_una_min','sin_una_max','sesiones','mediana','ponderada','media_sesiones','negativas']).round(5).to_string(index=False))
if __name__=='__main__':main()
