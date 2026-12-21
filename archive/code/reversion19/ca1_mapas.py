"""Correspondencia espacial relativa entre días con identidad celular y velocidad."""
from ca1_leer import *
from base import R,save,holm,regress,stats,st
import itertools,functools
def tabla():
 d=catalogo('OF',False)
 assert len(d)==63 and d.raton.nunique()==21
 assert d.groupby('raton').ses.apply(list).apply(lambda x:x==[1,2,3]).all()
 return d
def getlab(v,use='accepted'):
 if use=='accepted':
  J=np.flatnonzero(v['mask'])
  return J[np.argsort(v['label'][J])]
 if use=='all':return np.arange(len(v['mask']))
 raise ValueError(use)
def sparse(v,use='accepted'):
 I=getlab(v,use);events=v['events'][:,I]
 ot={k:v[k] for k in ['t','xy','centro','dentro','radio','head','body','speed','pose','conf']}
 for k in ['label','snr','event_snr','ml_keep_probability','center_x','center_y','area','merge','cnmf_component_idx','id','sin_fila']:ot[k]=v[k][I]
 ot['fr'],ot['ne']=np.nonzero(events)
 ot['n']=len(I)
 return ot
def triplet(td,use='accepted'):
 a=[sparse(leer(p),use) for p in td.path]
 assert len(a)==3
 for v in a:
  assert (a[0]['label']==v['label']).all()
  assert (a[0]['cnmf_component_idx']==v['cnmf_component_idx']).all()
  assert np.allclose(a[0]['center_x'],v['center_x'],equal_nan=True)
 return a
def polar(v,nsec=8,offset=0.,origin=None):
 x,y=(v['xy']-(v['centro'] if origin is None else origin)).T
 theta=(np.arctan2(y,x)/(2*np.pi)+offset)%1
 return (np.floor(theta*nsec).clip(0,nsec-1)).astype(int),np.hypot(x,y)
def make(v,nsec=8,offset=0.,mode='speed',include='todo',sm=4,other=None,extra=None,jitter=0,origin=None):
 bins,rad=polar(v,nsec,offset,origin)
 t=v['t'];vel=v['speed']
 ok=v['dentro']&np.isfinite(vel)&np.isfinite(rad)
 if include=='bounds':ok&=rad<=51
 if include=='outside':ok&=(rad>=20)&(rad<=51)
 if include=='walk':ok&=(vel>=2)&(rad<=51)
 if include=='run':ok&=(vel>=6)&(rad<=51)
 if include=='calidad':ok&=(rad<=51)&(v['conf']>.95)
 if extra is not None:ok&=extra
 z=np.digitize(vel,[2,6,12])
 if mode=='none':z[:]=0
 if mode=='fine':z=np.digitize(vel,[1,2,4,6,8,12,16,24,32])
 if 'rad' in mode:z=z*3+np.digitize(rad,[22,40])
 if 'head' in mode or 'body' in mode:
  ang=v['head' if 'head' in mode else 'body']
  ok&=np.isfinite(ang)
  z=z*8+np.floor(np.nan_to_num(ang/(2*np.pi)%1)*8).astype(int).clip(0,7)
 if 'time' in mode:z=z*12+np.floor(t*12/(t[-1]+1)).astype(int).clip(0,11)
 if 'path' in mode:
  f=np.clip(np.searchsorted(t,t+.5),0,len(t)-1);b=np.clip(np.searchsorted(t,t-.5),0,len(t)-1)
  dx,dy=(v['xy'][f]-v['xy'][b]).T
  ok&=np.isfinite(dx+dy)
  z=z*8+np.floor(np.nan_to_num(np.arctan2(dy,dx)/(2*np.pi)%1)*8).astype(int).clip(0,7)
 if other is not None:bins,z,ok=other(v,bins,z,ok)
 # El promedio temporal de la ocupación usa los fotogramas de calcio dentro del reloj conocido.
 allbins=int(nsec);levels=int(z.max()+1)
 occ=np.bincount(z[ok]*allbins+bins[ok],minlength=levels*allbins).reshape(levels,allbins)
 fr=(v['fr']+jitter)%len(t)
 valid=ok[fr]
 fr=fr[valid]
 return dict(bins=bins,rad=rad,z=z,ok=ok,occ=occ,fr=fr,ne=v['ne'][valid],n=v['n'],nsec=allbins,sm=sm,
             duration=ok.sum()*np.median(np.diff(t)),nt=len(t),meanvel=vel[ok].mean() if ok.any() else np.nan)
def coord(m,idx=None,shift=0):
 occ,fr,ne,n=m['occ'],m['fr'],m['ne'],m['n']
 if idx is not None:fr=fr[idx];ne=ne[idx]
 if shift:
  fr=(fr+shift)%m['nt'];ok=m['ok'][fr];fr=fr[ok];ne=ne[ok]
 w=np.bincount(ne,minlength=n)
 k=m['nsec'];nz=len(occ)
 nh=np.bincount(ne*k+m['bins'][fr],minlength=n*k).reshape(n,k)
 ng=np.bincount(ne*nz+m['z'][fr],minlength=n*nz).reshape(n,nz)
 a=nh-ng@(occ/np.maximum(1,occ.sum(1,keepdims=True)))
 return a/np.maximum(1,w[:,None]+m['sm']),w
def pieces(x,y,center=True):
 assert x.shape==y.shape
 n=len(x);assert n>=2
 if center:x=x-x.mean(0);y=y-y.mean(0)
 return np.einsum('ij,ij->i',x,y)*100*n/(n-1)
def sim(x,y):
 return pieces(x,y).mean()
def combine(M):
 a,b,c=M
 s12=sim(a,b);s23=sim(b,c);s13=sim(a,c)
 return dict(s12=s12,s23=s23,s13=s13,ret=s13-.5*(s12+s23),d12=s13-s12,d23=s13-s23)
def mkbase(r):
 return {k:int(getattr(r,k)) for k in ['ad','mk','fem','edad','dia']}|dict(raton=r.raton,hora=r.hora,am=r.ad*r.mk)
def check():
 d=tabla();vts=[];summary=[];celt=[]
 for animal,td in d.groupby('raton'):
  row=mkbase(td.iloc[0]);a=triplet(td)
  vv=[make(v) for v in a]
  z=[coord(q) for q in vv];x=[zz[0] for zz in z]
  order=combine(x);row.update(cel=len(x[0]),**order)
  for v,q,(f,n),r in zip(a,vv,z,td.itertuples()):
   sec=q['occ'].sum(0);sec=sec/sec.sum()
   dur=(q['duration']/60)
   sp=v['speed'][q['ok']]
   ts=v['t']
   ans=mkbase(r)|dict(ses=r.ses,aceptadas=len(f),sin_evento=(n==0).sum(),sin_fila=v['sin_fila'].sum(),eventos=int(n.sum()),dur_min=dur,media_ev=n.mean()/dur,mediana_ev=np.median(n)/dur,
     activos_pct=100*(n>0).mean(),p25=np.quantile(n/dur,.25),p75=np.quantile(n/dur,.75),
     velocidad=sp.mean(),cv_vel=sp.std(),explora=100*np.mean(sp>=2),max_sector=100*max(sec),nsectores=(sec>.02).sum(),nsectores_ef=np.exp(stats.entropy(sec)),rad_p95=np.quantile(q['rad'][q['ok']],.95),
     fuera=(q['rad'][q['ok']]>51).sum(),frac_calidad=100*(v['conf']>.95).mean(),huella_snr=np.nanmedian(v['snr']),
     max_hueco=np.diff(ts).max(),perdidos=(~q['ok']).sum(),potencia=sim(f,f))
   vts.append(ans)
   for k in ['media_ev','activos_pct','velocidad','explora','nsectores_ef','rad_p95','max_sector','nsectores','huella_snr','potencia']:row[k+str(r.ses)]=ans[k]
  for k in ['nsectores','nsectores_ef','explora','rad_p95']:row[k+'_min']=min(row[k+str(i)] for i in [1,2,3])
  row['distdias']=td.dia.iloc[-1]-td.dia.iloc[0]
  summary.append(row)
  for (i,j) in ((0,1),(0,2),(1,2)):
   g=x[i]@x[j].T
   s=100*(np.diag(g).mean()-(g.sum()-g.trace())/(len(g)*(len(g)-1)))
   assert abs(s-sim(x[i],x[j]))<1e-10
   celt.append(dict(raton=row['raton'],par=10*(i+1)+(j+1),n=len(g),igual=np.diag(g).mean()*100,distinto=(g.sum()-g.trace())/(len(g)*(len(g)-1))*100,dif=s))
 save(vts,'ca1_sesiones');save(summary,'ca1_raton');save(celt,'ca1_identidad')
 return pd.DataFrame(summary)
def welch(u,state):
 # estado indica interacción (2), 5xFAD (1) o WT (0)
 co=[1,-1,-1,1] if state==2 else ([-1,1,0,0] if state==0 else [0,0,-1,1])
 gs=[u[(u.ad==ad)&(u.mk==mk)].y.to_numpy() for ad in range(2) for mk in range(2)]
 v=np.array([np.var(y,ddof=1)/len(y) for y in gs])
 n=np.array([len(y) for y in gs])
 m=np.array([y.mean() for y in gs])
 vv=np.array(co)**2*v
 b=co@m
 se=np.sqrt(vv.sum())
 deg=se**4/np.sum(vv**2/(n-1))
 z=stats.t.ppf(.975,deg)*se
 return dict(p_welch=stats.t.sf(abs(b/se),deg)*2,li_w=b-z,ls_w=b+z)
@functools.lru_cache(None)
def assigns(n,k):
 a=np.array(list(itertools.combinations(range(n),k)))
 w=np.full((len(a),n),-1/(n-k))
 w[np.arange(len(a))[:,None],a]=1/k
 return w
def exact(z,y):
 z=np.asarray(z,dtype=bool);y=np.asarray(y,dtype=float)
 dif=y[z].mean()-y[~z].mean()
 mat=assigns(len(z),int(z.sum()))
 s=mat@y
 return dict(p_exacto=np.mean(abs(s)>=abs(dif)-1.e-12),asignaciones=len(s))
def contrast(d,key,groups=(1,2,0)):
 u=d.assign(y=d[key],am=d.ad*d.mk).copy().dropna(subset=['y'])
 for g in groups:
  v=u if g==2 else u[u.ad==g]
  if g==2:
   if v.groupby(['ad','mk']).size().reindex(pd.MultiIndex.from_product([[0,1],[0,1]]),fill_value=0).min()<2:continue
   r=regress(v,'am','y',['ad','mk'])
  else:
   if v.mk.value_counts().reindex([0,1],fill_value=0).min()<2 or len(v)<5:continue
   r=regress(v,'mk','y');r.update(exact(v.mk,v.y))
  t=dict(valor=key,grupo=['WT','5xFAD','inter'][g],**r,**welch(u,g))
  t['prueba']=t['p'] if g==2 else t['p_exacto']
  yield t
def main():
 d=check()
 ans=pd.DataFrame([t for key in ['s13','ret','s12','s23','d12','d23'] for t in contrast(d,key)])
 i=ans.valor.isin(['s13','ret'])&ans.grupo.ne('WT')
 assert i.sum()==4
 ans.loc[i,'holm4']=holm(ans.loc[i,'prueba'])
 save(ans,'ca1_contrastes')
 print(d.groupby(['ad','mk'])[['raton','fem','edad','dia','cel','s12','s23','s13','ret','nsectores_min','distdias']].agg({'raton':'size','fem':'sum'}|{k:'mean' for k in ['edad','dia','cel','s12','s23','s13','ret','nsectores_min','distdias']}).round(4).to_string())
 print(ans.loc[i,['valor','grupo','b','li','ls','prueba','holm4','p_welch','omite_min','omite_max']].round(5).to_string(index=False))
if __name__=='__main__':main()
