"""CPFE per-animal behavioral analysis. No treatment inference from nonrandom or incompletely documented groups."""
from c74_secuencia import *
from c74_pruebas import fit,contrast,holm,present
def union(intervals,a,b):
 h=np.asarray(intervals,dtype=float)
 if h.size==0:return np.empty((0,2))
 assert h.ndim==2 and h.shape[1]==2 and np.isfinite(h).all()and np.all(h[:,0]<=h[:,1])
 r=[]
 for x,y in sorted(h.tolist()):
  u=max(a,x);v=min(y,b)
  if u>=v:continue
  if r and r[-1][1]>=u:r[-1][1]=max(v,r[-1][1])
  else:r.append([u,v])
 return np.asarray(r).reshape(-1,2)
def integrate(iv,x):
 # Occupancy per interval in a nonoverlapping strictly ascending grid.
 k=np.zeros(len(x)-1)
 for a,b in iv:k+=np.maximum(0,np.minimum(b,x[1:])-np.maximum(a,x[:-1]))
 assert np.all(k<=np.diff(x)+1.e-8)
 return k
def behavior(z,a,b):
 assert z['bt'][0]<=a and z['bt'][-1]>=b
 assert 'freezing'in z
 periods=union(z['freezing'],a,b)
 full=np.sum(np.diff(periods,axis=1))
 xy=z['xy'];T=z['bt']
 assert np.all(np.diff(T)>0)
 s=(T>=a)&(T<b)
 ix=np.flatnonzero(s);t=T[s]
 mid=np.r_[a,(t[:-1]+t[1:])*.5,b]
 dur=np.diff(mid)
 u=integrate(periods,mid)
 valid=np.isfinite(xy[s]).all(axis=1)
 assert abs(u.sum()-full)<1.e-7 and abs(dur.sum()-b+a)<1.e-7
 yes=full/(b-a)
 valid_t=dur[valid].sum()
 ok=valid[1:]&valid[:-1]
 distance=np.linalg.norm(np.diff(xy[s],axis=0)[ok],axis=1)
 time=np.diff(t)[ok]
 assert time.sum()>0
 velocity=distance.sum()/time.sum()
 st=np.arange(a,b,.5)
 frozen=np.array([np.sum(np.maximum(0,np.minimum(iv+.5,periods[:,1])-np.maximum(iv,periods[:,0])))for iv in st])
 assert abs(frozen.sum()-full)<1.e-6
 # Coordinate path length can be inflated by tracking jitter. Provide also displacement at 0.5 s.
 sample=np.searchsorted(t,st).clip(max=len(t)-1)
 z0=np.linalg.norm(np.diff(xy[s][sample],axis=0),axis=1)
 assert np.isfinite(z0).any()
 return dict(duracion=b-a,inmovil=yes,segundos=full,episodios=len(periods),latencia=periods[0,0]-a if len(periods)else b-a,
     sin_xy=1-valid_t/(b-a),solo_validos=u[valid].sum()/valid_t,menor=u[valid].sum()/(b-a),
     mayor=(u[valid].sum()+b-a-valid_t)/(b-a),rapidez=velocity,rapidez05=np.nanmean(z0)*2,
     sin_segundo=np.mean(frozen==0),completo=np.mean(frozen>.49999))
def link():
 rr=[]
 for task in ('OF','EOF','CPFE','MOF'):
  for m,g,ids in groups(task):
   base=info(ids[0])[0]
   assert all(info(i)[0]==base for i in ids)
   rr.append(dict(**m,sub=base,intervalo=g[-1]['date'].item()-m['fecha']))
 a=pd.DataFrame(rr);assert len(a)==74 and a['sub'].nunique()==47
 private(a,'enlaces')
 rows=[];dt=[]
 for task,x in a.groupby('tarea'):
  for (gen,arm),u in x.groupby(['grupo','cond']):
   dt.append(dict(tarea=task,grupo=gen,cond=arm,n=len(u),min_dias=u.intervalo.min(),max_dias=u.intervalo.max(),dias7=sum(u.intervalo==7),
                  dias12=sum(u.intervalo==12),fechas=u.fecha.nunique(),edad_min=u.edad.min(),edad_max=u.edad.max(),hembras=sum(u.sex=='F')))
  for task2,h in a.groupby('tarea'):
   if task2<=task:continue
   v=pd.merge(x,h,on='sub',suffixes=('_1','_2'),validate='1:1')
   if len(v):
    assert (v.fecha_1-v.edad_1==v.fecha_2-v.edad_2).all()and (v.grupo_1==v.grupo_2).all()and (v.sex_1==v.sex_2).all()
   lag=v.fecha_2-v.fecha_1
   rows.append(dict(tarea1=task,tarea2=task2,n=len(v),mismo_brazo=sum(v.cond_1==v.cond_2),mismo_MK=sum((v.cond_1=='MK')&(v.cond_2=='MK')),
      mismo_sal=sum((v.cond_1=='sal')&(v.cond_2=='sal')),dias_dif_min=lag.min(),dias_dif_max=lag.max()))
 out(rows,'enlaces');out(dt,'intervalos')
def run():
 link()
 r=[]
 for m,g,ids in groups('CPFE'):
  assert [str(x['step'])for x in g]==['S1','S3']
  for first,last,name in [(5,295,'total'),(5,245,'calcio'),(5,125,'temprano')]:
   a,b=[behavior(z,first,last)for z in g]
   k=dict(**m,ventana=name)
   for key in a:k['a_'+key]=a[key];k['b_'+key]=b[key];k['d_'+key]=b[key]-a[key]
   k['d_min']=b['menor']-a['mayor'];k['d_max']=b['mayor']-a['menor']
   assert k['d_min']-1.e-7<=k['d_inmovil']<=k['d_max']+1.e-7
   r.append(k)
 t=pd.DataFrame(r);private(t,'cpfe_conducta')
 measure(t)
def measure(t):
 m=[k for k in t.columns if k[1:2]=='_']
 h=present(t,['ventana'],m);out(h,'cpfe_conducta')
 selected=['a_inmovil','b_inmovil','d_inmovil','d_solo_validos','d_rapidez05']
 r=[]
 for tag,a in t.groupby('ventana'):
  for k in selected:
   for item in contrast(a,k):r.append(dict(ventana=tag,medida=k,**item))
 d=pd.DataFrame(r);sel=d.ventana.eq('total')&d.medida.eq('d_inmovil')
 d.loc[sel,'holm3']=holm(d.loc[sel,'p_intercambio'])
 d['holm_total']=holm(d.p_intercambio)
 out(d,'cpfe_contrastes')
 print(h.query("ventana=='total'and medida in ('a_inmovil','b_inmovil','d_inmovil')")[['grupo','cond','ratones','medida','media','mediana','positivos','minimo','maximo']].round(5).to_string(index=False),flush=True)
 print(d[sel][['comparacion','tamanos','cambio','li_welch','ls_welch','sin_uno_min','sin_uno_max','p_intercambio','holm3']].round(5).to_string(index=False),flush=True)
if __name__=='__main__':run()
