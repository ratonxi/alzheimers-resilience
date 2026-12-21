"""Characterize silent components without interpreting arbitrary fluorescence units as spikes."""
from c74_traza import *
from c74_pruebas import fit,holm,present
def subsets(y):
 a,b,c=y.T;u=states(y);d=u['tres']
 return {**{k:u[k]for k in ['cero','cinco','tres','tres15','quinto']},
     'escasa':d&((a<5)|(c<5)),
     'n100':(a>0)&(b==0)&(c==0),'n110':(a>0)&(b>0)&(c==0),
     'n011':(a==0)&(b>0)&(c>0),'n0s2':b==0,'todas':np.ones(len(y),bool)}
def closest(y,m,exclude=()):
 # Select using counts in the other days only, averaging ties at the cutoff.
 bases=np.flatnonzero(m['tres']);cases=np.flatnonzero(m['cero'])
 u=np.log1p(y[:,[0,2]])
 z=np.zeros((len(cases),len(y)))
 if not len(cases):return z
 assert len(bases)>0
 d=cdist(u[cases],u[bases],'sqeuclidean')
 k=min(len(bases),5)
 cut=np.partition(d,k-1,axis=1)[:,k-1,None]
 lt=d<cut-1.e-10;eq=abs(d-cut)<1.e-10
 z[:,bases]=(lt+eq*((k-lt.sum(1))/eq.sum(1))[:,None])/k
 assert np.allclose(z.sum(1),1)and z[:,cases].sum()==0
 return z
def ratio(a,b):
 z=np.full(a.shape,np.nan,dtype=float)
 np.divide(a,b,out=z,where=b>0)
 return z
def avg(x):
 v=x[np.isfinite(x)]
 return v.mean()if v.size else np.nan
def measure(meta,g,tr):
 sel=g[0]['accepted'];y=number(g)[sel]
 assert np.array_equal(y,np.stack([z['n'].sum(0)for z in tr],1))
 m=subsets(y);k=closest(y,m)
 ct=m['cero'];q={};stats0=[];tab=[];bas=[]
 for j,z in enumerate(tr):
  d={key:z[key]for key in ['mini','maxi','p1','p50','p99','rango','amplitud','sd','dif_sd','mediana_30','cambios','segmentos','maxpaso','positivos']}
  for key in ['snr','noise_sn','r_value','ml_keep_probability','event_snr','area','edge_distance','events_per_min']:
   if key in g[j]:d[key]=g[j][key][sel]
  d['cuenta']=y[:,j]
  if 'noise_sn'in d:d['sd_ruido']=ratio(d['sd'],d['noise_sn'])
  q[j]=d
  for key,mask in m.items():
   if not mask.any():continue
   info=dict(**meta,seleccion=key,dia=j+1,n=int(mask.sum()))
   a=dict(**info,cero=int(z['todos_ceros'][mask].sum()),plana=int(sum(z['rango'][mask]==0)),
       sin_cambios=int(sum(z['cambios'][mask]==0)),sin_un_segmento=int(sum(z['planos'][mask]>0)),segmentos_planos=int(z['planos'][mask].sum()),
       variables22=int(sum(z['segmentos'][mask]==22)),eventos=y[mask,j].sum(),cruza_cero=int(sum((z['mini'][mask]<0)&(z['maxi'][mask]>0))),
       sdmin=z['sd'][mask].min(),sdmax=z['sd'][mask].max(),rango_min=z['rango'][mask].min(),cambios_min=z['cambios'][mask].min())
   stats0.append(a)
   for h,value in d.items():
    u=value[mask];v=u[np.isfinite(u)]
    tab.append(dict(**info,medida=h,tipo='propio',n_val=len(v),promedio=avg(v),mediana=np.median(v)if v.size else np.nan))
    if key=='cero':
     match=k@np.where(np.isfinite(value),value,0.)
     w=k@np.isfinite(value)
     h2=ratio(match,w);a2=u-h2
     for tag,X in [('similares',h2),('diferencia',a2)]:
      z2=X[np.isfinite(X)]
      tab.append(dict(**info,medida=h,tipo=tag,n_val=len(z2),promedio=avg(z2),mediana=np.median(z2)if z2.size else np.nan))
 for stat in ['sd','dif_sd','amplitud','mediana_30','rango','maxpaso','cambios','cuenta']:
  x,a,b=[q[j][stat]for j in range(3)]
  for label,den in [('media',(x+b)*.5),('geometrica',np.sqrt(x*b))]:
   h=ratio(a,den)
   for key,keep in m.items():
    if not keep.any():continue
    u=h[keep];v=u[np.isfinite(u)];info=dict(**meta,seleccion=key,referencia=label,medida=stat,n=keep.sum())
    bas.append(dict(**info,n_val=len(v),promedio=avg(v),mediana=np.median(v)if len(v)else np.nan,
        bajo10=sum(v<.1),bajo50=sum(v<.5),bajo100=sum(v<1),bajo_ambos=sum((a[keep]<x[keep])&(a[keep]<b[keep])),
        minimo=v.min()if len(v)else np.nan,maximo=v.max()if len(v)else np.nan))
 return stats0,tab,bas
def run():
 a=[];b=[];c=[]
 for meta,g,tr,ids in trace_groups():
  u,v,w=measure(meta,g,tr);a+=u;b+=v;c+=w
  print(meta['animal']+1,flush=True)
 a,b,c=map(pd.DataFrame,(a,b,c))
 for x,key in [(a,'traza_valida'),(b,'traza_estadistica'),(c,'traza_razon')]:private(x,key)
 report(a,b,c)
def report(a,b,c):
 r=[]
 for (key,j),z in a.groupby(['seleccion','dia']):
  q=dict(seleccion=key,dia=j,ratones=len(z),**{h:z[h].sum()for h in 'n cero plana sin_cambios sin_un_segmento segmentos_planos variables22 eventos cruza_cero'.split()})
  r.append(dict(**q,sdmin=z.sdmin.min(),sdmax=z.sdmax.max(),rango_min=z.rango_min.min(),cambios_min=z.cambios_min.min()))
 df=pd.DataFrame(r);out(df,'traza_valida');print(df.query("seleccion=='cero'").round(5).to_string(index=False),flush=True)
 u=[]
 for (key,j,t,k),z in b.groupby(['seleccion','dia','tipo','medida']):
  u.append(dict(seleccion=key,dia=j,tipo=t,medida=k,n=z.n.sum(),n_val=z.n_val.sum(),media_mediana=avg(z.mediana.to_numpy()),
         **fit(z.promedio,key=='cero'and t=='diferencia'and j==2)))
 u=pd.DataFrame(u);ok=u.p_signos.notna();u.loc[ok,'holm']=holm(u.loc[ok,'p_signos']);out(u,'traza_estadistica')
 v=[]
 for (key,h,k),z in c.groupby(['seleccion','referencia','medida']):
  v.append(dict(seleccion=key,referencia=h,medida=k,**{j:z[j].sum()for j in 'n n_val bajo10 bajo50 bajo100 bajo_ambos'.split()},
           media_mediana=avg(z.mediana.to_numpy()),min_ind=z.minimo.min(),max_ind=z.maximo.max(),**fit(z.promedio,False)))
 v=pd.DataFrame(v);out(v,'traza_razon')
 print(v.query("seleccion in ('cero','tres','escasa')and referencia=='media'and medida in ('sd','rango','amplitud','dif_sd')")[['seleccion','medida','n','n_val','bajo10','bajo50','bajo100','bajo_ambos','min_ind','max_ind','media']].round(5).to_string(index=False),flush=True)
if __name__=='__main__':run()
