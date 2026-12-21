from ca1_mapas import *
from base import tab
def verified(td):
 m=[]
 assert list(td.ses)==[1,3]
 for row in td.itertuples():
  with h5py.File(row.path,'r') as h:
   reg=h['analysis/cell_registration'];col=h['processing/ophys/ImageSegmentation/PlaneSegmentation']
   x=np.stack([reg[k][:] for k in ('S1','S3')]);m.append(x)
   assert np.array_equal(reg['id'][:],np.arange(x.shape[1]))
   a=col['cellmap_number'][:]; r=x[row.ses//2]; z=col['global_cell_id'][:]
   assert np.array_equal(a>0,col['accepted'][:]) and np.array_equal(np.sort(a[a>0]),np.sort(r[r>0]))
   for j,val in enumerate(r):
    if val>0:assert (a==val).sum()==1 and z[a==val][0].decode()==(row.raton+'_CPFE_'+str(j+1))
 assert np.array_equal(m[0],m[1]) and (m[0].sum(0)>0).all()
 return (m[0].min(0)>0).sum()
def interv(v):
 t=v['t'][v['dentro']]
 low,high=t[0],t[-1]
 e=v['episodios'].clip(low,high)
 return dict(f=100*(e[:,1]-e[:,0]).sum()/(high-low),ff=100*v['freeze'][v['dentro']].mean(),fepis=int((e[:,1]>e[:,0]).sum()))
def prep(v):
 I=np.flatnonzero(v['mask'])
 events=v['events'][:,I]
 ot={k:v[k] for k in ['t','xy','dentro','motion','freeze','episodios']}
 for k in ['label','snr','event_snr','ml_keep_probability','center_x','center_y','area','merge','cnmf_component_idx','id','sin_fila']:ot[k]=v[k][I]
 ot['fr'],ot['ne']=np.nonzero(events)
 ot['n']=len(I)
 return ot
def caja(w,ndiv=3,params=None):
 a=np.vstack([v['xy'][v['dentro']] for v in w])
 return np.nanpercentile(a,[1,99],axis=0)
def cajamap(v,lims,ndiv=3,modo='indice',sm=4,extra=None):
 t=v['t']
 ok=v['dentro']&np.isfinite(v['motion'])&np.isfinite(v['xy']).all(1)
 if extra is not None:ok&=extra
 assert (lims[1]>lims[0]).all()
 xy=np.floor((v['xy']-lims[0])/(lims[1]-lims[0])*ndiv).clip(0,ndiv-1)
 bins=np.nan_to_num(xy@np.array([ndiv,1])).astype(int)
 z=np.digitize(v['motion'],np.percentile(v['motion'][ok],[25,50,75]))
 if modo=='sin':z[:]=0
 if modo=='movil':ok&=~v['freeze']
 if modo=='estado':z=2*z+v['freeze']
 if modo=='rapido':ok&=z>=2
 if modo=='tiempo':z=z*5+np.floor(t*5/(t[-1]+1)).astype(int)
 if modo=='distancia':
  r=np.clip(np.searchsorted(t,t+.5),0,len(t)-1);b=np.clip(np.searchsorted(t,t-.5),0,len(t)-1)
  speed=np.linalg.norm(v['xy'][r]-v['xy'][b],axis=1)
  z=z*4+np.digitize(speed,[.5,2.,5.])
 levels=int(z.max()+1);allbins=ndiv**2
 occ=np.bincount(z[ok]*allbins+bins[ok],minlength=levels*allbins).reshape(levels,allbins)
 fr=v['fr'];valid=ok[fr]
 fr=fr[valid]
 return dict(bins=bins,z=z,ok=ok,occ=occ,fr=fr,ne=v['ne'][valid],n=v['n'],nsec=allbins,sm=sm,duration=ok.sum()*(t[-1]-t[0])/(len(t)-1),nt=len(t))
def paired(w):
 m,i,j=np.intersect1d(w[0]['label'],w[1]['label'],return_indices=True)
 assert not np.any(m=='') and len(m)>1
 return i,j
def ratecor(x,y):
 return stats.spearmanr(np.log1p(x),np.log1p(y)).statistic
def medidas(w,u,ndiv=3,modo='indice',sm=4):
 lims=caja(w)
 ms=[cajamap(v,lims,ndiv=ndiv,modo=modo,sm=sm) for v in w]
 model=[coord(m) for m in ms]
 a,b=[t[0][i] for t,i in zip(model,u)]
 f,g=[t[1][i]/(m['duration']/60) for t,m,i in zip(model,ms,u)]
 return dict(mapa=sim(a,b),tasas=ratecor(f,g),tasa1=np.mean(f),tasa3=np.mean(g),pot1=sim(a,a),pot3=sim(b,b))
def basic():
 d=catalogo('CPFE',False);assert len(d)==50 and d.raton.nunique()==25
 out=[];audit=[];sens=[]
 for animal,td in d.groupby('raton'):
  row=mkbase(td.iloc[0]);nw=verified(td)
  w=[prep(leer(p)) for p in td.path];u=paired(w)
  assert len(u[0])==nw
  row['npar']=nw;row['dias']=td.dia.iloc[-1]-td.dia.iloc[0]
  for e,v,i in zip([1,3],w,u):
   base=interv(v);m=cajamap(v,caja([v]))
   pos=m['occ'].sum(0)
   f,n=coord(m);ev=n/(m['duration']/60)
   selecion=np.isin(np.arange(v['n']),i)
   t=v['t']
   pos_info=dict(roi=v['n'],parejas=len(i),pareja_pct=100*np.mean(selecion),cero=int(np.sum(n==0)),activos=100*np.mean(n>0),eventos=int(n.sum()),tiempo=m['duration'],
       media=ev.mean(),mediana=np.median(ev),areas_eff=np.exp(stats.entropy(pos)),max_area=100*pos.max()/pos.sum(),mov=np.mean(v['motion'][m['ok']]),amplitud=sim(f,f),
       snr=np.nanmedian(v['snr']),max_hueco=np.diff(t).max(),perdidos=(~m['ok']).sum(),sin_fila=int(v['sin_fila'].sum()))
   for name,z in [('tasa',ev),('snr',v['snr']),('prob',v['ml_keep_probability']),('area',v['area'])]:
    pos_info[name+'_pareja']=np.nanmean(z[selecion])
    pos_info[name+'_otra']=np.nanmean(z[~selecion]) if (~selecion).any() else np.nan
   subs=[]
   for window in (30,60,150):
    a0=[coord(cajamap(v,caja([v]),extra=t//window%2==s)) for s in [0,1]]
    subs.append(sim(a0[0][0],a0[1][0]))
    pos_info['interna'+str(window)]=subs[-1]
   pos_info['interna']=np.mean(subs)
   audit.append(row.copy()|dict(ses=e)|base|pos_info)
   for k,x in (base|pos_info).items():row[k+str(e)]=x
  row.update(medidas(w,u))
  row['cambio']=row['f3']-row['f1']
  row['cambio_tasa']=row['media3']-row['media1']
  row['cambio_espacio']=row['areas_eff3']-row['areas_eff1']
  out.append(row)
  for modo in ['sin','movil','estado','rapido','tiempo','distancia','2','4','5','0sm','12sm']:
   if modo.endswith('sm'):result=medidas(w,u,sm=int(modo[:-2]))
   elif modo.isnumeric():result=medidas(w,u,ndiv=int(modo))
   else:result=medidas(w,u,modo=modo)
   sens.append(mkbase(td.iloc[0])|dict(modo=modo)|result)
 audit2=[{k:v for k,v in x.items() if not k[-1].isdigit() or k in ['interna30','interna60','interna150']} for x in audit]
 save(audit2,'cp_sesiones');save(out,'cp_raton');save(sens,'cp_variantes')
 return pd.DataFrame(out)
def cross(d):
 vals=[]
 for key in ['cambio','f1','f3','mapa','tasas','npar','roi1','media1','media3','cambio_tasa','areas_eff1','areas_eff3','amplitud1','pareja_pct1','pareja_pct3','interna1','interna3']:
  vals.extend(list(contrast(d,key)))
 adj=['f1','ad','mk','am']
 for key in ['mapa','tasas']:
  r=regress(d,key,'f3',adj);vals.append(dict(grupo='relacion',valor=key,prueba=r['p'],**r))
 g=pd.DataFrame(vals)
 i=(g.grupo.eq('relacion')|((g.grupo!='WT')&g.valor.eq('cambio')))
 assert i.sum()==4
 g.loc[i,'holm4']=holm(g.loc[i,'prueba'])
 save(g,'cp_contraste')
 print(d.groupby(['ad','mk'])[['f1','f3','cambio','mapa','tasas','npar','roi1','roi3']].mean().round(4).to_string())
 print(g.loc[i,['grupo','valor','b','li','ls','prueba','holm4','p_welch','omite_min','omite_max']].round(5).to_string(index=False))
if __name__=='__main__':cross(basic())
