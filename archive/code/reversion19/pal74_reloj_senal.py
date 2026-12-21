"""Independent time-domain and readout checks. No words or correctness labels used in event averages."""
from pal74_matrices import *
def eventcheck(x,ok):
 # x L x 6 x channel x 56. Hide timing outcomes, robust per-event scale, require >90% non-flat.
 # Control mean waveform of disjoint lists before versus after word onset. Only 50 ms averages.
 n,nt,nc,nx=x.shape
 assert nx==56 and nt==6
 x=x.astype(float)
 y=x-x.mean(-1,keepdims=True)
 u=np.linalg.norm(y,axis=-1,keepdims=True)
 good=(u[...,0]>1.e-10)&ok
 enabled=good.mean((0,1))>=.90
 if not np.any(enabled):return {}
 y=np.where(good[...,None],y,0.)/np.where(u>1.e-10,u,1.)
 def split(a):
  t=y[a][:,:,enabled];c=good[a][:,:,enabled]
  est=t.sum((0,1))/np.maximum(1,c.sum((0,1)))[:,None]
  return est
 a=split(slice(0,None,2));b=split(slice(1,None,2))
 # dot product without a same-trial square term
 m=nx*np.mean(a*b,0)
 def avg(lo,hi):
  return m[int(round(lo/.05))+20:int(round(hi/.05))+20].mean()
 v=dict(pre=avg(-.8,-.2),post=avg(.1,.7),cambio=avg(.1,.7)-avg(-.8,-.2),
        inicio=avg(0,.1),alejado=avg(1.,1.6),canales_utiles=int(enabled.sum()))
 return v
def check(e,w):
 info0=[];qc=[]
 n=len(e['z']);v=w['volt'].reshape(n,2,6,-1,56)
 flags=w['flags'].reshape(n,2,6,-1,len(WIN));df=w['bands'].reshape(n,2,6,-1,len(WIN),len(BAND))
 power0=df[...,0]
 keep=sample(w,'alta')[1];loc0=electrode(e['i'])[2]
 qc.append(dict(persona=e['persona'],sesion=e['sesion'],copia=e['estado'],estricta=e['estricta'],hz=e['hz'],listas=n,
       nc=len(keep),canales=keep.sum(),ITG=(keep&loc0['ITG']).sum(),ITG2=(keep&loc0['ITG_dos']).sum(),
       total=flags.size,clip=((flags&1)!=0).sum(),plano=((flags&2)!=0).sum(),uso_evento=(flags[...,3:5]==0).all(-1).sum(),
       margen_error=w['validate'][1],num_cotejo=int(w['validate'][0]),mb=filelist()[e['i']]['edf']['size']/1e6))
 for stage in range(2):
  x=power0[:,stage].astype(float)
  valid0=(flags[:,stage]==0)&(x>0)
  use=valid0[:,:,:,[0,1,3,4]].all(-1)&keep
  a=x[...,3:5].mean(-1);b=x[...,0:2].mean(-1)
  diff=np.log(np.where(use,a,1.))-np.log(np.where(use,b,1.))
  res=eventcheck(v[:,stage],np.all(flags[:,stage]==0,-1))
  assert len(res)and use.sum()
  info0.append(dict(persona=e['persona'],sesion=e['sesion'],copia=e['estado'],estricta=e['estricta'],
          listas=n,fase=['pareja','pregunta'][stage],potencia_media=np.mean(diff[use]),potencia_mediana=np.median(diff[use]),**res))
 return qc,info0
def run():
 a=[];b=[]
 for u,z in groups0('todas').items():
  for i in z:
   e=info(i);w=loaded(e)
   q,t=check(e,w);a.extend(q);b.extend(t)
   if len(a)%25==0:print(len(a),flush=True)
 x=pd.DataFrame(a);v=pd.DataFrame(b)
 local_df(x,'calidad');local_df(v,'reloj')
 assert len(x)==137 and x.num_cotejo.sum()==137*63
 y=[];z=[]
 for code,s in [('todo',x),('unica',x[x.copia!=2]),('estricta',x[(x.copia!=2)&x.estricta])]:
  y.append(dict(seleccion=code,personas=s.persona.nunique(),sesiones=len(s),listas=s.listas.sum(),contrastes=s.listas.sum()*6,bytes=int(np.rint(s.mb.sum()*1.e6)),
        canales=s.nc.sum(),canales_validos=s.canales.sum(),min_c=s.canales.min(),ITG=s.ITG.sum(),ITG2=s.ITG2.sum(),sesiones_ITG=(s.ITG>=4).sum(),sesiones_ITG2=(s.ITG2>=4).sum(),
        ventanas=s.total.sum(),planas=s.plano.sum(),recortes=s['clip'].sum(),num_cotejo=s.num_cotejo.sum(),error_rel_max=s.margen_error.max()))
  t=v[v.sesion.isin(s.sesion)]
  for label,h in t.groupby('fase'):
   for col in ['cambio','pre','post','inicio','alejado','potencia_media','potencia_mediana']:
    score=h.groupby('persona')[col].mean()
    z.append(dict(seleccion=code,fase=label,medida=col,**summary_t(score,col=='cambio')))
 write(y,'senales');write(z,'evocada')
 print(pd.DataFrame(y).T.to_string(),flush=True)
 print(pd.DataFrame(z).query("seleccion=='unica'")[['fase','medida','personas','media','li','ls','superan','p_inversion']].round(5).to_string(index=False),flush=True)
def duplicates(digital=False):
 a,b=duplicate()[0]
 i,j=[next(i for i in range(len(filelist()))if sid0(i)==k)for k in (a,b)]
 t,h=fetch(i),fetch(j)
 assert all(np.array_equal(t[z],h[z])for z in t)
 u,v=loaded(info(i)),loaded(info(j))
 row=dict(distinto_sha_edf=bool(u['sha']!=v['sha']),mismo_montaje=bool(electrode(i)[0]==electrode(j)[0]),
      cabecera_sin_184=loc(i,'header').read_bytes()==loc(j,'header').read_bytes(),relojes=np.array_equal(u['offset'],v['offset']),
      misma_posicion=np.array_equal(electrode(i)[1],electrode(j)[1]))
 for key in ['volt','bands','ok','flags','rms']:
  row[key+'_total']=u[key].size;row[key+'_iguales']=np.count_nonzero(u[key]==v[key])
 if digital:
  hashes=[]
  for k in (i,j):
   with localfile(k)as (p,sha):
    # Raw integer recording words for the bipolar channels only. Do not retain free-text headers or annotations.
    d=hashlib.sha256();bs=2*int(np.sum(t['samples']))
    nx=2*int(np.sum(t['samples'][:-1]))
    with p.open('rb') as f:
     f.seek(t['header'])
     for _ in range(t['records']):
      r=f.read(bs);assert len(r)==bs
      d.update(r[:nx])
     assert not f.read(1)
    hashes.append(d.digest())
  row.update(digital_completo=hashes[0]==hashes[1],digitos_cotejados=t['records']*nx//2)
  write([row],'doble_edf')
 print(row,flush=True)
if __name__=='__main__':
 if '--doble'in sys.argv:duplicates(True)
 else:run()
