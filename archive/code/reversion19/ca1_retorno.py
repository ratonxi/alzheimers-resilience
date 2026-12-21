from ca1_caidas import *
from scipy.spatial.distance import cdist
def getmap(a,blocks=0,even=0,extra=None):
 m=[]
 for j,v in enumerate(a):
  if blocks and j!=1:q=(v['t']//blocks)%2==even
  else:q=np.ones(len(v['t']),bool)
  if extra is not None:q&=extra(v)
  m.append(make(v,extra=q))
 c=np.stack([coord(x)[1] for x in m])
 r=np.array([v['duration'] for v in m])
 x=np.stack([coord(x)[0] for x in m])
 return (c,r,x)
def match(v,c,r,flag='valle10',mode='calidad'):
 group=motivos(c,r)
 good=group[flag].copy()
 stable=group['estrecho']&~good
 if flag=='valle10':
  stable&=(c[[0,2]].min(0)>=10)
 if flag=='valle20':
  stable&=(c[[0,2]].min(0)>=20)
 if not np.any(good) or not np.any(stable):return
 z=st(np.log1p(c[[0,2]].T))
 if mode=='calidad':
  vars=np.column_stack([v[k] for k in ('snr','area','center_x','center_y')])
  z=np.c_[z,.4*st(vars)]
 i=np.flatnonzero(good);j=np.flatnonzero(stable)
 a,b=linear_sum_assignment(cdist(z[i],z[j])**2)
 return i[a],j[b]
def score(w,a,c,r,x,flag='valle10',mode='calidad',m_alt=None):
 match0=match(a[0],c,r,flag,mode)
 if match0 is None:return
 j,k=match0
 tr=np.ones(len(x[0]),bool);tr[j]=tr[k]=False
 if tr.sum()<4:return
 u,m,v=x
 if m_alt is not None:
  u0,m0,v0=m_alt
 else:u0,m0,v0=x
 def align(u,v):return int(curvas(tr[None,:],u,v)[0].argmax())
 s=align(u0,v0)
 s_alt=(align(u0,m0)+align(m0,v0))%u.shape[1]
 # Media entre correspondencias, excluidos todos los objetos de prueba del cálculo de la referencia.
 def val(y,z):
  a1=(u[z]-u[tr].mean(0))
  b1=(y[z]-y[tr].mean(0))
  return 100*np.einsum('ij,ij->i',a1,b1)
 row=w.copy()
 for key,h in [('crudo',0),('giro',s),('comp',s_alt)]:
  y=np.roll(v,h,axis=1)
  gap=val(y,j).mean();ref=val(y,k).mean()
  # Contraste directo de intercambio dentro de cada pareja.
  m1=50*np.einsum('ij,ij->i',u[j]-u[k],y[j]-y[k])
  data=dict(n=len(j),modo=mode,evento=flag,lectura=key,gap=gap,control=ref,dif=gap-ref,parejas=m1.mean(),giro=h,
   propia_gap=sim(u[j],y[j]) if len(j)>1 else np.nan,propia_ctrl=sim(u[k],y[k]) if len(k)>1 else np.nan,
   e1=np.mean(c[0,j]),e3=np.mean(c[2,j]),r1=np.mean(c[0,k]),r3=np.mean(c[2,k]),snr_gap=np.nanmean(a[0]['snr'][j]),snr_ctrl=np.nanmean(a[0]['snr'][k]),
   espacio=np.mean(np.hypot(*(a[0][q][j]-a[0][q][k] for q in ['center_x','center_y']))))
  yield row|data
def study():
 d=tabla();out=[]
 for animal,td in d.groupby('raton'):
  row=mkbase(td.iloc[0]);a=triplet(td)
  for blocks,even in [(0,0),(30,0),(30,1),(60,0),(60,1)]:
   c,r,x=getmap(a,blocks,even)
   cv,rv,t=getmap(a,blocks,1-even) if blocks else (c,r,x)
   for e in ['valle10','valle','valle20','vuelta','deficit','bajada']:
    for mode in ['calidad','tasa']:
     for z in score(row,a,c,r,t,e,mode,x):
      z.update(bloque=blocks,parte=even)
      out.append(z)
 obs=pd.DataFrame(out)
 save(obs,'ca1_retorno')
 ans=[]
 for names,d0 in obs.groupby(['bloque','evento','lectura','modo']):
  t=d0.groupby('raton')[['n','gap','control','dif','parejas','propia_gap','propia_ctrl','e1','e3','r1','r3','espacio','snr_gap','snr_ctrl']].mean()
  for cut in [1,5,10]:
   z=t[t.n>=cut]
   if len(z)<4:continue
   one=dict(zip(['bloque','evento','lectura','modo'],names))|dict(minimo=cut,nrat=len(z),suma=z.n.sum(),dist=z.espacio.mean(),e1=z.e1.mean(),e3=z.e3.mean(),r1=z.r1.mean(),r3=z.r3.mean(),snr_gap=z.snr_gap.mean(),snr_ctrl=z.snr_ctrl.mean())
   for key in ['gap','control','dif','parejas','propia_gap','propia_ctrl']:
    s=z[[key,'n']].dropna()
    if len(s)<4:continue
    weighted=np.average(s[key],weights=s.n)
    v=s[key].to_numpy()
    r=stats.ttest_1samp(v,0)
    # Muestreo sencillo por animal. El p de inversión de signos se reserva para las comparaciones de interés.
    norm=inversions(v) if names[1]=='valle10' and names[3]=='calidad' and key in ['gap','dif'] else np.nan
    ci=r.confidence_interval()
    ans.append(one|dict(valor=key,n=len(s),media=s[key].mean(),mediana=s[key].median(),pondera=weighted,pos=int((v>0).sum()),li=ci.low,ls=ci.high,p_t=r.pvalue,p_signo=norm))
 g=pd.DataFrame(ans);save(g,'ca1_retorno_res')
 print(g.query("modo=='calidad' and evento=='valle10' and lectura=='giro' and minimo in [1,10] and valor in ['gap','control','dif']").round(4)[['bloque','minimo','nrat','suma','valor','media','li','ls','pondera','pos','p_t']].to_string(index=False))
if __name__=='__main__':study()
