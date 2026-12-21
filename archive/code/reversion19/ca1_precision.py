from ca1_dec import *
def nestedscale(tr):
 stv=tr['t'];n=len(stv)
 v=np.zeros_like(tr['Y']);r=np.zeros_like(v)
 for j in np.array_split(np.arange(n),4):
  k=(stv<stv[j[0]]-10)|(stv>stv[j[-1]]+10)
  assert len(j)>0 and np.sum(k)>=40 and not np.any(k[j])
  v[j],r[j],_,_,_=fit(pick(tr,k),pick(tr,j))
 energy=np.sum(v*v)
 return np.clip(np.sum(v*r)/max(1e-14,energy),0,1)
def error_angle(x,y):
 # Dirección no definida para un vector exactamente nulo, asignar la media bajo uniformidad.
 d=np.clip((x*y).sum(1)/np.maximum(np.linalg.norm(x,axis=1),1e-14),-1,1)
 return np.degrees(np.arccos(d))
def val(y,z,p):
 b=error_angle(z,y);a=error_angle(z+p,y)
 m=np.sum((y-z)**2,axis=1);v=np.sum((y-z-p)**2,axis=1)
 return dict(error0=b.mean(),error=a.mean(),grados=np.mean(b-a),mse0=m.mean(),mse=v.mean(),reduce=np.mean(m-v),
             mejora_rel=100*(m.mean()-v.mean())/m.mean(),cos=cr(p,y-z))
def evaluate2(tr,te,out='13'):
 a,s,z,b,e=fit(tr,te)
 alpha=nestedscale(tr)
 P=np.zeros_like(a);Z=np.zeros_like(a);H=np.zeros_like(a)
 S=np.zeros(len(a));f=te['t'];y=te['Y']
 for i,j in fold(f):
  train=pick(te,i)
  beta=nestedscale(train)
  new,_,base,_,motor=fit(train,pick(te,j))
  P[j]=new
  Z[j]=base
  S[j]=beta
  H[j]=(te['X'][j]-motor)@b
 outd=[]
 for name,w,p,avg in [('antiguo',z,a*alpha,alpha),('actual',Z,P*S[:,None],S.mean()),('comun',Z,H*alpha,alpha),('inicial',Z,P,1.),('previo',z,a,1.)]:
  r=dict(escala=avg,lectura=name,par=out,**val(y,w,p))
  for sel,mask in [('fuera',te['dist']>=20),('rapido',te['vel']>=6),('gira',te['vel']>=2)]:
   if np.any(mask):
    rr=val(y[mask],w[mask],p[mask]);r[sel+'_grados']=rr['grados'];r[sel+'_reduce']=rr['reduce']
  outd.append(r)
 return outd
def run():
 d=tabla();start=time.time();res=[]
 for ii,(animal,td) in enumerate(d.groupby('raton')):
  row=mkbase(td.iloc[0]);a=triplet(td)
  for cat,params in [('inicial',{}),('dos',{'seg':2.}),('cabeza',{'campo':'cabeza'}),('tres',{'seg':3.})]:
   w=assemble(a,params)
   for i,j in ([(0,2),(0,1),(1,2),(2,0)] if cat=='inicial' else [(0,2)]):
    out=evaluate2(w[i],w[j],10*(i+1)+(j+1))
    res.extend(row|dict(modo=cat)|r for r in out)
  print(ii,round(time.time()-start,1),flush=True)
 g=pd.DataFrame(res)
 save(g,'ca1_precision')
 t=g.query("modo=='inicial' and par==13")
 h=[]
 for name in ['antiguo','actual']:
  for k in ['grados','reduce']:
   h.append(dict(lectura=name,metrica=k,**prueba(t[t.lectura==name][k])))
 u=pd.DataFrame(h);u['holm4']=holm(u.p_media)
 save(u,'ca1_precision_prueba')
 print(u.round(6).to_string(index=False),flush=True)
 print(t.groupby('lectura')[['escala','error0','error','grados','mse0','mse','reduce','cos']].mean().round(5).to_string())
if __name__=='__main__':run()
