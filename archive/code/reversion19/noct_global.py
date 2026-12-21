from noct_metaboloma import *
def gram(x,verify=False):
 # 4 groups × n × metabolites. May pass 4 arrays with different n.
 m=np.array([v.mean(0) for v in x])
 raw=m@m.T/m.shape[1]
 g=raw-np.diag([v.var(0,ddof=1).mean()/len(v) for v in x])
 if verify:
  for i,r in enumerate(x):
   for j,s in enumerate(x):
    y=r@s.T/r.shape[1]
    if i==j:y=y[~np.eye(len(y),dtype=bool)]
    assert np.isclose(y.mean(),g[i,j],atol=1e-10)
 return g,raw
def measure(G):
 def dot(x,y):return x@G@y
 def q(x):return dot(x,x)
 a=np.array([-1,1,0,0]);b=np.array([0,0,-1,1])
 p=np.array([-1,0,1,0]);h=p+b;d=b-a
 assert np.isclose(q(h)-q(a),2*(dot(a,p)+dot(a,d))+q(p+d))
 assert np.isclose(q(b)-q(a),2*dot(a,d)+q(d))
 good=q(a)>0
 return dict(WT=q(a),shNoct=q(b),pre=q(p),post=q(p+d),cambio=q(d),de_WT_basal=q(h),
  dif_respuesta=q(b)-q(a),dif_origen=q(h)-q(a),p_a=dot(p,a),d_a=dot(d,a),
  doble=dot(a,b),traza=dot(p,d),fraccion_pre=dot(p,a)/q(a) if good else np.nan,
  fraccion_cambio=dot(d,a)/q(a) if good else np.nan,
  paralelo=dot(a,b)/q(a) if good else np.nan,
  perpendicular=q(b)-dot(a,b)**2/q(a) if good else np.nan)
K=['dif_respuesta','dif_origen','p_a','d_a']
def holm(p):
 r=np.argsort(p)
 return np.minimum(1,np.maximum.accumulate(np.asarray(p)[r]*np.arange(len(r),0,-1)))[np.argsort(r)]
def perms(x):
 idx=np.arange(12).reshape(4,3)
 splits=np.array([[list(k),[i for i in range(6) if i not in k]] for k in itertools.combinations(range(6),3)])
 a=idx[::2].flatten()[splits]
 b=idx[1::2].flatten()[splits]
 allx=x.reshape(12,-1)
 z=[]
 for i,j in itertools.product(a,b):
  v=allx[np.array([i[0],j[0],i[1],j[1]])]
  g,_=gram(v)
  z.append(measure(g))
 t=pd.DataFrame(z)
 p=[]
 for k in K:
  u=t[k];v=u.iloc[0]
  r=min(1.,2*min(np.mean(u<=v+1.e-10),np.mean(u>=v-1.e-10)))
  p.append(dict(test=k,observado=v,p=r,minimo=u.min(),maximo=u.max(),media=u.mean()))
 p=pd.DataFrame(p);p['holm4']=holm(p.p)
 return p
def verify():
 rng=np.random.default_rng(12672471)
 h=[]
 for rep in range(2000):
  c=rng.normal(size=(1,1,30));dif=rng.normal(size=(1,1,30))
  x=c+(np.arange(4).reshape(4,1,1)%2)*dif+rng.normal(size=(4,3,30))*np.array([.3,.5,1.3,1.2])[:,None,None]
  g,r=gram(x,rep<100)
  for kind,u in [('corregida',g),('simple',r)]:h.append(dict(tipo=kind,**measure(u)))
 d=pd.DataFrame(h)
 s=d.groupby('tipo')[K].agg(['mean','sem'])
 assert all(abs(s.loc['corregida',(j,'mean')])<4*s.loc['corregida',(j,'sem')] for j in K)
 print(s.round(4).to_string())
def run():
 names,x,y=raw_data()
 nm=tsv
 z=np.log2(y).transpose(1,2,0)
 c=z-z.mean(2,keepdims=True)
 u=np.log2(x).transpose(1,2,0)
 assert np.allclose(c,u-u.mean(2,keepdims=True))
 m=np.median(z-z.mean((0,1)),axis=2,keepdims=True)
 rank=stats.rankdata(z,axis=2)/170-.5
 dup=pd.read_csv(R/'nc_metabolitos.tsv',sep='\t').nombre_1.duplicated(keep=False).values
 assert dup.sum()==12
 test=c[:,:,~dup]
 unique= test-test.mean(2,keepdims=True)
 centered=c-c.mean((0,1))
 clip=np.clip(centered,-1,1);clip-=clip.mean(2,keepdims=True)
 rows=[];ps=[];omit=[];components=[]
 x0={'CLR':c,'original':u,'cruda':z,'mediana':z-m,'rango':rank,'sin_repetidos':unique,'recorte':clip}
 for kind,t in x0.items():
  g,raw=gram(t,True)
  for method,mat in [('corregida',g),('simple',raw)]:
   rows.append(dict(escala=kind,metodo=method,**measure(mat)))
  ps.append(perms(t).assign(escala=kind))
  for j in range(12):
   v=[np.delete(t[i],j%3,axis=0) if i==j//3 else t[i] for i in range(4)]
   omit.append(dict(escala=kind,omision='muestra',nombre=C[j//3]+'_'+str(j%3+1),**measure(gram(v,True)[0])))
  if kind=='CLR':
   for j,met in enumerate(names):
    v=np.delete(t,j,axis=2)
    v-=v.mean(-1,keepdims=True)
    omit.append(dict(escala=kind,omision='pico',nombre=met,**measure(gram(v)[0])))
    components.append(dict(nombre=met,**measure(gram(t[:,:,[j]])[0])))
   for k,v0 in measure(g).items():
    if k in K+['WT','shNoct','pre','post','cambio','de_WT_basal']:assert np.isclose(np.mean([w[k] for w in components]),v0)
 h=tsv(rows,'geometria');p=tsv(pd.concat(ps,ignore_index=True),'geometria_perm')
 o=tsv(omit,'geometria_omite')
 tsv(components,'geometria_pico')
 print(h.query("metodo=='corregida' or escala=='CLR'")[['escala','metodo','WT','shNoct','pre','post','cambio','de_WT_basal','paralelo','perpendicular']+K].round(5).to_string(index=False))
 print(p.head(4).round(5).to_string(index=False))
 print(o[o.escala=='CLR'].groupby('omision')[K].agg(['min','max']).round(4).to_string())
if __name__=='__main__':
 assert __debug__
 verify();run()
