"""Reanálisis agregado de JCI Insight 202983. Python >=3.11. No persiste filas individuales."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
from python_calamine import CalamineWorkbook
import itertools,hashlib,math,argparse,urllib.request
from functools import lru_cache
NAME='PMC13726408__jciinsight-11-202983-s231.xlsx'
URL='https://pmc-oa-opendata.s3.amazonaws.com/PMC13726408.1/jciinsight-11-202983-s231.xlsx'
SHA='2735a0fc8f4cbd28300ebada134a409da4d22bb49fe9ffb47e61812a90145811'
SUB=['V1A1','V1B2','V1C1','V1D','V1E1','V1F','V0a1','V0c','V0d1']
def source(root,download=False):
 p=root/NAME
 if not p.exists()and (root/NAME.split('__')[1]).exists():p=root/NAME.split('__')[1]
 if not p.exists() and download:
  with urllib.request.urlopen(URL,timeout=60)as resp:v=resp.read(10000000)
  assert hashlib.sha256(v).hexdigest()==SHA
  root.mkdir(exist_ok=True,parents=True)
  with p.open('xb') as f:f.write(v)
 assert hashlib.sha256(p.read_bytes()).hexdigest()==SHA
 w=CalamineWorkbook.from_path(str(p))
 assert len(w.sheet_names)==30
 return [w.get_sheet_by_index(k).to_python()for k in range(30)]
def holm(p):
 a=np.asarray(p,dtype=float);assert np.isfinite(a).all()
 ix=np.argsort(a)
 return np.minimum(1,np.maximum.accumulate(a[ix]*np.arange(len(a),0,-1))[np.argsort(ix)])
def put(rows,nm,root):
 t=pd.DataFrame(rows)
 assert len(t)
 root.mkdir(exist_ok=True,parents=True)
 t.to_csv(root/('vesiculas_'+nm+'.tsv'),sep='\t',index=False,lineterminator='\n',float_format='%.12g')
 return t
def arr(t):
 return pd.DataFrame(t).apply(pd.to_numeric,errors='coerce').to_numpy(float)
def welch(a,b):
 x,y=len(a),len(b)
 u,v=np.var(a,ddof=1)/x,np.var(b,ddof=1)/y
 delta=b.mean()-a.mean()
 if u+v<=1e-22:return dict(b=delta,li=np.nan,ls=np.nan,p=np.nan,se=0.,gl=np.nan)
 se=np.sqrt(u+v);df=(u+v)**2/(u*u/(x-1)+v*v/(y-1));q=se*stats.t.ppf(.975,df)
 p=2*stats.t.sf(abs(delta)/se,df)
 return dict(b=delta,li=delta-q,ls=delta+q,p=p,se=se,gl=df)
@lru_cache(None)
def cmat(n,m):
 assert math.comb(n+m,n)<=350000
 partition=np.array(list(itertools.combinations(range(n+m),n)),int)
 M=np.full((len(partition),n+m),1./m)
 M[np.arange(len(partition))[:,None],partition]=-1./n
 return M
def test(a,b,perms=True):
 a,b=np.asarray(a,float),np.asarray(b,float)
 assert np.isfinite(a).all()and np.isfinite(b).all()and min(len(a),len(b))>=2
 k,m=len(a),len(b)
 u,v=a.mean(),b.mean()
 t=welch(a,b)
 loo=np.r_[v-(k*u-a)/(k-1),(m*v-b)/(m-1)-u]
 x=np.r_[a,b]
 d=dict(n0=k,n1=m,media0=u,media1=v,mediana0=np.median(a),mediana1=np.median(b),pct_media=100*(v/u-1)if u>0 else np.nan,uno_min=loo.min(),uno_max=loo.max(),**t)
 if perms:
  M=cmat(k,m)
  z=M@x
  p=np.mean(abs(z)>=abs(z[0])-1.e-11)
  assert np.isclose(z[0],v-u)
  r=M@stats.rankdata(x)
  d.update(p_perm=p,n_perm=len(M),p_rango=np.mean(abs(r)>=abs(r[0])-1.e-11))
 if x.min()>1.e-12:
  q=welch(np.log(a),np.log(b))
  d.update({str(i)+'_geo':100*np.expm1(q[i])for i in ('b','li','ls')})
  d['p_geo']=q['p']
 return d
def activity(tab,k):
 n0,n1={0:(7,7),22:(7,7),8:(4,6),24:(4,6),14:(5,5)}[k]
 y=tab[k][2:n0+n1+2]
 labs=[q[-5]for q in y]
 assert [i for i,j in enumerate(labs)if j]==[0,n0]
 g=(np.arange(len(y))>=n0)
 x=arr(y)[:,-3:]
 return g,x
def act(tab,out):
 qc=[];ft=[];sc=[];mix=[]
 for k in [0,22,8,24,14]:
  g,x=activity(tab,k)
  t,b,y=x.T;s=t-b
  group='humano'if k in [0,22]else 'cultivo'if k==14 else 'raton'
  material='vesiculas'if k in [0,8]else 'tejido'if k in [22,24]else 'neuronas'
  call=dict(hoja=k,especie=group,material=material)
  assert np.allclose(abs(s),y,atol=1.1e-6,rtol=0.)
  for name,z in [('comparador',~g),('alteracion',g)]:
   qc.append(dict(**call,grupo=name,n=sum(z),firmada=int((abs(s[z]-y[z])<=1.1e-6).sum()),absoluta=int((abs(abs(s[z])-y[z])<=1.1e-6).sum()),negativa=sum(s[z]<-1.1e-6),desvio=max(abs(s[z]-y[z]))))
  feats={'sensible':y,'total':t,'resistente':b,'fraccion':y/t,'con_signo':s,'cero':np.maximum(s,0.)}
  for label,a in feats.items():
   ft.append(dict(**call,variable=label,**test(a[~g],a[g])))
   if label not in ('sensible','con_signo','cero')or k==14:continue
   rel=(1-a[g]/a[~g].mean())*100
   j=23 if group=='humano'else 25
   u=arr(tab[j][2:])[:,1 if material=='tejido'else 2]
   if label=='sensible':assert np.allclose(rel,u,atol=2.e-10)
   sc.append(dict(**call,variable=label,n=len(u),reduccion=rel.mean(),publicada=u.mean(),error=max(abs(rel-u))))
  if k==22:
   for label,mask in [('quita',s>=-1.1e-6)]:
    ft.append(dict(**call,variable=label,**test(y[~g&mask],y[g&mask])))
  # La actividad en vesículas y en tejido se presenta sin asegurar aquí qué muestras se emparejan.
 for tag,kk in [('humano',(0,22)),('raton',(8,24))]:
  for label in ('sensible','con_signo','cero'):
   z=[]
   for k in kk:
    g,x=activity(tab,k)
    t,r,a=x.T
    if label!='sensible':a=t-r if label=='con_signo'else np.maximum(t-r,0.)
    z.append((1-a[g]/a[~g].mean())*100)
   # Solo descriptivo. La media del comparador se comparte y no es una constante conocida.
   a,b=z
   d=a[None,:]-np.array(list(itertools.permutations(b)),float)
   edges=2*stats.t.sf(abs(d.mean(axis=1))*np.sqrt(len(a))/d.std(axis=1,ddof=1),len(a)-1)
   mix.append(dict(especie=tag,metodo=label,n=len(a),vesiculas=a.mean(),tejido=b.mean(),delta=a.mean()-b.mean(),p_par_min=min(edges),p_par_max=max(edges),p_no_par=welch(a,b)['p']))
 t=pd.DataFrame(ft)
 for row,lab in [('sensible','holm5'),('fraccion','holm5_frac')]:
  u=t.variable==row;t.loc[u,lab]=holm(t.loc[u,'p_perm'])
 t['holm_todo']=holm(t.p_perm)
 put(t,'actividad',out);put(qc,'integridad',out);put(sc,'relativas',out);put(mix,'tejidos',out)
 print(t[t.variable.isin(['sensible','fraccion','con_signo'])][['especie','material','variable','pct_media','p','p_perm','holm5']].round(5).to_string(index=False),flush=True)
def exact_by(x,y,l):
 # Producto cruzado de sumas centradas en cada grupo. Usar búsqueda binaria para contar las colas.
 t=[];obs=0.
 for j in np.unique(l):
  a=x[l==j].copy();b=y[l==j].copy()
  a-=a.mean();b-=b.mean()
  assert len(a)<=7
  u=np.array(list(itertools.permutations(a)),float)@b
  obs+=a@b;t.append(u)
 if len(t)==1:t.append(np.array([0.]))
 a,b=t;v=np.sort(a);tot=len(a)*len(b)
 cut=abs(obs)-1.e-11*max(1.,abs(obs))
 h=int(np.searchsorted(v,-cut-b,'right').sum()+(len(v)-np.searchsorted(v,cut-b,'left')).sum())if cut>0 else tot
 assert 0<h<=tot
 if tot<500000:assert h==int((abs(a[:,None]+b[None,:])>=cut).sum())
 return h/tot,tot,h
def assoc(x,y,g):
 a=x.copy();b=y.copy()
 for k in np.unique(g):
  i=g==k;a[i]-=x[i].mean();b[i]-=y[i].mean()
 if min(np.linalg.norm(a),np.linalg.norm(b))<1.e-10:return np.nan
 return float(a@b/np.linalg.norm(a)/np.linalg.norm(b))
def clinical(tab,out):
 g0,m=activity(tab,0)
 ans=[]
 for k,lab in enumerate(['MMSE','peso','placas','ovillos'],4):
  f=arr(tab[k][2:16])
  z=f[:,-2]
  assert np.allclose(z,m[:,2],rtol=0,atol=6.e-7)and len(np.unique(z))==14
  mask=np.isfinite(f[:,-1]);x=z[mask];y=f[mask,-1];g=g0[mask]
  terms=['total','ajustada','control','AD']
  for i,name in enumerate(terms):
   sel=(~g if i==2 else g if i==3 else np.ones(len(x),bool))
   a=x[sel];b=y[sel];u=g[sel].astype(int)if i!=0 else np.zeros(len(a),int)
   n=len(a)
   r=assoc(a,b,u)
   if not np.isfinite(r):raise ValueError((k,name))
   df=n-1-len(np.unique(u))
   p=2*stats.t.sf(abs(r)*np.sqrt(df/(1.-r*r)),df)
   ranged=assoc(stats.rankdata(a),stats.rankdata(b),u)
   ll=[assoc(np.delete(a,j),np.delete(b,j),np.delete(u,j))for j in range(n)]
   if i>0:perm,count,tail=exact_by(a,b,u)
   else:perm,count,tail=np.nan,0,0
   t=np.tanh(np.arctanh(r)+np.array([-1.,1.])*stats.norm.ppf(.975)/np.sqrt(df-1))
   ans.append(dict(hoja=k,rasgo=lab,modelo=name,n=n,nAD=int(g[sel].sum()),r=r,r_rangos=ranged,li=t[0],ls=t[1],p=p,p_perm=perm,permutaciones=count,cola=tail,omite_min=np.nanmin(ll),omite_max=np.nanmax(ll),omite_n=np.isfinite(ll).sum()))
 t=pd.DataFrame(ans);t['holm16']=holm(t.p)
 for lab in terms:
  sel=t.modelo==lab
  t.loc[sel,'holm4']=holm(t.loc[sel,'p']if lab=='total'else t.loc[sel,'p_perm'])
 ix=t.p_perm.notna();t.loc[ix,'holm12']=holm(t.loc[ix,'p_perm'])
 print(t[t.modelo.isin(['total','ajustada'])][['rasgo','modelo','n','r','p','p_perm','holm4','omite_min','omite_max']].round(5).to_string(index=False),flush=True)
 put(t,'clinica',out)
def roc(tab,out):
 x=arr(tab[3][3:])[:,1:].T.ravel()
 g,raw=activity(tab,0)
 assert np.allclose(x,raw[:,2],rtol=0,atol=6.e-7)
 ranks=stats.rankdata(x)
 auc=lambda a,y:np.mean((a[y,None]<a[None,~y])+0.5*(a[y,None]==a[None,~y]))
 assert len(np.unique(x))==14
 A=auc(x,g)
 z=cmat(7,7)@ranks
 p=np.mean(abs(z)>=abs(z[0])-1.e-10)
 u=np.array([auc(np.delete(x,j),np.delete(g,j))for j in range(14)])
 def best(a,y):
  s=np.sort(a)
  q=(s[1:]+s[:-1])/2
  f=a[:,None]<q[None,:]
  v=(f[y].mean(axis=0)+(~f[~y]).mean(axis=0))/2.
  return q[np.isclose(v,v.max(),rtol=0.,atol=1.e-12)]
 rows=[]
 for kind in ['menor','central','mayor']:
  def pick(q):return q[0]if kind=='menor'else q[-1]if kind=='mayor'else q[len(q)//2]
  apparent=x<pick(best(x,g))
  leave=np.array([x[j]<pick(best(np.delete(x,j),np.delete(g,j))) for j in range(14)])
  rows.append(dict(empate=kind,n=len(x),p_auc=p,auc=A,auc_omite_min=u.min(),auc_omite_max=u.max(),n_cortes=len(best(x,g)),dentro=sum(apparent==g),fuera=sum(leave==g),sens=leave[g].mean(),esp=(~leave[~g]).mean()))
 print(rows[1],flush=True);put(rows,'roc',out)
def detached(t):
 return t[np.isfinite(t)]
def assembly(tab,out):
 rows=[];sens=[]
 for k,names,group,cat,offset in [(1,['completo','inter_1','inter_2'],'humano','montaje',3),(2,SUB,'humano','subunidad',3),(9,['completo','inter_1','inter_2','inter_3'],'raton','montaje',3),(10,SUB,'raton','subunidad',3),(12,['V1D_ARN'],'cultivo','ARN',2),(13,['V1D'],'cultivo','subunidad',2),(15,['completo','inter_1'],'cultivo','montaje',3),(26,['CLCN3'],'cultivo','control',2),(27,[s for s in SUB if s not in ['V1D','V1F']],'cultivo','subunidad',3),(28,['VGLUT1_PSD95','VGLUT1','PSD95'],'cultivo','contactos',2)]:
  X=arr(tab[k][offset:])[:,1:]
  assert X.shape[1]==2*len(names)
  for j,key in enumerate(names):
   a,b=[detached(v)for v in X[:,2*j:2*j+2].T]
   rows.append(dict(hoja=k,especie=group,familia=cat,medida=key,**test(a,b,k!=28)))
  if cat=='montaje':
   for j in [0,1]:
    V=X[:,j::2];V=V[np.isfinite(V).all(axis=1)]
    if j==0:A=V
    else:B=V
   check=max(np.ptp(A.sum(axis=1)),np.ptp(B.sum(axis=1)))
   # Separar cociente descriptivo si la fila corresponde al mismo material. La variable primaria sigue siendo el complejo completo.
   for n,f in [('fraccion',lambda z:z[:,0]/z.sum(axis=1)),('razon',lambda z:z[:,0]/z[:,1:].sum(axis=1))]:
    sens.append(dict(hoja=k,especie=group,medida=n,rango_suma=check,**test(f(A),f(B))))
 d=pd.DataFrame(rows)
 for tag,u in d.groupby('familia'):
  if tag=='contactos':continue
  d.loc[u.index,'holm_familia']=holm(u.p_perm)
 q=d.p_perm.notna();d.loc[q,'holm_todo']=holm(d.loc[q,'p_perm'])
 put(d,'montaje',out);put(sens,'cocientes',out)
 print(d[d.medida.isin(['completo','V1D','V1D_ARN'])][['especie','medida','n0','n1','pct_media','p','p_perm','holm_familia']].round(5).to_string(index=False),flush=True)
def acid(tab,out):
 items=[];summary=[];curves=[]
 for k,lab in [(11,'raton'),(16,'cultivo')]:
  s=arr(tab[k][2:]);t=s[:,0]
  assert np.allclose(t,np.arange(0.,501.,10.))
  cuts=np.flatnonzero([bool(v)for v in tab[k][1]])
  assert len(cuts)==7 and cuts[1]==1
  groups=np.split(s[:,1:],cuts[2:]-1,axis=1)
  assert all(np.isfinite(h).all()for h in groups)
  assert np.all(s[10,1:]==100.)
  for name,p in [('ATP',0),('sin_ATP',2),('inhibida',4)]:
   a,b=groups[p:p+2]
   for state,f in [('comparador',a),('alteracion',b)]:
    for it,v in enumerate(t):
     curves.append(dict(hoja=k,especie=lab,control=name,grupo=state,tiempo=v,n=f.shape[1],media=f[it].mean(),se=stats.sem(f[it]),mediana=np.median(f[it])))
   # Lectura primaria, caída media 100 a 500 segundos en unidades relativas al segundo 100.
   # Curva completa por columna. No se cuenta cada segundo como unidad experimental.
   fn={'integral':lambda z:100.-np.trapezoid(z[10:],x=t[10:],axis=0)/400.,
       'final':lambda z:100.-z[-1],'final_media':lambda z:100.-z[-6:].mean(axis=0),
       'antes':lambda z:z[10]-z[0],
       'deriva':lambda z:z[:10].mean(axis=0)-np.trapezoid(z[10:],x=t[10:],axis=0)/400.,
       'pendiente':lambda z:(z[10]-z[20])}
   for h,f in fn.items():
    u=f(a);v=f(b)
    if np.var(u)+np.var(v)<1.e-12:continue
    values=test(u,v)
    if u.mean()*v.mean()<=0:values['pct_media']=np.nan
    items.append(dict(hoja=k,especie=lab,control=name,medida=h,**values))
   # Interacción con cada control solo como contraste de magnitud. La dependencia entre controles es desconocida.
   if p>0:
    for h in ['integral','final']:
     f=fn[h]
     val=f(b).mean()-f(a).mean()
     base=f(groups[1]).mean()-f(groups[0]).mean()
     summary.append(dict(hoja=k,especie=lab,control=name,medida=h,entre_ATP=base,entre_control=val,delta=base-val))
 df=pd.DataFrame(items);df['holm_todo']=holm(df.p_perm)
 i=df.medida.eq('integral')&df.control.eq('ATP')
 df.loc[i,'holm2']=holm(df.loc[i,'p_perm'])
 put(df,'acidez',out);put(curves,'curvas',out);put(summary,'control',out)
 print(df.loc[df.medida.eq('integral'),['especie','control','n0','n1','media0','media1','p','p_perm','holm2']].round(6).to_string(index=False),flush=True)
def partitions(n,g):
 def rec(t):
  if len(t)==n:
   if max(t)==g-1:yield t
   return
  if n-len(t)+1+max(t)<g:return
  for i in range(min(g,max(t)+2)):
   yield from rec(t+[i])
 p=np.array(list(rec([0])),int)
 assert len(p)=={(6,3):90,(8,4):1701,(7,4):350}[(n,g)]
 M=np.stack([(p==j).astype(float)for j in range(g)],axis=1)
 M=M/M.sum(axis=2,keepdims=True)
 assert np.allclose(M.sum(axis=2),1.)
 return M
def linked(a,b,ii,tag,name,rows):
 # Correspondencia por columna como supuesto, y cota en la media por ratón si se pierde el enlace antes/después.
 # a y b son matrices de dos filas por número de células.
 m=3 if ii in [17,18]else 4
 assert a.shape[0]==b.shape[0]==2
 x,y=a[1]-a[0],b[1]-b[0]
 u,v=test(a[0],a[1]),test(b[0],b[1])
 d=test(x,y)
 P,Q=partitions(len(x),m),partitions(len(y),m)
 lo,hi=P.mean(axis=1)@x,Q.mean(axis=1)@y
 # Sin saber la agrupación de células por animal, recorrer todos los repartos no vacíos.
 # Cota amplia si ni siquiera se puede suponer conexión por columna entre antes y después.
 def bound(R,z):
  w=np.sort(R.mean(axis=1),axis=1)
  first,second=np.sort(z,axis=1)
  return ((w@(second[::-1]-first)).min(),(w@(second-first[::-1])).max())
 lowA,hiA=bound(P,a);lowB,hiB=bound(Q,b)
 cells=dict(n_ratones=m,asignaciones=len(P)*len(Q),delta_animal_min=hi.min()-lo.max(),delta_animal_max=hi.max()-lo.min(),sin_enlace_min=lowB-hiA,sin_enlace_max=hiB-lowA,piso_p_bilateral=2/math.comb(m*2,m))
 rows.append(dict(hoja=ii,clase=tag,medida=name,antes0=u['media0'],despues0=u['media1'],antes1=v['media0'],despues1=v['media1'],**d,**cells))
def electric(tab,out):
 data=[]
 for i,tag in [(17,'frecuencia'),(18,'amplitud')]:
  t=arr(tab[i][2:])[:,1:]
  assert t.shape==(2,12)
  a,b=t.reshape(2,2,6)
  linked(a,b,i,'sEPSC',tag,data)
 p=arr(tab[19][2:]);times=p[:,0]
 assert np.allclose(times,[20,50,100,200,400])
 w=p[:,1:]
 assert w.shape==(5,30)
 a=w[:,:16].reshape(5,2,8);b=w[:,16:].reshape(5,2,7)
 for j,ms in enumerate(times):
  linked(a[j],b[j],19,'PPR',str(int(ms)),data)
 linked(a.mean(axis=0),b.mean(axis=0),19,'PPR','media',data)
 q=pd.DataFrame(data);q['holm_celulas']=holm(q.p_perm)
 put(q,'electricidad',out)
 print(q[['clase','medida','media0','media1','b','delta_animal_min','delta_animal_max','sin_enlace_min','sin_enlace_max']].round(4).to_string(index=False),flush=True)
def slices(tab,out):
 rows=[]
 j=arr(tab[20][1:])[:,1]
 z=arr(tab[29][2:])[:,1:]
 assert len(j)==12 and z.shape==(12,8)
 q=np.insert(z,3,j,axis=1)
 for nr,name in enumerate(SUB):
  x=q[:,nr].reshape(4,3)
  for a,b,key in [(0,1,'Ab_control'),(1,2,'pre1_Ab'),(1,3,'pre2_Ab'),(0,2,'pre1_control'),(0,3,'pre2_control')]:
   rows.append(dict(hoja=20 if name=='V1D'else 29,medida=name,contraste=key,**test(x[a],x[b])))
 t=arr(tab[21][2:])[:,1:]
 assert t.shape==(10,4)
 for f,n in [(t[:5],'completo'),(t[5:],'intermedio')]:
  for a,b,key in [(0,1,'Ab_control'),(1,2,'pre1_Ab'),(1,3,'pre2_Ab'),(0,2,'pre1_control'),(0,3,'pre2_control')]:
   rows.append(dict(hoja=21,medida=n,contraste=key,**test(detached(f[:,a]),detached(f[:,b]))))
 d=pd.DataFrame(rows);d['holm_todo']=holm(d.p_perm);d['holm_todo_t']=holm(d.p)
 m=d.medida.isin(['completo','V1D'])&d.contraste.isin(['pre1_Ab','pre2_Ab'])
 d.loc[m,'holm4']=holm(d.loc[m,'p_perm'])
 put(d,'cortes',out)
 print(d.loc[m,['medida','contraste','n0','n1','pct_media','p','p_perm','holm4']].round(4).to_string(index=False),flush=True)
def main():
 p=argparse.ArgumentParser()
 p.add_argument('--entradas',type=Path,default=Path('fuentes'))
 p.add_argument('--salida',type=Path,default=Path('recalculo'))
 p.add_argument('--descargar',action='store_true')
 a=p.parse_args()
 t=source(a.entradas,a.descargar)
 for f in [act,clinical,roc,assembly,acid,electric,slices]:f(t,a.salida)
if __name__=='__main__':main()
