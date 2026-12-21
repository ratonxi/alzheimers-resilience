"""Cotas agudas de movilidad binaria con un resultado no negativo de media conocida."""
from gvb_respuesta import *
from scipy.optimize import linprog
def masas(p,q,bp,bm,yp,ym):
 # Medias basales b y finales y. Primer y segundo sufijos = positivas y negativas.
 assert 0<p<1 and 0<q<1 and min(bp,bm,yp,ym)>=0
 a=q*yp;b=(1-q)*ym;y=a+b;c=p*bp+(1-p)*bm
 x=y-c
 # K es la masa de intensidad final que corresponde al grupo inicialmente positivo si la ganancia media es igual en ambos.
 k=p*(bp+x)
 assert np.isclose(y-k,(1-p)*(bm+x))
 return a,b,k
def minima(p,q,a,b,k,U):
 if not (-1e-10<=k<=p*U+1e-10 and -1e-10<=a+b-k<=(1-p)*U+1e-10 and a<=q*U+1e-10 and b<=(1-q)*U+1e-10):return np.inf
 return abs((k-a)/U)+abs(p-q-(k-a)/U)
def tope_necesario(p,q,a,b,k,h=None):
 if k<0 or a+b-k<0:return np.inf
 low=max(k/p,(a+b-k)/(1-p),a/q,b/(1-q))
 if h is None:return low
 d=p-q
 if h<abs(d)-1e-10:return np.inf
 aux=h+np.sign(k-a)*d
 if np.isclose(k,a,atol=1.e-10,rtol=0):return low
 if aux<=1e-12:return np.inf
 return max(low,2*abs(k-a)/aux)
def banda(p,q,a,b,U,h):
 assert h>=abs(p-q)-1e-12 and U+1.e-12>=max(a/q,b/(1-q))
 li=max(0.,a+b-(1-p)*U,a+U*(p-q-h)/2)
 ls=min(a+b,p*U,a+U*(p-q+h)/2)
 assert ls>=li-1.e-8
 return li,ls
def lp(p,q,a,b,U,k=None,h=None,sgn=1):
 # Método independiente por masas celulares y de intensidad. ++,+−,−+,−−
 eq=[];be=[]
 for f,v in [([1,1,1,1],1.),([1,1,0,0],p),([1,0,1,0],q)]:
  eq.append(f+[0]*4);be.append(v)
 for f,v in [([1,0,1,0],a),([0,1,0,1],b)]:
  eq.append([0]*4+f);be.append(v)
 m=[0,1,1,0]+[0]*4;j=[0]*4+[1,1,0,0];ub=np.c_[-U*np.eye(4),np.eye(4)];bv=[0.]*4
 if k is not None:eq.append(j);be.append(k);obj=m
 else:ub=np.vstack([ub,m]);bv.append(h);obj=np.array(j)*sgn
 r=linprog(obj,A_ub=ub,b_ub=bv,A_eq=eq,b_eq=be,bounds=(0,None),method='highs')
 if r.status==2:return np.inf
 assert r.success
 return r.fun*sgn
def check(n=300):
 rng=np.random.default_rng(20261220);yes=0;worst=0
 for i in range(n):
  p,q=rng.uniform(.005,.995,2);bp,bm,yp,ym=rng.uniform(.01,5,4)
  if i%7==0:q=p
  if i%11==0:bp=bm=yp=ym=1.
  a,b,k=masas(p,q,bp,bm,yp,ym);U=rng.uniform(1,3)*max(yp,ym)
  r=minima(p,q,a,b,k,U);o=lp(p,q,a,b,U,k=k)
  if np.isfinite(r):
   yes+=1;assert abs(r-o)<1.e-8;worst=max(worst,abs(r-o))
   if r>abs(p-q)+1.e-7:assert np.isclose(tope_necesario(p,q,a,b,k,r),U)
  else:assert o==np.inf
  h=rng.uniform(abs(p-q),1)
  if i%4==0:h=abs(p-q)
  for s,l in zip([1,-1],banda(p,q,a,b,U,h)):
   val=lp(p,q,a,b,U,h=h,sgn=s);assert abs(l-val)<1.e-8
   worst=max(worst,abs(l-val))
 # Marginales iguales, sin diferencia basal y con ventaja final: transferencias en ambos sentidos.
 assert np.isclose(minima(.2,.2,.4,.8,.24,2),.16)
 assert np.isinf(tope_necesario(.2,.2,.4,.8,.24,0))
 assert np.isclose(minima(.2,.4,.4,.6,.2,1.2),.2)
 save([dict(ejemplos=n,programas=n*3,viables=yes,nulos=n-yes,max_error=worst)],'gvb_validar')
def evaluar():
 out=[];curve=[];agg=[]
 for z,m in [('6F','ARC'),('6G','c-FOS')]:
  a=intensities(z,True)
  for rep,d in a.groupby(level='exp'):
   df=d.droplevel('exp');c=df.loc['Ctr'];t=df.loc['4BF']
   assert t['wm']==t['wp'] and c['wm']==c['wp']
   p=c.np/(c.np+c.nm);q=t.np/(t.np+t.nm);den=t['0']-c['0']
   assert den>0
   bp,bm,yp,ym=c.p,c.m,t.p,t.m
   A,B,K=masas(p,q,bp,bm,yp,ym)
   h=abs(q-p);M=max(yp,ym)
   im=(ym-bm)/den;ip=(yp-bp)/den;D=ip-im
   G=(A+B-p*bp-(1-p)*bm)/den;mix=(q-p)*(bp-bm)/den
   assert np.isclose(G,im+q*D+mix)
   assert np.isclose((K/p-(A+B-K)/(1-p))-(bp-bm),0)
   f=(1-im)/D if D else np.nan
   row=dict(medida=m,replica=rep,inicial=p,final=q,variacion=q-p,min_etiqueta=h,total_base=(c.np+c.nm)/c.wm,total_estimulo=(t.np+t.nm)/t.wm,razon_numero=(t.np+t.nm)/t.wm/((c.np+c.nm)/c.wm),
     im=im,ip=ip,dif=D,ventaja=q*D,mezcla=mix,global_obs=G,frac_necesaria=f,alcanzable=0<=f<=1,porcion_deficit=q*D/(1-im) if im<1 else np.nan,
     minimo_tope=tope_necesario(p,q,A,B,K)/M,un_sentido=tope_necesario(p,q,A,B,K,h)/M,
     contrapeso=(K-A)/M,base_p=bp,base_m=bm,final_p=yp,final_m=ym,den=den)
   out.append(row)
   for u in np.linspace(1,4,61):
    U=u*M;hm=minima(p,q,A,B,K,U)
    assert np.isclose(hm,lp(p,q,A,B,U,k=K))
    for extra in [0,.01,.025,.05,.1,.2,1.]:
     li,ls=banda(p,q,A,B,U,min(1,h+extra))
     curve.append(dict(medida=m,replica=rep,tope=u,extra=extra,h_min=hm,h_neto=h,necesario_extra=hm-h,li=(li-K)/(p*(1-p)*den),ls=(ls-K)/(p*(1-p)*den)))
 x=pd.DataFrame(out);save(x,'gvb_etiquetas');save(curve,'gvb_sensibilidad')
 for m,t in x.groupby('medida'):
  for k in ['inicial','final','variacion','min_etiqueta','razon_numero','im','ip','dif','ventaja','mezcla','global_obs','porcion_deficit']:
   r=summary(t[k],medida=m,variable=k)
   for nm in ['p','pt','pw','perm','nulidad','precision_equiv_1']:r.pop(nm)
   agg.append(r)
 save(agg,'gvb_reparto')
 return x
if __name__=='__main__':
 check()
 d=evaluar();print(d[['medida','replica','inicial','final','razon_numero','global_obs','ventaja','ip','im','frac_necesaria','un_sentido']].round(4).to_string(index=False))
