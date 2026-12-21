"""Comprobaciones exclusivamente con las dos tablas de coeficientes públicos.
Índices 0:D-C, 1:F-C, 2:R-C, 3:F-D, 4:R-D, 5:F-R. F es fragilidad.
No se infiere quién está en cada muestra. Las cotas no requieren datos de las personas."""
from vf_comun import *
from scipy import stats
from scipy.linalg import eigvalsh
from vf_pep_persona import Q4,Q5
from types import SimpleNamespace
import hashlib
NAMES=['Dementia_Control','Frail_Control','Resilient_Control','Frail_Dementia','Resilient_Dementia','Frail_Resilient']
TERM=['cogn_global_lv','gpath']
L=np.array([[1.,0,0],[0,1.,0],[0,0,1.],[-1.,1.,0],[-1.,0,1.],[0,1.,-1.]])
def readtab(folder):
 a,b=[pd.read_csv(folder/f)for f in [Q4,Q5]]
 return matrix(a,b)
def matrix(a,b):
 names=['estimate','std.error','statistic','p.value','padjBH']
 key=a.drop_duplicates('FullPeptide').sort_values('FullPeptide').set_index('FullPeptide').FullPeptideID
 key2=b.drop_duplicates('FullPeptide').sort_values('FullPeptide').set_index('FullPeptide').FullPeptideID
 assert key.equals(key2)and key.is_unique and len(key)==3696
 ids=pd.DataFrame({'id_pub':key.values,'etiqueta':[hashlib.sha256(i.encode()).hexdigest()[:14]for i in key.index]})
 ids['simbolo']=ids.id_pub.str.rsplit('_',n=2).str[0]
 def matrices(t,group,order,params):
  assert len(t)==len(order)*len(ids)and not t.duplicated([group,'FullPeptide']).any()
  M=[t.pivot(columns='FullPeptide',index=group,values=j).loc[order,key.index].to_numpy(dtype=float)for j in names]
  c,s,u,p,q=M
  assert abs(u-c/s).max()<2e-12 and np.isfinite(M).all()
  assert np.max(abs(bh(p,0)-q))<1e-12
  i=np.arange(82,103);e=abs(np.log(2*stats.t.sf(abs(u)[:,:,None],i-params))-np.log(p)[:,:,None])
  assert e.min(axis=2).max()<1e-12 and ((e<1.e-12).sum(axis=2)==1).all()
  n=i[e.argmin(axis=2)]
  assert np.array_equal(n,np.broadcast_to(n[:1],n.shape))
  return c,s,u,p,q,n[0]
 c,s,t,p,q,n=matrices(a,'contrasts',['class1'+j for j in NAMES],8)
 b0,e,tx,v,w,nv=matrices(b,'term',TERM,7)
 assert np.array_equal(n,nv)
 assert all(np.array_equal(z[3],z[5])for z in [c,s,t,p,q])
 assert abs(c[:5]-L[:5]@c[:3]).max()<1.e-13
 ids['n']=n
 return SimpleNamespace(ids=ids,n=n,c=c,s=s,t=t,p=p,q=q,b=b0,e=e,v=v,w=w,coef=(c[1]-c[2]),keys=key.index)
def bounds(s):
 """Los dos extremos proyectan F-C y R-C sobre D-C. No requieren independencia."""
 h=s[0]
 m=(h**2+s[1:3]**2-s[3:5]**2)/(2*h)
 z=s[1:3]**2-m**2
 assert (z>0).all()
 u,v=np.sqrt(z)
 return np.sqrt((m[0]-m[1])**2+(u-v)**2),np.sqrt((m[0]-m[1])**2+(u+v)**2)
def square(s):
 """Geometría por forma, salvo entrada FR. Escala H[0,0] unitaria."""
 v=(s[:5]/s[:1])**2
 a,b=(1.+v[1:3]-v[3:5])/2
 x,y=np.sqrt(v[1]-a*a),np.sqrt(v[2]-b*b)
 return a,b,x,y
def varmat(s,rho):
 a,b,x,y=square(s)
 return np.array([[1.,a,b],[a,a*a+x*x,a*b+rho*x*y],[b,a*b+rho*x*y,b*b+y*y]])
def system(d):
 """Igualdad entre sumas de cuadrados sin los términos clínicos. 5 incógnitas."""
 a,b,x,y=square(d.s)
 k,h=(d.c[1]-a*d.c[0])/x,(d.c[2]-b*d.c[0])/y
 t=d.e[1]/d.e[0]
 m,n=d.b[0],d.b[1]/t
 return np.c_[-(k*k+h*h),-2*k*h,(d.n-7)*d.e[0]**2,m*m+n*n,2*m*n],(d.n-8)*d.s[0]**2+d.c[0]**2
def model_blocks(d):
 """Solo se agrupa por razones de errores coincidentes, sin información individual."""
 h=pd.DataFrame(np.c_[d.n,(d.s[1:5]/d.s[:1]).T,d.e[1]/d.e[0]]).round(9)
 return sorted(h.groupby(list(h.columns),sort=True).indices.values(),key=lambda z:(-len(z),min(z)))
def fitlin(A,B):
 scale=np.linalg.norm(A,axis=0)
 y=A/scale
 cf,_,rank,spec=np.linalg.lstsq(y,B,rcond=None)
 assert rank==5
 cf/=scale
 aa,g,h,cc,e=cf
 r,t=-g/aa,-e/cc
 assert abs(r)<1. and abs(t)<1. and h>0
 rest=np.array([aa*(1-r*r)-1.,cc*(1.-t*t)/h-1])
 return r,t,h,max(abs(rest)),spec[0]/spec[-1],cf
def fitblocks(d,minimum=8):
 A,B=system(d)
 log=[]
 u=np.full(len(B),np.nan);diag0=np.full((3,len(B)),np.nan)
 for block in model_blocks(d):
  if len(block)<minimum:continue
  # Exigir coincidencia de razones y verificar en datos no usados para el ajuste.
  Xi,Yi=A[block],B[block]
  r,t,h,e,cond,cf=fitlin(Xi,Yi)
  z=np.vstack([d.s[:5,block]/d.s[:1,block],d.e[1,block]/d.e[0,block]])
  assert np.max(np.ptp(z,axis=1))<5e-11
  err=np.max(abs((Xi@cf-Yi)/Yi))
  j=len(block)
  # Calibración repetida. Una fila reservada en los grupos pequeños.
  test=[]
  for chunk in np.array_split(np.arange(j),min(j,8)):
   q=np.ones(j,bool);q[chunk]=False
   rr,tt,hh,ee,co,cc=fitlin(Xi[q],Yi[q])
   diff=np.max(abs((Xi[chunk]@cc-Yi[chunk])/Yi[chunk]))
   test.append(max(diff,abs(rr-r),abs(tt-t),abs(hh/h-1.),ee))
  assert max(e,err,max(test))<1.e-7 and cond<1e6
  H=varmat(d.s[:,block[0]],r)
  ratio=np.sqrt(L[5]@H@L[5])
  u[block]=ratio*d.s[0,block]
  diag0[:,block]=np.array([r,t,h])[:,None]
  log.append(dict(n=d.n[block[0]],formas=j,condicion=cond,error_rel=err,identidad=e,error_fuera=max(test),factor=ratio))
 return u,pd.DataFrame(log),diag0
def singleremoval(d,mat,mask):
 """Con una observación menos, H-Hcompleta es de rango 1.
 El menor autovalor generalizado en dos bloques fija el factor de escala.
 No se estima el vector de diseño retirado."""
 s=d.s[:,mask];a,b,x,y=square(s)
 s0=[];errors=[]
 for j in range(len(a)):
  v=varmat(s[:,j],0.)
  v0=[eigvalsh(mat[np.ix_(k,k)],v[np.ix_(k,k)])[-1] for k in [[0,1],[0,2]]]
  delta=v0[0]*v-mat
  assert delta[0,0]>1.e-11
  v[1,2]=v[2,1]=(delta[0,1]*delta[0,2]/delta[0,0]+mat[1,2])/v0[0]
  r=np.linalg.eigvalsh(v*v0[0]-mat)
  errors.append(max(abs(v0[0]-v0[1]),np.max(abs(r[:2]))))
  s0.append(s[0,j]*np.sqrt(L[5]@v@L[5]))
 assert max(errors)<2.e-8
 return np.array(s0),max(errors)
def rebuild(d):
 low,high=bounds(d.s)
 pred,report,diag=fitblocks(d)
 i=np.where(d.n==102)[0][0]
 full=varmat(d.s[:,i],diag[0,i])
 pred1,error=singleremoval(d,full,d.n==101)
 method=np.where(np.isfinite(pred),'dos_modelos','intervalo')
 match=pred[d.n==101];idx=np.isfinite(match)
 if idx.any():assert abs(match[idx]-pred1[idx]).max()<1e-9
 method[(d.n==101)&~np.isfinite(pred)]='rango_uno'
 pred[d.n==101]=pred1
 use=np.isfinite(pred)
 assert (low[use]<pred[use]+1e-9).all()and(high[use]>pred[use]-1e-9).all()
 return np.where(use,pred,low),np.where(use,pred,high),method,report,diag,error

def profiles(d,sl,sh):
 out={'publicado':(d.p,d.q)}
 for name,s in [('inf',sl),('sup',sh)]:
  p=d.p.copy();p[5]=2*stats.t.sf(abs(d.coef)/s,d.n-8)
  out[name]=p,bh(p,0)
 return out
def summarize(d,profiles,method):
 a=[]
 p0=d.p
 for rev,(p,q)in profiles.items():
  adj=bh(p)
  for k,nm in enumerate(NAMES):
   a.append(dict(escenario=rev,contraste=nm,p_lt05=(p[k]<.05).sum(),bh_dentro=(q[k]<.05).sum(),bh_entre=(adj[k]<.05).sum(),holm_entre=(holm(p[k])<.05).sum(),pasa_antes_ahora_no=((d.q[k]<.05)&(q[k]>=.05)).sum(),no_antes_ahora_si=((d.q[k]>=.05)&(q[k]<.05)).sum()))
 for k,nm in enumerate(TERM):
  a.append(dict(escenario='publicado',contraste=nm,p_lt05=(d.v[k]<.05).sum(),bh_dentro=(d.w[k]<.05).sum(),bh_entre=(bh(d.v[k])<.05).sum(),holm_entre=(holm(d.v[k])<.05).sum(),pasa_antes_ahora_no=0,no_antes_ahora_si=0))
 b=[];c=[]
 for rev,(p,q)in profiles.items():
  change=(d.q<.05)!=(q<.05)
  cat=(q<.05).any(axis=0)
  lab=d.ids.simbolo
  b.append(dict(escenario=rev,aciertan=cat.sum(),simbolos=lab[cat].nunique(),cambia_alguna=change.any(axis=0).sum(),otras_cinco=change[:5].any(axis=0).sum(),f_r=(q[5]<.05).sum(),cambia_fr=change[5].sum(),baja_fr=(q[5,method!='intervalo']<.05).sum(),cambia_otra_decision=((d.q<.05).any(axis=0)!=cat).sum()))
  for nombre,mask in [('p_nominal',d.v[0]<.05),('bh_tabla2',d.w[0]<.05),('bh_entre',bh(d.v[0])<.05)]:
   l=(q[1]<.05)&mask;h=(q[4]<.05)&mask
   n=l|h
   c.append(dict(escenario=rev,criterio=nombre,cognicion=mask.sum(),frail=l.sum(),resilient=h.sum(),bajan_f=(l&(d.c[1]<0)).sum(),suben_f=(l&(d.c[1]>0)).sum(),suben_r=(h&(d.c[4]>0)).sum(),suma=l.sum()+h.sum(),ambas=(l&h).sum(),distintas=n.sum(),simbolos=lab[n].nunique(),simbolos_f=lab[l].nunique(),simbolos_r=lab[h].nunique(),VGF_R=(h&lab.eq('VGF')).sum(),SST_R=(h&lab.eq('SST')).sum(),TAC1_R=(h&lab.eq('TAC1')).sum()))
 return [pd.DataFrame(z)for z in [a,b,c]]
def run_table(src,out):
 d=readtab(src)
 low,high,met,report,diag,er=rebuild(d)
 lo,hi=bounds(d.s)
 prof=profiles(d,low,high)
 comp=summarize(d,prof,met)
 t=d.ids.copy()
 t['metodo']=met;t['efecto_publicado']=d.c[5];t['efecto_recalculado']=d.coef
 t['signo_distinto']=np.sign(d.c[5])!=np.sign(d.coef)
 t['ee_publicado']=d.s[5]
 t['ee_geometria_inf']=lo;t['ee_geometria_sup']=hi
 t['ee_inf']=low;t['ee_sup']=high
 for k,(p,q)in prof.items():
  t['p_FR_'+k]=p[5];t['bh_FR_'+k]=q[5];t['bh_FC_'+k]=q[1];t['bh_RD_'+k]=q[4]
  t['bh_entre_FR_'+k]=bh(p[5])
 t['p_cognicion']=d.v[0];t['bh_cognicion']=d.w[0]
 t['FC_nominal']=((t.p_cognicion<.05)&(t.bh_FC_publicado<.05))
 t['RD_nominal']=((t.p_cognicion<.05)&(t.bh_RD_publicado<.05))
 assert (t.FC_nominal&t.RD_nominal).sum()==1
 assert t.id_pub[t.FC_nominal&t.RD_nominal].item()=='MAP2_HPPE_17'
 d0=profiles(d,lo,hi)
 tb=summarize(d,d0,np.repeat('intervalo',len(t)))
 for name,v in zip(['contrastes','cambios','seleccion'],comp):save0(v,out,'tablas_'+name)
 for name,v in zip(['contrastes','cambios','seleccion'],tb):save0(v,out,'tablas_solo_geometria_'+name)
 save0(report,out,'tablas_bloques')
 save0(t,out,'tablas_por_forma')
 save0(t.loc[t.FC_nominal|t.RD_nominal].copy(),out,'tablas_figura5')
 save0(pd.DataFrame([dict(n=len(t),distintos=(~np.isclose(d.c[5],d.coef,rtol=0.,atol=1.e-10)).sum(),cambian_signo=t.signo_distinto.sum(),error_maximo=abs(d.coef-d.c[5]).max(),error_rango=er,consistencia_cinco=abs(d.c[:5]-L[:5]@d.c[:3]).max(),repetidos=(d.s[3]==d.s[5]).sum())]),out,'tablas_integridad')
 return d,comp,t
if __name__=='__main__':
 d,c,t=run_table(Path('fuentes'),Path('res'))
 for z in c:print(z.to_string(index=False))
