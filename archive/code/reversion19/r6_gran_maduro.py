from r6_granulos import *
from r6_maduro import raw,runfit
CG=['CHGA','CHGB','SCG5']
KEPT=list(dict.fromkeys(G+V+CG+'GAD2 GAD1 SST SLC32A1 CPE PCSK1 PCSK2 NPTXR RPH3A NPTX2 NRXN3 NRXN1 NRXN2'.split()))
def separate(d,t,s):
 def v(x,lib):
  z=np.log2((x+.5).div(lib/1.e6,axis=0))
  z['gr']=z[G].mean(axis=1)
  z['ves']=z[V].mean(axis=1)
  z[BASE]=z.gr-z.ves
  z['otras_ves']=z[CG].mean(axis=1)-z.ves
  z['quita_VGF']=z[['SCG2','SCG3']].mean(axis=1)-z.ves
  z['suma']=np.log2((x[G].sum(axis=1)+.5)/(x[V].sum(axis=1)+.5))
  for g in G+['SST','GAD2','SLC32A1']:z[g+'_ves']=z[g]-z.ves
  return z
 a=v(t,d.lib)
 b=v(s,d.S)
 c=v(t-s,d.U)
 w=a-b
 z=pd.concat([p.add_prefix(k+'|')for k,p in [('t',a),('s',b),('u',c),('ts',w)]],axis=1)
 z['s|fraccion']=d.ls
 return z
def local(tag,cl,zone,te,nu):
 x={};cov=[]
 for j in CL:
  d,t,s=raw(j,cl,zone,te,nu)
  if len(d)<16:continue
  t=t[KEPT];s=s[KEPT]
  x[j]=d,separate(d,t,s)
  for g in KEPT:
   ag=t[g].sum()
   cov.append(dict(poblacion=tag,clase=CL[j],gen=g,n=len(d),total=ag,procesado=s[g].sum(),fraccion=s[g].sum()/max(1.,ag),md=t[g].median(),md_s=s[g].median(),md_u=(t[g]-s[g]).median(),pos_s=(s[g]>0).sum(),pos_u=(t[g]>s[g]).sum()))
 ret=[]
 for h,w in WAYS.items():
  if not set(w)<=set(x):continue
  f=[x[k][0]for k in w];idx=f[0].index
  for k in f[1:]:idx=idx.intersection(k.index)
  if len(idx)<16:continue
  d=sum(q.loc[idx] for q in f)/len(f)
  for j in ['x','sex']:
   assert np.allclose(d[j],f[0].loc[idx,j],equal_nan=True)
  z=sum(x[k][1].loc[idx]*b for k,b in w.items())
  d['age']=f[0].loc[idx,'age']
  for i,q in zip(w,f):
   for j in ['dep','ls','sdep','mt','genes','ln','logdep']:d[j+str(i)]=q.loc[idx,j]
  def vec(*tags):return [j+str(k)for k in w for j in tags]
  a=['age','sex'];b=a+['pre','vis','v2','v3'];c=b+vec('dep')
  covars=[('base',c),('minimo',a+vec('dep')),('calidad',c+['rin','pmi','neu']+vec('mt','genes')),('fraccion',c+vec('ls')),('prof_s',b+vec('sdep')),('nucleos',c+vec('ln')),('log',b+vec('logdep')),('sin',[])]
  for adj,cc in covars[:(8 if tag=='primario'else 3)]:
   r=runfit(d,z,'x',cc)
   if not len(r):continue
   r[['capa','medida']]=r.senal.str.split('|',expand=True,regex=False)
   r=r.drop(columns='senal')
   r['clase']=h;r['poblacion']=tag;r['ajuste']=adj
   p=r.pivot(index='medida',columns='capa',values='b')
   if {'t','s','ts'}<=set(p):
    u=p.dropna(subset=['t','s','ts'])
    assert np.max(abs(u.t-u.s-u.ts))<1.e-6
   ret.append(r)
 return ret,cov
def run():
 a=[];b=[]
 setups=[('primario','modelo','todas',None,None),('autores','autor','todas',None,None),('alta_conf','firme','todas',None,None)]
 setups+=[(k,'modelo',k,None,None) for k in ['BA9','BA7','BA17']]
 setups+=[(k,'modelo','todas',k,None) for k in ['10X-Chr-V2','10X-Chr-V3','DropSeq']]
 setups+=[('separado'+str(k),'modelo','todas',None,k) for k in [0,1]]
 for p in setups:
  f,c=local(*p);a.extend(f);b.extend(c);print(p[0],len(a),flush=True)
 a=pd.concat(a,ignore_index=True);b=pd.DataFrame(b)
 a['cambio6']=100*np.expm1(a.b*6*np.log(2.))
 a['q']=bh(a.p.fillna(1))
 s=a[a.poblacion.eq('primario')&a.ajuste.eq('base')&a.medida.eq(BASE)]
 v=s[s.clase.isin(MAIN)&s.capa.isin(['t','s','ts'])]
 a.loc[v.index,'holm12']=holm(v.p)
 u=tab('r6_granulos_datos')
 u=u[u.senal.eq(BASE)&u.serie.eq(A46)&u.version.eq('base')].set_index('clase')
 t=s[s.capa.eq('t')].set_index('clase')
 assert np.allclose(u.b,t.loc[u.index].b)
 save(a,'r6_gran_maduro');save(b,'r6_gran_maduro_cobertura')
 print(report(a.loc[v.index],'clase capa n b cambio6 r p holm12',5))
 print(report(b[(b.poblacion=='primario')&b.clase.eq('Sst')&b.gen.isin(G+V)],'gen fraccion md md_s md_u pos_s pos_u',4))
if __name__=='__main__':run()
