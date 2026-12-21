"""Relaciones descriptivas a partir de productos cruzados de grupo. No se estiman puntuaciones personales."""
from vf_ejes import *
import json
from scipy.spatial import ConvexHull
ACC='VF_UniProt_P05067.json'
def residual(V,idx,adj):
 M=V[np.ix_(idx,idx)]
 if len(adj)>0:
  X=V[np.ix_(adj,idx)]
  M=M-X.T@np.linalg.solve(V[np.ix_(adj,adj)],X)
 return (M+M.T)/2
def posapp(src,f):
 u=json.loads((src[0]/ACC).read_bytes())
 r=u['sequence']['value']
 assert u['organism']['taxonId']==9606 and len(r)==770
 k=next(y for y in u['features'] if y.get('description')=='Amyloid-beta protein 42')
 pos=(k['location']['start']['value'],k['location']['end']['value'])
 assert pos==(672,713)
 s=[]
 for t in f.loc[f.gen.eq('APP')].itertuples():
  x=t.secuencia;a=r.index(x)+1;assert r.count(x)==1
  s.append(dict(id_pub=t.id_pub,gen='APP',desde=a,hasta=a+len(x)-1,inicio_ab=a-671,fin_ab=a+len(x)-672,entero=len(x)==42,version=u['entryAudit']['entryVersion']))
 u=pd.DataFrame(s).sort_values('desde')
 assert u.inicio_ab.tolist()==[1,35]and u.fin_ab.tolist()==[10,42]
 return u
def alignment(Q,Md,Mm,gd,mask):
 part=Q[np.ix_(mask,mask)]
 eig,U=np.linalg.eigh((part+part.T)/2.)
 keep=eig>np.max(eig)*1.e-10
 K=U[:,keep]/np.sqrt(eig[keep])[None,:]
 T=Md[:,mask]@K
 score=T@(Mm[:,mask]@K).T
 gap=np.max(abs(gd-T@T.T))
 return score,dict(n_familias=len(mask),rango=keep.sum(),error_clases=gap)
def joint_products(z,slots):
 a,h,s,t=bilinear(z,slots.to_numpy())
 Q=h+t.T@z.M@t
 assert abs(Q-a-s.T@z.D@s).max()<1.e-7
 gd=z.D@s;gm=z.M@t
 jj=np.arange(Q.shape[0]);rows=[]
 for nm,sel in [('todas',jj),('sin_cuatro',jj[~slots.columns.isin(['CCK','SST','APP','VGF'])]),('pares',jj[::2]),('impares',jj[1::2]),('inicio',jj[:120]),('final',jj[-120:])]:
  score,info=alignment(Q,gd,gm,z.D,sel)
  if nm=='todas':link=score
  rows.append(dict(conjunto=nm,**info,error_entre=np.max(abs(score-link))))
 report=pd.DataFrame(rows)
 assert (report.rango==80).all() and report[['error_clases','error_entre']].max().max()<1.e-8
 return link,Q,report
def record(z,B,link):
 a,h,s,t=bilinear(z,B.to_numpy())
 Q=h+t.T@z.M@t
 V=np.block([[z.M,z.M@t],[t.T@z.M,Q]])
 Z=np.c_[link,z.D@s]
 R=V-Z.T@z.K@Z
 assert np.max(abs(a-R[2:,2:]))<1e-8
 assert np.max(abs(np.linalg.solve(z.M,V[:2,2:])-t))<1e-8
 return V,R
def assoc(V):
 d=np.diag(V)
 assert len(d)==2 and np.linalg.det(V)>1e-14
 return dict(r=V[0,1]/np.sqrt(d.prod()),pendiente=V[0,1]/d[0],varx=d[0],vary=d[1],residuo=d[1]-V[0,1]**2/d[0])
def detail(z,link,B):
 V,R=record(z,B,link)
 names=['cognicion','lesion']+list(B.columns)
 sets={'ambas':['VGF_CCK','APP_SST'],'partes':['VGF','CCK','APP','SST'],'app_inicial':['VGF_CCK','APP1_SST'],'app_final':['VGF_CCK','APP2_SST'],'ambas_graninas':['VGF_CCK','APP_SST','SCG'],'ambas_pre':['VGF_CCK','APP_SST','PRE','estructura'],'ambas_todo':['VGF_CCK','APP_SST','PRE','estructura','SCG'],'partes_todo':['VGF','CCK','APP','SST','PRE','estructura','SCG'],'controles':['VGF_SCG','CCK_SCG','APP_SST'],'sola_VC':['VGF_CCK'],'sola_AS':['APP_SST']}
 rows=[]
 for group,terms in sets.items():
  for p in terms:
   j=names.index(p)
   for i in [0,1]:
    adj=[1-i]+[names.index(t) for t in terms if t!=p]
    v=assoc(residual(V,[i,j],adj));r=assoc(residual(R,[i,j],adj))
    r0=v['pendiente']*np.sqrt(r['varx']/(v['residuo']+r['varx']*v['pendiente']**2))
    rows.append(dict(grupo=group,panel=p,term=names[i],r_antes=v['r'],r_despues=r['r'],r_solo_restriccion=r0,pendiente_antes=v['pendiente'],pendiente_despues=r['pendiente'],fraccion_varx=r['varx']/v['varx'],fraccion_vary=r['vary']/v['vary'],otros=len(adj)-1))
 return pd.DataFrame(rows),pd.DataFrame(dict(variable=names,fraccion_dentro=R.diagonal()/V.diagonal()))
def ranks(z,link,B):
 V,R=record(z,B,link)
 out=[];summ=[]
 controls=[B.columns.get_loc(s)+2 for s in pre+struct if s in B.columns]
 for nm,adj in [('ninguno',[]),('estructura_pre',controls)]:
  inc=np.array([i for i in range(2,len(V))if i not in adj])
  names=B.columns[inc-2].to_numpy()
  mask=np.isin(names,['APP','SST','CCK','VGF','SCG2','SCG3','CHGB','TAC1','NPTXR','NPY','PCSK1N','APOE','MAPT'])
  for x in [0,1]:
   covs=[1-x]+adj
   p,q=[residual(t,[x]+inc.tolist(),covs)for t in [V,R]]
   for code in ['sola','diferencia']:
    if code=='sola':
     lab=pd.DataFrame(dict(a=names,b=''));flag=mask
     def take(c):return c[0,1:],c.diagonal()[1:]
    else:
     i,j=indices(names);lab=pd.DataFrame(dict(a=names[i],b=names[j]));flag=mask[i]&mask[j]
     def take(c):return c[0,1:][i]-c[0,1:][j],norms(c[1:,1:],i,j,-1)
    def val(c):
     w,var=take(c)
     return w/np.sqrt(c[0,0]*var),w/c[0,0]
    r,b=val(p);s,c=val(q)
    order0=stats.rankdata(-abs(r),method='min');order=stats.rankdata(-abs(s),method='min')
    sel=flag|(order<=30)|(order0<=30)
    assert np.isfinite(s).all()and abs(s).max()<1
    t=lab.assign(control=nm,term=TERM[x],tipo=code,elementos=len(lab),r_antes=r,r_despues=s,pendiente_antes=b,pendiente_despues=c,orden_antes=order0,orden_despues=order)
    out.append(t.loc[sel].sort_values('orden_despues'))
    summ.append(dict(control=nm,term=TERM[x],tipo=code,n=len(lab),r_spearman=stats.spearmanr(r,s).statistic,cambian_signo=(np.sign(r)!=np.sign(s)).sum(),en_ambos_10=((order<=10)&(order0<=10)).sum(),en_ambos_50=((order<=50)&(order0<=50)).sum(),en_ambos_200=((order<=200)&(order0<=200)).sum()))
 return pd.concat(out,ignore_index=True),pd.DataFrame(summ)
def synthetic(seed):
 rng=np.random.default_rng(seed)
 G=rng.normal(size=(3,28));C=rng.normal(size=(2,28));Y=rng.normal(size=(96,28));Q=Y@Y.T
 S,d=alignment(Q,G@Y.T,C@Y.T,G@G.T,np.arange(96))
 assert d['rango']==28
 r=np.max(abs(S-G@C.T))
 def adj(Z,B):return B-Z@(np.linalg.lstsq(Z,B,rcond=None)[0])
 X=np.c_[C.T,G.T];A=Y.T[:,:7]
 V=np.c_[X,A];V=V-V.mean(axis=0)
 J=V.T@V
 err=0
 for i in range(7):
  other=[j for j in range(len(V[0]))if j not in [0,5+i]]
  v=adj(V[:,other],V[:,[0,5+i]])
  q=assoc(residual(J,[0,5+i],other))
  err=max(err,abs(q['r']-np.corrcoef(v.T)[0,1]),abs(q['pendiente']-(v[:,0]@v[:,1])/(v[:,0]@v[:,0])))
 assert max(r,err)<1.e-9
 return dict(semilla=seed,grupo=r,parcial=err)
def inside(src,out):
 m,x,f,a,b=loadq(src)
 g,z,_=group_public(m,x,f,matrix(a,b))
 slots=pd.get_dummies(g,dtype=float).drop(columns=['*']).sort_index(axis=1)
 slots/=slots.sum(axis=0)
 v=posapp(src,f)
 link,Q,report=joint_products(z,slots)
 B=basis(g)[['VGF','CCK','SCG','PRE','estructura','VGF_SCG']].copy()
 B[['APP','SST']]=slots[['APP','SST']]
 B['VGF_CCK']=B.VGF-B.CCK;B['APP_SST']=B.APP-B.SST;B['CCK_SCG']=B.CCK-B.SCG
 ids=f.set_index('codigo').id_pub.reindex(g.index)
 for a,name in enumerate(v.id_pub):B['APP'+str(a+1)+'_SST']=ids.eq(name).astype(float)-B.SST
 ctl=pd.DataFrame([synthetic(i) for i in range(20)])
 y,part=detail(z,link,B)
 t,h=ranks(z,link,slots)
 for key,r in [('app',v),('identidad',report),('simulacion',ctl),('detalle',y),('variacion',part),('puestos',t),('resumen',h)]:save0(r,out,'dentro_'+key)
 return y,t
if __name__=='__main__':
 t,q=inside([Path('fuentes'),Path('../resistencia19/literatura')],Path('res'))
 print(t.loc[t.grupo.eq('ambas')].round(5).to_string(index=False))
 print(q.loc[(q.orden_despues<=2)].round(5).to_string(index=False))
