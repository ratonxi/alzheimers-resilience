from puente_clinico import *
from auditar_nerve import data0 as raw_s14,split7,contrast,samples
from functools import lru_cache
from gvd_cognicion import run_matrix,partial,PRIM_H,ALL_H,permute,cleanfit
@lru_cache(None)
def hcop(sp='rat',minn=3):
 path=F/('human_'+sp+'_hcop_fifteen_column.txt.gz')
 a=pd.read_csv(path,sep='\t',low_memory=False,keep_default_na=False)
 v=a[['human_symbol',sp+'_symbol','support']].copy()
 v.columns=['humano','otro','fuentes']
 v=v.loc[v.otro.ne('-')&v.humano.ne('-')].copy()
 v['otro']=v.otro.str.upper()
 v['n']=1+v.fuentes.str.count(',')
 v=v[v.n>=minn]
 v=v.loc[~v.otro.duplicated(keep=False)&~v.humano.duplicated(keep=False)]
 return v.set_index('otro')
def qnorm(v):
 h=np.sort(v,axis=0).mean(axis=1)
 return np.interp(stats.rankdata(v,axis=0)-1,np.arange(len(h)),h)
@lru_cache(None)
def source14():
 k,x=raw_s14(F/'mmc11.xlsx')
 s=tab('nrn_respuesta').set_index('proteina').loc[k.index].copy()
 assert np.allclose(s.p_S15,k.p_S15)
 d,ee=samples(x,split7(3),3)
 assert np.allclose(d[0],s.b) and np.allclose(ee[0],s.ee)
 src=hcop()
 s['humano']=s.simbolo.map(src.humano)
 s['coherente']=s.humano.eq(s.simbolo)
 s['n_hcop']=s.simbolo.map(src.n)
 q=qnorm(x)
 s['b_q']=contrast(q,3)[0]
 y=x-np.median(x,axis=0)
 s['b_centro']=contrast(y,3)[0]
 assert np.std((s.b_centro-s.b).values)<1.e-10
 for i in range(7):
  yy=np.delete(x,i,axis=1)
  s['om_%d'%i]=contrast(yy,3-int(i<3))[0]
 z=annot()
 for col in ['tm','mit','mc','syn_plus','neuronal','4glia']:
  s[col]=s.simbolo.map(z[col]).eq(True)
 for name,ctl in [('intensidad',['promedio']),('peptidos',['promedio','peptidos','exclusivos','aa','numero_psm']),('contexto',['promedio','peptidos','exclusivos','aa','numero_psm','tm','mit','syn_plus','neuronal','4glia'])]:
  a=s[ctl].astype(float)
  for col in ['peptidos','exclusivos','aa','numero_psm']:
   if col in a:a[col]=np.log1p(a[col])
  a['prom2']=a.promedio**2
  Z=np.c_[np.ones(len(s)),st(a)]
  s['b_'+name]=s.b-Z@(np.linalg.pinv(Z)@s.b)
 ok=s.enlace&s.simbolo.notna()&~s.simbolo.isin(removegenes())
 u=s.loc[ok].copy()
 assert u.simbolo.is_unique
 save(u.reset_index(),'nrn_fuente')
 return u,d[:,ok.to_numpy(dtype=bool)]
def norm_w(ser):
 assert ser.index.is_unique and ser.notna().all()
 a=ser[ser!=0]
 if min((a<0).sum(),(a>0).sum())<3:return None
 w=a-a.mean()
 w/=w[w>0].sum()
 assert abs(w.sum())<1.e-10
 return w
def weigh(z):
 x=z.to_numpy(float)
 a,b=np.quantile(x,[.01,.99])
 return norm_w(z.clip(a,b))
def splitmean(u):
 v=u.loc[u!=0]
 if min((v>0).sum(),(v<0).sum())<3:return None
 return pd.Series(np.where(v>0,1/(v>0).sum(),-1/(v<0).sum()),index=v.index)
def matrixw(available,details=False,perm=False):
 u,d=source14()
 mask=u.simbolo.isin(available)
 a=u.loc[mask].set_index('simbolo').copy();perm0=d[:,mask.to_numpy()]
 assert len(a)>20
 vals={}
 def put(n,q):
  if q is None:return
  assert abs(q.sum())<1.e-10 and q.index.is_unique and not set(q.index)&removegenes()
  vals[n]=q
 put('principal',weigh(a.b))
 put('bruta',norm_w(a.b))
 put('rango',norm_w(a.b.rank()-len(a)/2))
 for k in ['student','grupo216','ambos','literal','estable','coherente','alta']:
  put(k,splitmean(a.b[a[k]]))
 for k in ['b_q','b_intensidad','b_peptidos','b_contexto']:
  put(k,weigh(a[k]))
 for k,cond in [('exclusivo',a.exclusivos>0),('dos',a.exclusivos>=2),('hcop',a.coherente),('sin216',~a.grupo216),('sin996',~a.student),('sinmit',~(a.mc|a.mit)),
  ('sincel',~(a.syn_plus|a.neuronal|a['4glia'])),('solo_sin',a.syn_plus),('solo_mit',a.mc),('sin_membrana',~a.tm),('firme',a.estable)]:
  if cond.sum()<10:continue
  put(k,weigh(a.b.loc[cond]))
 b=u.loc[u.humano.isin(available)&~u.humano.isin(removegenes())].set_index('humano')
 b=b.loc[~b.index.duplicated(keep=False)]
 put('ortologo',weigh(b.b))
 for i in range(7):put('omitir_%d'%i,weigh(a['om_%d'%i]))
 if perm:
  for i,t in enumerate(perm0):put('asig_%02d'%i,weigh(pd.Series(t,index=a.index)))
 w=pd.DataFrame(vals).fillna(0.)
 assert np.allclose(w.sum(),0) and np.allclose(w.clip(lower=0).sum(),1.)
 if perm:assert np.allclose(w.principal,w.asig_00)
 return w
def profile(k):
 d,m,x,_,sets=prim(k)
 return d.copy(),dict(m),x
@lru_cache(None)
def commonw():
 z=matrixw(commoncv('nueva'),perm=True)
 assert not set(z.index)&set(removegenes())
 save(z.rename_axis('gen').reset_index(),'nrn_pesos')
 return z
def project(x,w):
 assert set(w.index)<=set(x.columns)
 v=x.loc[:,w.index].values@w.values
 assert np.isfinite(v).all()
 return pd.DataFrame(v,index=x.index,columns=w.columns)
def human0():
 w=commonw();results=[];correlations=[];cov=[]
 for n in w.columns:cov.append(dict(senal=n,positivos=int((w[n]>0).sum()),negativos=int((w[n]<0).sum()),efectivos=4./np.sum(w[n]**2),peso_abs_max=max(abs(w[n]))))
 save(cov,'nrn_cobertura')
 for k in ALL_H:
  d,c,x=profile(k)
  assert d.index.equals(x.index)
  y=project(x,w)
  y['senal_propia']=project(x,matrixw(x.columns)).principal
  if 'NRN1' in x:
   d['nrn0']=x.NRN1
   c['nrn_local']=c['local']+['nrn0']
   c['nrn_cs']=c['cel_sin']+['nrn0']
  for how in ['local','cel_sin','celula','sinapsis','amplio','amplia_cs','con_post','mediana_global','externo','externo_pre','relacion','nrn_local','nrn_cs']:
   if how not in c:continue
   v=cleanfit(d,c[how],lot=k not in UW)
   if v is None:continue
   j,W,fr=v;Y=y.loc[j.index];l=j.libre.to_numpy(dtype=float)
   r=run_matrix(Y.values,l,W)
   base=dict(area=k,modelo=how,n=len(j),n1=int(l.sum()),gl=len(j)-W.shape[1]-1,frac=fr)
   for i,n in enumerate(y.columns):
    f=r.iloc[i]
    rr=dict(**base,senal=n,**routine(f,None))
    if n=='principal':
     rr['r_rangos']=partial(Y[n].rank().values,l,W)
     labels=j.groupby('lote').indices if k not in UW else None
     if k in PRIM_H+['BA37-BA6'] and how in ['local','cel_sin']:
      rr.update(permute(Y[n],l,W,labels,44201+ALL_H.index(k),B=29999))
     if labels:
      b=[]
      for label in labels:
       u=cleanfit(j[j.lote!=label],c[how],lot=True)
       if u:
        a,V,_=u
        b.append(run_matrix(Y.loc[a.index,[n]].values,a.libre.values.astype(float),V).b.iloc[0])
      if b:rr.update(lotes=len(b),lote_min=min(b),lote_max=max(b))
    results.append(rr)
   if 'nrn0' in j and 'nrn0' not in c[how]:
    for use,control in [('sin',W),('grupo',np.c_[W,l])]:
     if control.shape[1]+3>=len(control):continue
     try:sub=run_matrix(Y.values,j.nrn0.values,control)
     except AssertionError:continue
     for i,n in enumerate(y.columns):
      if n not in ['principal','ortologo','b_contexto','sincel','senal_propia','student','grupo216']:continue
      correlations.append(dict(**base,ajuste=use,senal=n,**routine(sub.iloc[i],None)))
  print(k,len(x),len(x.columns),len(y.columns),len(results),flush=True)
 a=pd.DataFrame(results);b=pd.DataFrame(correlations)
 v=a.area.isin(PRIM_H)&a.modelo.eq('cel_sin')&a.senal.eq('principal')
 assert v.sum()==4
 a.loc[v,'holm4']=holm(a.loc[v,'p'])
 a['q']=bh(a.p.fillna(1));b['q']=bh(b.p.fillna(1))
 save(a,'nrn_clinica');save(b,'nrn_asocia')
 sens=[]
 for (k,how),d in a.groupby(['area','modelo']):
  p=d[d.senal.eq('principal')].iloc[0];g=d[d.senal.str.startswith('asig_')]
  om=d[d.senal.str.startswith('omitir_')]
  assert len(g)==35 and len(om)==7
  sens.append(dict(area=k,modelo=how,r=p.r,p=p.p,b=p.b,min_om=om.b.min(),max_om=om.b.max(),
   rank1=int((g.r>=p.r-1.e-10).sum()),rank2=int((abs(g.r)>=abs(p.r)-1.e-10).sum()),n=len(g)))
 save(sens,'nrn_35')
 print(report(a[a.senal.eq('principal')&a.modelo.eq('cel_sin')],'area n b r cambio p holm4 q r_rangos p_perm',5))
 print(report(b[b.senal.eq('principal')&b.ajuste.eq('grupo')&b.modelo.eq('cel_sin')],'area n b r p q',5))
if __name__=='__main__':human0()
