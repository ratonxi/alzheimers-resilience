from dbt_procesar46 import *
from ovillos_tests import scalar
from functools import lru_cache
SORTS=['NeuN','All Nuclei']
REGS=['BA9','BA17','BA7']
CL46=['IT','IT+','E','I','todos','L2/3 IT','L4 IT','L5 IT','L6 IT','Sst','Pvalb','Lamp5','Vip','Astrocyte','Oligodendrocyte']
HM=['DBT','PAFAH1B3',DBTR,'BCKDK','PAFAH1B1','PAFAH1B2','BCKDHA','BCKDHB','VGF','SCG2','NRN1','MAP1B','VGF/SCG2','PRKCG','MPC2','NDUFS8','GRHPR','NDUFS8/GRHPR']
@lru_cache(None)
def prep46(ly):
 d=pd.read_parquet(META46)
 d['mujer']=d.sex.eq('F').astype(int)
 d['adx']=d.class_dx.map({'low':0,'int':1,'high':2}).astype(int)
 d['pla']=d.ab.map({'No':0,'DP (C0)':0,'C1':1,'C2':2,'C3':3}).astype(int)
 h=dict(np.load(C/('dbt_46peque_'+ly+'.npz')))
 assert len(d)==len(h['n'][0])
 return d,h
def inputs(ly,cl):
 d,h=prep46(ly);k=list(h['keys']).index(cl)
 w=d.copy()
 w['n']=h['n'][k];w['tot']=h['total'][k]
 w=w[w.n.ge(50)&w.tot.gt(0)].copy()
 w['prof']=np.log(w.tot/w.n)
 m=pd.DataFrame(h['x'][k],columns=h['genes']).loc[w.index]
 e,_=ratios(m,w.tot)
 return w.join(e),m,list(e.columns)
def dec(m,k,g):
 y=m.loc[k].copy()
 names=g.split('/')
 y1=y.median()
 for a in names:
  if a in PROGRAMS:y1[a]=y1[PROGRAMS[a].split()].min()
 return y1[names].min()
def ff(u,g,cc):
 if len(u)<max(len(cc)+5,6):return None
 take=u[['braak',g]+cc].dropna()
 if len(take)<max(len(cc)+5,6) or take.std().min()<1.e-10:return None
 try:r=regress(take,'braak',g,cc)
 except (AssertionError,np.linalg.LinAlgError):return None
 try:ss=regress(take.rank(),'braak',g,cc)['r']
 except (AssertionError,np.linalg.LinAlgError):ss=np.nan
 return r|{'r_rangos':ss,'gl':len(take)-len(cc)-2}|scale(r,3*np.log(2.))
def dd(w,m,keys):
 v=w[w.tech.eq('DropSeq')]
 a0=['age','mujer']
 for (reg,sort),u in v.groupby(['reg','sort'],observed=True):
  assert len(u)==u.id.nunique()
  for g in keys:
   for cc in ([a0,[],a0+['prof'],a0+['rin','pmi','prof'],a0+['pla']] if g==DBTR else [a0]):
    cv=dict(region=reg,separacion=sort,gen=g,ajuste=','.join(cc),tipo='corte')
    valid=u[['braak',g]+cc].notna().all(axis=1)
    mn=dec(m,u.index[valid],g) if valid.sum() else 0
    f=ff(u,g,cc) if mn>=5 else None
    yield cv|dict(disponibles=valid.sum(),mediana=mn,apto=f is not None)|(f or {})
 for sort in SORTS:
  r=v[v['sort'].eq(sort)]
  for alt in ['BA17','BA7']:
   q=r[r.reg.eq('BA9')].reset_index(names='src').set_index('id')
   z=r[r.reg.eq(alt)].reset_index(names='src').set_index('id')
   same=q.index.intersection(z.index);q=q.loc[same];z=z.loc[same]
   if len(same)<3:continue
   assert np.array_equal(q.braak,z.braak)
   for g in keys:
    mn=min(dec(m,p.src,g) for p in (q,z))
    for cc in [a0,[]]:
     cv=dict(region='BA9-'+alt,separacion=sort,gen=g,ajuste=','.join(cc),tipo='diferencia')
     u=q[['braak']+cc].copy();u[g]=q[g]-z[g]
     f=ff(u,g,cc) if mn>=5 else None
     yield cv|dict(disponibles=len(u.dropna()),mediana=mn,apto=f is not None)|(f or {})
def pairedkeys(w,tech):
 u=w[w.reg.eq('BA9')].reset_index(names='key0')
 group=['id','sort']
 a=u.loc[u.tech.eq(tech)].set_index(group)
 b=u.loc[u.tech.eq('DropSeq')].set_index(group)
 j=a.index.intersection(b.index)
 assert a.index.is_unique and b.index.is_unique
 return a.loc[j],b.loc[j]
def tech46(w,m,keys):
 for v in ['V2','V3']:
  a,b=pairedkeys(w,'10X-Chr-'+v)
  if len(a)<1:continue
  for sort in ['media']+SORTS:
   i=a.index if sort=='media' else a.index[a.index.get_level_values(1)==sort]
   if len(i)<1:continue
   x,y=a.loc[i],b.loc[i]
   diff=(x[keys+['prof']]-y[keys+['prof']]).groupby(level='id',observed=True).mean()
   for g in keys+['prof']:
    mn=min(dec(m,p.key0,g) for p in [x,y]) if g!='prof' else np.inf
    val=diff[g].to_numpy()
    flag=len(val)>=3 and mn>=5
    k0=dict(version=v,separacion=sort,gen=g,apto=flag,muestras=len(i),disponibles=len(val),mediana=mn if np.isfinite(mn) else None)
    if not flag:yield k0;continue
    z=scalar(val) 
    yield k0|z|scale(z,np.log(2.) if g!='prof' else 1.)
def go_tech(lys=SECS):
 out=[];tech=[]
 for ly in lys:
  for cl in CL46:
   w,m,allg=inputs(ly,cl)
   keys=allg if cl=='IT' and ly=='counts' else HM if cl in ['IT','E','IT+','I','L2/3 IT','L4 IT'] else ['DBT','PAFAH1B3',DBTR,'VGF','MAP1B']
   ky=dict(capa=ly,celula=cl)
   out.extend([k|ky for k in dd(w,m,keys)])
   tech.extend([k|ky for k in tech46(w,m,keys)])
  print('evaluada',ly,flush=True)
 a,b=pd.DataFrame(out),pd.DataFrame(tech)
 def core(t):return t[(t.celula=='IT')&t.gen.eq(DBTR)&t.capa.eq('counts')]
 q=core(a);q=q[(q.region=='BA9')&q.separacion.eq('NeuN')&q.ajuste.eq('age,mujer')]
 z=core(b);z=z[z.separacion.eq('media')]
 assert len(q)==1 and len(z)==2
 t=pd.concat([q.assign(version='Braak'),z],ignore_index=True);t['holm3']=holm(t.p.fillna(1.))
 print(report(t,'capa gen version n mediana cambio cambio_li cambio_ls r p holm3'))
 for d in [a,b]:
  d['q_expl']=bh(d.p.fillna(1.))
 if set(lys)==set(SECS):
  save(t,'dbt_46principal');save(a,'dbt_46braak');save(b,'dbt_46metodo')
 return t,a,b
if __name__=='__main__':go_tech()
