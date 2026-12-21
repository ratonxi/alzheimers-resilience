from r6_gran_def import *
from scipy.stats import rankdata
from itertools import combinations
SITES=['banner','rosmap','BA37','SMTG','P2']
def p2(d,cc,lab):
 for cat in ['alta','baja','total','int','dentro']:
  u=d[d.alta==1]if cat=='alta'else d[d.alta==0]if cat=='baja'else d
  extra={'alta':[],'baja':[],'total':['alta'],'int':['libre','alta'],'dentro':['dx']}[cat]
  for tar in ['int'] if cat=='int'else ['cog'] if cat=='dentro'else ['cog','libre']:
   yield u,extra+cc,'P2_'+cat,tar
def allsites():
 r=[]
 for k in ALL_H+['P2']:
  d,z,c,versions=gen(k);lot=k not in UW
  for md,x in [('primaria',z)]+list(versions.items()):
   w=contrasts(x)
   for label,cc in c.items():
    if md!='primaria'and label!='cel_sin':continue
    for use,adj,region,tar in (p2(d,cc,label) if k=='P2'else [(d,cc,k,'libre')]):
     t=fac(use,w,adj,lot=lot,tar=tar)
     if not t:continue
     a=pd.DataFrame(t)
     v=a.set_index('senal').b
     if BASE in v:assert abs(v[BASE]-v.quita_VGF-v[CREL]/3.)<1.e-6
     r.append(a.assign(archivo=k,area=region,modelo=label,version=md,variable=tar))
  print(k,len(r),flush=True)
 a=pd.concat(r,ignore_index=True);a['q_all']=bh(a.p.fillna(1.))
 t=a.version.eq('primaria')&a.variable.eq('libre')&((a.area.eq('P2_alta')&a.modelo.eq('basico'))|(a.area.isin(SITES[:-1])&a.modelo.eq('cel_sin')))
 a['principal']=t
 for s,m in [([CREL],'holm5'),([CREL,'VGF','VGF_SCG2','VGF_SCG3','VGF_ves','quita_VGF','gr_ves','RPH3A_pre'],'holm40')]:
  u=t&a.senal.isin(s)
  assert u.sum()==len(s)*5
  a.loc[u,m]=holm(a.loc[u,'p'])
 g=tab('r6_gran_prot');g['area']=g.area.str.replace('P2_3_','P2_',regex=False)
 h=a[a.version.eq('primaria')].merge(g,on=['area','modelo','variable','senal'],validate='1:1')
 assert np.allclose(h.b_x,h.b_y,atol=1.e-6)
 save(a,'r6_gran_trio_prot')
 print(report(a[t&a.senal.isin([CREL,'VGF','VGF_SCG2','RPH3A_pre'])],'area senal n cambio cambio_li cambio_ls r p holm5 holm40',6),flush=True)
def grams(k,lab=None):
 d,z,cc,versions=gen(k)
 if lab is None:lab='basico'if k=='P2'else 'cel_sin'
 if k=='P2':d=d[d.alta.eq(1)]
 u,Z,fr=cleanfit(d,cc[lab],key='libre',lot=k not in UW)
 x=z.loc[u.index].astype(float)
 x=x.dropna(axis=1)
 ix=x.columns
 y=u.libre.to_numpy(dtype=float)
 H=np.eye(len(Z))-Z@np.linalg.pinv(Z)
 return u,Z,x,y,H,cc[lab]
def ranks(X,y,names):
 g=names.get_indexer(G)
 assert min(g)>=0 and X.shape==(len(y),len(names))
 norm=np.linalg.norm(y)
 s=(X[:,g[1:]].mean(axis=1))
 a=X-s[:,None]
 r=y@a/np.maximum(np.linalg.norm(a,axis=0)*norm,1.e-12)
 obs=r[g[0]]
 v=names!='VGF';w=~names.isin(G)
 alt=X[:,g[0],None]-X[:,v]
 r1=y@alt/np.maximum(np.linalg.norm(alt,axis=0)*norm,1.e-12)
 cols=names[v];sc=cols.get_indexer(G[1:])
 nr=float(np.linalg.norm(y))
 t=alt.T@y/nr
 diag=np.sum(alt*alt,axis=0)
 smax=-1.;n=0;good=0;one=0;total1=0;hits0=0;allrows=[]
 for i in range(0,len(t),256):
  sel=np.arange(i,min(len(t),i+256));dots=alt[:,sel].T@alt
  R=(t[sel,None]+t[None,:])/np.sqrt(np.maximum(diag[sel,None]+diag[None,:]+2*dots,1.e-30))
  lt=sel[:,None]<np.arange(len(t))[None,:]
  if sc[0]in sel:assert np.isclose(R[sc[0]-i,sc[1]],obs)
  j0,j1=np.unravel_index(np.where(lt,R,-2.).argmax(),R.shape)
  share=np.isin(sel,sc)[:,None]|np.isin(np.arange(len(t)),sc)[None,:]
  best=R[j0,j1]
  if best>smax:
   smax=best;pair=(cols[sel[j0]],cols[j1])
  n+=int(lt.sum());good+=int(((R>obs+1.e-9)&lt).sum())
  one+=int(((R>obs+1.e-9)&lt&share).sum());total1+=int((lt&share).sum())
  hits0+=int(((abs(R)>abs(obs)+1.e-9)&lt).sum())
 assert n==len(t)*(len(t)-1)//2
 return dict(r=obs,proteinas=len(names),pares=n,rango=good+1,rango_abs=hits0+1,comparten=total1,mejor_comparten=one,mejor_sin_ambas=good-one,maximo=smax,par=' '.join(pair),rango_numerador=int((r[w]>obs+1.e-9).sum())+1,candidatos_numerador=int(w.sum())+1,mejor_numerador=names[w][np.argmax(r[w])],rango_solo=int((r1>obs+1.e-9).sum())+1,singles=len(r1))
def allranks():
 out=[];v=tab('r6_gran_trio_prot')
 for k in SITES:
  for lab in (['cel_sin','local']if k!='P2'else ['basico','pre_post']):
   u,Z,x,y,H,cc=grams(k,lab)
   rec=ranks(H@x.values,H@y,x.columns)
   p0=v[v.area.eq(k if k!='P2'else 'P2_alta')&v.version.eq('primaria')&v.modelo.eq(lab)&v.variable.eq('libre')&v.senal.eq(CREL)]
   assert len(p0)==1 and np.isclose(p0.r.item(),rec['r'],atol=1.e-6)
   out.append(dict(area=k,modelo=lab,n=len(y),**rec))
   print(k,lab,rec['rango'],rec['pares'],rec['rango_numerador'],flush=True)
 save(out,'r6_gran_trio_rangos')
if __name__=='__main__':allsites();allranks()
