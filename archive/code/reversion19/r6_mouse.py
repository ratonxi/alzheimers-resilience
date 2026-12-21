from r6_mouse_lee import *
from base import *
from r6_somas import perms
import itertools
from r6_rsrp_splice import splicing
from r6_rsrp1 import RSET,NOBJ,RL
PRIMARY=['RSRP1','RBM25','nueve',RL]
def norm(y):
 # Símbolo por símbolo en las columnas objetivo. No es una inferencia de ortología del resto.
 y=y.copy();y.columns=y.columns.str.upper();y=y.loc[:,~y.columns.duplicated(keep=False)]
 q=y[y.columns.intersection([j.upper()for j in GENES]+RSET)].copy()
 s=splicing(y)
 z=q.join(s[s.columns.difference(q.columns)])
 return z
def contrasts(d):
 tau=d.tau.eq(1);cc=d.cc.eq(1);late=d.batch.eq(1);t=d.trat.eq(1)
 for src,i in [('ambas',None),('primera',0),('segunda',1)]:
  keep=(~t)&(d.batch.eq(i)if i is not None else True)
  for n,a,b in [('CC_tau',tau,cc),('CC_sana',~tau,cc),('tau_WT',~cc,tau),('tau_CC',cc,tau)]:
   yield src,n,keep&a,b
 for name,sel in [('TDI_tau',tau),('TDI_sana',~tau)]:yield 'segunda',name,sel&late&~cc,t
def comparison(q,y,key,tag,sel,g):
 m=q[sel]
 index=m.index
 z=y.loc[index]
 assert not z.isna().any().any()
 pm=[];n0=0
 for _,batch in m.groupby('batch'):
  a=g.loc[batch.index]
  j=m.index.get_indexer(batch.index)
  n1=int(a.sum());n0+=n1
  if len(a)!=6 or n1!=3:return
  dm=np.zeros((20,len(m)));dm[:,j]=perms(6,3)
  pm.append(dm)
 if len(pm)==1:p=pm[0]
 else:p=(pm[0].repeat(len(pm[1]),axis=0)+np.tile(pm[1],(len(pm[0]),1)))/2
 yy=z.to_numpy()
 gg=g.loc[index].to_numpy(bool);a=yy[gg];b=yy[~gg]
 delta=a.mean(axis=0)-b.mean(axis=0)
 pp=np.mean(abs(p@yy)>=abs(delta)[None,:]-1.e-10,axis=0)
 assert np.min(pp)>0
 res=pd.DataFrame(dict(senal=z.columns,n1=int(sum(gg)),n0=int(sum(~gg)),b=delta,cambio=100*np.expm1(np.log(2)*delta),p=pp,B=len(p),mayor=(a[:,None,:]>b[None,:,:]).sum(axis=(0,1)),cruces=len(a)*len(b)))
 return res.assign(lote=key,contraste=tag)
def inter(q,y,treatment):
 use=q[~q.cc.eq(1)&q.batch.eq(1)]if treatment else q[q.trat.eq(0)]
 D=use[['batch','cc','trat','tau']].copy()
 D['ix']=D.tau*D.trat if treatment else D.tau*D.cc
 cc=['tau','trat']if treatment else ['tau','cc','batch']
 if not treatment:
  D['b_t']=D['batch']*D.tau;D['b_c']=D['batch']*D.cc;cc+=['b_c','b_t']
 Z=matrix(D,cc);H=np.eye(len(D))-Z@np.linalg.pinv(Z);x=H@D.ix
 y0=y.loc[use.index].to_numpy();M=H-np.outer(x,x)/(x@x)
 slope=(x@y0)/(x@x)
 se=np.linalg.norm((M@y0)/np.diag(M)[:,None]*x[:,None]/(x@x),axis=0)
 gl=len(D)-len(cc)-2
 r=stats.t.ppf(.975,gl)
 p=2*stats.t.sf(abs(slope)/np.maximum(se,1.e-14),gl)
 return pd.DataFrame(dict(senal=y.columns,contraste='TDI_x_tau'if treatment else 'CC_x_tau',n=len(D),b=slope,li=slope-r*se,ls=slope+r*se,p=p))
def run():
 d,x,y=retrieve()
 t=[];ii=[];summary=[]
 keep=[g for g in x if g.upper()in set([k.upper()for k in GENES]+RSET)]
 for (mode,cl),q in d.groupby(['mode','clase']):
  if len(q)!=30:continue
  for (batch,tau,cc,trat),a in q.groupby(['batch','tau','cc','trat']):
   summary.append(dict(modo=mode,clase=cl,lote=batch,tau=tau,cc=cc,trat=trat,n=len(a),nuc=int(a.n.sum()),total=int(a.celdas.sum()),nuc_min=int(a.n.min()),mediana=a.mediana.median(),mito=a.mt.mean()))
  for method in ['cpm','presencia','mediana'] if cl in ['Exc','Mic','Inh','ExcF','Slc']and mode=='base'else ['cpm']:
   if method=='cpm':z=np.log2((x.loc[q.index,keep]+.5).div(q.lib+1,axis=0)*1e6)
   if method=='presencia':z=np.log2((y.loc[q.index,keep]+.5).div(q.n+1,axis=0)*100.)
   if method=='mediana':
    raw=x.loc[q.index];good=raw.min()>0
    base=np.log2(raw.loc[:,good])
    z=np.log2(raw[keep]+.5).sub((base-base.mean()).median(axis=1),axis=0)
   v=norm(z);assert set(PRIMARY)<=set(v)
   for spec in contrasts(q):
    r=comparison(q,v,*spec)
    if r is not None:t.append(r.assign(modo=mode,clase=cl,escala=method))
   for tr in [False,True]:
    ii.append(inter(q,v,tr).assign(modo=mode,clase=cl,escala=method))
 a=pd.concat(t,ignore_index=True);u=pd.concat(ii,ignore_index=True)
 for v in [a,u]:
  v['previsto']=v.clase.eq('Exc')&v.modo.eq('base')&v.escala.eq('cpm')&v.senal.isin(PRIMARY)
  v['q_todas']=bh(v.p)
 sel=a.previsto&a.lote.eq('ambas')&a.contraste.eq('CC_tau')
 assert sel.sum()==4
 a.loc[sel,'holm4']=holm(a.loc[sel,'p'])
 j=u.previsto;assert j.sum()==8
 u.loc[j,'holm8']=holm(u.loc[j,'p'])
 b=a[a.previsto];m=b[(b.contraste=='CC_tau')|(b.lote=='ambas')|(b.contraste=='TDI_tau')]
 for label,l in [('CC_x_tau',['CC_tau','CC_sana','ambas']),('TDI_x_tau',['TDI_tau','TDI_sana','segunda'])]:
  h=a[a.lote.eq(l[2])&a.contraste.isin(l[:2])].pivot(index=['modo','clase','senal','escala'],columns='contraste',values='b')
  exp=u[u.contraste==label].set_index(['modo','clase','senal','escala']).b
  assert np.allclose((h[l[0]]-h[l[1]]).loc[exp.index],exp)
 save(a,'r6_raton');save(u,'r6_raton_interaccion');save(summary,'r6_raton_meta')
 print(report(m,'senal lote contraste n1 n0 cambio p holm4',4),flush=True)
 print(report(u[u.previsto],'senal contraste b li ls p holm8',4))
def rat():
 d,x,y=retrieve('342037')
 out=[]
 for (cl,mode),q in d.groupby(['clase','mode']):
  if len(q)<2:continue
  z=np.log2((x.loc[q.index]+.5).div(q.lib+1,axis=0)*1e6)
  v=norm(z)
  a=v[q.treatment.eq('SD')].iloc[0]-v[q.treatment.eq('Ctrl')].iloc[0]
  rr=pd.DataFrame(dict(senal=a.index,b=a.values,cambio=100*np.expm1(a.values*np.log(2)),control=int(q.loc[q.treatment.eq('Ctrl'),'n'].iat[0]),sd=int(q.loc[q.treatment.eq('SD'),'n'].iat[0])))
  out.append(rr.assign(modo=mode,clase=cl))
 r=pd.concat(out,ignore_index=True);save(r,'r6_rata_descriptivo')
 print(report(r[r.modo.eq('base')&r.clase.isin(['Inh','Exc','todos'])&r.senal.isin(PRIMARY)],'clase senal control sd cambio',3))
if __name__=='__main__':run();rat()
