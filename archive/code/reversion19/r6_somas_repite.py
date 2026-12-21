from r6_somas import *
from dbt_quimica import chemistry,meta
from scipy.optimize import brentq
def small():
 t=pd.read_parquet(NUEVO/'retag.parquet')
 x=pd.read_parquet(NUEVO/'expr_sel.parquet')
 assert t.index.equals(x.index)
 u,c=meta();v=chemistry()
 codes=c.titulo.str.extract('Control-([0-9]+)-')[0].astype(int).to_numpy()+8
 chem=dict(zip(codes,v.to_numpy()[16:]))
 t['ver']=t.idp.map(chem).fillna('v2');assert t[t.grupo.eq('control')].groupby('ver').idp.nunique().eq(4).all()
 return t,x
def raw(d,x):
 y=x.loc[d.index].copy()
 ix,keys=pd.factorize(pd.MultiIndex.from_frame(d[['grupo','idp','ver']]),sort=True)
 X=y.groupby(ix).sum()
 obs=d.groupby(ix).agg(nuc=('n','size'),lib=('n','sum'),med=('n','median'),g=('genes','median'),mt=('mt','median'))
 z=pd.DataFrame(keys.tolist(),columns=['grupo','idp','ver']).join(obs)
 assert (X.sum(axis=1)<=z.lib).all()
 v=(X+.5).div(z.lib+1,axis=0)*1e6
 return z,v
def aug(y):
 y=y.copy()
 y['pre_sin']=y[['SNAP25','SYT1','STXBP1','RAB3A','SYP']].mean(axis=1)
 for g in ['NRXN3','RPH3A','VGF','MAP1B']:
  y[g+'_pre']=y[g]-y['pre_sin']
 y['NRXN3_otras']=y.NRXN3-.5*(y.NRXN1+y.NRXN2)
 y['cociente']=.5*y.RPH3A+.5*y.HES4-y.MID1IP1
 return y
def split(u,v,need=5):
 a={}
 for name,keep in [('AT8',u.grupo.eq('AT8')),('MAP2',u.grupo.eq('MAP2')),('control',u.grupo.eq('control')),('v2',u.grupo.eq('control')&u.ver.eq('v2')),('v3',u.grupo.eq('control')&u.ver.eq('v3'))]:
  m=u[keep&u.nuc.ge(need)]
  z=v.loc[m.index].copy();z.index=m.idp
  if len(z):a[name]=z.sort_index()
 return a
def allcmp(u,v,mode,cl,need=5):
 d=split(u,aug(np.log2(v)),need)
 rows=[]
 for a,b in [('AT8','MAP2'),('AT8','control'),('MAP2','control'),('AT8','v2'),('MAP2','v2'),('v2','v3')]:
  if a not in d or b not in d:continue
  t=cmp(d[a],d[b],b=='MAP2')
  if t is not None:rows.append(t.assign(primero=a,segundo=b,modo=mode,cl=cl))
 return rows
def subsets(t):
 yield 'ninguno',-1,t.qc
 yield 'ninguno_250',-1,t.genes.ge(250)&t.n.le(12000)
 for mode in ['', '_sin_NR','_sin_varios','_v25','_v50','_v100','_w25','_w50','_w100']:
  for sel in ['qc','si']:
   lab=t['cl'+mode];ok=t['si'+mode] if sel=='si'else t.qc
   for cl in [-2,-3,9,10,11,12,2,-4]:
    inc=lab.between(9,17) if cl==-2 else lab.between(0,8)if cl==-3 else lab.isin([9,10,11,12]) if cl==-4 else lab.eq(cl)
    yield sel+mode,cl,ok&inc
def threshold(s,f,goal):
 # La curva de la media geométrica es log-cóncava. Contemplar cero, una o dos raíces.
 def val(r):return np.log2(s*(1-r)+f*r).mean()-goal
 def deriv(r):return np.mean((f-s)/(s*(1-r)+f*r))
 x=0. if deriv(0)<=0 else 1. if deriv(1)>=0 else brentq(deriv,0,1)
 roots=[]
 for a,b in [(0.,x),(x,1.)]:
  if b>a and val(a)*val(b)<=0:roots.append(brentq(val,a,b))
 return dict(w0=min(roots)if roots else np.nan,w_otra=max(roots)if len(roots)>1 else np.nan,w_pico=x,delta_pico=100*np.expm1(val(x)*np.log(2)))
def mix(z,v,name,cl):
 d=split(z,v)
 df=split(z,z[['lib','nuc']])
 if 'AT8'not in d or 'MAP2'not in d:return []
 ids=d['AT8'].index.intersection(d['MAP2'].index)
 if len(ids)<7:return []
 rows=[]
 ra=df['AT8'].loc[ids].to_numpy();rb=df['MAP2'].loc[ids].to_numpy()
 factor=(ra[:,0]/ra[:,1])/(rb[:,0]/rb[:,1])
 for ctrl in ['control','v2','v3']:
  if ctrl not in d or len(d[ctrl])<3:continue
  for g in ['NRXN3','RPH3A','MAP1B','VGF','HES4','MID1IP1','SNAP25','SCG2']:
   a=d['AT8'].loc[ids,g].to_numpy()
   b=d['MAP2'].loc[ids,g].to_numpy()
   c=np.log2(d[ctrl][g].to_numpy()).mean()
   r=threshold(b,a,c)
   u=dict(modo=name,cl=cl,control=ctrl,senal=g,n=len(a),nc=len(d[ctrl]),suben=int(sum(a>b)),factor=np.exp(np.log(factor).mean()),**r)
   effect=lambda x:100*np.expm1((np.log2(x).mean()-c)*np.log(2))
   u['delta_lo']=effect(np.minimum(a,b));u['delta_hi']=effect(np.maximum(a,b))
   for w in [0,.063,.105,.117,.15,.25,.5,1.]:
    q=int(round(1000*w))
    u['rna_'+str(q)]=effect(a*w+b*(1-w))
    v0=w*factor/(1.-w+w*factor)
    u['captura_'+str(q)]=effect(a*v0+b*(1.-v0))
    u['max_captura_'+str(q)]=effect(np.maximum(b,a*v0+b*(1.-v0)))
   rows.append(u)
 return rows
def main():
 t,x=small()
 out=[];qc=[];m=[]
 for mode,cl,index in subsets(t):
  d=t[index]
  if len(d)<16:continue
  q,v=raw(d,x)
  for a,h in q.groupby(['grupo','ver']):
   qc.append(dict(modo=mode,cl=cl,grupo=a[0],tecnica=a[1],n=len(h),nuc=h.nuc.sum(),ming=h.nuc.min(),dep=h.med.mean(),mito=h.mt.mean()))
  out+=allcmp(q,v,mode,cl)
  if cl in [-1,9,-2,-4]:m+=mix(q,v,mode,cl)
 print('listo',len(out),len(m),flush=True)
 a=pd.concat(out,ignore_index=True);b=pd.DataFrame(m)
 a['q_todas']=bh(a.p)
 save(a,'r6_somas_repite');save(b,'r6_somas_peso');save(qc,'r6_somas_repite_n')
 sel=a[(a.senal=='NRXN3')&(a.primero=='AT8')&(a.segundo=='MAP2')&a.cl.isin([-1,9])]
 print(report(sel,'modo cl n b delta pos p',3))
 print(report(b[(b.senal=='NRXN3')&b.cl.eq(9)&b.modo.isin(['qc','si','qc_sin_NR','si_sin_NR','qc_v50'])],'modo control n nc suben factor w0 rna_0 captura_117 max_captura_117 rna_1000',3))
if __name__=='__main__':main()
