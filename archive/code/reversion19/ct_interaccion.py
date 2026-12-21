from base import *
from functools import lru_cache
import itertools
from arn_global import holm
CT='d62e823_Fig'
@lru_cache(None)
def csv0(name='5de'):
 p=C/(CT+name+'-data.csv')
 assert digest(p)==(C/(p.name+'.origen.tsv')).read_text(encoding='utf8').splitlines()[1].split('\t')[2]
 return pd.read_csv(p,low_memory=False)
def fpkm():
 a=csv0()
 g=a.columns[a.columns.str.endswith('Pool_fpkm')]
 ids=sorted({s.split('_')[0] for s in g});assert len(ids)==3
 assert a.gene.is_unique
 vals=[]
 for k in ['Vehicle','Drug']:
  t=[]
  for p in ['Abplus','Abminus','Media']:
   u=a[[i+'_'+k+'_'+p+'_Pool_fpkm' for i in ids]].to_numpy(dtype=float)
   assert np.allclose(u.mean(1),a[k+'_'+p+'_avg_fpkm'],atol=2e-6)
   t.append(u.T)
  vals.append(np.stack(t))
 x=np.stack(vals)
 assert x.shape==(2,3,3,len(a)) and np.isfinite(x).all() and (x>=0).all()
 return a,x
def effects(z):
 A,B,E=z[0];C0,D0,F0=z[1];ret={}
 for k,h in [('daño',A-B),('cambio',C0-A),('depl',D0-B),('medio',F0-E),('residuo',C0-D0),('residuo0',C0-B),('inter',(C0-D0)-(A-B)),('fondo',B-E),('conjunto',A-E),('total_ct',C0-F0),('resto',D0-F0),('alfa',C0-E)]:
  ret[k]=h
 return ret
def dot(x,y):
 assert x.shape==y.shape and x.shape[0]==3
 return (x@y.T)/x.shape[1]
def flat(h,inc=False):
 return np.mean(np.diag(h)) if inc else np.mean(h[~np.eye(3,dtype=bool)])
def matrix(d,e):
 h=dot(d,e);s=dot(d,d);u=dot(e,e)
 den=np.sqrt(np.outer(np.diag(s),np.diag(u)))
 r=np.divide(h,den,out=np.full_like(h,np.nan),where=den>0)
 return dict(same=flat(h,True),other=flat(h),self1=flat(s),self2=flat(u),same1=flat(s,True),same2=flat(u,True),
   same_r=flat(r,True),other_r=flat(r),n_opp=np.sum((r<0)&~np.eye(3,dtype=bool)),omit_min=np.min((h+h.T)[np.triu_indices(3,k=1)])/2,
   omit_max=np.max((h+h.T)[np.triu_indices(3,k=1)])/2,rho_est=flat(h)/np.sqrt(flat(s)*flat(u)) if min(flat(s),flat(u))>0 else np.nan,
   coef=flat(h)/flat(s) if flat(s)>0 else np.nan)
def center(w,kind='centrada'):
 if kind=='nivel':return w
 if kind=='rango':w=stats.rankdata(w,axis=1)/w.shape[1]
 if kind=='recorte':
  h=np.quantile(w,[.01,.99],axis=1)
  w=np.clip(w,h[0][:,None],h[1][:,None])
 return w-w.mean(axis=1,keepdims=True)
def summary(y,kind='centrada',pair='AB'):
 z={k:center(v,kind) for k,v in effects(y).items()}
 if pair=='AB':r,k,m='daño','residuo','residuo0'
 elif pair=='BE':r,k,m='fondo','resto',None
 elif pair=='AE':r,k,m='conjunto','total_ct','alfa'
 else:raise ValueError()
 comp=z[r];q=z[k]
 v=matrix(comp,q-comp)
 a0=matrix(comp,comp);b0=matrix(q,q)
 assert np.isclose(v['self1'],a0['other'])
 real=a0['other'];t=b0['other']
 ans=dict(inicial=real,final=t,delta=t-real,frac=1-t/real if real>0 and t>=0 else np.nan,iniz=a0['same'],finz=b0['same'],delta_z=b0['same']-a0['same'],
   producto=v['other'],corr=v['other_r'],corr_comp=v['same_r'],inter=v['self2'],coef=v['coef'],est_inicial=a0['other_r'],est_final=b0['other_r'])
 if m:
  w=matrix(comp,z[m]-comp);b1=matrix(z[m],z[m])
  ans.update(delta_0=b1['other']-real,delta_0z=b1['same']-a0['same'],coef_0=w['coef'],corr_0=w['other_r'],corr_0comp=w['same_r'])
 if kind in ['centrada','nivel']:
  assert np.isclose(v['self2']+2*v['other'],t-real)
 return ans
def switch(x,sw):
 temp=x.copy()
 for i,yes in enumerate(sw):
  if yes:temp[:,:,i]=x[::-1,:,i]
 return temp
def testflip(x,pair='AB'):
 u=pd.DataFrame([summary(switch(x,sw),'centrada',pair) for sw in itertools.product([0,1],repeat=3)])
 for key in ['delta','producto','corr','delta_z','corr_comp','delta_0','corr_0','corr_0comp']:
  if key not in u:continue
  t=u[key].to_numpy()
  yield dict(metrica=key,real=t[0],media=t.mean(),minimo=t.min(),maximo=t.max(),p_menor=(t<=t[0]+1e-12).mean(),
     p_dos=min(1.,2*min((t<=t[0]+1e-12).mean(),(t>=t[0]-1e-12).mean())))
def grams(a,x):
 scores=[];vals=[];checks=[];raw=[]
 names=dict(daño='vehicle_abplus_vs_abminus',cambio='abplus_drug_vs_vehicle',depl='abminus_drug_vs_vehicle',
  medio='media_drug_vs_vehicle',residuo='drug_abplus_vs_abminus',inter='abplus_abminus_treatment_interaction',fondo='vehicle_abminus_vs_media')
 logs=np.log2(x+.5)
 for out,j in names.items():
  g=a[j+'.padj'].to_numpy()
  pc=a[j+'.l2fc'].to_numpy()
  m=effects(logs)[out].mean(0)
  rr=stats.pearsonr(pc,m).statistic
  raw.append(dict(contraste=out,n=len(a),coef_r=rr,coef_rs=stats.spearmanr(pc,m).statistic,menor05=int(sum(g<.05)),positivo=int(sum((g<.05)&(pc>0)))))
 save(raw,'ct_estimaciones')
 rule=x.mean((0,1,2))
 for panel,sel in [('todos',rule>=0),('principal',rule>=1),('medio',rule>=.5),('completo',np.min(x,axis=(0,1,2))>=.5),
  ('codifica',(rule>=1)&a.gene_type.eq('protein_coding').values),('alto',rule>=5),('siete',a['vehicle_abplus_vs_abminus.padj'].lt(.05).values)]:
  for eps in [.5,.1,1.]:
   y=np.log2(x[:,:,:,sel]+eps);z=effects(y)
   base=dict(panel=panel,eps=eps,n=int(sel.sum()))
   for kind in ['nivel','centrada','recorte','rango']:
    vals0={k:center(w,kind) for k,w in z.items()}
    for i,j in [('daño','cambio'),('daño','inter'),('daño','medio'),('daño','depl'),('medio','cambio'),('depl','cambio'),('daño','fondo'),('daño','residuo'),('fondo','medio'),('daño','conjunto')]:
     scores.append(dict(**base,modo=kind,a=i,b=j,**matrix(vals0[i],vals0[j])))
    for p in ['AB','BE','AE']:
     vals.append(dict(**base,modo=kind,par=p,**summary(y,kind,p)))
   for p in ['AB','BE','AE']:
    for v in testflip(y,p):checks.append(dict(**base,par=p,**v))
 q=pd.DataFrame(scores);u=pd.DataFrame(vals)
 save(q,'ct_cruce');save(u,'ct_distancia');save(checks,'ct_orden')
 print(report(q.query("panel=='principal' and eps==0.5 and modo=='centrada'"),'a b n same_r other_r same other self1 self2 coef n_opp',6))
 print(report(u.query("panel=='principal' and eps==0.5 and modo=='centrada'"),'par inicial final delta frac iniz finz est_inicial est_final',6))
if __name__=='__main__':grams(*fpkm())
