"""Métricas por arquitectura, con los dos estímulos pareados. Incluye la regla histórica solo como control."""
from pathlib import Path
import numpy as np,pandas as pd,itertools,sys,hashlib
from auditar_auc_r7 import windows,arms,mat,cruce,SOURCE,SHA
from scipy import stats
E=['e'+str(i)for i in range(8)]
RES=['previa','sst_hz','x_ssv','p_dcv','g_girk','deplecion','r_ssv','r_dcv','g_gaba','entrega','x_dcv','q']
BASE=['sana','cambio','paralela','pam','dcv','completa']
GRID=['cambio','pam']+['s%02d_%d'%(g,d) for g in [10,11,12,14,16] for d in [18,22,28]if (g,d)not in [(10,18),(16,28)]]
def complete(root,expected):
 folders={}
 for p in sorted(root.glob('*.parquet')):
  g,t,i=p.stem.rsplit('_',2)
  if int(t)not in [80000,81000]or not int(i)in ([0,1]if t=='80000'else [40,41]):raise ValueError(p)
  folders.setdefault((int(t),g),[]).append(p)
 out={}
 for (s,key),ps in folders.items():
  if len(ps)!=2:continue
  t=pd.concat([pd.read_parquet(p)for p in ps],ignore_index=True)
  assert t.grupo.nunique()==1
  assert t.grupo.iloc[0]==key.removesuffix('_unica')
  assert len(t)==64*expected and t.red.nunique()==64
  assert t.select_dtypes('number').notna().all().all()
  assert t.groupby('red').size().eq(expected).all()
  assert not t.duplicated(['red','prueba','ventana']).any()
  out[(s,key)]=t.sort_values('red')
 return out
def fraction(a,b):
 return a/np.maximum(b,1)
def counts(x):
 win=x.fin_ms.sub(x.inicio_ms)
 assert win.nunique()==1 and len(x)==64
 scale=float(win.iloc[0])*.019
 a=np.ascontiguousarray(x[E].to_numpy(dtype=np.float32))
 raw=a.astype(float)*scale;c=np.rint(raw).astype(np.int64)
 assert abs(raw-c).max()<.001 and (c>=0).all()
 return a,c,scale
def pair_stats(t):
 p=t[t.prueba=='pista'].sort_values('red');r=t[t.prueba=='senuelo'].sort_values('red')
 assert np.array_equal(p.red,r.red)
 a,c,sec=counts(p);b,d,sec2=counts(r)
 assert sec==sec2
 med=np.sort(d,axis=1)[:,-2]
 other=c[:,1:].max(1);n=c[:,0];u=c.sum(1);m=d.max(1);v=d.sum(1)
 order=cruce(n,u,m,v)
 n0=a[:,0]/(a.sum(1)+np.float32(1.e-6))
 m0=b.max(1)/(b.sum(1)+np.float32(1.e-6))
 amp=mat(n,m)
 frac=fraction(n,u);lure=fraction(m,v)
 raw=dict(objetivo=a[:,0],otro=a[:,1:].max(1),senuelo=b.max(1),max_pista=a.max(1),margen=(n-other)/sec,
     margen_senuelo=(m-med)/sec,total_pista=u/sec,total_senuelo=v/sec,
     fraccion=frac,fraccion_senuelo=lure,fraccion_ant=n0,fraccion_senuelo_ant=m0,identidad=n>other,
     silencio=u==0,silencio_senuelo=v==0,empate=(u>0)&(n==other),unico_senuelo=m>med,
     pura=(n==u)&(n>0),pura_senuelo=(m==v)&(m>0),acierto_cada_red=(n>m)+.5*(n==m))
 for tag,x in [('',p),('_senuelo',r)]:
  for col in RES:
   if col in t:raw[col+tag]=x[col].to_numpy(float)
 valid=order[np.ix_(u>0,v>0)]
 matrices=dict(auc=order,auc_anterior=mat(n0,m0),auc_bruta=amp,auc_max=mat(c.max(1),m),
  auc_margen=mat(n-other,m-med),auc_total=mat(u,v),auc_dominante=cruce(c.max(1),u,m,v))
 z={k:float(np.mean(x,dtype=float))for k,x in {**raw,**matrices}.items()}
 z.update(n=len(n),sin_silencios=valid.mean()if valid.size else np.nan,misma_red=order.diagonal().mean(),
  empates_auc=(order==.5).sum(),sin_diagonal=order[~np.eye(64,dtype=bool)].mean())
 return raw,matrices,z
def replay(d,source):
 assert hashlib.sha256(source.read_bytes()).hexdigest()==SHA
 org=pd.read_parquet(source)
 old=org[org.record_type=='ARCH_RUN']
 out=[]
 for g,label in arms.items():
  x=d[(80000,g)]
  for window,k in windows.items():
   t=x[x.ventana==window]
   y=old[(old.arm==label)&(old.window==k)].sort_values('arch_seed')
   p=t[t.prueba=='pista'].sort_values('red')
   assert np.array_equal(p.red,y.arch_seed)
   u,_,_=pair_stats(t)
   for c,f in {'partial_e0_hz':'objetivo','lure_max_hz':'senuelo','partial_other_max_hz':'otro','norm_win_partial':'fraccion_ant','norm_win_lure':'fraccion_senuelo_ant','win_strict':'identidad','baseline_pre_hz':'previa','sst_hz':'sst_hz','x_ssv_avail':'x_ssv','p_dcv_gate':'p_dcv','g_girk_ns':'g_girk','atp_depletion':'deplecion'}.items():
    obs=y[c].values.astype(float)
    ref=u[f].astype(float)
    alt=window
    if f=='previa':alt='tarde'
    if f in ['sst_hz','x_ssv','p_dcv','g_girk','deplecion']:
     alt=('tarde'if window=='breve'else ('theta'if f!='deplecion'else 'tarde')if window=='theta_inicio'else window)
    expected=ref if alt==window else pair_stats(x[x.ventana==alt])[0][f]
    out.append(dict(grupo=g,ventana=window,campo=c,n=len(obs),distintos=(obs!=ref).sum(),max_abs=abs(obs-ref).max(),
     publicado=obs.mean(),directo=ref.mean(),origen=alt,resto=abs(obs-expected).max(),exacto=(obs==expected).sum()))
 return pd.DataFrame(out)
def sections(d):
 all0=[];ready={}
 for (seed,g),x in d.items():
  for w,t in x.groupby('ventana'):
   r,h,z=pair_stats(t)
   all0.append(dict(semilla=seed,grupo=g,ventana=w,**z))
   ready[(seed,g,w)]=(r,h)
 return pd.DataFrame(all0),ready
def distances(frame):
 out=[]
 for seed,v in frame.groupby('semilla'):
  if 'sana'not in v.grupo.unique():continue
  w=v.set_index(['grupo','ventana'])
  for g in v.grupo.unique():
   for metodo in ['exacta','anterior']:
    for sub in ['ambas','pista','senuelo']:
     suffix=''if metodo=='exacta'else '_ant'
     scales={'objetivo':20.,'senuelo':20.,'auc'if metodo=='exacta'else'auc_anterior':1.}
     if sub!='senuelo':scales['fraccion'+suffix]=1.
     if sub!='pista':scales['fraccion_senuelo'+suffix]=1.
     c={k+'_'+win:((w.loc[(g,win),k]-w.loc[('sana',win),k])/s)**2 for win in ['tarde','theta']for k,s in scales.items()}
     out.append(dict(semilla=seed,grupo=g,metodo=metodo,fracciones=sub,distancia=np.sqrt(sum(c.values())),cuadricula=g in GRID,**c))
 d=pd.DataFrame(out)
 d['puesto']=d.distancia.where(d.cuadricula).groupby([d.semilla,d.metodo,d.fracciones]).rank(method='min')
 return d
def ci(h,vals):
 return dict(d=h,li=np.quantile(vals,.025),ls=np.quantile(vals,.975))
def paired(ready,cmp,windows,B=5000):
 rng=np.random.default_rng(83268)
 wt=rng.multinomial(64,np.ones(64)/64,size=B)/64
 rows=[]
 for seed,x,y in cmp:
  for w in windows:
   if (seed,x,w)not in ready or (seed,y,w)not in ready:continue
   (r,h),(z,m)=[ready[(seed,k,w)]for k in (x,y)]
   for name in ['objetivo','senuelo','fraccion','fraccion_senuelo','identidad','margen','x_ssv','g_girk','r_ssv','r_dcv','g_gaba','entrega','q','x_dcv','deplecion','sst_hz','auc','auc_anterior','auc_bruta','auc_margen','auc_max']:
    scale=dict(semilla=seed,a=x,b=y,ventana=w,medida=name)
    if name in r and name in z:
     delta=r[name].astype(float)-z[name].astype(float)
     vals=wt@delta
    elif name in h and name in m:
     delta=h[name]-m[name]
     vals=np.sum((wt@delta)*wt,axis=1)
    else:continue
    rows.append(dict(**scale,**ci(delta.mean(),vals)))
 return pd.DataFrame(rows)
def analyze(folder,source,out):
 d=complete(folder,14)
 frame,r=sections(d)
 test=replay(d,source)
 dist=distances(frame)
 for key,z in [('metricas',frame),('cotejo',test),('distancias',dist)]:
  z.to_csv(out/('r71_red_'+key+'.tsv'),sep='\t',index=False)
 print(test.groupby('campo').agg({'n':'sum','distintos':'sum','max_abs':'max','resto':'max'}).to_string(),flush=True)
 assert test.resto.eq(0).all()
 comp=[(a,b)for a in ['cambio','dcv','pam','completa','inversa','neutral','inversa_fuerte','misma','sin_peptido','solo_girk','solo_global','dcv_activacion','dcv_energia','cambio_energia','cambio_activacion','sana_x1','sana_x05','sana_mezcla','cambio_x1','cambio_x05','cambio_mezcla','dcv_x1','dcv_x05','dcv_mezcla']for b in ['sana','cambio']if a!=b]
 if set(GRID)<=set(frame.loc[frame.semilla.eq(80000),'grupo']):
  win=dist.query("semilla==80000 and puesto==1 and fracciones=='ambas'")
  for name in win.grupo.unique():comp.extend([(name,g)for g in ['sana','cambio','pam','dcv','completa']if g!=name])
 q=paired(r,[(s,g,f)for s in [80000,81000]for g,f in sorted(set(comp))],['breve','tarde','theta','post_2'])
 q.to_csv(out/'r71_red_pareadas.tsv',sep='\t',index=False)
 print('Condiciones',len(d),'de la cuadrícula',sum(g in GRID for s,g in d if s==80000),'/',len(GRID))
 print(frame.query("ventana=='tarde' and grupo in @BASE")[['grupo','semilla','objetivo','senuelo','auc','auc_bruta','auc_margen']].round(4).to_string(index=False),flush=True)
if __name__=='__main__':
 from origenes import C,R
 analyze(C/'r7_auditoria/red',C.parents[1]/'results/circuit_r7'/SOURCE,R)
