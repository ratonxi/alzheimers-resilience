"""Lectura de los resultados sintéticos de la red. No contiene datos humanos."""
from pathlib import Path
import numpy as np,pandas as pd,sys
from scipy.special import ndtri
from scipy.stats import binomtest,rankdata
D=Path(__file__).resolve().parent
if (D/'sim').exists():
 DIR=D/'sim';R=D/'replica';R.mkdir(exist_ok=True)
 def save(x,n):pd.DataFrame(x).to_csv(R/(n+'.tsv'),sep='\t',index=False,float_format='%.12g')
else:
 from r6_base import R,K,save
 DIR=K/'sim'
T='perdida regimen tiempo'.split()
AUCN=4999
def data(tag,count,initial=True):
 r=[]
 for i in range(-1 if tag=='original' else (0 if initial else 1),0 if tag=='original' else count+1):
  a=7200+16*max(0,i);noise=-1 if i<0 else 22 if i==0 else 2000+i
  x=pd.read_parquet(DIR/f'{tag}_{a}_{noise}.parquet')
  assert set(x.semilla)==set(range(a,a+16))
  if noise>=0:assert x.ruido.eq(noise).all()
  r.append(x)
 d=pd.concat(r,ignore_index=True)
 assert not d.duplicated(T+['prueba','semilla']).any()
 return d
def side(d,cue):
 return d[d.prueba==cue+'_cue'].sort_values('semilla')
def parts(g):
 a=side(g,'partial');b=side(g,'lure')
 assert np.array_equal(a.semilla,b.semilla) and np.array_equal(a.ruido,b.ruido)
 get=lambda y:y.to_numpy(float)
 t,c,z=get(a.unprompted),get(a.competidor),get(a.fondo)
 v,h=get(b.unprompted),get(b.fondo)
 x=np.maximum(t,c)
 return dict(x=x,y=v,t=t,c=c,bg=z,h=h,win=t>c,ok=t>np.maximum(1.35*c,z+4),z=h>=12)
def binary(q,u,kind):
 if kind=='r6':return (q['t']>=u)&q['ok'],(q['y']>=u)|q['z']
 return (q['x']>=u)&q['win'],q['y']>=u
def train(q,kind):
 v=np.unique(np.r_[q['x'],q['y']])
 u=np.unique(np.r_[10.,v[0]-1.e-6,(v[:-1]+v[1:])/2,v[-1]+1.e-6])
 h,f=binary(q,u[:,None],kind)
 delta=h.sum(1)-f.sum(1)
 j=np.lexsort((u,abs(u-10),-delta))[0]
 return u[j]
def stack(qs):
 return {g:np.concatenate([x[g] for x in qs]) for g in qs[0]}
def dic(g):
 return dict(zip(T,g))
def bs(n):
 return np.random.default_rng(31220065).multinomial(n,np.full(n,1./n),size=AUCN).astype(float)
def span(x,prefix):
 a,b=np.quantile(x,[.025,.975])
 return {prefix+'_li':a,prefix+'_ls':b}
def dp(x,y,n):
 return ndtri((x+.5)/(n+1))-ndtri((y+.5)/(n+1))
def stats(h,f,W=None):
 n=len(h);x=int(h.sum());y=int(f.sum())
 d=dp(x,y,n)
 a,b=binomtest(x,n).proportion_ci();c,e=binomtest(y,n).proportion_ci()
 o=dict(n=n,aciertos=x,alarmas=y,hit=x/n,fa=y/n,d=d,pasa=int(d>=2 and y/n<=.15),
         hit_li=a,hit_ls=b,fa_li=c,fa_ls=e,utilidad=(x-y)/n)
 if W is not None:
  z=W@np.stack([h,f],axis=1)
  o.update(span(dp(z[:,0],z[:,1],n),'d'));o.update(span((z[:,0]-z[:,1])/n,'utilidad'))
 return o
def auc(x,y,W):
 n=len(x);assert len(y)==n
 g=np.sign(x[:,None]-y[None,:])*.5+.5
 mu=g.mean()
 assert abs((rankdata(np.r_[x,y])[:n].sum()-n*(n+1)/2)/n**2-mu)<1.e-10
 d=dict(n=n,auc=mu,par=np.diag(g).mean(),media_positiva=x.mean(),media_negativa=y.mean())
 if W is not None:
  aucboot=((W@g)*W).sum(1)/n**2
  d.update(span(aucboot,'auc'));d.update(span((W@np.diag(g))/n,'par'))
 return d
def learn(d):
 assert set(d.semilla)==set(range(7200,7216))
 qs={k:parts(x) for k,x in d.groupby(T)}
 rows=[]
 for kind in ['r6','ganador']:
  for (f,l,t),q in qs.items():
   rules={'diez':10.,'once':11.,'doce':12.,'propio':train(q,kind),'comun':train(stack([v for k,v in qs.items() if k[-1]==t]),kind),'referencia':train(qs[(0,'ref',t)],kind)}
   for label,u in rules.items():
    rows.append(dict(perdida=f,regimen=l,tiempo=t,criterio=kind,regla=label,umbral=u,**stats(*binary(q,u,kind))))
 return pd.DataFrame(rows)
def readouts(d,calib,tag):
 rows=[];curves=[];cross=[];comp={}
 W=bs(d.semilla.nunique())
 for k,x in d.groupby(T):
  q=parts(x);f,l,t=k
  a=side(x,'partial');b=side(x,'lure')
  assert len(a)==W.shape[1]
  hi,fa=binary(q,10.,'r6')
  cross.append(dict(**dic(k),distinto_hit=(a.pasa.to_numpy()!=hi).sum(),distinto_fa=(b.pasa.to_numpy()!=fa).sum()))
  for m,u in [('maximo',q['x']),('objetivo',q['t'])]:
   curves.append(dict(**dic(k),medida=m,gana=q['win'].mean(),empate=np.mean(q['t']==q['c']),**auc(u,q['y'],W)))
  if tag=='quita':
   xx=dict(diez=10.)
   for lab,u in xx.items():
    for kind in ['r6','ganador']:
     h,v=binary(q,u,kind);comp[(k,kind,lab)]=(h,v,q['x'],q['y'])
     rows.append(dict(**dic(k),criterio=kind,regla=lab,umbral=u,**stats(h,v,W)))
  else:
   r=calib[(calib.perdida==f)&(calib.regimen==l)&(calib.tiempo==t)]
   assert len(r)==12
   for z in r.itertuples():
    h,v=binary(q,z.umbral,z.criterio)
    comp[(k,z.criterio,z.regla)]=(h,v,q['x'],q['y'])
    rows.append(dict(**dic(k),criterio=z.criterio,regla=z.regla,umbral=z.umbral,**stats(h,v,W)))
 contrasts=[]
 for (k,kind,rule),(h,f,a,b) in comp.items():
  m,name,t=k
  target=['doble'] if name=='triple' else []
  if tag=='quita':
   target=['base' if name.startswith('asignar') or name in ['doble','rest'] else 'doble' if name.startswith('retirar') else 'triple' if name.startswith('quitar') else 'doble' if name=='triple' else '']
  for ref in target:
   if not ref:continue
   v,y,x,z=comp[((m,ref,t),kind,rule)]
   u=W@np.stack([h,f,v,y],axis=1);n=W.shape[1]
   delta=dp(u[:,0],u[:,1],n)-dp(u[:,2],u[:,3],n)
   obj=dict(**dic(k),referencia=ref,criterio=kind,regla=rule,n=n,d=dp(h.sum(),f.sum(),n)-dp(v.sum(),y.sum(),n),**span(delta,'d'))
   for nombre,j,r in [('hit',h,v),('fa',f,y)]:
    w=j.astype(int)-r.astype(int);m1=(w>0).sum();m2=(w<0).sum()
    obj.update({nombre:w.mean(),nombre+'_pos':m1,nombre+'_neg':m2,nombre+'_p':binomtest(m1,m1+m2).pvalue if m1+m2 else 1.,**span((W@w)/n,nombre)})
   contrasts.append(obj)
 for name,r in [('red',rows),('auc',curves),('precision',cross),('pareado',contrasts)]:
  save(pd.DataFrame(r),'r6_'+name+'_'+tag)
 print(tag,'precisión',pd.DataFrame(cross)[['distinto_hit','distinto_fa']].sum().to_list())
 o=pd.DataFrame(rows)
 cols=['perdida','regimen','tiempo','regla','umbral','aciertos','alarmas','d','pasa']
 print(o[(o.criterio=='r6')&o.regla.isin(['diez','comun','propio'])&o.tiempo.isin(['r6','tras'] if tag!='quita' else ['r6'])&o.perdida.isin([.35,.50,0])][cols].round(4).to_string(index=False,float_format='%.12g'),flush=True)

def eight(d,summary):
 W=bs(d.semilla.nunique())
 rows=[];obs=[]
 for k,x in d.groupby(T):
  c=[f'm{j}' for j in range(8)]
  def eval8(x):
   m=x[c].to_numpy(float);z=x.fondo.to_numpy(float)
   a,b=np.sort(m,axis=1)[:,[-1,-2]].T
   win=(m[:,0]==a)&(a>b)
   r=np.minimum(np.minimum(a-10,a-b*1.35),a-z-4)
   decision=(a>=10)&(a>np.maximum(b*1.35,z+4))
   return dict(maximo=a,ventaja=a-b,margen=r,fondo=z,segundo=b),win,decision,((a>=10)|(z>=12)),(m.argmax(axis=1)==0)
  a,win,yes,_,arg=eval8(side(x,'partial'))
  b,_,no,j,_=eval8(side(x,'lure'))
  assert len(win)==W.shape[1]
  f,u,t=k
  pre=summary[(summary.perdida==f)&(summary.regimen==u)&(summary.tiempo==t)&(summary.lote=='nuevas')].iloc[0]
  for r in a:
   o=auc(a[r],b[r],W)
   if r!='segundo':assert np.isclose(o['auc'],pre[r+'_auc'])
   rows.append(dict(**dic(k),medida=r,gana=win.mean(),empate=arg.mean()-win.mean(),**o))
  for label,v in [('original',j),('simetrica',no)]:
   out=stats(yes&win,v,W)
   assert out['aciertos']==pre[label+'_h'] and out['alarmas']==pre[label+'_fa']
   obs.append(dict(**dic(k),lectura=label,**out))
 save(pd.DataFrame(rows),'r6_ocho_auc')
 save(pd.DataFrame(obs),'r6_ocho_lecturas')
 a=pd.DataFrame(rows)
 print(a[(a.perdida.isin([.35,.50,0]))&(a.tiempo.isin(['r6','tras']))].pivot(index=T,columns='medida',values='auc').round(3).to_string())
def main(mode):
 cal=learn(data('common',0))
 if mode=='calib':
  save(cal,'r6_umbral_fijo')
  print(cal.query("regla=='propio' and criterio=='r6' and tiempo=='r6'")[T+['umbral','aciertos','alarmas']].to_string(index=False,float_format='%.12g'))
 else:
  root=D/'tablas' if (D/'sim').exists() else R
  c=pd.read_csv(root/'r6_umbral_fijo.tsv',sep='\t')
  pd.testing.assert_frame_equal(c,cal,check_exact=False,atol=1.e-10,rtol=1.e-10,check_dtype=False)
  if mode=='pista':eight(data('pista',8,False),pd.read_csv(root/'r6_pista.tsv',sep='\t'))
  if mode=='comun':readouts(data('common',16,False),cal,mode)
  if mode=='quita':readouts(data('remove',16,False),cal,mode)
  if mode=='primera':readouts(data('original',0),cal,mode)
if __name__=='__main__':
 for mode in sys.argv[1:] or ['pista','comun','quita','primera']:main(mode)
