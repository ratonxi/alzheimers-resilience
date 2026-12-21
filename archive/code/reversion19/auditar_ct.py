"""Reanálisis de cinco tablas públicas de Edimburgo. Mantiene líneas y animales como unidades."""
from pathlib import Path
import numpy as np,pandas as pd
from scipy import stats
from functools import lru_cache
import argparse,urllib.request,itertools,hashlib,math
from urllib.parse import urlparse
from concurrent.futures import ThreadPoolExecutor
ROOT=Path(__file__).resolve().parent
def controls():
 m=(ROOT/'SHA256.txt').read_text(encoding='UTF8')
 for row in m.splitlines():
  want,n=row.split('  ',1);p=(ROOT/n).resolve()
  assert p.is_relative_to(ROOT) and hashlib.sha256(p.read_bytes()).hexdigest()==want,n
 print(len(m.splitlines()),'huellas comprobadas',flush=True)
def fetch(item,a):
 url=item.origen;name=item.fichero;want=item.sha256
 assert urlparse(url).hostname=='datashare.ed.ac.uk' and url.startswith('https://')
 assert len(Path(name).parts)==1 and name.endswith(('.csv','.Rmd'))
 for fn in [name,name.split('_',1)[1]]:
  path=a.entradas/fn
  if path.exists():break
 else:
  if not a.descargar:raise FileNotFoundError(name)
  with urllib.request.urlopen(url,timeout=140)as r:v=r.read(int(item.bytes)+1)
  assert len(v)==item.bytes and hashlib.sha256(v).hexdigest()==want
  path=a.entradas/name;path.parent.mkdir(exist_ok=True,parents=True)
  with path.open('xb')as w:w.write(v)
 assert path.stat().st_size==item.bytes and hashlib.sha256(path.read_bytes()).hexdigest()==want
 if path.suffix=='.Rmd':return path.read_text(encoding='UTF8')
 return pd.read_csv(path,low_memory=False)
def get_sources(d,a):
 with ThreadPoolExecutor(4)as pool:qs=list(pool.map(lambda row:fetch(row,a),d.itertuples()))
 assert d.clave.is_unique
 return {k:x for k,x in zip(d.clave,qs)}
def holm(p):
 t=np.array(p,float);assert np.isfinite(t).all()
 ix=np.argsort(t)
 return np.minimum(1,np.maximum.accumulate(t[ix]*np.arange(len(t),0,-1))[np.argsort(ix)])
def save(t,name,folder):
 u=pd.DataFrame(t)
 assert len(u)and not any(x.lower()in {'person','donor','sample','case','line','exp','id','treatment'}for x in u)
 folder.mkdir(exist_ok=True,parents=True)
 u.to_csv(folder/('ct_alterna_'+name+'.tsv'),sep='\t',index=False,lineterminator='\n',float_format='%.12g')
def cube(df):
 ids=sorted({s.split('_')[0] for s in df if s.endswith('_Pool_fpkm')})
 assert len(ids)==3 and df.gene.is_unique
 mats=[]
 for term in ['Vehicle','Drug']:
  col=[]
  for part in ['Abplus','Abminus','Media']:
   h=df[[s+'_'+term+'_'+part+'_Pool_fpkm'for s in ids]].to_numpy(dtype=float)
   assert np.allclose(df[term+'_'+part+'_avg_fpkm'],h.mean(axis=1),atol=2.e-6)
   col.append(h.T)
  mats.append(np.stack(col))
 x=np.stack(mats)
 assert x.shape==(2,3,3,14641)and (x>=0).all()and np.isfinite(x).all()
 return x
def trans(z,mode):
 if mode=='cruda':return z
 if mode=='q01':
  h=np.quantile(z,[.01,.99],axis=-1,keepdims=True)
  z=z.clip(h[0],h[1])
 if mode=='rango':z=stats.rankdata(z,axis=-1)/z.shape[-1]
 return z-z.mean(axis=-1,keepdims=True)
def geometry(z,profile,scale='centro'):
 # Comparar las dos condiciones al mismo tiempo final, con y sin tratamiento en cada una.
 # El punto de referencia es simultáneo. No se midió cada célula antes.
 i,j={'AB':(0,1),'AE':(0,2),'BE':(1,2)}[profile]
 P=trans(z[0,i]-z[0,j],scale);Q=trans(z[1,i]-z[1,j],scale)
 if scale in ('cruda','centro'):
  U=trans(z[1,i]-z[0,i],scale);V=trans(z[1,j]-z[0,j],scale)
 else:
  # Contrastes no lineales con Shapley simétrico de las dos órdenes posibles.
  U=trans(z[1,i]-z[0,j],scale)-P;V=P-trans(z[0,i]-z[1,j],scale)
 R=trans(z[1,i]-z[0,j],scale);S=trans(z[0,i]-z[1,j],scale)
 D={k:a@a.T/P.shape[1] for k,a in [('base',P),('ambos',Q),('solo_uno',R),('solo_dos',S)]}
 D['cambio']=D['ambos']-D['base']
 D['uno']=.5*(D['solo_uno']-D['base']+D['ambos']-D['solo_dos'])
 D['dos']=.5*(D['solo_dos']-D['base']+D['ambos']-D['solo_uno'])
 D['proy_uno']=P@U.T/P.shape[1];D['proy_dos']=P@V.T/P.shape[1]
 D['proy_inter']=P@(Q-P).T/P.shape[1]
 if scale in ('centro','cruda'):
  A=U@(P+Q).T/P.shape[1];B=-V@(P+Q).T/P.shape[1]
  assert np.allclose(D['uno'],(A+A.T)/2)and np.allclose(D['dos'],(B+B.T)/2)
  assert np.allclose(D['proy_uno']-D['proy_dos'],D['proy_inter'])
 assert np.allclose(D['uno']+D['dos'],D['cambio'])
 for key,T in [('r_uno',U),('r_dos',V),('r_inter',Q-P),('r_resto',Q)]:
  den=np.outer(np.linalg.norm(P,axis=1),np.linalg.norm(T,axis=1))
  D[key]=np.divide(P@T.T,den,where=den>0,out=np.full_like(den,np.nan))
 row=[]
 full=np.ones((3,3),bool);diag=np.eye(3,dtype=bool)
 for lab,ix in [('propia',diag),('cruzada',~diag),('media',full)]:
  rec={k:v[ix].mean()for k,v in D.items()}
  rec['opuestos']=int((D['proy_uno'][ix]<0).sum());rec['opuestos_dos']=int((D['proy_dos'][ix]>0).sum())
  rec['n_pares']=ix.sum()
  for k in ['base','ambos','solo_uno','solo_dos','cambio','uno','dos','proy_uno','proy_dos','proy_inter']:
   piece=((D[k]+D[k].T)/2)[np.triu_indices(3,k=1)]
   rec[k+'_omite_min']=piece.min();rec[k+'_omite_max']=piece.max()
  row.append(dict(analisis=lab,**rec))
 return row
def select(z,allow):
 # Se eligen genes solo por los otros dos pares. El nivel medio se calcula sin la línea de prueba.
 r=allow
 diff=z[0,0]-z[0,1]
 U=z[1,0]-z[0,0];V=z[1,1]-z[0,1]
 rec={}
 for i in range(3):
  v=diff[np.arange(3)!=i]
  w=np.mean(v,axis=0);se2=(v[0]-v[1])**2/4.
  ok=(r[np.arange(3)!=i].mean(0)>=1.)
  ok&=np.isfinite(w)
  method={'magnitud':np.abs(w),'regularizada':abs(w)/np.sqrt(se2+np.median(se2[ok])),'acuerdo':np.where(v[0]*v[1]>0,np.minimum(abs(v[0]),abs(v[1])),-1.)}
  for label,metric in method.items():
   order=np.argsort(-np.where(ok,metric,-1.),kind='stable')
   for n in [7,20,50,100,500,1500,3000]:
    ix=order[:n]
    if metric[ix].min()<0:continue
    a=w[ix]
    x=diff[i,ix]
    up=U[i,ix];down=V[i,ix]
    rec.setdefault((label,n),[]).append(dict(afirma=np.mean(a*x),accion=np.mean(a*up),referencia=np.mean(a*down),inter=np.mean(a*(up-down)),misma_lesion=np.mean(a*x>0.),opuesto=np.mean(a*up<0.),otro=np.mean(a*down>0.),coincide=np.mean((a*x>0.)&(a*up<0.)),dos=np.mean((a*x>0.)&(a*down>0.)),norma=np.mean(a*a)))
 out=[]
 for key,vals in rec.items():
  if len(vals)!=3:continue
  t=pd.DataFrame(vals)
  row=dict(metodo=key[0],seleccion=key[1],**t.mean().to_dict())
  for lab in ['afirma','accion','referencia','inter']:
   row[lab+'_neg']=sum(t[lab]<0)
   row[lab+'_min']=t[lab].min();row[lab+'_max']=t[lab].max()
  out.append(row)
 return out
def flip(z,sg):
 t=z.copy()
 for j,swap in enumerate(sg):
  if swap:t[:,:,j]=z[::-1,:,j]
 return t
def expression(tab,folder):
 X=cube(tab)
 tests=[];stats0=[];gene=[];pvals=[];cross=[]
 keep=X.mean(axis=(0,1,2))
 sevens=tab['vehicle_abplus_vs_abminus.padj'].lt(.05).to_numpy();assert sevens.sum()==7
 for col in tab:
  if not col.endswith('.padj'):continue
  z=tab[col].to_numpy(dtype=float)
  pvals.append(dict(medida=col[:-5],completos=sum(np.isfinite(z)),cambios=sum(z<.05),menor=np.nanmin(z)))
 for eps in [.5,.1,1.]:
  zz=np.log2(X+eps)
  for label,mask in [('principal',keep>=1),('todos',keep>=0),('sin_siete',(keep>=1)&~sevens),('alto',keep>=5),('completo',X.min(axis=(0,1,2))>=.5),('proteinas',(keep>=1)&tab.gene_type.eq('protein_coding').values),('siete',sevens)]:
   z=zz[:,:,:,mask]
   for tag in ['AB','AE','BE']:
    for scale in ['centro','cruda','q01','rango']:
     common=dict(panel=label,genes=int(sum(mask)),eps=eps,referencia=tag,escala=scale)
     t=geometry(z,tag,scale)
     tests.extend(dict(**common,**q)for q in t)
     if scale!='centro':continue
     scenarios=[geometry(flip(z,sg),tag,scale)[1]for sg in itertools.product([0,1],repeat=3)]
     for field in ['cambio','uno','dos','proy_uno','proy_dos','proy_inter','r_uno','r_inter']:
      values=np.array([e[field]for e in scenarios]);v=values[0]
      stats0.append(dict(**common,variable=field,real=v,minimo=min(values),maximo=max(values),media=values.mean(),p_abs=np.mean(abs(values)>=abs(v)-1.e-11),p_menor=np.mean(values<=v+1.e-11),p_mayor=np.mean(values>=v-1.e-11)))
  cross.extend(dict(eps=eps,**r)for r in select(zz,X.mean(axis=(0,1))))
 for key in tab.index[sevens]:
  a,b=np.log2(X[:,:2,:,key]+.5)
  left,right=a[0]-a[1],b[0]-b[1]
  c=b[0]-a[0];d=b[1]-a[1]
  gene.append(dict(gen=tab.at[key,'gene_name'],contraste=left.mean(),accion=c.mean(),referencia=d.mean(),final=right.mean(),interaccion=right.mean()-left.mean(),opone=int(sum(c*left<0)),mueve_control=int(sum(d*left>0)),cruzadas=int(sum((np.outer(left,c)<0)[~np.eye(3,dtype=bool)])),p_cond=tab.at[key,'abplus_drug_vs_vehicle.padj'],p_inter=tab.at[key,'abplus_abminus_treatment_interaction.padj']))
 t=pd.DataFrame(tests)
 for key,r in dict(geometria=t,orden=stats0,siete=gene,significancia=pvals,retirada=cross).items():save(r,key,folder)
 k=t.query("panel in ('principal','siete')and eps==0.5 and escala=='centro' and analisis=='cruzada'")
 print(k[['panel','referencia','base','ambos','solo_uno','solo_dos','uno','dos','r_uno','r_dos']].round(6).to_string(index=False),flush=True)
 return t
