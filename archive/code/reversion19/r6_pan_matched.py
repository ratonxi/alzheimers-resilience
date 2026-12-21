"""Comparación descriptiva con firmas formadas por genes próximos sin utilizar tau para emparejar."""
from r6_pan_completo import load_all
from r6_pan_local import DP,PAIR,component,targets,CLA,LEX,join0,regress,unit,HT,V3,MULTI
from r6_base import *
from r6_maduro import raw
from scipy import sparse
import itertools,sys
DRAWS=9999
def inventory():
 t=targets().sort_values(['clase','senal']).reset_index(drop=True)
 data={k:load_all(c)for k,c in CLA.items()}
 names=data[0]['MTG',V3][1].columns
 for k in CLA:
  for q,v in data[k].values():assert v.columns.equals(names)
 assert set(t.senal)<=set(names)
 x=pd.read_parquet(OLD/'hg38.parquet').set_index('gen')
 ix=names[names.isin(x.index)|names.isin(t.senal)]
 for key in data:
  for a,(q,m)in data[key].items():data[key][a]=q,m[ix]
 ann=x.reindex(ix)
 assert ann.length.dropna().gt(0).all()
 ann['genoma']=np.log2(ann.length)
 cv=[]
 for k in CLA:
  d,r,s=raw(k);lib=r.sum(axis=0)
  y=np.log2((s.sum(axis=0)+1)/(lib-s.sum(axis=0)+1));ann['proc'+str(k)]=y.where(lib>=30)
  a=[]
  for reg in ['MTG','DFC']:
   u,m=data[k][reg,V3]
   z=np.log2((m+.5).div(u.suma_X,axis=0)*1.e6)
   a.append(pd.DataFrame(dict(mu=z.mean(),sd=z.std(),pos=(m>0).mean(),med=m.median())))
  b=(a[0]+a[1])/2
  b['ratio']=a[0].mu-a[1].mu
  ann=ann.join(b.add_suffix(str(k)))
 for k in CLA:
  ann['esp'+str(k)]=ann['mu'+str(k)]-ann[['mu'+str(h)for h in CLA if h!=k]].mean(axis=1)
 return t,data,ann
def pick(t,ann,level):
 qs=ann[~ann.index.isin(t.senal)]
 groups=[];record=[];matches=[]
 full=[]
 for gene,v in t.groupby('senal',sort=True):
  kk=sorted(set(itertools.chain(*[LEX[c].keys() for c in v.clase])))
  known=['genoma']+['proc'+str(h)for h in kk]
  if ann.loc[gene,'genoma']!=ann.loc[gene,'genoma'] and level!='relajado':continue
  if level=='estricto' and not np.isfinite(ann.loc[gene,known].to_numpy(dtype=float)).all():continue
  gg=[h for h in known if np.isfinite(ann.at[gene,h])]
  if level=='longitud':gg=[v for v in gg if v=='genoma']
  mask=np.ones(len(qs),bool)
  for k in kk:
   mask&=qs['pos'+str(k)].to_numpy()>=min(.6,ann.at[gene,'pos'+str(k)])
  candidates=qs[mask]
  div={'mu':1.,'sd':.25,'ratio':.45,'esp':1.45,'genoma':1.4,'proc':1.5}
  features=[];scale=[]
  for k in kk:
   for c in ['mu','sd','esp','ratio']:
    features.append(c+str(k));scale.append(div[c]*np.sqrt(len(kk)))
  for g in gg:
   features.append(g);scale.append(div['genoma'] if g=='genoma' else div['proc']*np.sqrt(len(kk)))
  f=ann.loc[gene,features].to_numpy(float)
  a=candidates[features].to_numpy(float)
  dist=((a-f)/np.array(scale))**2;dist=dist.sum(1)
  order=np.argsort(dist);order=order[np.isfinite(dist[order])]
  assert len(order)>100
  ids=order[:(12 if level=='estricto' else 24)]
  others=candidates.index[ids]
  assert not others.isin(t.senal).any()and len(others)==len(set(others))
  groups.append((gene,ann.index.get_indexer(others)))
  record.append(dict(modelo=level,gen=gene,k=len(v),clases='|'.join(v.clase),dimensiones=len(f),disponibles=len(order),dist0=dist[ids[0]]**.5,dist_media=np.mean(dist[ids]**.5),rebajados=','.join(x for x in known if x not in features),cercanos='|'.join(others)))
  for j,name in enumerate(features):
   matches.append(dict(modelo=level,gen=gene,rasgo=name,original=f[j],referencia=a[ids,j].mean(),sesgo=(f[j]-a[ids,j].mean())/scale[j],dist_abs=np.mean(abs(f[j]-a[ids,j]))/scale[j]))
 rng=np.random.default_rng(591205)
 nt=len(groups)
 order=np.argsort([len(g) for k,g in groups])
 idx=np.full((DRAWS+1,nt),-1,dtype=np.int32)
 for j in order:
  g,v=groups[j];idx[0,j]=ann.index.get_loc(g)
  rr=np.argsort(rng.random((DRAWS,len(v))),axis=1)
  sel=v[rr[:,0]];dup=(idx[1:,:]==sel[:,None]).any(axis=1);a=1
  while dup.any():
   sel[dup]=v[rr[dup,a]];dup=(idx[1:,:]==sel[:,None]).any(axis=1);a+=1
  idx[1:,j]=sel
 assert np.diff(np.sort(idx,axis=1),axis=1).min()>0
 genes=pd.Index([g for g,v in groups])
 use=t[t.senal.isin(genes)].copy().reset_index(drop=True)
 c=idx[:,genes.get_indexer(use.senal)]
 assert np.array_equal(ann.index[c[0]],use.senal)
 return use,c,record,matches
def coef(mx,x,q,cc):
 H,_=component(q,cc);r=H@x;s=H@mx
 u=(r@mx)/(r@r)
 a=(r@s)/np.linalg.norm(r)
 k=np.divide(a,np.linalg.norm(s,axis=0),out=np.zeros(s.shape[1]),where=np.linalg.norm(s,axis=0)>1.e-10)
 return u,k
def compose(t,choices,ds,a,tech):
 ii=ds[0][a,tech][0].index
 for k in CLA:ii=ii.intersection(ds[k][a,tech][0].index)
 q=ds[0][a,tech][0].loc[ii,['AT8','nAT8']].copy()
 q['area_ln']=q.AT8/np.log(2)-np.log2(100.)
 q['AT8_n']=q.nAT8/np.log(2)
 signed=np.sign(t.z_geo.to_numpy())
 ans=np.zeros((len(ii),len(choices)));mt={}
 for k in CLA:
  d,m=ds[k][a,tech];d=d.loc[ii]
  y=np.log2((m.loc[ii].to_numpy(float)+.5)*1.e6/d.suma_X.to_numpy()[:,None])
  mt[k]=y
  co=np.array([LEX[g].get(k,0)for g in t.clase])*signed/len(t)
  v=co!=0
  H=sparse.csr_matrix((np.tile(co[v],len(choices)),choices[:,v].ravel(),np.arange(len(choices)+1)*int(v.sum())),shape=(len(choices),y.shape[1]))
  ans+=(H@y.T).T
  q['prof'+str(k)]=d.prof
 return q,ans,mt
def runpair(t,choices,ds,a,b,tech):
 q,u,m=compose(t,choices,ds,a,tech);z,v,r=compose(t,choices,ds,b,tech)
 ids=q.index.intersection(z.index)
 j=q.index.get_indexer(ids);k=z.index.get_indexer(ids)
 x=join0((q.loc[ids]+z.loc[ids])/2)
 y=join0(q.loc[ids]-z.loc[ids]);assert x.index.equals(ids)and y.index.equals(ids)
 C=(u[j]+v[k])/2;D=u[j]-v[k]
 co=['edad','mujer']+DP
 direction=(t.z_geo>0).to_numpy()
 signs=np.zeros(len(choices))
 for g,xx in t.groupby('clase'):
  expr=sum(h*(m[stem][j]+r[stem][k])/2 for stem,h in LEX[g].items())
  slope,_=coef(expr,x.braak.to_numpy(),x,['edad','mujer']+['prof'+str(stem)for stem in LEX[g]])
  signs+=np.sum((slope[choices[:,xx.index]]>0)==direction[xx.index],axis=1)
 results=[];components=[]
 def summarize(name,vals,n):
  ref=vals[1:];aa=vals[0]
  assert np.isfinite(vals).all()
  results.append(dict(contraste=name,n=n,B=len(ref),real=aa,mediana=np.median(ref),media=np.mean(ref),li=np.quantile(ref,.025),ls=np.quantile(ref,.975),p_mayor=(1+(ref>=aa-1.e-12).sum())/(len(ref)+1),p_menor=(1+(ref<=aa+1.e-12).sum())/(len(ref)+1)))
 summarize('signos_braak',signs,len(ids))
 for var in ['braak','area_ln','AT8_n']:
  if not np.isfinite(x[var]).all():continue
  p0,r0=coef(C,x[var].to_numpy(),x,co)
  summarize('b_entre_'+var,p0,len(ids));summarize('r_entre_'+var,r0,len(ids))
  if var!='braak':
   p1,r1=coef(D,y[var].to_numpy(),y,DP)
   summarize('b_dentro_'+var,p1,len(ids));summarize('r_dentro_'+var,r1,len(ids))
   summarize('delta_b_'+var,p0-p1,len(ids));summarize('delta_r_'+var,r0-r1,len(ids))
  for typ,xx,mat,c in [('entre',x,C,co),('dentro',y,D,DP)]:
   if var=='braak' and typ=='dentro':continue
   fg=xx.copy()
   fg['real']=mat[:,0];fg['ctrl']=mat[:,1:].mean(1);fg['exceso']=fg.real-fg.ctrl
   for score in ['real','ctrl','exceso']:
    try:w=regress(fg,var,score,c)
    except AssertionError:continue
    components.append(dict(variable=var,tipo=typ,marcador=score,**w))
 return results,components
def main():
 t,data,ann=inventory()
 print('genes',len(ann),flush=True)
 a=[];b=[];c=[];d=[]
 for level in ['relajado','longitud','principal','estricto']:
  use,choices,r,f=pick(t,ann,level);a+=r;b+=f
  for i,j,tech in PAIR:
   if i=='ITG'and j=='V1C' or i=='STG':continue
   if level not in ['principal','relajado'] and tech!=V3:continue
   u,v=runpair(use,choices,data,i,j,tech);dic=dict(modelo=level,genes=use.senal.nunique(),senales=len(use),par=i+'-'+j,tecnica=tech)
   c.extend([dic|k for k in u]);d.extend([dic|k for k in v])
   print(level,i,j,tech,len(use),flush=True)
 c=pd.DataFrame(c);d=pd.DataFrame(d)
 d['q']=bh(d.p)
 save(c,'r6_pan_aleatorias');save(d,'r6_pan_exceso');save(a,'r6_pan_vecinos');save(b,'r6_pan_equilibrio')
 print(report(c[c.tecnica.eq(V3)&c.contraste.isin(['signos_braak','r_entre_area_ln','delta_b_area_ln'])],'modelo senales n contraste real mediana li ls p_mayor',5))
if __name__=='__main__':main()
