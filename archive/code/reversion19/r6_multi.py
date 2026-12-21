from r6_base import *
from scipy.spatial.distance import cdist
import warnings
GEN='SST VGF FOS EGR1 NPAS4 ARC GAD1 SLC32A1 NTRK2 GRIA4'.split()
GEN2='JUN SCG2 SCG3 FGF1 SNAP25 SYT1 SYP PCSK1 CORT NPY SLC32A1'.split()[:-1]
STAGE={'I+A':[2,3],'alta':[3],'baja':[0,1]}
def match(t,mode='exacto',atac=True):
 cat=['id']+(['region'] if mode=='region' else (['region','subtipo'] if mode!='r6' else []))
 x=['n']+(['frag'] if atac else [])+(['g'] if mode=='calidad' else [])
 scale=[.15]+([.25] if atac else [])+([.10] if mode=='calidad' else [])
 z=t[t.est!=1]
 out=[]
 for _,s in z.groupby(cat,sort=False,observed=True):
  a=s[s.est==2];b=s[s.est==0]
  if min(len(a),len(b))<(3 if mode=='r6' else 1): continue
  if mode=='r6':
   assert atac
   aa=np.log10(a[x].to_numpy());bb=np.log10(b[x].to_numpy())
   used=set()
   for i in range(len(a)):
    dist=np.sqrt(((bb[:,0]-aa[i,0])/.15)**2+((bb[:,1]-aa[i,1])/.25)**2)
    for j in np.argsort(dist):
     if dist[j]>1.5:break
     if j not in used:out.append((a.index[i],b.index[j],dist[j]));used.add(j);break
  else:
   dis=cdist(np.log10(a[x])/scale,np.log10(b[x])/scale)
   i,j=linear_sum_assignment(np.where(dis<=1.5,dis,(1+min(dis.shape))*2.))
   ok=dis[i,j]<=1.5
   out.extend(zip(a.index[i[ok]],b.index[j[ok]],dis[i[ok],j[ok]]))
 p=pd.DataFrame(out,columns=['plus','zero','dist'])
 assert p.plus.is_unique and p.zero.is_unique
 for v in cat:
  assert np.array_equal(t.loc[p.plus,v],t.loc[p.zero,v])
 p['id']=t.loc[p.plus,'id'].to_numpy()
 p=p[p.groupby('id').dist.transform('size')>=3].copy()
 return p
def verify(d):
 r=srctab('vcell','chromatin_poise_and_dormancy_signature.csv')
 for label,grupo in [('IntHigh_ADNC','I+A'),('High_ADNC_Only','alta')]:
  u=d[(d.muestra==grupo)&(d.modelo=='r6')].copy()
  for a in r.query('stratum==@label').itertuples():
   if a.gene not in GEN+GEN2 or a.modality not in ['RNA_log1p_CP10k','ATAC_gene_body_per20k','ATAC_open_fraction']:continue
   key={'RNA_log1p_CP10k':'ARN','ATAC_gene_body_per20k':'zona','ATAC_open_fraction':'zona_si'}[a.modality]
   v=u[(u.gen==a.gene)&(u.tipo==key)]
   assert len(v)==1
   assert abs(v.cero.iat[0]-a.mean_dormant_or_hitau)<5.001e-6 and abs(v.doble.iat[0]-a.mean_awake_or_lowtau)<5.001e-6
def features(t,atac=True):
 data={}
 for g in GEN+GEN2:
  data[g,'ARN']=np.log1p(1e4*t[g]/t.n)
  data[g,'detectado']=(t[g]>0).astype(float)
  if atac:
   for c in ['zona','prom','flancos']:
    if c=='flancos' and g+'_prom' in t:
     v=t[g+'_zona']-t[g+'_prom']
     assert v.min()>=-1.e-12
    elif g+'_'+c in t:v=t[g+'_'+c]
    else:continue
    data[g,c]=v
    data[g,c+'_si']=(v>1.e-12).astype(float)
 for c in ['g','mt','db','rin','n']+(['frag','n_leidos'] if atac else []):data[c,'control']=t[c]
 return pd.DataFrame(data,index=t.index)
def analyze(t,f,p,lab,mode,seed=246799):
 a=t.loc[p.plus].reset_index(drop=True);b=t.loc[p.zero].reset_index(drop=True)
 assert np.array_equal(a.id,b.id) and (a.est==2).all() and (b.est==0).all()
 base=dict(muestra=lab,modelo=mode,n=p.id.nunique(),pares=len(p))
 info=dict(**base,otra_region=sum(a.region!=b.region),otro_subtipo=sum(a.subtipo!=b.subtipo),otra_region_o_tipo=sum((a.region!=b.region)|(a.subtipo!=b.subtipo)),otra_biblioteca=sum(a.lib!=b.lib),media_dist=p.dist.mean(),mediana_dist=p.dist.median(),regiones=a.region.nunique())
 n=base['n']
 assert n>=2
 dr=np.random.default_rng(seed).multinomial(n,[1/n]*n,19999)/n
 def take(px):
  return f.loc[px].groupby(p.id.to_numpy()).mean().to_numpy(float)
 x=take(p.plus);y=take(p.zero)
 xa=x.mean(0);ya=y.mean(0);dv=ya-xa
 X=dr@x;Y=dr@y
 def ratio(a,b):return np.divide(a,b,out=np.full_like(a,np.nan),where=b>0)
 with warnings.catch_warnings():
  warnings.simplefilter('ignore',RuntimeWarning)
  ratios=ratio(Y,X)
  lo,q5,q95,hi=np.nanquantile(ratios,[.025,.05,.95,.975],axis=0)
  shaky=(~np.isfinite(ratios)).mean(0)>.01
  for a0 in (lo,q5,q95,hi): a0[shaky]=np.nan
  dlo,dhi=np.nanquantile(Y-X,[.025,.975],axis=0)
  r=ratio(ya,xa)
 rows=[]
 for j,(g,k) in enumerate(f.columns):
  dif=y[:,j]-x[:,j]
  p0=stats.wilcoxon(dif).pvalue if np.any(dif!=0) else 1.
  rows.append(dict(**base,gen=g,tipo=k,cero=ya[j],doble=xa[j],dif=dv[j],li=dlo[j],ls=dhi[j],razon=r[j],rlo=lo[j],rhi=hi[j],p5=q5[j],p95=q95[j],compatible80_125=int(q5[j]>.8 and q95[j]<1.25),p=p0,menor=sum(dif<0),igual=sum(dif==0),positivos_cero=int(f.loc[p.zero,f.columns[j]].gt(0).sum()),positivos_doble=int(f.loc[p.plus,f.columns[j]].gt(0).sum())))
 return info,rows
def bygroup(t,atac=True):
 infos=[];allrows=[]
 if atac:t=t[t.n.between(4000,35000)&(t.frag>=5000)].copy()
 else:t=t[t.n.between(4000,35000)].copy()
 f=features(t,atac)
 for lab,sel in STAGE.items():
  b=t[t.ad.isin(sel)]
  for mode in (['r6','region','exacto','calidad'] if atac else ['exacto','calidad']):
   m=match(b,mode,atac)
   if m.id.nunique()<2: continue
   ic,r=analyze(t,f,m,lab,mode)
   print(lab,mode,ic['n'],ic['pares'],ic['otra_region'],ic['otro_subtipo'],flush=True)
   infos.append(ic);allrows+=r
 df=pd.DataFrame(allrows)
 df['familia']=np.select([(df.tipo=='ARN')&df.gen.isin(GEN[2:]),(df.tipo.isin(['zona','prom']))&df.gen.isin(['SST','VGF'])],['ARN8','ATAC4'],default='resto')
 df['p_holm']=df.groupby(['muestra','modelo','familia']).p.transform(holm)
 return df,pd.DataFrame(infos)
def main():
 t=multi()
 d,u=bygroup(t)
 verify(d)
 save(d,'r6_multi');save(u,'r6_cruces')
 a=rna();z=a[a.region=='ITG'];v,w=bygroup(z,False)
 save(v,'r6_itg');save(w,'r6_itg_cruces')
 for b in [d,v]:
  x=b[(b.muestra=='I+A')&(b.modelo=='exacto')&b.familia.ne('resto')]
  print(report(x,'muestra modelo n pares gen tipo cero doble razon rlo rhi p p_holm'))
if __name__=='__main__':main()
