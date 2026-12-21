from paneles_libres import *
import motores as car
import pruebas_motores as car_models
from scipy.special import stdtr
EXCL=['ATP8A1','TMEM30A','ATP8A2','C3','APOE','ATG9A','HEXB','HDLBP','PLD3','APP','MAPT','NRN1','MDK','SMOC1','SQSTM1','CDC50A','SEPTIN5']+REFC['PRE']+['RPH3A','SEPT5','DOC2B','STX1A']
def exl():
 return set(EXCL)
@lru_cache(None)
def table_paas(k):
 w=CalamineWorkbook.from_path(str(F/'43587_2025_823_MOESM3_ESM.xlsx'))
 return w.get_sheet_by_index(k).to_python()
def protein_name(x):
 # Explicitly record the one recurrent synonym; retain exact case-folded symbols otherwise.
 return pd.Series(x).astype(str).str.upper().replace({'SEPTIN5':'SEPT5','CDC50A':'TMEM30A'}).to_numpy()
@lru_cache(None)
def direct():
 t0=table_paas(1)
 g=protein_name([r[0] for r in t0[1:]])
 raw=pd.DataFrame([r[1:] for r in t0[1:]],index=g,columns=t0[0][1:],dtype=float)
 assert raw.index.is_unique and raw.columns.is_unique
 w=table_paas(2)
 gene=protein_name([r[0] for r in w[1:]])
 sel=pd.DataFrame([r[4:] for r in w[1:]],index=gene,columns=w[0][4:],dtype=float)
 assert len(sel)==821 and gene.size==len(set(gene))
 assert np.allclose(raw.loc[gene,sel.columns].replace(0,.1).values,sel.values)
 hg=raw.loc[gene]
 arrays=[]
 for tag in ['AD','Ctr']:
  names=[c for c in hg if c.endswith('_'+tag+'_PLD3')]
  others=[s[:-len('PLD3')]+'noAb' for s in names]
  assert all(s in hg for s in others) and len(others)==(6 if tag=='AD' else 8)
  a,b=[hg[s].to_numpy() for s in [names,others]]
  arrays.append((a,b))
 weights=pd.DataFrame({'gen':gene}).set_index('gen')
 for i,(tag,off,scale) in enumerate([('directo',.1,'directo'),('fondo',.1,'fondo'),('cero',.1,'cero'),('suave',1.,'directo'),('inespecifico',.1,'inespecifico')]):
  vals=[]
  for group,(a,b) in zip(['AD','control'],arrays):
   if i==0:
    for label,q in [('pld',a),('back',b)]:
     weights[label+'_'+group]=q.mean(axis=1)
     weights[label+'_n_'+group]=(q>0).sum(axis=1)
   z=np.log2(a+off)
   if scale=='fondo':z-=np.log2(b+off)
   if scale=='cero':z=np.log2(np.where(a==0,.1,a))
   if scale=='inespecifico':z=np.log2(b+off)
   vals.append(z)
  a,b=vals
  se2=a.var(axis=1,ddof=1)/6+b.var(axis=1,ddof=1)/8
  delta=a.mean(axis=1)-b.mean(axis=1)
  tstat=np.where(se2>1.e-10,delta/np.sqrt(np.maximum(se2,1.e-10)),np.sign(delta)*3.)
  w=np.clip(tstat,-3.,3.)
  weights[tag]=w
  weights[tag+'_dif']=delta
  weights[tag+'_t']=tstat
  if tag=='directo':
   h1=a.var(axis=1,ddof=1)/6;h2=b.var(axis=1,ddof=1)/8
   ok=se2>1.e-10
   df=np.full(len(h1),np.nan);df[ok]=(h1[ok]+h2[ok])**2/(h1[ok]**2/5+h2[ok]**2/7)
   u=(h1>1.e-12)&(h2>1.e-12)
   v=stats.ttest_ind(a[u],b[u],axis=1,equal_var=False)
   assert np.allclose(v.statistic,tstat[u]) and np.allclose(v.df,df[u])
   weights['p']=2*stdtr(df,-abs(tstat))
 q=weights.index.to_series().str.fullmatch('[A-Z0-9._-]+',na=False)
 weights['valida']=q&~weights.index.isin(exl())
 return weights
def mouse():
 q={}
 for key,j in [('raton',4),('lamp',6),('neun',8)]:
  t=table_paas(j)
  a=pd.DataFrame(t[1:],columns=t[0])
  r=a.iloc[:,3].astype(float)
  names=protein_name(a.iloc[:,0])
  assert np.min(r)>0
  z=pd.Series(np.log2(r.values),index=names)
  z=z.groupby(level=0).mean()
  z=z.loc[z.index.str.fullmatch('[A-Z0-9._-]+')&~z.index.isin(exl())]
  q[key]=z
 return q
@lru_cache(None)
def profile_source():
 h=direct();ok=h[h.valida]
 q={i:ok[i] for i in ['directo','fondo','cero','suave','inespecifico']}
 m=mouse()
 q.update(m)
 common=ok.index.intersection(m['raton'].index)
 q['conservado']=ok.loc[common,'directo']
 # Separate localization versus relative changes within PLD3 enrichments.
 q['sin_lamp']=ok.loc[~ok.index.isin(m['lamp'].index),'directo']
 q['con_lamp']=ok.loc[ok.index.isin(m['lamp'].index),'directo']
 q['endosoma']=ok.loc[ok.index.isin(m['raton'].index.intersection(m['lamp'].index)),'directo']
 assert not any(set(w.index)&exl() for w in q.values())
 return q
def reduce_proteins(x,meta,acc):
 # x in log2 with unique technical columns, meta with gene names in the same order.
 assert len(meta)==len(acc)==x.shape[1]
 a=pd.DataFrame({'gen':protein_name(meta),'acc':np.asarray(acc),'j':np.arange(x.shape[1]),'coverage':x.notna().sum().to_numpy()})
 b=a[a.coverage.eq(len(x))&a.gen.str.fullmatch('[A-Z0-9._-]+')&~a.gen.isin(['','NAN','<NA>'])].copy()
 b['canonical']=b.acc.str.fullmatch(r'[OPQ][0-9][A-Z0-9]{3}[0-9]',na=False).astype(int)
 b=b.loc[b.canonical.eq(b.groupby('gen').canonical.transform('max'))]
 yy=x.iloc[:,b.j].T
 yy.index=b.gen.to_numpy()
 y=yy.groupby(level=0,sort=False).mean().T
 assert y.columns.is_unique and np.isfinite(y.values).all()
 return y,b
def add_scores(part,vals,src):
 q=profile_source()
 out={};cv=[];weights=[]
 for key,y in q.items():
  g=y.index.intersection(vals.columns)
  g=g[vals[g].std().to_numpy()>1.e-10]
  if len(g)<15:continue
  omega=y.loc[g]-y.loc[g].mean()
  assert not set(g)&exl() and abs(omega.sum())<1.e-9
  if not (omega>0.).any():continue
  omega/=omega[omega>0].sum()
  assert abs(omega[omega<0].sum()+1.)<1.e-8
  raw=vals[g].to_numpy()
  out[key]=raw@omega.values
  out[key+'_z']=st(raw)@omega.values
  cv.append(dict(serie=src,senal=key,n=len(vals),detectados=len(g),objetivo=len(y),efectivo=4/(omega@omega),max_peso=omega.abs().max(),positivos=(omega>0).sum()))
  if key in ['directo','fondo','raton']:weights.extend(dict(serie=src,senal=key,gen=k,peso=v) for k,v in omega.items())
 df=pd.DataFrame(out,index=vals.index)
 assert part.index.equals(df.index)
 return pd.concat([part.drop(columns=part.columns.intersection(df.columns)),df],axis=1),cv,weights
def carlyle(num):
 d,_,bb,_,meta,raw=car.chicago(num)
 v=pd.DataFrame(raw)
 a,l=select_fields(v,meta.GeneName,meta.UniprotAccession)
 z,c=composite(a)
 assert z.index.equals(d.index) and 'R_NRN1' in z
 d=pd.concat([d.drop(columns=d.columns.intersection(z.columns)),z],axis=1)
 d['R_PRE']=d.NRN1-d.PRE
 x,j=reduce_proteins(v,meta.GeneName,meta.UniprotAccession)
 return d,bb,x,l,c
def run():
 p=direct()
 print(p.valida.value_counts().to_dict(),flush=True)
 save(p.reset_index(),'paas_humano')
 save(pd.concat(mouse(),axis=1).reset_index().rename(columns={'index':'gen'}),'paas_raton')
 for num in [3,5]:
  d,b,x,j,co=carlyle(num)
  print(num,len(d),x.shape,[s for s in ['flip','liberacion','NPTX2','TMEM30A','ATP8A1'] if s in d])
  z,cv,c=add_scores(d,x,'S'+str(num))
  print([(a['senal'],a['detectados']) for a in cv])
if __name__=='__main__':run()
