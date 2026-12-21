from r6_base import *
from scipy.special import gammaln
from scipy.stats import rankdata
TARGETS='SST VGF SLC32A1 GAD1 GAD2 NPAS4 EGR1 FOS ARC NTRK2 GRIA4 SCG2 CORT JUN LHX6 SOX6 RBFOX3'.split()
MAIN={'HIP':'10xMulti','LEC':'10xMulti','AnG':'10xMulti','FI':'10xMulti','MTG':'10Xv3.1','MEC':'10Xv3.1','DFC':'10Xv3.1','ITG':'10xV3.1_HT','STG':'10xV3.1_HT','V1C':'10xV3.1_HT'}
def detect(n,x,d=4000):
 n=np.asarray(n,float);x=np.asarray(x,float);assert min(n)>=d and min(x)>=0 and min(n-x)>=0
 if d==0:return (x>0).astype(float)
 b=np.maximum(n-x-d,0)
 log_c=gammaln(n-x+1)-gammaln(n+1)+gammaln(n-d+1)-gammaln(b+1)
 return np.where(x==0,0,np.where(n-x<d,1.,np.clip(-np.expm1(log_c),0.,1.)))
def prepare():
 z=rna();z=z[z.n>=4000].copy()
 q=pd.read_parquet(OLD/'diez_resumen.parquet').set_index('grp')
 assert (z.groupby('grp').size()==q.loc[z.groupby('grp').size().index].n4).all()
 z['logd']=np.log2(z.n);z['efic']=np.log2(z.g/z.n)
 z['bin']=np.floor(2*z.logd).astype(int)
 return z,q
def joint(z,d,a='SST',b='VGF'):
 n=z.n
 pa=detect(n,z[a],d);pb=detect(n,z[b],d)
 u=detect(n,z[a]+z[b],d)
 both=np.clip(pa+pb-u,0.,1.)
 assert np.allclose(both,pa+pb-u) and min(np.minimum(pa,pb)-both)>-1.e-7
 f=z[['grp','subtipo','bin']].assign(pa=pa,pb=pb,both=both,zero=1-u)
 for mode,cc in [('ind',['grp']),('cond',['grp','subtipo','bin']),('tipo',['grp','subtipo'])]:
  g=f.groupby(cc,observed=True); v=g[['pa','pb']].transform('mean')
  f['E_'+mode]=(1-v.pa)*(1-v.pb)
  f['X_'+mode]=f.zero-f['E_'+mode]
  f['ot_'+mode]=v.pa*v.pb
 r=f.groupby('grp').mean(numeric_only=True)
 assert np.allclose(r.zero,r.E_cond+r.X_cond) and np.allclose(r.both,r.ot_cond+r.X_cond)
 return r.drop(columns='bin')
def summarize(z,q):
 w=z.groupby('grp')
 g=w.agg(age=('age','first'),sex=('sex','first'),ad=('ad','first'),br=('br','first'),ld=('logd','median'),eff=('efic','median'),mt=('mt','median'),db=('db','median'),nuc=('est','size'),t=('n','sum'))
 h=g.join(q[['region','method','id','tau','ab','fraccion','main','rin','n4','ok']])
 h['lt']=np.log2(.01+h.tau);h['la']=np.log2(.01+h.ab)
 h['alta']=(h.ad==3).astype(float);h.loc[h.ad==2,'alta']=np.nan
 h['fSst']=np.exp(h.fraccion);h['logSst']=h.fraccion/np.log(2)
 assert np.array_equal(h.nuc,h.n4)
 # Estandarización indirecta. El patrón de subtipo y región se mantiene fijo para todos los donantes.
 for d in [0,4000]:
  j=joint(z,d)
  join=j.add_prefix('ep' if d==0 else 'eq')
  h=h.join(join)
 m={}
 for v in TARGETS:
  cnt=detect(z.n,z[v])
  mean=pd.Series(cnt,index=z.index)
  m['D_'+v]=mean.groupby(z.grp).mean()
  m['logD_'+v]=np.log2((m['D_'+v]*h.nuc+.5)/(h.nuc+1))
  m['R6_'+v]=np.log1p(1e4*z[v]/z.n).groupby(z.grp).mean()
  m['B_'+v]=np.log2(1e6*(w[v].sum()+.5)/(h.t+1))
  mid=mean.groupby([z.region,z.method,z.subtipo]).transform('mean')
  m['S_'+v]=(mean-mid).groupby(z.grp).mean()
  m['T_'+v]=mid.groupby(z.grp).mean()
  assert np.allclose(m['S_'+v]+m['T_'+v],m['D_'+v])
 h=h.join(pd.DataFrame(m))
 assert np.allclose(h.D_SST,h.eqpa) and np.allclose(h.D_VGF,h.eqpb)
 return h
def bootstrap(x,r):
 # Correlación de rangos y comparación por persona. Se vuelven a formar los rangos en cada remuestra.
 y=stats.rankdata(x[r],axis=1)
 return np.sum(st0(y[:,:,0])*st0(y[:,:,1]),axis=1)
def st0(y):
 t=y-y.mean(1,keepdims=True)
 u=np.linalg.norm(t,axis=1,keepdims=True)
 return np.divide(t,u,where=(u>0),out=np.full_like(t,np.nan))
def compare(h):
 rng=np.random.default_rng(763453)
 ref=srctab('circuit','ten_region_dormancy_gradient.parquet')
 ref=ref[ref.record_type=='DONOR_REGION'].set_index(['region','id'])
 assert ref.index.is_unique
 x=h[h.main].reset_index().set_index(['region','id'])
 b=x.loc['ITG']; a=ref.loc['ITG']
 assert b.index.is_unique and a.index.is_unique
 assert np.allclose(b.loc[a.index,'R6_SST'],a.logcpm_SST) and np.allclose(a.tau_region,b.loc[a.index,'tau']) and np.allclose(a.sst_structural_frac,b.loc[a.index,'fSst'])
 out=[]
 for code,table,cols in [('R6',ref,['tau_region','logcpm_SST']),('principal',x,['tau','R6_SST']),('profundidad',x,['tau','D_SST']),('subtipo',x,['tau','S_SST']),('agregado',x,['tau','B_SST'])]:
  w=table.loc['ITG',cols]
  for k in MAIN:
   if k=='ITG':continue
   j=table.loc[k,cols]
   m=w.add_suffix('_1').join(j.add_suffix('_2'),how='inner').dropna().to_numpy(float)
   n=len(m)
   if n<12:continue
   r=rng.integers(0,n,(9999,n));u=bootstrap(m[:,:2],r);v=bootstrap(m[:,2:],r)
   uu=stats.spearmanr(m[:,0],m[:,1]);vv=stats.spearmanr(m[:,2],m[:,3])
   lo,hi=np.nanquantile(u-v,[.025,.975])
   out.append([code,k,n,uu.statistic,uu.pvalue,vv.statistic,vv.pvalue,uu.statistic-vv.statistic,lo,hi,np.nanmean(u<v)])
 return pd.DataFrame(out,columns='modelo frente n r_itg p_itg r_otra p_otra diferencia li ls proporcion_menor'.split())
ADJ=['age','sex','rin','ld','eff','mt','db']
def features(h):
 return ['fSst','logSst']+[j for j in h if j.startswith(('R6_','D_','S_','B_','T_','logD_','ep','eq'))]
def models(h):
 f=features(h)
 rows=[]
 def fit(k,d,u,labels):
  d=d.copy()
  for title,x,cc in labels:
   cc=[i for i in cc if d[i].std()>1e-10]
   for y in u:
    m=d[[x,y]+cc].dropna()
    if len(m)<12 or m[y].std()<1e-10:continue
    a=regress(d,x,y,cc,influence=False)
    rr,pp=stats.spearmanr(m[x],m[y])
    rows.append(dict(region=k,modelo=title,factor=x,variables='+'.join(cc),medida=y,rho=rr,p_rho=pp,**a))
 p=h[h.main].copy()
 for reg in ['ITG','STG','V1C','MTG','DFC','MEC','AnG','HIP','FI']:
  s=p[p.region==reg].copy()
  target=f if reg in ['ITG','STG'] else ['R6_SST','B_SST','D_SST','S_SST','D_VGF','D_SLC32A1','eqzero','eqX_cond','epzero','epX_cond']
  fit(reg,s,target,[('bruto','lt',[]),('ajustado','lt',ADJ),('alta-baja','alta',[]),('alta-baja_adj','alta',ADJ)])
 a=p.query("region=='ITG'").set_index('id');b=p.query("region=='STG'").set_index('id').loc[a.index]
 assert a.index.is_unique and b.index.is_unique and np.array_equal(a.ad,b.ad)
 d=a[f+['lt','la','ld','eff','mt','db','rin']]-b[f+['lt','la','ld','eff','mt','db','rin']]
 d['alta']=a.alta;d['t_media']=(a['lt']+b['lt'])/2;d['t_itg']=a['lt']
 cc=['ld','eff','mt','db','rin']
 fit('ITG-STG',d,f,[('dif_local','lt',[]),('dif_ajustada','lt',cc),('dif_cond','lt',cc+['la','t_media']),('regional','alta',[]),('regional_adj','alta',cc),('trato_itg','t_itg',cc)])
 o=pd.DataFrame(rows)
 for c,prefix in [('familia_sst',['D_'+i for i in TARGETS]),('familia_sub',['S_'+i for i in TARGETS]),('familia_joint',['eqzero','eqX_cond','epzero','epX_cond'])]:
  m=o.medida.isin(prefix)
  o.loc[m,c]=o[m].groupby(['region','modelo']).p.transform(holm)
 return o
def levels(h):
 f=features(h)
 out=[]
 for k,g in h[h.main].groupby('region'):
  for l,t in [('baja',g[g.ad<=1]),('intermedia',g[g.ad==2]),('alta',g[g.ad==3]),('toda',g)]:
   if not len(t):continue
   for name in f+['nuc','age','rin','ld','mt','db']:
    x=t[name]
    out.append(dict(region=k,grupo=l,n=len(t),nuc=t.nuc.sum(),medida=name,media=x.mean(),mediana=x.median(),se=x.sem(),de=x.std()))
 return pd.DataFrame(out)
def main():
 h=summarize(*prepare())
 u=levels(h);save(u,'r6_niveles')
 v=compare(h);save(v,'r6_regiones')
 print(report(v[v.frente=='STG']),flush=True)
 a=models(h);save(a,'r6_local')
 b=a[(a.region=='ITG')&a.modelo.isin(['alta-baja','ajustado'])&a.medida.isin(['D_SST','R6_SST','S_SST','D_VGF','B_SST','fSst','D_SLC32A1','D_NTRK2','epzero','eqzero','eqX_cond'])]
 print(report(b,'region modelo n medida b li ls p rho p_rho familia_sst familia_sub familia_joint'),flush=True)
if __name__=='__main__':main()
