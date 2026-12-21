from r6_puente_lee import *
from scipy.stats import wilcoxon,binomtest
TRIPLE=[('RSRP1','LONP1'),('FBXW7','DDIT3'),('CAP2','DDIT3')]
CORE=SEEDS+['NRXN3','GAD2','GAD1','SLC32A1','NPTXR','SCG3','SST','VGF','FOS','EGR1']
def get():
 v=multi()
 raw=getrna().set_index('key')
 c=raw.columns.intersection(v)
 assert np.array_equal(v[c].values,raw.loc[v.key,c].values)
 return v.join(raw[raw.columns.difference(v.columns)],on='key',validate='1:1')
def tests(delta):
 return dict(p=wilcoxon(delta).pvalue if np.any(delta!=0)else 1.,p_signo=binomtest(int((delta>0).sum()),int((delta!=0).sum())).pvalue if np.any(delta!=0)else 1.,aumentos=int((delta>0).sum()),descensos=int((delta<0).sum()))
def work(t,p,mode):
 q=['SST','VGF']
 target=[]
 for g in q:
  for tag in ['zona','prom']:
   key=g+'_'+tag
   a=(t.loc[p.zero,key].to_numpy()>1e-12)
   b=(t.loc[p.plus,key].to_numpy()>1e-12)
   ab=pd.DataFrame(dict(sin=a,con=b)).groupby(p.id.to_numpy()).mean()
   dif=ab.sin-ab.con
   target.append(dict(modelo=mode,gen=g,zona=tag,personas=len(ab),pares=len(p),con_pico_sin=a.sum(),con_pico_con=b.sum(),por_persona_sin=ab.sin.mean(),por_persona_con=ab.con.mean(),dif=dif.mean(),ambos=(a&b).sum(),sin_unicamente=(a&~b).sum(),con_unicamente=(b&~a).sum(),ninguno=(~a&~b).sum(),**tests(dif)))
 ret=[]
 for meas in ('deteccion','log_normalizado','suma'):
  def val(ix):
   y=t.loc[ix,CORE]
   if meas=='deteccion':return (y>0).groupby(p.id.to_numpy()).mean()
   if meas=='log_normalizado':return np.log1p(y.div(t.loc[ix,'n'],axis=0)*1.e4).groupby(p.id.to_numpy()).mean()
   tot=t.loc[ix,'n'].groupby(p.id.to_numpy()).sum()
   return np.log2((y.groupby(p.id.to_numpy()).sum()+.5).div(tot+1,axis=0)*1.e6)
  x=val(p.zero);y=val(p.plus)
  assert x.index.equals(y.index)
  if meas=='suma':
   for a,b in TRIPLE:x[a+'/'+b]=x[a]-x[b];y[a+'/'+b]=y[a]-y[b]
  for g in x.columns:
   d=x[g]-y[g]
   extra={}
   if g in CORE:
    a=t.loc[p.zero,g].to_numpy();b=t.loc[p.plus,g].to_numpy()
    extra=dict(positivos_sin=int((a>0).sum()),positivos_con=int((b>0).sum()),lecturas_sin=int(a.sum()),lecturas_con=int(b.sum()),cero_sin=int((a==0).sum()),cero_con=int((b==0).sum()))
   ret.append(dict(modelo=mode,medida=meas,gen=g,personas=len(x),pares=len(p),sin=x[g].mean(),con=y[g].mean(),dif=d.mean(),delta_pct=100*np.expm1(d.mean()*np.log(2))if meas=='suma'else np.nan,**tests(d),**extra))
 return target,ret
def run():
 v=get()
 t=v[v.n.between(4000,35000)&v.frag.ge(5000)&v.ad.isin([2,3])]
 ref=tab('r6_multi');ac=[];ex=[]
 for m in ['exacto','calidad']:
  p=match(t,m)
  assert len(p)==dict(exacto=238,calidad=209)[m]
  z,b=work(t,p,m);ac+=z;ex+=b
  for r in z:
   h=ref[(ref.gen==r['gen'])&(ref.modelo==m)&(ref.muestra=='I+A')&(ref.tipo==r['zona']+'_si')].iloc[0]
   assert np.allclose([h.cero,h.doble,h.positivos_cero,h.positivos_doble],[r['por_persona_sin'],r['por_persona_con'],r['con_pico_sin'],r['con_pico_con']])
 f=pd.DataFrame(ac);e=pd.DataFrame(ex)
 f['holm8']=holm(f.p)
 sel=~e.gen.isin(['SST','VGF'])
 e.loc[sel,'holm']=holm(e.loc[sel,'p'])
 save(f,'r6_puente_acceso');save(e,'r6_puente_mismos')
 print(report(f,'modelo gen zona con_pico_sin con_pico_con por_persona_sin por_persona_con p holm8',4))
 print(report(e[(e.modelo=='exacto')&(e.medida=='deteccion')],'gen positivos_sin positivos_con sin con p holm',4))
if __name__=='__main__':run()
