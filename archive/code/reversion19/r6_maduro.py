from r6_maduro_lee import *
from sea_matriz import massfit
from functools import lru_cache
TARGETS='SST VGF SCG2 SCG3 CHGA CHGB GAD1 GAD2 SLC32A1 NPTXR NTRK2 NRN1 NPTX2 GRIA1 GRIA2 RBFOX3'.split()
IGNORE=TARGETS+'SCG5 PCSK1 PCSK2 CPE PENK PDYN NPY TAC1 PVALB VIP GAL CORT CRH CCK'.split()
LEVELS={0:'Sst',1:'Pvalb',9:'L23-IT'}
ADJUST=['age','sex','dep','pre','vis','v2','v3']
@lru_cache(None)
def total():
 return (pd.read_parquet(CUBE/'agrupacion.parquet'),pd.read_parquet(CUBE/'genes.parquet').gen.to_numpy(),sparse.load_npz(CUBE/'spliced.npz'),sparse.load_npz(CUBE/'unspliced.npz'))
@lru_cache(None)
def donor():
 return baseframe()
def raw(typ,cla='modelo',zone='todas',tech=None,sort=None):
 q,genes,s,u=total()
 z=q[q.tipo.eq(typ)&q.clasif.eq(cla)].copy()
 if zone!='todas':z=z[z.region==zone]
 if tech:z=z[z.tc==tech]
 if sort!=None:z=z[z.neu==sort]
 z=z[z.groupby('unidad').nuc.transform('sum')>=10]
 z['v2']=z.tc.eq('10X-Chr-V2').astype(float)
 z['v3']=z.tc.eq('10X-Chr-V3').astype(float)
 z['pre']=z.region.eq('BA7').astype(float);z['vis']=z.region.eq('BA17').astype(float)
 g=z.groupby('unidad');ids=g.size().index
 H=csr_matrix((np.ones(len(z),np.int32),(ids.get_indexer(z.unidad),z.index)),shape=(len(ids),len(q)))
 x=pd.DataFrame((H@s).toarray(),columns=genes,index=ids)
 y=pd.DataFrame((H@u).toarray(),columns=genes,index=ids)
 d=g.agg(nuc=('nuc','sum'),x=('x','first'),lib=('lib','sum'),S=('s','sum'),U=('u','sum'))
 assert np.array_equal(d.S,x.sum(axis=1)) and np.array_equal(d.U,y.sum(axis=1)) and np.array_equal(d.lib,d.S+d.U)
 for name in ['age','sex','pre','vis','v2','v3','rin','pmi','neu','mt']:
  d[name]=(z[name]*z.nuc).groupby(z.unidad).sum(min_count=1)/z.nuc.where(z[name].notna()).groupby(z.unidad).sum()
 d['age']=d.age.fillna(d.age.median());d['ls']=np.log2(d.S/d.lib);d['ln']=np.log2(d.nuc)
 t=donor();mask=t.qc&t.unidad.isin(ids)
 mask&=t.cl.eq(typ) if cla=='modelo' else t.ac.eq(typ) if cla=='autor' else t.cl.eq(typ)&t.sel
 if zone!='todas':mask&=t.region.eq(zone)
 if tech:mask&=t.tc.eq(tech)
 if sort!=None:mask&=t.neu.eq(sort)
 f=t[mask].groupby('unidad')
 assert d.nuc.equals(f.size())
 d['dep']=f.n.median();d['sdep']=f.spliced_n.median();d['genes']=f.g.median();d['logdep']=np.log2(d.dep)
 assert np.array_equal(d.lib,f.n.sum())
 return d,x+y,x
def cover(d,x,y):
 m=x.sum(axis=0)
 return pd.DataFrame(dict(prop=y.sum(axis=0)/m,total=m,media=x.mean(axis=0),exp=np.log2((x+.5).div(d.lib,axis=0).mean(axis=0)*1.e6),mediana=x.median(axis=0),med_s=y.median(axis=0),frac=(x>0).mean(axis=0)))
def closest(cv,tg,n=50):
 eligible=(cv.mediana>=1)&(cv.frac>=.5)&~cv.index.isin(IGNORE)&~cv.index.str.match(r'^MT-|^RP[S,L][0-9]')
 q=cv[eligible]
 score=(q.exp-cv.at[tg,'exp'])**2+((q.prop-cv.at[tg,'prop'])/.1)**2
 return score.nsmallest(n).pow(.5)
def transform(d,x,y):
 a=np.log2(x+.5).sub(np.log2(d.lib/1e6),axis=0)
 b=np.log2(y+.5).sub(np.log2(d.S/1e6),axis=0)
 c=np.log2((x+.5)/(y+.5))
 assert np.allclose(a,(b+c).add(d.ls,axis=0),atol=1.e-10)
 return a,b,c
def runfit(d,m,x,adj):
 t=d.join(m);cc=list(dict.fromkeys([g for g in adj if d[g].std()>1.e-10]))
 z=massfit(t,list(m),x,cc,invert=True)
 if len(z):return z
 return pd.DataFrame()
def family(d,x,y,cv):
 good=(cv.mediana>=5)&(cv.frac>=.75)
 f=cv[good].copy()
 a,b,c=transform(d,x[f.index],y[f.index])
 r=[]
 for name,t in [('total',a),('procesado',b),('resto',c)]:
  v=runfit(d,t,'x',ADJUST)
  z=v.set_index('senal')[['b','se','r','p','r_rangos','p_rangos','mejora','omite_min','omite_max']]
  z['q']=bh(z.p)
  z.loc[z.index.intersection(f.index[f.med_s>=5]),'q_maduro']=bh(z.loc[z.index.intersection(f.index[f.med_s>=5]),'p'])
  r.append(z.add_prefix(name+'_'))
 m=f.join(r)
 return m.reset_index(names='gen')
def one(typ,cla,zone,te,nu,tag):
 d,x,y=raw(typ,cla,zone,te,nu)
 if len(d)<16:return None
 n=len(d);cv=cover(d,x,y)
 crit=tag=='primario'
 fam=family(d,x,y,cv) if crit else None
 if fam is not None:fam['clase']=LEVELS[typ]
 if min(cv.loc[TARGETS].total)==0:
  tar=list(cv.loc[TARGETS].query('total>0').index)
 else:tar=TARGETS.copy()
 save_ctrl={g:closest(cv,g) for g in tar}
 gg=sorted(set(tar+sum([list(x.index) for x in save_ctrl.values()],[])))
 ct=[]
 for g,v in save_ctrl.items():
  b=cv.loc[v.index]
  ct.append(dict(clase=LEVELS[typ],poblacion=tag,gen=g,n=len(b),nivel=cv.at[g,'exp'],mediana=cv.at[g,'mediana'],fraccion=cv.at[g,'prop'],exp_ref=b.exp.mean(),fraccion_ref=b.prop.mean(),fraccion_min=b.prop.min(),fraccion_max=b.prop.max(),dist_media=v.mean(),dist_max=v.max(),referentes='|'.join(v.index)))
 a,b,c=transform(d,x[gg],y[gg])
 z={}
 for name,v in [('total',a),('procesado',b),('resto',c)]:
  w=v[tar].copy()
  for g in tar:w[g+'_ref']=v[g]-v[save_ctrl[g].index].mean(axis=1)
  for g in ['SCG2','SCG3','CHGA','GAD1']:
   if set([g,'VGF'])<=set(v):w['VGF_'+g]=v.VGF-v[g]
  z[name]=w
 out=[]
 frames=[('principal',ADJUST),('minimo',['dep','age','sex']),('sin',[]),('separacion',ADJUST+['neu']),('calidad',ADJUST+['pmi','rin','neu','mt','genes']),('prof_s',[g for g in ADJUST if g!='dep']+['sdep']),('log',[g for g in ADJUST if g!='dep']+['logdep']),('cond',ADJUST+['ls'])]
 if tag!='primario':frames=frames[:4]+[frames[4]]
 for label,adj in frames:
  f=pd.concat([v.add_prefix(name+'|') for name,v in z.items()],axis=1)
  f['procesado|fraccion']=d.ls
  v=runfit(d,f,'x',adj)
  if not len(v):continue
  v[['capa','medida']]=v.senal.str.split('|',expand=True,regex=False)
  v=v.drop(columns='senal')
  v['clase']=LEVELS[typ];v['poblacion']=tag;v['ajuste']=label
  v['nuc']=d.dropna(subset=[g for g in adj if d[g].std()>1.e-10]).nuc.sum()
  v['cambio']=100*np.expm1(np.log(2)*v.b)
  if label!='cond':
   p=v.pivot(index='medida',columns='capa',values='b')
   if {'procesado','total','resto'}<=set(p):
    for g in tar:
     if g in p.index and np.isfinite(p.loc[g]).all():assert abs(p.at[g,'total']-p.at[g,'procesado']-p.at[g,'resto']-p.at['fraccion','procesado'])<2.e-8
  out.append(v)
 return (pd.concat(out,ignore_index=True) if out else None),ct,fam
def verify(d):
 a=d.query("poblacion=='primario' and ajuste=='principal' and capa=='procesado'").copy()
 flag=a.clase.eq('Sst')&a.medida.isin(['SST','VGF'])|a.clase.eq('Pvalb')&a.medida.isin(['VGF','VGF_SCG2'])
 assert flag.sum()==4
 d.loc[a[flag].index,'holm4']=holm(a.loc[flag,'p'])
 print(report(d[d.holm4.notna()],'clase medida n b li ls r p p_rangos holm4 omite_min omite_max',6))
def main():
 allx=[];c=[];gen=[]
 for typ in LEVELS:
  setups=[('primario','modelo','todas',None,None),('autores','autor','todas',None,None),('alta_conf','firme','todas',None,None)]
  setups+=[(k,'modelo',k,None,None) for k in ['BA9','BA7','BA17']]
  setups+=[(k,'modelo','todas',k,None) for k in ['10X-Chr-V2','10X-Chr-V3','DropSeq']]
  setups+=[('separado'+str(k),'modelo','todas',None,k) for k in [0,1]]
  for tag,cla,zone,te,nu in setups:
   o=one(typ,cla,zone,te,nu,tag)
   if o is None:continue
   v,w,f=o
   if v is not None:allx.append(v)
   if f is not None:gen.append(f)
   c.extend(w)
   print(typ,tag,len(c),len(v) if v is not None else '-',flush=True)
 a=pd.concat(allx,ignore_index=True);g=pd.concat(gen,ignore_index=True)
 verify(a);save(a,'r6_maduro');save(c,'r6_maduro_ref');save(g,'r6_maduro_genes')
 print(report(a.query("poblacion=='primario' and ajuste=='principal' and medida in ['SST','VGF','VGF_ref','SST_ref','VGF_SCG2','fraccion'] and clase in ['Sst','Pvalb']"),'clase medida capa n r b li ls p p_rangos',5),flush=True)
if __name__=='__main__':main()
