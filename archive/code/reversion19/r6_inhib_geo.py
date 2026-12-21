from r6_geo import *
from r6_dentro import fit
def inputs(n):
 t=link(n)
 if n==A46:
  u=old(n)
  t['rin']=u.rin;t['pmi']=u.pmi
  lab=u.label.astype(str)
  t['ac']=np.select([t.autor,lab.str.contains('PVALB',regex=False),lab.str.startswith('Ex1:')],[0,1,9],default=-1)
  t['wide']=lab.str.match(r'^Ex[1-4]:')
  t['exc']=lab.str.startswith('Ex')
  for tag in ['spliced','unspliced']:
   v=pd.read_parquet(file(n,tag))
   assert np.array_equal(v.SST,t[tag+'_SST'])
   for g in ['VGF','SCG2','SCG3','NPTXR']:t[tag+'_'+g]=v[g]
 return t
def frame(t,n,typ,mode):
 k=mode.lower()
 orig=t
 if n=='GSE147528': t=t[t.region==('SFG' if mode=='SFG' else 'EC')]
 if n==A46 and mode.endswith('BA9'): t=t[t.region=='BA9']
 mask=t.qc&t.cl.eq(typ)
 if mode=='segura':mask&=t.sel
 if mode=='1500':mask&=t.n.between(1500,15000)
 if n==A46 and k.startswith('autor'):
  mask=t.qc&t.ac.eq(typ)
  if typ==9 and k.endswith('4'):mask=t.qc&t.wide
  if typ==9 and k.endswith('e'):mask=t.qc&t.exc
  if k.endswith('ambas'):mask&=t.cl.eq(typ)
 z=t[mask].copy()
 z=z[z.groupby('i',observed=True).dx.transform('size')>=(10 if n==A46 else 5)]
 g=z.groupby('i',observed=True)
 d=g.agg(nuc=('n','size'),x=('dx','first'),dep=('n','median'),lib=('n','sum'),g=('g','median'),mt=('mt','median'))
 ctrl=['dep']
 if n==A46:
  add=['age','sex','v2','v3','pre','vis','rin','pmi']
  d=d.join(g[add].mean());d['age']=d.age.fillna(orig.groupby('i',observed=True).age.first().median())
  ctrl+=['age','sex']
  if k in ['ajuste','amplio','rin','autorrin']:ctrl+=add[2:6]
  if k in ['rin','autorrin']:ctrl+=['rin','pmi']
 if k=='amplio':ctrl+=['g','mt']
 if k=='simple':ctrl=[]
 panel=GENES if mode in ['principal','BA9','segura','autor','amplio'] else ['SST','VGF','SCG2','SCG3','GAD1','GAD2','NPTXR','NTRK2','SYP','SYT1','NPY']
 if k in ['spliced','unspliced'] and n==A46:
  panel=['SST','VGF','SCG2','SCG3','GAD1','GAD2','NPTXR','NTRK2']
  v=g[[k+'_'+tag for tag in panel]].sum(min_count=1);v.columns=panel
  d['lib']=g[k+'_n'].sum();d['dep']=g[k+'_n'].median()
 else:v=g[panel].sum(min_count=1)
 log=np.log2((v+.5).div(d.lib+1,axis=0)*1.e6)
 log['VGF_SCG2']=log.VGF-log.SCG2;log['VGFySCG2']=.5*(log.VGF+log.SCG2)
 log['VGF_SCG3']=log.VGF-log.SCG3;log['VGF_GAD1']=log.VGF-log.GAD1
 return d,ctrl,log,v
def one(t,n,m):
 a,c,u,r=frame(t,n,0,m);b,_,v,s=frame(t,n,1,m);e,_,w,l=frame(t,n,9,m)
 names=a.index.intersection(b.index).intersection(e.index)
 if len(names)<6:return [],[]
 x=a.loc[names].copy();y=b.loc[names];z=e.loc[names]
 assert x.x.equals(y.x) and x.x.equals(z.x)
 u=u.loc[names];v=v.loc[names];w=w.loc[names]
 r=r.loc[names];s=s.loc[names];l=l.loc[names]
 cols=[g for g in u if not u[g].isna().any() and not v[g].isna().any() and not w[g].isna().any()]
 info=[]
 for tag,j in zip(['S','P','E'],[r,s,l]):
  for g in j.columns:
   info.append(dict(serie=n,modelo=m,clase=tag,gen=g,n=len(j),n_deteccion=int((j[g]>0).sum()),suma=j[g].sum(min_count=1),mediana=j[g].median() if j[g].notna().all() else np.nan))
 fo=[]
 for name in c:
  if name not in ['age','sex','pre','vis','v2','v3','rin','pmi']:
   x[name+'_p']=y[name];x[name+'_e']=z[name]
   fo.extend([name+'_p',name+'_e'])
 x.nuc+=y.nuc+z.nuc
 for key in ['pre','vis','v2','v3','rin','pmi']:
  if key in c:x[key]=(x[key]+y[key]+z[key])/3.
 d={'S':u,'P':v,'E':w,'S-E':u-w,'P-E':v-w,'I2-E':.5*(u+v)-w,'I2':.5*(u+v),'P-S':v-u}
 ans=[]
 for k,F in d.items():
  fitcols=cols
  ans+=fit(x.join(F[fitcols]),c+fo,fitcols,n,m,k,'comun')
 # Separar el efecto estimado dentro de Pvalb usando todas las personas disponibles.
 pcols=[g for g in v if g in ['VGF','SCG2','VGF_SCG2','VGFySCG2','SCG3','SST']]
 _,_,full,_=frame(t,n,1,m)
 ans+=fit(b.join(full[pcols]),c,pcols,n,m,'P_completa','individual')
 return ans,info
def main():
 rows=[];obs=[]
 for n in SERIES:
  t=inputs(n)
  for m in ['principal','segura','BA9','SFG','ajuste','1500','simple','amplio','autor','autor4','autorE','autorBA9','autorAmbas','autorRIN','RIN','spliced','unspliced']:
   r,f=one(t,n,m);rows+=r;obs+=f
  print(n,len(rows),flush=True)
 a=pd.DataFrame(rows);b=pd.DataFrame(obs)
 save(a,'r6_i_geo');save(b,'r6_i_geo_cobertura')
 v=pd.concat([combine(s).assign(clase=k) for k,s in a.groupby('clase')],ignore_index=True)
 keep=v.medida.isin(GENES)
 v.loc[keep,'q_panel']=v[keep].groupby(['modelo','clase']).p.transform(bh)
 v.loc[keep,'holm_panel']=v[keep].groupby(['modelo','clase']).p.transform(holm)
 u=a[a.modelo=='principal'];med=b.query("modelo=='principal'").groupby('gen').mediana.min()
 v['min_med']=v.medida.map(med)
 for tag,thr in [('diez',10),('cinco',5)]:
  ok=keep & (v.min_med>=thr)&(v.k==5)
  v.loc[ok,'holm_'+tag]=v[ok].groupby(['modelo','clase']).p.transform(holm)
 sel=v.modelo.eq('principal')&(v.clase.eq('P_completa')&v.medida.isin(['VGF','SCG2','VGF_SCG2'])|v.clase.eq('P-E')&v.medida.eq('VGF_SCG2'))
 v.loc[sel,'holm4']=holm(v.loc[sel,'p'])
 assert sel.sum()==4
 save(v,'r6_i_geo_meta')
 print(report(v[sel|v.clase.eq('I2-E')&v.medida.eq('VGF')],'clase medida modelo k n r_neg z p p_peor holm4 q_panel min_med',6))
 print(report(v[(v.clase=='I2-E')&(v.modelo=='principal')&keep].nsmallest(10,'p'),'medida k n r_neg z p p_peor holm_panel holm_cinco q_panel min_med',6))
 print(report(a.query("medida=='VGF' and clase=='I2-E' and (modelo=='principal' or serie=='GSE263468')"),'serie modelo n r p gl cambio',5))
if __name__=='__main__':main()
