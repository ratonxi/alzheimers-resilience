from r6_syt_lee import dest,CONTROL
from r6_maduro import *
TAR='SYTL2 NPPC'.split()
LGEN=TAR+'SYTL1 SYTL3 SYTL4 SYTL5 SYT2 STOML2 STXBP6 RAB27A RAB27B RAB3A SHC3 FAM171B ADCY2 LGI2 TANC1 LRP8 NRXN3 SLC25A29 VGF SST NPTXR CHGA SCG2 SCG3 GFAP AQP4 ALDH1L1 SYP SYT1 GAD1 GAD2 NPPA NPPB NPR1 NPR2 NPR3 FURIN MME'.split()
def extra_closest(t):
 out={};ref=[]
 for k,nm,gs in [(1,'Pvalb',['NPPC','VGF','LGI2','ADCY2']),(9,'L23-IT',['SYTL2','SLC25A29','NRXN3']),(0,'Sst',['SST','SHC3'])]:
  d,x,y=raw(k);u=cover(d,x,y)
  w=u[~u.index.isin(LGEN+CONTROL)]
  for g in gs:
   a=closest(pd.concat([w,u.loc[[g]]]),g,51).drop(index=[g],errors='ignore').head(50)
   assert len(a)==50
   ref.append(dict(clase=nm,gen=g,n=len(a),nivel=u.at[g,'exp'],frac=u.at[g,'prop'],nivel_ref=u.loc[a.index,'exp'].mean(),frac_ref=u.loc[a.index,'prop'].mean(),genes='|'.join(a.index)))
   sa,sb,sc=transform(d,x,y);cc={'total':sa,'procesado':sb,'resto':sc}
   for what,meas in cc.items():
    out[nm,g,what]=meas[g]-meas[a.index].mean(axis=1)
 save(ref,'r6_syt_ref')
 return out
@lru_cache(None)
def prep():
 t=donor().copy();u=old(A46)
 t['et']=u.label.astype(str).str.split(':',n=1).str[0]
 t['autor_major']=u.major.astype(str)
 t['autor_label']=u.label.astype(str)
 g=LGEN
 import pyarrow.parquet as pq
 g=[j for j in g if j in pq.ParquetFile(dest('counts')).schema.names]
 x,s,f=[pd.read_parquet(dest(ty),columns=g)for ty in ['counts','spliced','unspliced']]
 assert np.array_equal(x,s+f)and t.index.equals(x.index)
 for gg in ['SST','VGF','SCG2']:
  assert np.array_equal(x[gg],t[gg]) and np.array_equal(s[gg],t['spliced_'+gg])
 return t,x,s,f,g
def select(t):
 m=t.qc
 yield 'L23-IT',m&t.cl.eq(9)
 yield 'Pvalb',m&t.cl.eq(1)
 yield 'Sst',m&t.cl.eq(0)
 yield 'Ex1_4',m&t.wide
 yield 'L23_segura',m&t.cl.eq(9)&t.sel
 yield 'Pvalb_segura',m&t.cl.eq(1)&t.sel
 yield 'Pvalb_autor',m&t.ac.eq(1)
 yield 'L23_Ex1',m&t.cl.eq(9)&t.et.eq('Ex1')
 yield 'L23_Ex1_4',m&t.cl.eq(9)&t.wide
 yield 'L23_fuera',m&t.cl.eq(9)&~t.wide
 yield 'Pvalb_In1_3',m&t.cl.eq(1)&t.et.isin(['In1','In2','In3'])
 yield 'Ex1_resto',m&t.et.eq('Ex1')&~t.cl.eq(9)
 for j in sorted(t.loc[m,'autor_major'].unique()):
  yield j,m&t.autor_major.eq(j)
 for j in sorted(t.loc[m,'et'].unique()):
  yield j,m&t.et.eq(j)
 for lab in ['BA9','BA7','BA17']:
  for k,nm in [(1,'Pvalb'),(9,'L23-IT')]:
   yield nm+'_'+lab,m&t.cl.eq(k)&t.region.eq(lab)
def summarise(q,x,s,y,gs,lab,ref):
 g=q.groupby('unidad',observed=True)
 d=g.agg(nuc=('n','size'),x=('dx','first'),lib=('n','sum'),dep=('n','median'),genes=('g','median'),S=('spliced_n','sum'),U=('unspliced_n','sum'),sdep=('spliced_n','median'),udep=('unspliced_n','median'),mt=('mt','median'))
 d=d.join(g[['age','sex','pre','vis','v2','v3','pmi','rin','neu']].mean())
 d=d[d.nuc>=10].copy()
 if len(d)<16 or d.x.nunique()<2:return [],[],[]
 d['age']=d.age.fillna(d.age.median());d['ln']=np.log2(d.nuc)
 keep=q.unidad.isin(d.index);q=q[keep]
 big=lab in ['L23-IT','Pvalb','Sst','Ex1','In1','In2','In3','Astrocytes','Pvalb_autor','Ex1_4','L23_segura','Pvalb_segura']
 u=gs if big else ['SYTL2','NPPC','SLC25A29','VGF','GFAP','GAD1','SHC3','ADCY2','NRXN3','LGI2']
 xf=x.loc[q.index,u];pf=s.loc[q.index,u];uf=y.loc[q.index,u]
 a=xf.groupby(q.unidad).sum().loc[d.index]
 b=pf.groupby(q.unidad).sum().loc[d.index]
 e=uf.groupby(q.unidad).sum().loc[d.index]
 assert a.equals(b+e)
 des=[];pr=[]
 for v in u:
  j=a[v].sum()
  des.append(dict(clase=lab,gen=v,n=len(d),nuc=d.nuc.sum(),total=j,procesado=b[v].sum(),intron=e[v].sum(),frac=b[v].sum()/max(1,j),positivos=(a[v]>0).sum(),nuc_pos=(xf[v]>0).sum(),mediana=a[v].median(),M_cpM=(1.e6*a[v]/d.lib).median(),media_cpm=1.e6*j/d.lib.sum()))
 if not (a[TAR].sum()>0).any():return [],des,[]
 nz=a.sum()>0
 a=a.loc[:,nz];b=b.loc[:,nz];e=e.loc[:,nz]
 lm=lambda a,v:np.log2((a+.5).div(v+1,axis=0)*1.e6)
 V={'total':lm(a,d.lib),'procesado':lm(b,d.S),'sin_procesar':lm(e,d.U),'log_sobre_p':np.log2((a+.5)/(b+.5)),'porc':100*(xf[a.columns]>0).groupby(q.unidad).mean().loc[d.index]}
 V['total']['comp_S']=np.log2((d.S+1)/(d.lib+1))
 for name,col in [('total',xf),('procesado',pf),('sin_procesar',uf)]:
  lens={'total':q.n,'procesado':q.spliced_n,'sin_procesar':q.unspliced_n}[name]
  bind=V[name]
  if lab in ['L23-IT','Pvalb','Sst']:
   for g0 in TAR+['LGI2','SST','VGF','SHC3','NRXN3','ADCY2','SLC25A29']:
    if (lab,g0,name) in ref:bind[g0+'_ref']=ref[lab,g0,name]
  for cond,tag in [(q.autor_label,'aj_tipo'),(q.autor_label+'_'+q.region.astype(str)+'_'+q.tc.astype(str),'aj_tipo_reg_tc')]:
   totals=lens.groupby(cond).sum()
   props=col[a.columns].groupby(cond).sum().div(totals,axis=0).fillna(0.)
   exposure=lens.groupby([q.unidad,cond]).sum().unstack(fill_value=0).loc[d.index]
   ex=exposure@props
   assert np.allclose(ex.sum(axis=0),col[a.columns].sum(axis=0))
   z={'total':a,'procesado':b,'sin_procesar':e}[name]
   v=[g for g in ['NPPC','SYTL2','LGI2','SST','VGF','SLC25A29','SHC3','NRXN3','ADCY2']if g in z]
   bind[[g+'_'+tag for g in v]]=np.log2((z[v]+.5)/(ex[v]+.5))
   if name=='total' and tag=='aj_tipo' and lab in ['L23-IT','Pvalb','Sst']:
    for g0 in TAR:
     if g0 not in v:continue
     comp=exposure.mul(props[g0],axis=1)
     for cat in comp:
      pr.append(dict(clase=lab,gen=g0,etiqueta=cat,n=len(d),nuc=int(cond.eq(cat).sum()),lecturas=col.loc[cond.eq(cat),g0].sum(),cuota=comp[cat].sum()/comp.sum().sum(),expresion=1.e6*props.at[cat,g0]))
  if {'NPPC','VGF'}<=set(bind):bind['NPPC_VGF']=bind.NPPC-bind.VGF
 z=pd.concat([x.add_prefix(k+'|')for k,x in V.items()],axis=1)
 reg=[]
 for tag,ad in [('principal',ADJUST),('calidad',ADJUST+['rin','pmi','neu','genes','mt']),('sencillo',['age','sex','dep']),('intrones',ADJUST+['comp_S'])]:
  if not big and tag!='principal':continue
  if tag=='intrones':d['comp_S']=V['total'].comp_S
  r=runfit(d,z,'x',ad)
  if tag=='intrones':d=d.drop(columns='comp_S')
  if not len(r):continue
  r[['capa','gen']]=r.senal.str.split('|',expand=True,regex=False)
  r=r.drop(columns='senal')
  r=r.assign(clase=lab,modelo=tag)
  if tag=='principal':
   pivot=r.pivot(index='gen',columns='capa',values='b')
   if {'procesado','log_sobre_p','total'}<=set(pivot.columns)and 'comp_S'in pivot.index:
    for m in TAR+['SST','VGF']:
     if m in pivot.index and np.isfinite(pivot.loc[m,['total','log_sobre_p','procesado']]).all():
      assert abs(pivot.at[m,'total']-pivot.at[m,'procesado']-pivot.at[m,'log_sobre_p']-pivot.at['comp_S','total'])<1e-8
  reg.append(r)
 return reg,des,pr
def run():
 t,x,s,y,g=prep();ref=extra_closest(t)
 rows=[];obs=[];pr=[]
 for lab,mask in select(t):
  a,b,c=summarise(t[mask],x,s,y,g,lab,ref);rows+=a;obs+=b;pr+=c
  if lab in ['L23-IT','Sst','In1','Ex1','Ex17','Pvalb_BA17']:print(lab,len(a),flush=True)
 f=pd.concat(rows,ignore_index=True)
 p=f.clase.isin(['L23-IT','Ex1'])&f.modelo.eq('principal')&f.gen.eq('SYTL2')&f.capa.isin(['procesado','sin_procesar'])
 assert p.sum()==4
 f.loc[p,'holm4']=holm(f[p].p)
 f['qtotal']=bh(f.p.fillna(1))
 f['porcentaje']=100*np.expm1(np.log(2)*f.b.clip(-100,100));f.loc[f.capa=='porc','porcentaje']=np.nan
 save(f,'r6_syt46');save(obs,'r6_syt46_cobertura');save(pr,'r6_syt46_mezcla')
 print(report(f[p],'clase capa n b li ls p holm4 omite_min omite_max porcentaje'))
if __name__=='__main__':run()
