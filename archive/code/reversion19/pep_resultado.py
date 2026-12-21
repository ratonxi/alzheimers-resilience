from pep_pares import *
INTEREST=[(TR,FA),('Q8NBU5','Q16881'),('Q9UPR0','P22314'),('P11182',FA),('P11182','Q15349-2'),(VG,SC),(FA,FA2),('Q14832','P51790-2')]
def measured(areas=CHI+UW,plus=True):
 for k in areas:
  d,t=frames(k)
  yield k,d,t,('Chicago' if k in CHI else 'Washington' if k in UW else 'Johnson')
 if plus:
  k='BA37-BA6'
  d=pd.read_parquet(C/('gf_'+k+'.parquet'))
  u=frames('BA37')[1];v=frames('BA6')[1]
  assert np.allclose((u-v)[VG],d.VGF)
  yield k,d,u-v,'Chicago'
def tablepep(k):
 return pd.read_parquet(C/('crosspep_'+k+'.parquet'))
def features(k,src):
 c=dict(controls(src))
 return {'sin':c['simple'],'local':c['local'],'presinaptica':c['local']+['PRE','NRN1']}
def validfit(d,x,adj,lot):
 u=d.join(x)
 count0=u.libre.eq(0).sum()
 count1=u.libre.eq(1).sum()
 if min(count0,count1)<3:return []
 try:result=fit_block(u,adj,list(x.columns),lot=lot)
 except (ValueError,AssertionError):return []
 return result
def run():
 z=tab('pep_verificado')
 labs=wanted()
 by_source={};all_panels=[];each=[];both=[];direct=[];corrs=[]
 for base,d,t,src in measured():
  print(base,flush=True)
  lot=src=='Chicago'
  for variant in (['3A','2'] if base in UW else ['PD']):
   name=base+('_2' if variant=='2' else '')
   x=tablepep(name)
   assert x.index.equals(d.index)
   complete=x.columns[x.notna().all()]
   qq=z[z.senal.isin(complete)]
   for panel,selected in [('local',select_segments(qq)),('comunes',list(z.loc[z.dosniveles,'senal'])),('solo_gen',select_segments(qq[qq.unitario&qq.localiza]))]:
    if not set(selected).issubset(x):raise RuntimeError('No coinciden áreas')
    genes={a:x[m.senal].mean(axis=1,skipna=False) for a,m in qq[qq.senal.isin(selected)].groupby('ac')}
    met=qq[qq.senal.isin(selected)].groupby('ac').senal.agg(list).to_dict()
    w=pd.DataFrame(genes)
    assert w.notna().all().all()
    for ac,y in w.items():
     corrs.append(dict(area=base,tecnica=variant,panel=panel,gen=labs[ac],ac=ac,segmentos=len(met[ac]),r=y.corr(t[ac]) if ac in t else None))
    weights=[];gnames={}
    for ac,g in genes.items():gnames[ac]=labs[ac];weights.append((ac,None))
    for a,b in INTEREST:
     if a not in w or b not in w:continue
     w[a+'/'+b]=w[a]-w[b];gnames[a+'/'+b]=sig(a,b,labs)
     if panel!='comunes' or a==VG:continue
     for aa,bb in itertools.product(met[a],met[b]):
      w[aa+'/'+bb]=x[aa]-x[bb];gnames[aa+'/'+bb]=aa+'/'+bb
     for h in [a,b]:
      if len(met[h])<2:continue
      for j in met[h]:
       val=x[[u for u in met[h] if u!=j]].mean(axis=1)
       w[a+'/'+b+'_'+j]=val-w[b] if h==a else w[a]-val
       gnames[a+'/'+b+'_'+j]=sig(a,b,labs)+'_sin_'+j
    for how,adj in features(base,src).items():
     res=validfit(d,w,adj,lot)
     assert len(res)==len(w.columns),(base,variant,how)
     for r in res:all_panels.append(dict(area=base,tecnica=variant,panel=panel,modelo=how,elemento=gnames[r['senal']],**r))
   # Individual segments observed in all subjects in the area. Also attempt incomplete markers in the three nominated genes.
   for ac,sub in z[z.senal.isin(x.columns)&z.gen.isin(['SARM1','MYH10','ATP8A1','PLCL2','UBA1','PAFAH1B3','TRAPPC3','ATAD1','TXNRD1'])].groupby('ac'):
    sub1=sub[sub.senal.isin(complete)].copy()
    nonoverlap=select_segments(sub1)
    for r in validfit(d,x[sub1.senal],dict(controls(src))['local'],lot) if len(sub1) else []:
     each.append(dict(area=base,tecnica=variant,gen=labs[ac],ac=ac,completa=True,elegida=r['senal'] in nonoverlap,**r))
    if labs[ac] not in ['SARM1','MYH10','ATP8A1']:continue
    for s in sub.senal[~sub.senal.isin(complete)]:
     hit=x[s].notna()
     if hit.sum()<.7*len(x):continue
     for r in validfit(d.loc[hit],x.loc[hit,[s]],dict(controls(src))['local'],lot):
      each.append(dict(area=base,tecnica=variant,gen=labs[ac],ac=ac,completa=False,elegida=False,**r))
 allp=pd.DataFrame(all_panels)
 allp['q_total']=bh(allp.p)
 by=allp.query("modelo=='local' and panel=='comunes' and tecnica!='2' and area!='BA37-BA6' and elemento in ['TRAPPC3/PAFAH1B3','ATAD1/TXNRD1']")
 by=by.copy();assert len(by)==12
 by['p_holm']=holm(by.p)
 j=pd.DataFrame(each);j['q']=bh(j.p)
 for name,u in [('contrastes',allp),('piezas',j),('enlaces',corrs),('pares',by)]:save(u,'pep_'+name)
 print(report(by,'area elemento n cambio cambio_li cambio_ls r p p_holm mismo',5))
 print(report(j.query("gen in ['SARM1','MYH10','ATP8A1'] and tecnica!='2' and area!='BA37-BA6'").head(12),'area gen senal n r p q'))
if __name__=='__main__':run()
