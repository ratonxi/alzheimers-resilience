from vgf_funcion import *
from vgf_fuente import fasta,vscan,qq
G_CH=['VGF','SCG2','CHGB','SCG5','CHGA','SCG3','NPTXR','NPTX1','NPTX2','SST','PTPRN','CPE','RPH3A','NRN1']
def segments_chicago():
 d=common('Chicago')
 v=vscan()
 z=v[v.Confidence.eq('High')&v['# Protein Groups'].eq(1)&~v.Modifications.str.contains('Oxidation|Deamidated|Acetyl',na=False)].copy()
 z['gen']=z['Master Protein Accessions'].map({v:g for g,v in TARGETS.items() if g in G_CH})
 z=z[z.gen.notna()].copy()
 seq={g:fasta((g,TARGETS[g]))[1] for g in G_CH}
 z['inicio']=[seq[g].find(k)+1 for g,k in zip(z.gen,z.Sequence)]
 z['fin']=z.inicio+z.Sequence.str.len()-1
 z=z[z.inicio.gt(0)]
 y=np.log2(qq(z))
 assert y.index.equals(d.index)
 y=y.sub(d.med,axis=0)
 ref=y.loc[d.ref].copy().set_axis(d.loc[d.ref,'lote'].to_numpy(),axis=0)
 y-=ref.loc[d.lote].set_axis(y.index,axis=0)
 z['n']=y.loc[d.alta].count()
 z['total']=d.alta.sum()
 z['varias']=z['# Proteins']>1
 z['senal']=z.gen+'_'+z.inicio.astype(str)+'_'+z.fin.astype(str)
 z=z.sort_values(['n','varias','# PSMs'],ascending=[False,True,False]).drop_duplicates('senal')
 z=z[z.n>0].sort_values(['gen','fin','inicio'],ascending=[True,True,False]).copy()
 x=y[z.index].copy()
 x.columns=z.senal.to_list()
 z['elegida']=0
 for gen,q in z.groupby('gen'):
  e=0
  for k,r in q.iterrows():
   if r.inicio>e and r.n==r.total:z.loc[k,'elegida']=1;e=r.fin
 z=z[['gen','inicio','fin','senal','n','total','elegida','varias','# PSMs']]
 return d,x,z
def go():
 d,x,z=segments_chicago()
 w=d.join(x)
 gfields={}
 for gene,m in z[z.elegida.eq(1)].groupby('gen'):
  fields=m.senal.to_list()
  w['pep_'+gene]=x[fields].mean(axis=1,skipna=False)
  gfields[gene]=fields
 print({k:len(v) for k,v in gfields.items()},flush=True)
 uw=tab('vgf_uw_segmentos').query("region=='HIPP'")
 shared=uw[uw.senal.isin(z.senal)].copy()
 for gene in ['VGF','SCG2']:
  print(gene,shared.loc[shared.gen.eq(gene),'senal'].to_list())
 w['pep_razon']=w.pep_VGF-w.pep_SCG2
 select_uw=uw[uw.n.eq(uw.total)&uw.gen.eq('SCG2')&uw.senal.isin(z.senal)].senal.to_list()
 if 'VGF_296_308' in w and select_uw:w['pep_igual']=w.VGF_296_308-w[select_uw].mean(axis=1,skipna=False)
 w['pep_296']=w['VGF_296_308']-w.pep_SCG2 if 'VGF_296_308' in w else np.nan
 if 'VGF_256_267' in w:w['pep_256']=w.VGF_256_267-w.pep_SCG2
 if 'VGF_256_267' in w and 'VGF_296_308' in w:w['pep_256_296']=w.VGF_256_267-w.VGF_296_308
 panels=[];parts=[];links=[]
 for area,v in zip(['BA37','BA6','BA37-BA6'],pairs(w)):
  t=mix(v).copy()
  prog=pd.read_parquet(C/('gf_'+area+'.parquet'))
  assert np.allclose(t['libre'],prog.libre) and np.allclose(t.NRN1,prog.NRN1) and np.allclose(t.APP17solo,prog.APP17solo)
  for g in G_CH:
   if g not in prog:continue
   t['pd_'+g]=prog[g].to_numpy()
   if 'pep_'+g not in t:continue
   links.append(dict(zona=area,gen=g,n=len(t),piezas=len(gfields[g]),proteina=t['pep_'+g].corr(t['pd_'+g])))
  t['pd_razon']=t.pd_VGF-t.pd_SCG2
  for model,feat in [('sin',[]),('local',['APP17solo','tau354']),('directo',['APPdentro','tau354']),('interno',['ABx','Tx']),('pre_nr',['APP17solo','tau354','PRE','NRN1'])]:
   for k in [x for x in t if x.startswith('pep_') or x.startswith('pd_')]:
    if t[k].notna().sum()<20:continue
    for r in fit_block(t,feat,[k]):
     panels.append(dict(zona=area,modelo=model,**r))
  for gene,grp in z.groupby('gen'):
   if gene not in ['VGF','SCG2','NPTXR','CHGB','SCG5','CHGA','SCG3']:continue
   for _,row in grp.iterrows():
    k=row.senal
    if t[k].count()<20:continue
    for name in ['ninguna','cruzada','misma','propia']:
     if name=='ninguna':comp=0.
     elif name=='cruzada':comp=t.pep_SCG2 if gene!='SCG2' else t.pep_VGF
     elif name=='propia':comp=t['pd_'+gene]
     else:
      idx=grp.loc[grp.elegida.eq(1)&((grp.fin<row.inicio)|(grp.inicio>row.fin)),'senal']
      if idx.empty:continue
      comp=t[idx].mean(axis=1,skipna=False)
     t['valor']=t[k]-comp
     if t.valor.count()<20:continue
     for r in fit_block(t,['APP17solo','tau354'],['valor']):
      r['senal']=k
      parts.append(dict(zona=area,gen=gene,elegida=row.elegida,referencia=name,**r))
 v=pd.DataFrame(panels);r=pd.DataFrame(parts)
 for _,q in r.groupby(['referencia','gen']):
  r.loc[q.index,'holm']=holm(q.p)
 r['holm_global']=holm(r.p)
 save(z,'vgf_ch_segmentos');save(v,'vgf_ch_panel');save(r,'vgf_ch_partes');save(links,'vgf_ch_enlace')
 print(report(v[(v.modelo=='local')&v.senal.isin(['pep_razon','pep_igual','pd_razon','pep_296','pep_256','pep_256_296'])],'zona senal n cambio cambio_li cambio_ls p',4))
 print(report(r[(r.zona=='BA37')&r.gen.eq('VGF')&r.referencia.eq('cruzada')&r.elegida.eq(1)],'senal n cambio p holm',4))
if __name__=='__main__':go()
