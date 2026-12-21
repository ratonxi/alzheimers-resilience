from hurst_segmentos import *
def anchors():
 a=scan()
 d=key_file()
 p=next(F.glob('PXD040*.xlsx'))
 t=CalamineWorkbook.from_path(str(p)).get_sheet_by_index(1).to_python()
 t=pd.DataFrame(t[1:],columns=t[0]).set_index('batch.channel').reindex(d.index)
 d['marca']=pd.to_numeric(t['apoe.genotype'],errors='coerce').map({23:0.,33:0.,34:1.,44:1.})
 d['dosis']=pd.to_numeric(t['apoe.genotype'],errors='coerce').map({23:0.,33:0.,34:1.,44:2.})
 assert (pd.to_numeric(t.iloc[:,9],errors='coerce').dropna()==0).all()
 d['coincide_orden']=1-d.original
 d['control']=d.dx.eq('Control')*1.
 d['temp']=d.zona.eq('BA37')*1.
 z=a[a.Confidence.eq('High')]
 y=qq(z)
 y.index=d.index
 big=z['Master Protein Accessions'].eq('P02649')
 unmodified=~z.Modifications.fillna('').str.contains('Oxidation|Deamidated|Acetyl')
 pept=z.Sequence.eq('LGADMEDVCGR')
 total=big&(~pept)&unmodified&(z['# PSMs']>=35)
 valid=y.loc[d.uso,total].notna().mean()>.8
 ix=valid[valid].index
 assert len(ix)>=4
 raw=np.log2(y[ix])
 norm=(raw-raw.median(axis=0)).median(axis=1)
 for name,sub in [('E23',big&pept&unmodified),('E23_ox',big&pept&~unmodified)]:
  assert sub.sum()==1
  d[name]=np.log2(y.loc[:,sub].iloc[:,0])-norm
 d['ambos']=.5*(d.E23+d.E23_ox)
 for key,k in MAPP.items():
  g=z.Sequence.eq(key)&unmodified
  if g.sum()==1:d[k]=np.log2(y.loc[:,g].iloc[:,0])
 d['AB']=d[['APP17','APP6']].mean(axis=1,skipna=False)
 d['N2N1']=d.N2-d.N1a
 d['N1ox']=np.log2(y.loc[:,z.Sequence.eq('LGDSMANYPQGLDDK')&z.Modifications.str.contains('Oxidation')&~z.Modifications.str.contains('Deamidated')].iloc[:,0])
 nr=nrpep(a)
 assert nr['Master Protein Accessions'].eq(HNR).all()
 return d
def std_batch(q,d):
 return q-q.groupby(d.lote).transform('median')
def panels(d):
 gis=d[d.ref].copy()
 rows=[];xy=[]
 for key in ['E23','E23_ox','ambos','APP17','APP6','AB','TauSeg']:
  ref=gis.set_index('lote')[key]
  for tag in ['lote','estandar']:
   t=d[d.uso].copy()
   if tag=='lote':t['x']=std_batch(t[key],t)
   else:t['x']=t[key]-t.lote.map(ref)
   t=t[np.isfinite(t.x)]
   for zone,z in [('BA6',t[t.zona=='BA6']),('BA37',t[t.zona=='BA37'])]:
    if key in ['E23','E23_ox','ambos']:
     grade='marca'
    else:grade='control'
    u=regress(z,grade,'x')
    rows.append(dict(region=zone,senal=key,norma=tag,exposicion=grade,**u))
   v=t.pivot(index='persona',columns='zona',values='x').dropna()
   xy.append(dict(senal=key,norma=tag,pares=len(v),r=v.BA6.corr(v.BA37),rho=stats.spearmanr(v.BA6,v.BA37).statistic))
 return pd.DataFrame(rows),pd.DataFrame(xy)
def consistency(d):
 rows=[]
 for a,b in [('APP17','APP6'),('E23','E23_ox'),('N2','N1a'),('N1ox','N1a')]:
  sel=d[d.uso].dropna(subset=[a,b]).copy()
  for how in ['conjunto','por_lote']:
   if how=='por_lote':
    sel[a]=std_batch(sel[a],sel);sel[b]=std_batch(sel[b],sel)
   rows.append(dict(metodo=how,senal_a=a,senal_b=b,n=len(sel),r=sel[a].corr(sel[b]),rho=stats.spearmanr(sel[a],sel[b]).statistic))
 return pd.DataFrame(rows)
def main():
 d=anchors();a,b=panels(d);c=consistency(d)
 save(a,'hurst_marcaje');save(b,'hurst_repeticion');save(c,'hurst_interna')
 print(report(a[a.norma.eq('lote')],'region senal exposicion n b li ls r p',4))
 print(report(b,None,3));print(report(c,None,3))
if __name__=='__main__':main()
