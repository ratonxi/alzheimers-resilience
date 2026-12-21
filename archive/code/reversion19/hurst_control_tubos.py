from hurst_marcaje import *
def controls():
 d=anchors()
 p=next(F.glob('PXD040*.xlsx'))
 t=CalamineWorkbook.from_path(str(p)).get_sheet_by_index(1).to_python()
 t=pd.DataFrame(t[1:],columns=t[0]).set_index('batch.channel').reindex(d.index)
 codes=t[['HomogenateTube','Original (Expected) Order\n(HomogenateTube)','REAL\nSAMPLE #']].apply(pd.to_numeric,errors='coerce')
 real,exp,check=[codes[k] for k in codes]
 assert real.equals(check) and real.dropna().is_unique and exp.dropna().is_unique
 assert (real==exp).sum()==3 and real.notna().sum()==254
 rows=[]
 use=['lote','tag','E23','E23_ox','ambos','APP17','APP6','AB','TauSeg']
 for how,k in [('vigente',real),('previsto',exp)]:
  anchor=d[['zona','dx','persona','marca','control','uso']].set_index(real).dropna(subset=['zona'])
  ref=d[use].set_index(k)
  # Internal QC with two spreadsheet fields only. Aggregate outputs only, no individual data saved.
  sel=anchor.index.dropna().intersection(ref.index.dropna())
  g=anchor.loc[sel].join(ref.loc[sel]);g=g[g.uso].copy()
  for name in ['E23','E23_ox','ambos','APP17','APP6','AB','TauSeg']:
   g['x']=std_batch(g[name],g)
   m=g.pivot(index='persona',columns='zona',values='x').dropna()
   for zone,z in g.groupby('zona'):
    var='marca' if name in ['E23','E23_ox','ambos'] else 'control'
    a=regress(z,var,'x')
    rows.append(dict(orden=how,zona=zone,senal=name,n=a['n'],test=var,b=a['b'],r=a['r'],p=a['p'],
       n_pares=len(m),r_pares=m.BA6.corr(m.BA37),rho_pares=stats.spearmanr(m.BA6,m.BA37).statistic))
 return pd.DataFrame(rows)
if __name__=='__main__':
 a=controls();save(a,'hurst_dos_ordenes')
 print(report(a[a.senal.isin(['ambos','AB','TauSeg'])],None,3))
