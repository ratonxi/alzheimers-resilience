from hurst_hgnc import archive,load_hgnc
from base import *
def change(df,g):
 return 'igual' if df.gen==g.symbol else ('anterior' if df.gen in str(g.prev_symbol).split('|') else 'distinto')
def map_hgnc(t):
 keep=['symbol','prev_symbol','uniprot_ids','hgnc_id','date_symbol_changed','alias_symbol']
 a=pd.read_csv(t,sep='\t',usecols=keep,low_memory=False)
 a=a.dropna(subset=['uniprot_ids']).copy()
 a['ac']=a.uniprot_ids.str.split('|',regex=False)
 a=a.explode('ac')
 a=a[~a.ac.duplicated(keep=False)].set_index('ac')
 return a
def run():
 v=tab('huecos_proteinas').set_index('ac')
 assert len(v)==10426
 v=v[v.elegida].copy()
 rows=[];genes=[];full=[]
 for t in archive():
  p=load_hgnc(t);h=map_hgnc(p);yr=p.stem.split('_')[-1]
  for mode in ['exacta','base']:
   a=v.copy();a['hit']=a.index if mode=='exacta' else a.index.str.replace(r'-\d+$','',regex=True)
   a=a.join(h,on='hit')
   a['exacto']=a.gen.eq(a.symbol).fillna(False)
   old=a.prev_symbol.fillna('');alias=a.alias_symbol.fillna('')
   a['ex']=np.asarray([s in tt.split('|') for s,tt in zip(a.gen,old)],bool)
   a['otros']=np.asarray([s in tt.split('|') for s,tt in zip(a.gen,alias)],bool)
   a['tipo']=np.select([a.symbol.isna(),a.exacto,a.ex,a.otros],['no','actual','anterior','sinonimo'],default='otro')
   if mode=='exacta':
    genes.append(a.loc[a.recupera,['gen','symbol','tipo','date_symbol_changed']].reset_index().assign(fecha=yr))
   z=a.groupby(['tipo','recupera']).agg(n=('gen','size'),intensidades=('faltaban','sum')).reset_index()
   rows.append(z.assign(modo=mode,fecha=yr))
   s=a.symbol.notna()
   for label,ense in [('cambio',s&~a.exacto),('anterior',s&a.tipo.eq('anterior'))]:
    ii=s if label=='cambio' else (a.tipo.eq('actual')|a.tipo.eq('anterior'))
    pos=int((ii&ense&a.recupera).sum());neg=int((ii&ense&~a.recupera).sum());fp=int((ii&~ense&a.recupera).sum());tn=int((ii&~ense&~a.recupera).sum())
    full.append(dict(fecha=yr,modo=mode,regla=label,expuestos=pos+neg,ausentes=pos,otros=fp+tn,otros_ausentes=fp,sin_ref=(~s).sum(),sin_ref_ausentes=(~s&a.recupera).sum(),tasa1=pos/(pos+neg),tasa0=fp/(fp+tn),razon=(pos/(pos+neg))/(fp/(fp+tn)) if fp>0 else np.nan))
 save(pd.concat(rows),'huecos_hgnc');save(pd.concat(genes),'huecos_hgnc_ausencias')
 x=pd.DataFrame(full);save(x,'huecos_hgnc_tasas')
 print(report(x[x.modo.eq('exacta')&x.regla.eq('cambio')],'fecha expuestos ausentes otros otros_ausentes sin_ref_ausentes tasa1 tasa0 razon',4))
if __name__=='__main__':run()
