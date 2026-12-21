from integrar_sea import *
import json
s=pd.read_csv(out/'personas.tsv',sep='\t')[['id','casi','adnc']]
genes=sorted(pd.read_csv(out/'panel.tsv',sep='\t').preferido.unique().tolist())
assert len(genes)==87
regions={}
for label,name in [('publicado','panel'),('sensibilidad','sensibilidad')]:
 t=pd.read_csv(out/('expresion_'+name+'.tsv.gz'),sep='\t').merge(s,on='id',validate='m:1')
 by=t.groupby(['Brain Region','Subclass'])
 ret={}
 for (r,sub),b in by:
  signal=b[genes].gt(0)
  eleg=b.casi.notna()&(b.adnc>=2)
  assert len(b)==b.id.nunique()
  row=[len(b),int(eleg.sum()),int(b.nucleos.sum()),signal.sum().to_list(),signal.loc[eleg].sum().to_list()]
  ret.setdefault(r,{})[sub]=row
 regions[label]=ret
obj=dict(genes=genes,datos=regions)
(out/'disponibilidad.json').write_text(json.dumps(obj,ensure_ascii=False,separators=(',',':')),encoding='utf8')
print('MTG L2/3 IT',regions['publicado']['MTG']['L2/3 IT'][:3],regions['publicado']['MTG']['L2/3 IT'][3][genes.index('NRN1')])
