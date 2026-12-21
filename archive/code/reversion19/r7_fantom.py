"""Inicio de transcripción con el conjunto robusto de FANTOM5, ensamblaje hg38."""
from pathlib import Path
import pandas as pd,numpy as np,json
def run(src,out):
 z=pd.read_csv(out/'r7_sstr_atac_coordenadas.tsv',sep='\t')
 rows=[]
 for g in ['SSTR2','SSTR4','GAPDH','SSTR1','VIP','PVALB','GAD1','SNAP25']:
  r=z[z.gen.eq(g)].iloc[0];ch=r.pico.split(':')[0];t=int(r.tss)-1
  p=src/('R7_FANTOM5_'+g+'.json')
  j=json.loads(p.read_bytes())
  assert j['genome']=='hg38'and j['track']=='robustPeaks'and j['start']==t-1500 and j['end']==t+1500
  a=j.get('robustPeaks',[]);assert (len(a)==int(j.get('itemsReturned',0)))
  b=[v['thickStart']-t for v in a if v['strand']==r.sentido]
  rows.append(dict(gen=g,cromosoma=ch,hebra=r.sentido,inicio=t+1,deposito=j['track'],en_ventana=len(a),misma_hebra=len(b),en_500=sum(abs(v)<=500 for v in b),menor_distancia=min(map(abs,b))if b else np.nan))
 pd.DataFrame(rows).to_csv(out/'r7_sstr_fantom.tsv',sep='\t',index=False)
if __name__=='__main__':run(Path('fuentes'),Path('res'))
