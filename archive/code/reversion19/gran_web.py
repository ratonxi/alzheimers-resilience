"""Construye una vista sin dependencias desde resultados agregados.
Para regenerar intervalos de las diez series hace falta el entorno de investigación.
"""
from pathlib import Path
import json,hashlib
import re
import sys
import numpy as np
import pandas as pd
from base import tab,save,regress,holm
NAMES=['gr_ves','quita_VGF','VGF_SCG','VGF_ves','gr','ves']
def intervals():
 from r6_gran_def import contrasts
 from r6_granulos import getdata,mixture,WAYS
 rows=[]
 for (block,st),dd in getdata().items():
  for c,how in WAYS.items():
   d,cc,z,meta,_=mixture(st,dd,c)
   t=sum(contrasts(np.log2((dd[i][2].loc[d.index]+.5).div(dd[i][3].loc[d.index]+1,axis=0)*1.e6))*w for i,w in how.items())
   for name in NAMES:
    f=regress(d.assign(valor=t[name]),'x','valor',cc)
    assert f['n']==meta['n']
    rows.append(dict(serie=st,clase=c,senal=name,**f))
 x=pd.DataFrame(rows)
 assert len(x)==420
 a=x[x.senal=='gr_ves'].merge(tab('r6_gran_perm_quita'),on=['serie','clase'],validate='1:1')
 for name in ['b','li','ls','se','p','r','omite_min','omite_max']:
  assert np.allclose(a[name+'_x'],a[name+'_y'],atol=1e-10)
 save(x,'gran_web_ic')
def fields(x,cols):
 return json.loads(x[cols.split()].to_json(orient='records',double_precision=12))
def make():
 names=NAMES
 geo=tab('r6_gran_trio_geo')
 v=geo[geo.senal.isin(names)].rename(columns={'b':'beta','r':'r_rango','p':'p_rango'}).merge(tab('gran_web_ic'),on=['serie','clase','senal','n'],validate='1:1')
 assert len(v)==420 and np.allclose(v.b,v.beta,atol=1e-10)
 v['cambio_li']=100*np.expm1(np.log(2)*v.li*v.rango_exposicion)
 v['cambio_ls']=100*np.expm1(np.log(2)*v.ls*v.rango_exposicion)
 assert (v.cambio_li<=v.cambio).all() and (v.cambio<=v.cambio_ls).all()
 v['grupo']=v.serie.map(dict(zip(['GSE263468','GSE147528','GSE129308','GSE157827','GSE188545','297004','Rexach','243292','272082','222494'],'ACABDBCCEF')))
 assert not v.grupo.isna().any()
 s=tab('r6_diez_sea');b=s.loc[s.holm24.notna()].copy()
 assert len(b)==24 and np.allclose(holm(b.p),b.holm24)
 p=tab('r6_gran_trio_prot')
 p=p[p.principal & p.senal.isin(names[:4])].copy()
 assert len(p)==20
 p['holm5_misma_medida']=p.groupby('senal').p.transform(lambda x:holm(x.to_numpy()))
 assert np.allclose(p.holm5_misma_medida[p.holm5.notna()],p.holm5.dropna())
 assert p.holm40.notna().all()
 cols='senal n b cambio cambio_li cambio_ls p'
 data={'geo':fields(v,'serie grupo clase rango_exposicion df completas r_rango p_rango mismo_signo '+cols),
 'sea':fields(b,'clase area y controles n r p holm24 mejora'),
 'prot':fields(p,'area modelo holm5_misma_medida holm40 '+cols)}
 txt=Path('R6_NOTA_GRANULOS.md').read_text(encoding='utf-8-sig')
 refs=re.findall(r'^\| \[([^]]+)\]\(([^)]+)\) \| ([^|]+) \|',txt,flags=re.M)
 assert len(refs)==15
 data['refs']=refs
 html=Path('gran_planta.html').read_text(encoding='utf-8-sig')
 assert html.count('__DATA__')==1
 out=Path('../../outputs/Reversibilidad_neuronal_20261220.html')
 body=html.replace('__DATA__',json.dumps(data,ensure_ascii=False,allow_nan=False,separators=(',',':')).replace('<',r'\u003c'))
 assert 'NaN'not in body and len(body)<600_000
 out.write_text(body,encoding='utf-8',newline='\n')
 print(out.name,out.stat().st_size, hashlib.sha256(out.read_bytes()).hexdigest())
if __name__=='__main__':
 if '--intervalos' in sys.argv:intervals()
 if '--datos' not in sys.argv:make()
