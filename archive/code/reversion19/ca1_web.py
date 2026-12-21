from pathlib import Path
import pandas as pd,numpy as np,json
def create(tablas,html,dest):
 def t(n):return pd.read_csv(tablas/('ca1_'+n+'.tsv'),sep='\t')
 a=t('aparicion')
 b=t('primera_deteccion');h=t('actividad_larga')
 u=t('aporte').query("ventana==180 & prueba=='completo' & sesion==3").set_index('raton')
 p=t('precision').query("modo=='inicial' & par==13").pivot(index='raton',columns='lectura',values='grados')
 g=t('ct_OF_grupos').query("universo=='comun' & par==13").set_index('grupo')
 sels={'todos':a.n>0,'5xFAD':a.ad==1,'WT':a.ad==0}
 for group in ['5xFAD','WT']:
  for mk,name in [(1,'MK'),(0,'veh')]:sels[group+'_'+name]=sels[group]&a.mk.eq(mk)
 out={}
 for name,sel in sels.items():
  d=a.loc[sel].copy()
  idx=sorted(d.raton.unique())
  z=b[b.raton.isin(idx)];w=h[h.raton.isin(idx)]
  dd=d.groupby('inicio')[['n','ambas','nuevas','ya','perdidas']].sum()
  assert (dd.n==w.n.sum()).all()
  last=dd.iloc[0];nt=int(last.n)
  assert len(z)==last.nuevas and z.hasta_s.gt(0).sum()==last.ya
  q=g.loc[name]
  assert q.aparentes==len(z) and q.parejas==nt
  f=d.assign(pct=100*(d.nuevas-d.perdidas)/d.n).groupby('inicio').pct.mean()
  assert len(f)==486
  sensors=[]
  for i in idx:
   r=u.loc[i]
   assert np.isclose(p.loc[i,'actual'],r.base-r.con)
   sensors.append([i,int(r.ad),int(r.mk),int(r.cel),int(r.sin_inicio),int(r.s3_activa_total),
      *[round(float(k),6) for k in (p.loc[i,'actual'],p.loc[i,'comun'],r.aporta_grados,r.adicional_grados,r.activa_grados)]])
  out[name]=dict(n=nt,m=len(idx),times=sorted(z.hasta_s.tolist()),rep=int((z.cuantos>=5).sum()),
   long=[int(w.act1.sum()),int(w.act3.sum()),round(100*((w.act3-w.act1)/w.n).mean(),6)],
   limits=[int(q.num_min),int(q.den_min),float(q.pct_min),float(q.pct_max)],
   event=dd[['ambas','nuevas','ya','perdidas']].astype(int).values.tolist(),
   diff=f.round(5).tolist(),mice=sensors)
 y=html.read_text(encoding='utf-8-sig')
 assert y.count('@@CA1@@')==1
 data=json.dumps(out,ensure_ascii=False,separators=(',',':'),allow_nan=False).replace('<','\\u003c')
 dest.write_text(y.replace('@@CA1@@',data),encoding='utf-8')
 print(dest.name,dest.stat().st_size)
if __name__=='__main__':
 import sys
 here=Path(__file__).parent.resolve()
 packed=(here/'tablas').is_dir()
 create(here/('tablas' if packed else 'res'),here/'ca1_plantilla.html',(here if packed else here.parent.parent/'outputs')/'Neuronas_CA1_20261220.html')
