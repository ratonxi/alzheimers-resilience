"""Control autocontenido del simulador. Ejecutar aquí, con NumPy, pandas, pyarrow y SciPy."""
from pathlib import Path
import numpy as np,pandas as pd,hashlib
from scipy.stats import norm,binomtest
from contextlib import redirect_stdout
import io,sys
D=Path(__file__).resolve().parent
def sources():
 n=0
 for line in (D/'SHA256.txt').read_text(encoding='utf8').splitlines():
  h,p=line.split('  ',1)
  assert (D/p).resolve().is_relative_to(D) and hashlib.sha256((D/p).read_bytes()).hexdigest()==h,p
  n+=1
 return n
def original():
 t=pd.read_parquet(D/'modelo'/'fase.parquet')
 s=t[t.record_type=='SEED_RUN']
 assert len(s)==496
 q=pd.read_csv(D/'tablas'/'r6_sim_decision.tsv',sep='\t')
 assert len(q)==155
 for v in q.itertuples():
  x=s[(s.regime==v.regimen)&(s.f_dead==v.perdida)]
  assert x.seed.nunique()==len(x)==16
  y=t[(t.record_type=='PHASE_SUMMARY')&(t.f_dead==v.perdida)&(t.regime==v.regimen)].iloc[0]
  h=(x.uncued_e0_hz>=v.umbral)&(x.uncued_e0_hz>1.35*x.other_max_hz)&(x.uncued_e0_hz>x.mean_firing_hz+4)
  f=(x.lure_max_hz>=v.umbral)|(x.lure_bg_hz>=12)
  if v.umbral==10:
   assert np.array_equal(h,x.hit) and np.array_equal(f,x.false_alarm)
   assert np.isclose(y.d_prime,v.d)
  assert h.sum()==v.aciertos and f.sum()==v.alarmas
  z=norm.ppf((v.aciertos+.5)/17)-norm.ppf((v.alarmas+.5)/17)
  assert np.isclose(z,v.d) and (z>=2 and v.alarmas/16<=.15)==bool(v.cumple)
  lo,hi=binomtest(v.alarmas,16).proportion_ci()
  assert np.allclose([v.li,v.ls],[lo,hi])
def chk(name):
 f=name+'.tsv'
 a,b=[pd.read_csv(D/q/f,sep='\t')for q in ['tablas','replica']]
 pd.testing.assert_frame_equal(a,b,check_exact=False,atol=5.e-9,rtol=5.e-9,check_dtype=False)
 return len(a)
def direct():
 def get(prefix):
  return pd.concat([pd.read_parquet(p) for p in (D/'sim').glob(prefix+'_*.parquet')],ignore_index=True)
 v=get('remove')
 s=v[(v.tiempo=='r6')&(v.semilla>=7216)]
 assert s.semilla.nunique()==256 and len(s)==256*2*20
 b=s.groupby(['regimen','prueba']).pasa.sum().unstack()
 assert tuple(b.loc['triple'])==(2,249) and tuple(b.loc['quitar_ampa_engram_scale'])==(0,0)
 u=s[(s.prueba=='partial_cue')&(s.regimen=='quitar_ampa_engram_scale')]
 assert (u.unprompted>u.competidor).all()
 t=get('distinta')
 z=t[(t.lectura=='fija')&t.intensidad.isin([0,16])]
 h=z[[f'm{j}' for j in range(8)]].to_numpy()
 s=np.sort(h,axis=1)
 ans=(s[:,7]>s[:,6])&(np.argmax(h,axis=1)==np.where(z.intensidad==16,z.objetivo,z.alternativo))
 w=z.assign(ok=ans).groupby(['regimen','tiempo','semilla']).ok.all().groupby(level=[0,1]).sum().unstack()
 assert w.inicial.eq(128).all() and w.antes.eq(0).all() and w.loc['base','tardia']==74 and w.loc['triple','tardia']==5
 print('Control independiente del umbral y del patrón ganador superado.')
def main(quick=False):
 print('Archivos con huella confirmada',sources(),flush=True)
 original();direct()
 if quick:return
 import r6_red,r6_lee_paso,r6_lee_nueva,r6_ganancia
 tasks=[('lectura de tasas',lambda:[r6_red.main(k) for k in ['primera','comun','quita','pista']]),
        ('nuevas pistas',r6_lee_nueva.main),('escala de salida',r6_ganancia.main),('estabilidad temporal',r6_lee_paso.main)]
 for title,fn in tasks:
  print('Comprobando',title,flush=True)
  with redirect_stdout(io.StringIO()):fn()
 names=[p.stem for p in sorted((D/'tablas').glob('*.tsv')) if p.stem not in {'r6_sim_decision','r6_pista_origen','r6_pista','r6_umbral_fijo','r6_sim_audita'}]
 rows=sum(chk(n)for n in names)
 print('Tablas coincidentes',len(names),'filas',rows)
if __name__=='__main__':main('--rapido'in sys.argv)
