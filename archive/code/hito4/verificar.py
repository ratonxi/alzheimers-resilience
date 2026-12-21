from pathlib import Path
import tempfile,zipfile,sys,hashlib,subprocess
w=Path(__file__).resolve().parent
with tempfile.TemporaryDirectory(dir=w) as t:
 d=Path(t)
 with zipfile.ZipFile(w/'Hito_4_memoria.zip') as z:
  assert z.testzip() is None and all((d/k).resolve().is_relative_to(d) for k in z.namelist())
  z.extractall(d)
 for l in (d/'sha256.txt').read_text('utf8').splitlines():
  h,p=l.split('  ',1)
  assert hashlib.sha256((d/p).read_bytes()).hexdigest()==h
 print('Huellas verificadas',flush=True)
 reports=[p.relative_to(w) for p in (w/'resultados').glob('*')]+[Path('Hito_4_memoria.html')]
 for p in reports:(d/p).unlink()
 x=subprocess.run([sys.executable,'-B','reproducir.py'],cwd=d,stdout=subprocess.PIPE,stderr=subprocess.PIPE,creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0))
 if x.returncode:print(x.stderr.decode('utf8','ignore')[-1200:]);sys.exit(1)
 diff=[p for p in reports if (d/p).read_bytes()!=(w/p).read_bytes()]
 if diff:
  print('Comparar',diff)
  import pandas as pd,numpy as np
  for p in diff:
   if p.suffix=='.csv':
    def leer(f):return pd.read_csv(f,sep=';',decimal=',')
    pd.testing.assert_frame_equal(leer(w/p),leer(d/p),check_exact=False,rtol=1e-8,atol=1e-10)
   elif p.suffix=='.npz':
    a,b=np.load(w/p),np.load(d/p)
    assert np.array_equal(a['genes'],b['genes']) and np.allclose(a['peso'],b['peso'])
   else:raise ValueError(p)
 print('OK',len(reports),'archivos reconstruidos y validados.')
