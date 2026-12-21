from auditar_vesiculas import *
from auditar_vesiculas_extra import verify,contrasts
def run():
 p=argparse.ArgumentParser()
 p.add_argument('--entradas',type=Path,default=Path('fuentes'))
 p.add_argument('--salida',type=Path,default=Path('recalculo'))
 p.add_argument('--descargar',action='store_true')
 a=p.parse_args()
 root=Path(__file__).resolve().parent
 ref=root/'resultados'
 assert a.salida.resolve()!=ref
 z=(root/'SHA256.txt').read_text(encoding='utf-8-sig').splitlines()
 for row in z:
  h,n=row.split('  ',1)
  fp=(root/n).resolve()
  assert fp.is_relative_to(root)and hashlib.sha256(fp.read_bytes()).hexdigest()==h,n
 print(len(z),'huellas verificadas',flush=True)
 t=source(a.entradas,a.descargar)
 for f in [act,clinical,roc,assembly,acid,electric,slices]:f(t,a.salida)
 verify(a.entradas,t,a.salida)
 contrasts(t,a.salida)
 files=list(ref.glob('vesiculas_*.tsv'));assert len(files)==15
 rows=0;cells=0
 for u in files:
  x,y=[pd.read_csv(j,sep='\t')for j in [u,a.salida/u.name]]
  pd.testing.assert_frame_equal(x,y,check_exact=False,atol=2.e-10,rtol=2.e-9)
  rows+=len(x);cells+=x.size
 print('Tablas cotejadas',len(files),'filas',rows,'celdas incluidas las vacías',cells,flush=True)
if __name__=='__main__':run()
