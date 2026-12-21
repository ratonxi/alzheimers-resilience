"""Consulta local del banco. Usar desde la carpeta datos16 con Python 3.12 y dependencias del estudio."""
from integrar_sea import *
import argparse, re
def extraer(genes,region,subclase,sens):
 ref=pd.read_csv(out/'genes.tsv',sep='\t',keep_default_na=False)
 pos=[]
 for gene in genes:
  z=ref.loc[(ref.simbolo==gene)|(ref.Ensembl==gene)]
  if len(z)!=1:raise ValueError(f'{gene} tiene {len(z)} coincidencias. Consulte integrado/genes.tsv y use el código Ensembl único.')
  pos.append(int(z.columna_0.iloc[0]))
 meta=pd.read_csv(out/('expresion_sensibilidad.tsv.gz' if sens else 'expresion_panel.tsv.gz'),sep='\t')
 need=['id','Brain Region','Subclass','nucleos','suma_X','protocolos','bibliotecas','supertipos','matriz','fila_npz_0']
 meta=meta[need]
 if region:meta=meta[meta['Brain Region'].str.upper()==region.upper()]
 if subclase:meta=meta[meta.Subclass.str.lower()==subclase.lower()]
 if meta.empty:raise ValueError('Ninguna fila con los filtros indicados. Consulte integrado/cobertura_subclase.tsv.')
 res=[]
 for name,t in meta.groupby('matriz'):
  a=np.load(d/name)['X'][:,pos].astype(np.int64)
  if sens and (out/'correcciones'/name).exists():
   with np.load(out/'correcciones'/name) as z:a[z['filas']]-=z['restar'][:,pos]
  r=t.copy()
  vals=a[r.fila_npz_0.to_numpy(),:]
  assert (vals>=0).all()
  for j,k in enumerate(genes):
   r[k+'_UMI']=vals[:,j]
   r[k+'_CPM']=vals[:,j]*1e6/r.suma_X.where(r.suma_X>0)
  res.append(r)
 datos=pd.concat(res,ignore_index=True)
 phen=pd.read_csv(out/'personas.tsv',sep='\t').drop(columns=['Donor ID'])
 return datos.merge(phen,on='id',how='left',validate='m:1')
if __name__=='__main__':
 p=argparse.ArgumentParser(description='Extrae conteos, CPM descriptivos y covariables por donante, región y subclase. El archivo queda en consultas/.')
 p.add_argument('genes',nargs='+',help='Símbolos o códigos ENSG separados por espacios')
 p.add_argument('--region',help='Ejemplo MTG')
 p.add_argument('--subclase',help='Ejemplo "L2/3 IT"')
 p.add_argument('--sensibilidad',action='store_true',help='Retirar el componente marcado experiment_component_failed')
 p.add_argument('--nombre',default='consulta',help='Nombre del TSV local')
 args=p.parse_args()
 if not re.fullmatch('[a-zA-Z0-9_-]+',args.nombre):p.error('Usar solo letras, números, guion o guion bajo.')
 z=extraer(list(dict.fromkeys(args.genes)),args.region,args.subclase,args.sensibilidad)
 o=Path('consultas');o.mkdir(exist_ok=True)
 dest=o/(args.nombre+'.tsv')
 z.to_csv(dest,sep='\t',index=False)
 print(dest,len(z),'filas de',z.id.nunique(),'donantes. Solo comparación descriptiva dentro de grupos equiparables.')
