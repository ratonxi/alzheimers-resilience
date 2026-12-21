"""ChEMBL 37 and Fridén et al. (2011), table 1 and equation 4. Python 3.10+.
Compares original measurements with numeric fingerprints, without republishing the article.
"""
from pathlib import Path
import math,statistics,hashlib,argparse,csv,re,sys,json,time,urllib.request
HERE=Path(__file__).parent.resolve()
ROOT='https://www.ebi.ac.uk/chembl/api/data/'
PREFIX='R72_Friden_'
DOC='CHEMBL3525927'
ASSAYS={'3537288':'Fu','3537289':'Vd','3537290':'Kp'}
PAPER='3c6f2c02487e7735f9643d78b0ea4bdcc7645497b2d568e5e7abecddb34670d6'
COLUMN='824b41090e6dbd5c2eb0051ad7d363c5dfa9f8955dc63fb705c4b3064cdc9db2'
def fingerprint(rows):
 data=''.join('|'.join(format(float(v),'.8g') for v in x)+'\n' for x in rows)
 return hashlib.sha256(data.encode('ascii')).hexdigest()
def get(folder,dl,name,link):
 p=folder/(PREFIX+name+'.json')
 if not p.exists()and dl:
  folder.mkdir(parents=True,exist_ok=True)
  for n in range(3):
   try:
    with urllib.request.urlopen(ROOT+link,timeout=60)as conn:data=conn.read(2500001)
    break
   except OSError:
    if n==2:raise
    time.sleep(2.)
  if len(data)>2500000:raise ValueError(name)
  json.loads(data)
  with p.open('xb')as handle:handle.write(data)
 if not p.exists():raise FileNotFoundError('Usar --descargar o indicar --fuentes. '+p.name)
 return json.loads(p.read_bytes())
def verify(folder,dl=False):
 f=lambda name,link:get(folder,dl,name,link)
 a=f('ensayos','assay.json?document_chembl_id='+DOC+'&limit=100')
 t={r['assay_chembl_id']:r['description']for r in a['assays']}
 assert 'plasma'in t['CHEMBL3537290'].lower(),'Description changed. Verify the current version.'
 assert 'homogenate'in t['CHEMBL3537288']and 'slices'in t['CHEMBL3537289']
 d=f('nombres','compound_record.json?document_chembl_id='+DOC+'&limit=1000')
 names=d['compound_records']
 ids={r['record_id']:r for r in names}
 assert len(ids)==len(names)==d['page_meta']['total_count']==56
 assert len(set(r['molecule_chembl_id']for r in names))==56
 def order(r):
  return re.sub('[^a-z0-9]','',ids[r]['compound_key'].lower())
 assert len(set(map(order,ids)))==56
 data={}
 for key,col in ASSAYS.items():
  b=f(key,'activity.json?assay_chembl_id=CHEMBL'+key+'&limit=1000')
  rows=b['activities']
  assert len(rows)==b['page_meta']['total_count']==56
  data[col]={r['record_id']:r for r in rows}
  assert set(data[col])==set(ids)
  for i,r in data[col].items():
   assert r['molecule_chembl_id']==ids[i]['molecule_chembl_id']
   assert r['document_chembl_id']==DOC and r['assay_chembl_id']=='CHEMBL'+key
   assert r['standard_relation']=='='and r['standard_type']==col
   assert r['standard_units']==('L.kg-1' if col=='Vd'else None)
 matrix=[[float(data[c][r]['standard_value'])for c in ['Fu','Vd','Kp']]for r in sorted(ids,key=order)]
 assert fingerprint([[x[2]]for x in matrix])==COLUMN
 assert fingerprint(matrix)==PAPER,'Table or numeric convention mismatch'
 rows=[]
 for record,(fu,vu,k) in zip(sorted(ids,key=order),matrix,strict=True):
  cap=order(record)in ['gabapentin','moxalactam']
  assert cap==(fu>1)
  # Table 1, note d. In the paper these two entries used fu = 1 for the calculation.
  est=(1. if cap else fu)*vu
  rows.append(dict(compuesto=ids[record]['molecule_chembl_id'],registro=record,
    actividad_fu=data['Fu'][record]['activity_id'],actividad_vu=data['Vd'][record]['activity_id'],
    actividad_celula=data['Kp'][record]['activity_id'],usar_nota_d=int(cap),cociente_celular=k,
    producto_aprox=round(est,9),error_relativo=abs(est/k-1)))
 assert max(x['error_relativo']for x in rows)<.033
 print('56 de 56 coeficientes y 168 de 168 campos numéricos. Huella',PAPER)
 print('Ecuación 4 con redondeos y nota d, error relativo mediano y máximo',statistics.median(v['error_relativo']for v in rows),max(v['error_relativo']for v in rows))
 return rows
def paired(rows,folder,dl=False):
 f=lambda name,link:get(folder,dl,name,link)
 a=f('origen_2009','assay/CHEMBL1798466.json')
 assert a['document_chembl_id']=='CHEMBL1795238'and 'to plasma'in a['description']
 v=f('1798466','activity.json?assay_chembl_id=CHEMBL1798466&limit=1000')
 assert len(v['activities'])==42
 u={r['compuesto']:r for r in rows}
 ps=[]
 for r in v['activities']:
  k=r['molecule_chembl_id']
  if k not in u:continue
  assert r['standard_relation']=='='and r['standard_units']is None and r['standard_type']=='K(p,uu,brain)'
  x=u[k]['cociente_celular'];y=float(r['standard_value'])
  ps.append(dict(compuesto=k,actividad_celula=u[k]['actividad_celula'],actividad_cerebro=r['activity_id'],
     cociente_celular=x,cociente_cerebro=y,cruza_025=int((x>=.25)!=(y>=.25))))
 assert len(ps)==len(set(r['compuesto']for r in ps))==39
 assert sum(r['cruza_025']for r in ps)==22
 assert all(r['cociente_celular']>=.25 for r in ps)
 assert statistics.median(r['cociente_celular']/r['cociente_cerebro']for r in ps)==12.
 print('Mismas estructuras en ambos artículos',len(ps),'cambios',sum(x['cruza_025']for x in ps))
 return sorted(ps,key=lambda r:r['compuesto'])
def write(rows,dest):
 with dest.open('w',encoding='utf8',newline='')as f:
  t=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n')
  t.writeheader();t.writerows(rows)
if __name__=='__main__':
 if not __debug__:raise SystemExit('Ejecutar sin -O.')
 p=argparse.ArgumentParser()
 p.add_argument('--fuentes',type=Path,default=HERE/'originales')
 p.add_argument('--salida',type=Path)
 p.add_argument('--descargar',action='store_true')
 p.add_argument('--cotejar-2009',type=Path)
 a=p.parse_args()
 rows=verify(a.fuentes,a.descargar)
 if a.salida:write(rows,a.salida)


 if a.cotejar_2009:write(paired(rows,a.fuentes,a.descargar),a.cotejar_2009)
