from pmc_abierto import *
from comun import *
def material(ids):
 todo=['PMC'+p for p in ids]
 def get(z):
  try:return obtain(z)
  except Exception as e:print('descarga',z[0],str(e)[:50])
 def find(p):
  try:return scan(p)
  except Exception as e:print('catálogo',p,str(e)[:50]);return []
 rows=[]
 with ThreadPoolExecutor(4) as pool:
  for t,items in zip(todo,pool.map(find,todo)):
   print(t,len(items),round(sum(z[2] for z in items)/1e6,2),flush=True)
   rows.extend([z for z in items if z[1].endswith('.xml') or (z[1].endswith(('.xlsx','.csv','.tsv','.xls','.zip','.txt.gz')) and z[2]<=80e6)])
  out=[z for z in pool.map(get,rows) if z]
 a=pd.DataFrame(out,columns=['ref','clave','bytes','url','sha256'])
 save(a,'sinapsis_fuentes')
 print(len(a),round(a.bytes.sum()/1e6,2),flush=True)
if __name__=='__main__':material('8338777 11497288 10562992 10970005 6453881 5269514 7577712 7522715 10524948 12687933'.split())
