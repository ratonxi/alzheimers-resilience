from pmc_abierto import *
from comun import *
def material():
 urls=['PMC'+p for p in '9264367 12737942'.split()]
 rows=[]
 for t in urls:
  try:
   items=scan(t);print(t,len(items),[(Path(k).name,n) for _,k,n,u in items][:12],flush=True)
   for line in items:
    if line[1].endswith('.xml') or (line[1].endswith(('.xlsx','.csv','.tsv','.xls','.zip')) and line[2]<55e6):
     rows.append(obtain(line))
  except Exception as e:print(t,str(e)[:80])
 save(pd.DataFrame(rows,columns=['ref','clave','bytes','url','sha256']),'vgf_fuentes2')
if __name__=='__main__':material()
