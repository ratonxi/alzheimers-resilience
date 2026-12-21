from pmc_abierto import *
from comun import *
def material():
 urls=['PMC'+p for p in '10524948 13837138 10080684 12229143 8027124'.split()]
 rows=[]
 for t in urls:
  try:
   items=scan(t);print(t,len(items),[(Path(k).name,n) for _,k,n,u in items][:16],flush=True)
   for line in items:
    if line[1].endswith('.xml') or (t in ['PMC13837138','PMC10524948','PMC10080684'] and line[1].endswith(('.xlsx','.csv','.tsv')) and line[2]<80e6):
     rows.append(obtain(line))
  except Exception as e:print(t,str(e)[:80])
 save(pd.DataFrame(rows,columns=['ref','clave','bytes','url','sha256']),'vgf_fuentes')
if __name__=='__main__':material()
