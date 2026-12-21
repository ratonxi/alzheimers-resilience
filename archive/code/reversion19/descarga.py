from depositos import *
items=[(ED_IDS[0],'.'),(ED_IDS[1],'.'),(ED_IDS[2],'spreadsheets'),(ED_IDS[3],'[.](csv|Rmd|xlsx|txt)$'),('5523860','tables.zip|README.xlsx'),('5606203','MIBI'),('4608775','[.]pzfx'),('10891892','data.zip|README.md'),('4969716','[.]xls|Poisson_Human')]
def trydo(item):
 k,pat=item
 try:
  o=pick(k,pat,limit=1_000_000_000);print(k[:7],len(o),sum(i.stat().st_size for i in o),flush=True)
 except Exception as e: print(k[:7],str(e)[:250],flush=True)
if __name__=='__main__':
 with cf.ThreadPoolExecutor(4) as ex:list(ex.map(trydo,items))
