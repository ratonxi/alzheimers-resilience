from suplementos import *
def extra(k,x):
 return public('PMC'+str(k)+'__'+x,pmc(str(k)).rsplit('/',1)[0]+'/'+x,limit=300000000,wait=65)
def task(t):
 k,x=t
 try:return extra(k,x).stat().st_size
 except Exception as e:print(k,x,str(e)[:110],flush=True);return 0
def new(k,j=0):
 name=excel(str(k))[j]
 from python_calamine import CalamineWorkbook
 return CalamineWorkbook.from_path(str(extra(k,name)))
if __name__=='__main__':
 pairs=[(k,v) for k in sys.argv[1:] for v in excel(k)]
 with cf.ThreadPoolExecutor(4) as ex:ok=list(ex.map(task,pairs))
 print('XLSX',len(ok),ok.count(0),'ausentes',sum(ok),'bytes',flush=True)
