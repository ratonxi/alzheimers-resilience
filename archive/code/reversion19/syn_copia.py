from depositos import *
def main():
 k='5523860'
 f=[x for x in zen(k) if '_hSyn_' in x[0] and x[0].endswith('.txt')]
 f.sort(key=lambda i: (i[0].split('_')[4] not in ('BA9','Hipp','DLCau'),'2019' not in i[0],i[1]))
 def one(j):
  for n in range(3):
   name,siz,url,h=j
   try:
    p=public((k[:7]+'_'+name).replace(' ','_'),url,limit=450_000_000,root=C,md5=h,wait=180)
    assert p.stat().st_size==siz
    return True
   except Exception as e:
    if n==2:print('Intentos agotados',f.index(j),type(e).__name__,flush=True)
    else: time.sleep(10+25*n)
  return False
 with cf.ThreadPoolExecutor(2) as ex:
  actual=0
  for i,q in enumerate(ex.map(one,f)):
   actual+=q
   if i%10==0:print(i+1,actual,flush=True)
 print('Total',len(f),actual);assert actual==len(f)
if __name__=='__main__':main()
