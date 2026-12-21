from pride_serie import *
def tabla():
 k='061887';src=files(k)['output.tsv'];fn=ident(k)+'_output.tsv'
 p=C/fn;tmp=C/(fn+'.parcial'); log=C/(fn+'.origen.tsv')
 if p.exists():return public(fn,src,limit=2180000000,root=C)
 with DataRange(src) as http:
  assert http.size==1947105820
  n=tmp.stat().st_size if tmp.exists() else 0
  if n:
   assert n<=http.size
   with tmp.open('rb') as f:
    assert f.read(64)==http.bytes0
    f.seek(max(0,n-8192));assert f.read()==http.fetch(max(0,n-8192),n)
  step=16*2**20
  print('Recibido',n,'total',http.size,flush=True)
  with tmp.open('ab') as f:
   for j,pos in enumerate(range(n,http.size,step)):
    b=http.fetch(pos,min(pos+step,http.size));assert f.tell()==pos
    f.write(b)
    if j%16==0:print(f.tell(),flush=True)
  assert tmp.stat().st_size==http.size
  sha=digest(tmp);tmp.replace(p)
  save_rows(log,[['fichero','bytes','sha256','origen'],[fn,p.stat().st_size,sha,src]])
  print('sha256',sha,flush=True);return p
if __name__=='__main__':tabla()
