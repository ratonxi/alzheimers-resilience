"""Independent, integer-only enumeration of candidate denominators, via dynamic programming.
No unit assignments exported. A consistency bound is not a classification of missing units."""
from tau73_meftah import F,NAME,raw,out
from collections import Counter
import openpyxl
from fractions import Fraction
def parse(t):
 a=list(t.values)
 i0=next(i for i,r in enumerate(a)if any(c is not None for c in r))
 j0=next(j for j in range(len(a[i0]))if any(r[j] is not None for r in a))
 return [r[j0:] for r in a[i0+2:]]
def solve0(t,key,limit=948):
 d={}
 for r in t:
  rat=r[0];tag=r[1].endswith('+/-');p=[int(round(v*10000))for v in r[2:5]]
  assert all(abs(q-z*10000)<1.e-7 for q,z in zip(p,r[2:5]))
  variants=[]
  for n in range(key[rat],limit+1):
   vals=[(n*v+5000)//10000 for v in p]
   if sum(vals)!=n:continue
   if all(2*abs(u*10000-n*v)<=n for u,v in zip(vals,p)):variants.append(n)
  d[rat]=(tag,variants)
 return d
def build(d,r,m):
 z={0:(1,Fraction(0),Fraction(0))}
 for k,(g,q)in d.items():
  b={}
  for n0,(count,ap,wt)in z.items():
   for n in q:
    if n0+n>948:break
    th=min(Fraction(1),Fraction(r[k]+m[k],n))
    cnt,u,v=b.get(n0+n,(0,Fraction(-1),Fraction(-1)))
    b[n0+n]=(cnt+count,max(u,ap+th*int(g)),max(v,wt+th*int(not g)))
  z=b
 return z[948]
def run():
 raw()
 w=openpyxl.load_workbook(F/NAME,data_only=True,read_only=True)
 q=parse(w.worksheets[5])[:16]
 v=parse(w.worksheets[6]);y=parse(w.worksheets[12])
 r=Counter(a[0]for a in v if a[0]);m=Counter(a[7]for a in v if a[7])
 ns=[Counter(p[j]for p in y if p[j])for j in [1,8,15,23]]
 assert sum(r.values())==359 and sum(m.values())==314
 tests=[]
 for lab,series,goal in [('fig_7',[r,m],355),('fig7_y_S5',[r,m]+ns,1)]:
  key={a[0]:max(s[a[0]]for s in series)for a in q}
  n,f,t=build(solve0(q,key),r,m)
  assert n==goal and f/7<Fraction(7835,10000) and t/9<Fraction(7765,10000)
  tests.append(dict(datos=lab,soluciones=n,techo_ap=float(f/7),techo_wt=float(t/9)))
 w.close()
 out(tests,'meftah_entera');print(tests)
if __name__=='__main__':run()
