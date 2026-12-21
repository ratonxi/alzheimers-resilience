"""Pure Python check of the achievable ratio bounds by integer dynamic programming (no scientific libraries)."""
import csv,itertools,random,sys,math
from fractions import Fraction
from pathlib import Path
from collections import defaultdict
def read(p):
 with open(p,encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f,delimiter='\t'))
def check(pairs):
 # For each attainable total Z (apparent novelties without an event in the longer initial session),
 # keep the minimum and maximum possible totals of short-window appearances.
 states={0:(0,0)}
 for opts in pairs:
  new={}
  for a,(l,h) in states.items():
   for z,lo,hi in opts:
    assert hi>=lo>=z>=0
    x=lo+l;y=hi+h;k=z+a
    if k in new:x,y=min(x,new[k][0]),max(y,new[k][1])
    new[k]=x,y
  states=new
 ratios=[Fraction(n-z,n) for z,ext in states.items() for n in ext if n>0]
 return (min(ratios),max(ratios)) if ratios else (None,None)
def brute(pairs):
 ratios=[]
 for k in itertools.product(*pairs):
  z=sum(r[0] for r in k)
  for n in map(sum,itertools.product(*(r[1:] for r in k))):
   if n:ratios.append(Fraction(n-z,n))
 return (min(ratios),max(ratios)) if ratios else (None,None)
def test():
 rnd=random.Random(10638)
 for _ in range(500):
  q=[]
  for i in range(rnd.randint(1,4)):
   opts=[]
   for j in range(rnd.randint(1,4)):
    s=rnd.randrange(5);lo=s+rnd.randrange(8);opts.append((s,lo,lo+rnd.randrange(8)))
   q.append(opts)
  assert check(q)==brute(q)
def group(an,ad,mk):
 return ['todos',('5xFAD' if ad else 'WT'),('5xFAD' if ad else 'WT')+('_MK' if mk else '_veh')]
def verify(root):
 test()
 totals=0
 for u in ['OF','CPFE','MOF','EOF']:
  def rd(t):return read(root/('ca1_ct_'+u+'_'+t+'.tsv'))
  chars={r['raton']:group(r['raton'],int(r['ad']),int(r['mk'])) for r in rd('sesiones')}
  w=rd('prueba')
  fx=defaultdict(list)
  for r in rd('frontera'):fx[r['par'],r['universo'],r['raton']].append(tuple(int(r[k]) for k in ['sin_evento','lo','hi']))
  cases={(r['par'],r['universo'],r['raton']):r for r in rd('casos')}
  for row in rd('grupos'):
   tag=row['par'],row['universo'],row['grupo']
   animals=[m for m,v in chars.items() if tag[2] in v]
   pairs=[fx[tag[0],tag[1],m] for m in animals]
   assert len(animals)==int(row['animales']) and all(pairs)
   for k in ['aparentes','ya_activas','sin_evento','parejas','total_solo_final']:
    assert sum(int(cases[tag[0],tag[1],m][k]) for m in animals)==int(row[k])
   for ext,val in zip(('min','max'),check(pairs)):
    totals+=1
    if val is None:assert row['pct_'+ext]=='';continue
    q=[r for r in w if (r['par'],r['universo'],r['grupo'],r['extremo'])==tag+(ext,)]
    assert sorted(r['raton'] for r in q)==sorted(animals)
    numer=sum(int(r['ya']) for r in q);den=sum(int(r['total']) for r in q)
    assert int(row['num_'+ext])==numer and int(row['den_'+ext])==den
    assert Fraction(numer,den)==val and math.isclose(100*float(val),float(row['pct_'+ext]),abs_tol=1.e-10)
    for r in q:
     n=int(r['total']);z=n-int(r['ya']);a=r['raton']
     assert any(z==zz and (n in (l,h) or (val==1 and l<=n<=h)) for zz,l,h in fx[tag[0],tag[1],a]),(tag,ext,val,n,z,a,fx[tag[0],tag[1],a])
  print(u,len(rd('grupos')))
 print('500 brute-force checks,',totals,'certified bounds')
if __name__=='__main__':verify(Path(sys.argv[1]))
