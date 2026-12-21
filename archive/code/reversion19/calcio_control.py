"""Independent arithmetic and exhaustive ranking check, Python standard library only."""
import argparse, csv, io, json, math, statistics as st
from itertools import permutations,combinations,product
from zipfile import ZipFile
from pathlib import Path
from bisect import bisect_left,bisect_right

def from_raw(path,fig,key):
 with ZipFile(path/f'18623500__Figure_{fig}.prism') as z:
  sheets=[json.loads(z.read(n)) for n in z.namelist() if n.startswith('data/sheets/') and n.endswith('.json')]
  tab,=[a['table'] for a in sheets if a['title']=='Figure '+key]
  labels=[]
  for u in tab['dataSets']:
   t=json.loads(z.read('data/sets/'+u+'.json')) if 'data/sets/'+u+'.json' in z.namelist() else json.loads(z.read('data/sets/'+u+'/content.json'))
   v=t.get('title','')
   labels.append((v.get('string','') if isinstance(v,dict) else v).replace('\r',' ').strip())
  f='data/tables/'+tab['uid']+'/data.csv'
  raw=list(csv.reader(io.StringIO(z.read(f).decode('utf-8-sig'))))
  start=int('rowTitlesDataSet' in tab)
  return {k:[float(r[i]) for r in raw if len(r)>i and r[i].strip()] for i,k in enumerate(labels,start) if k}
def div(x,y):return [a/b for a,b in zip(x,y,strict=True)]
def gm(x):return math.prod(x)**(1/len(x))
def avg(x):return st.fmean(x)
def delta(x):return [a-b for a,b in zip(x['Posttreatment'],x['Baseline'],strict=True)]
def series(x):return x['Baseline'],x['Posttreatment']
def two(x,y):
 m=len(x);n=len(y)
 z=x+y
 actual=abs(avg(x)-avg(y))
 ds=[sum(v) for v in combinations(z,m)]
 return sum(abs(t/m-(sum(z)-t)/n)>=actual-1.e-10 for t in ds)/len(ds)
def summary(x,y):
 # Decompose sum of the first group's label assignments over two independently permuted rows.
 m=len(x[0]);n=len(y[0]);total=m+n
 nx=math.comb(total,m)
 mu=avg(x[0])-avg(y[0])
 sx=sum(x[0])+sum(y[0])
 lower=(sx/n-abs(mu))*m*n/total+1.e-10
 upper=(sx/n+abs(mu))*m*n/total-1.e-10
 def pools(a):
  t=len(a[0])
  return [[sorted(sum(h) for h in combinations(row,k)) for row in a] for k in range(t+1)]
 u=pools(x);v=pools(y)
 results=[0]*(len(x)*len(y))
 for k in range(max(0,m-n),m+1):
  for i,t in enumerate(u[k]):
   for j,w in enumerate(v[m-k]):
    results[i*len(y)+j]+=sum(bisect_right(w,lower-a)+len(w)-bisect_left(w,upper-a) for a in t)
 assert math.isclose(two(x[0],y[0]),results[0]/nx)
 assert math.isclose(two(x[-1],y[-1]),results[-1]/nx)
 return {'matchings':len(results),'permutations':nx,'min':min(results)/nx,'max':max(results)/nx,'geometric':math.exp(mu)}
def run(path):
 x=from_raw(path,5,'5F_Rate');a=from_raw(path,5,'5F_Silent')
 assert set(x)==set(a)=={'Baseline','Posttreatment'}
 f0,f1=series(x)
 p0,p1=([1-t/100 for t in v] for v in series(a))
 gain=gm(f1)/gm(f0)
 obs=gm(p1)/gm(p0)
 rr=math.log(obs,gain)
 raw=[];omit=[];wrong=[]
 for p in permutations(range(4)):
  v0=[p0[i] for i in p];v1=[p1[i] for i in p]
  r0=div(f0,v0);r1=div(f1,v1)
  assert math.isclose(gm(r1)/gm(r0),gain/obs)
  term=[(a1-a0)*(u0+u1)/2 for a0,a1,u0,u1 in zip(v0,v1,r0,r1)]
  raw.append(avg(term)/(avg(f1)-avg(f0)))
  wrong.append(sum(u1<u0 for u0,u1 in zip(r0,r1)))
  for k in combinations(range(4),3):
   omit.append(math.log(math.prod(v1[i]/v0[i] for i in k),math.prod(f1[i]/f0[i] for i in k)))
 stats={'factor_f':gain,'factor_a':obs,'factor_r':gain/obs,'share_log':rr,'min_if_drop':min(omit),'max_if_drop':max(omit),
    'min_share_add':min(raw),'max_share_add':max(raw),'cols_decreasing_r_min':min(wrong),'uniform_poisson_limit':1-(1-avg(p0))**(avg(f1)/avg(f0))}
 for k,v in [('5D','TAU'),('5E','AB')]:
  u=from_raw(path,5,k+'_Rate')
  stats['p_'+v]=two(delta(x),delta(u))
 j=from_raw(path,7,'7B')
 t=from_raw(path,'S7','S7L')
 m=from_raw(path,'S7','S7M')
 h='BACE-I & DOX'
 assert j['WT']==m['Control']
 stats['same']=len(j['WT'])
 stats['min_mismatch']=min(sum(z>l for z,l in zip(j[h],w)) for w in permutations(m[h]))
 def logs(k):
  return [[math.log(a/b) for a,b in zip(j[k],w)] for w in permutations(t[k])]
 stats['density']=summary(logs(h),logs('WT'))
 a=from_raw(path,7,'7D');b=from_raw(path,'S7','S7N')
 def impl(k):
  return [[math.log(s*t/100) for s,t in zip(a[k],w)] for w in permutations(b[k])]
 stats['ca1']=summary(impl('Severe'),impl('Moderate'))
 u=from_raw(path,6,'6F')
 v=from_raw(path,6,'6G')
 def diff(k):return avg(z*z for z in u[k])-avg(z*z for z in v[k])
 stats['contrast_pct']=diff(h)-diff('Untreated')
 stats['high_weight']=sum(z*z for z in sorted(u[h])[-3:])/sum(z*z for z in u[h])
 return stats
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__)
 p.add_argument('folder',type=Path);p.add_argument('--out',type=Path)
 opt=p.parse_args()
 if not __debug__:raise SystemExit('Run without -O')
 v=run(opt.folder);s=json.dumps(v,indent=2,allow_nan=False)
 print(s)
 if opt.out:opt.out.write_text(s+'\n',encoding='utf8')
