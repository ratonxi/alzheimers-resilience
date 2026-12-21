"""Dos CSV de Morgan et al. 2024. Python 3 sin paquetes. Sin datos clínicos de cada persona."""
from pathlib import Path
import csv, io, hashlib, sys, urllib.request, collections
hashes={4:'1dc65946b20c4df49b60bf20aa4b75909485cce9488e139b04622096ab756589',
        5:'24ed231cecc087075465b469913ab569065911f2bf08d66f2e740af606671602'}
def rows(k,p=None):
    f='41598_2024_57104_MOESM'+str(k)+'_ESM.csv'
    if p is None:
        with urllib.request.urlopen('https://pmc-oa-opendata.s3.amazonaws.com/PMC10966065.1/'+f,timeout=60)as resp:
            data=resp.read(6_000_000)
    else:
        file=p/f
        if not file.exists():file=p/('PMC10966065__'+f)
        data=file.read_bytes()
    if hashlib.sha256(data).hexdigest()!=hashes[k]:raise ValueError('Verifique la versión de '+f)
    out=collections.defaultdict(dict)
    for r in csv.DictReader(io.StringIO(data.decode('utf-8-sig'))):
        n=r['FullPeptide']
        key=r['contrasts'].removeprefix('class1') if k==4 else r['term']
        assert key not in out[n]
        out[n][key]=r
    assert len(out)==3696 and all(len(w)==(6 if k==4 else 2) for w in out.values())
    return out
def bh(x):
    order=sorted(x,key=x.get)
    result={}; last=1
    for i in range(len(x),0,-1):
        key=order[i-1]
        last=min(last,len(x)*x[key]/i)
        result[key]=last
    return result
def test(p=None):
    if not __debug__:raise SystemExit('Ejecute el programa sin -O.')
    a,b=rows(4,p),rows(5,p)
    assert a.keys()==b.keys()
    cols=['estimate','std.error','statistic','p.value','padjBH']
    rep=signs=0;dev=derived=0.
    for n,h in a.items():
        rep+=int(all(h['Frail_Dementia'][col]==h['Frail_Resilient'][col] for col in cols))
        def c(key):return float(h[key]['estimate'])
        fr=c('Frail_Control')-c('Resilient_Control')
        signs+=int(fr*c('Frail_Resilient')<0)
        derived=max(derived,abs(fr-(c('Frail_Dementia')-c('Resilient_Dementia'))))
        for group in ['Frail','Resilient']:
            assert abs(c(group+'_Control')-c('Dementia_Control')-c(group+'_Dementia'))<2e-13
        for model in [h,b[n]]:
            adj=bh({k:float(v['p.value']) for k,v in model.items()})
            dev=max(dev,max(abs(adj[k]-float(model[k]['padjBH']))for k in model))
    assert rep==3696 and signs==627 and derived<1e-13 and dev<1e-13
    print('Cinco campos iguales',rep,'cambios de signo',signs,'discrepancia máxima de referencias',derived,'y de BH',dev)
    for tab,key in [(a,'Frail_Control'),(a,'Resilient_Dementia'),(b,'cogn_global_lv'),(b,'gpath')]:
        q=bh({k:float(v[key]['p.value'])for k,v in tab.items()})
        print(key,'BH entre las 3696 formas',sum(v<.05 for v in q.values()))
    for col in ['p.value','padjBH']:
        y=[{n for n,h in a.items() if float(h[k]['padjBH'])<.05 and float(b[n]['cogn_global_lv'][col])<.05}
           for k in ['Frail_Control','Resilient_Dementia']]
        print(col,'F-C',len(y[0]),'R-D',len(y[1]),'distintas',len(y[0]|y[1]),'ambas',[a[n]['Frail_Control']['FullPeptideID']for n in y[0]&y[1]])
if __name__=='__main__':test(Path(sys.argv[1])if len(sys.argv)>1 else None)
