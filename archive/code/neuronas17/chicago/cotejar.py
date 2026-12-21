"""Compara símbolos de Seattle y firmas proteicas sin fusionar cohortes ni p."""
from preparar import *
import io,gzip
SEA=base.parent/'resultados'/'principal.tsv'
SIX='NAMPT NMNAT2 SARM1 WWC1 NRN1 SYP'.split()
def cod(x):
    return int(np.sign(float(x))) if x else 0
def acorde(r,z):
    return '' if not cod(r) or not cod(z) else 'si' if cod(r)==cod(z) else 'no'
def distrib(M,K,n):
    if n==0:return np.array([1.])
    mass=stats.hypergeom.pmf(np.arange(n+1),M,K,n)
    assert np.isclose(mass.sum(),1)
    return mass
def concordancia(rows,reg,sens):
    def compatible(t):
        values=[cod(t['d'+k] or (t['med'+k] if sens else '')) for k in reg]
        return int(all(v==cod(t['r']) for v in values)) if all(values) and cod(t['r']) else None
    tests={'analisis':'mediana_si_multiple' if sens else 'univoco',
           'region':'+'.join('BA'+k for k in reg)}
    mass=np.array([1.]);obs=n=M=0;expected=0.
    for sign,suffix in [(1,'pos'),(-1,'neg')]:
        u=[(int(t['puesto'])<=50,compatible(t)) for t in rows if cod(t['r'])==sign]
        u=[(a,b) for a,b in u if b is not None]
        N=len(u);K=sum(v for _,v in u)
        m=sum(a for a,_ in u);k=sum(v for a,v in u if a)
        tests.update({k2+'_'+suffix:v for k2,v in zip(['fondo','aciertos_fondo','medidos_50','aciertos_50'],[N,K,m,k])})
        mass=np.convolve(mass,distrib(N,K,m))
        M+=N;n+=m;obs+=k
        if N:expected+=m*K/N
    assert np.isclose(float(mass@np.arange(len(mass))),expected)
    tests.update(fondo_total=M,medidos_50=n,acuerdos=obs,fraccion=obs/n if n else '',
                 esperados=expected,cola_superior_simbolos=float(mass[obs:].sum()) if n else '')
    return tests
def comparar():
    sea=leer(SEA)
    ps={p['gen']:p for p in leer(base/'proteinas.tsv')}
    assert len({norm(r['gen']) for r in sea})==len(sea)
    sea.sort(key=lambda t:int(t['puesto']))
    assert all(int(r['puesto'])==i for i,r in enumerate(sea,1))
    assert all(float(a['p'])<=float(b['p']) for a,b in zip(sea,sea[1:]))
    assert len(sea)>=50 and float(sea[49]['p'])<float(sea[50]['p'])
    header='puesto gen Ensembl r p q p_maxT estado_BA d6 p6 q6 d37 p37 q37 acuerdo6 acuerdo37 ambas b_yu b_zammit srm2022 srm2025 revisar_zammit'.split()
    joined=[]
    for r in sea:
        g=norm(r['gen'])
        p=ps.get(g,{})
        n=int(p.get('n_BA',0))
        data={**p,**r,'gen':g}
        data['estado_BA']='univoco' if n==1 else ('multiple' if n else 'sin_cobertura')
        for k in ('6','37'):
            for col in ('d','p','q','med'):
                data.setdefault(col+k,'')
            data['acuerdo'+k]=acorde(r['r'],data['d'+k])
        data['ambas']=('si' if data['acuerdo6']==data['acuerdo37']=='si' else 'no') if data['acuerdo6'] and data['acuerdo37'] else ''
        joined.append(data)
    top=joined[:50]
    selected={r['gen']:r for r in joined if r['gen'] in SIX}
    six=[selected[g] for g in SIX]
    escribir('seattle_50.tsv',top,header)
    escribir('seattle_seis.tsv',six,header)
    escribir('seattle_dlpfc.tsv',[r for r in joined if any(r.get(k) for k in ('b_yu','b_zammit','srm2022','srm2025'))],header)
    # El archivo principal conserva el universo completo. El cruce comprimido
    # solo repite las columnas necesarias para reconstruir las dos comparaciones.
    with (base/'seattle_total.tsv.gz').open('wb') as f,gzip.GzipFile(fileobj=f,mode='wb',mtime=0) as g,io.TextIOWrapper(g,encoding='utf-8',newline='') as h:
        w=csv.DictWriter(h,fieldnames='puesto gen Ensembl r estado_BA d6 d37 med6 med37'.split(),extrasaction='ignore',delimiter='\t',lineterminator='\n')
        w.writeheader();w.writerows(joined)
    tests=[concordancia(joined,reg,sens) for sens in (False,True) for reg in [('6','37'),('6',),('37',)]]
    escribir('concordancia.tsv',tests)
    for t in tests:print(t['analisis'],t['region'],t['fondo_total'],t['medidos_50'],t['acuerdos'],t['esperados'],t['cola_superior_simbolos'])
    print('Cobertura top',collections.Counter(t['estado_BA']for t in top))
    print('Seis',[(t['gen'],t['acuerdo6'],t['acuerdo37'])for t in six])
    print('DLPFC top',[(t['gen'],t['b_yu'],t['b_zammit'],t['srm2022'],t['srm2025'])for t in top if any(t.get(k)for k in ('b_yu','b_zammit','srm2022','srm2025'))])
    print('Control direccional de perfiles, r Seattle frente a rangos Hurst')
    for k in ['6','37']:
        vs=np.array([[float(r['r']),float(r['d'+k])] for r in joined if r['d'+k]])
        print('BA'+k,len(vs),np.corrcoef(vs[:,0],stats.rankdata(vs[:,1]))[0,1])
    escribir('fuentes_cotejo.tsv',[entra(p)for p in (SEA,base/'proteinas.tsv',base/'plan.md')])
if __name__=='__main__':comparar()
