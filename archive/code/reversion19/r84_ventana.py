"""Peso del pico prefrontal de 1.093 bases sobre los mapas agregados de Seattle."""
import numpy as np
from r75_mapas_segundo import Kent
from r75_mapas import Public,get,need,sha,ranges,which,target,put,pybigtools
from pathlib import Path
import sys
a0=101165142
a1=101166235
def main(ref,dest):
    cached=get(ref,'mapas_areas')
    known={(s['zona'],s['clase'],s['etiqueta']):s['sha256']for s in cached if s['gen']=='VGF'}
    g=next(i for i in get(ref,'genes_bw')if i['gen']=='VGF')
    chrom,l,r=ranges(g);t=int(g['tss'])
    b,e=int(g['a']),int(g['b'])
    need((chrom,t,b,e)==('chr7',101165568,101159531,101171997),'Coordenada')
    need(b<=a0<t<a1<=e and a1-a0==1093,'Inicio del gen')
    rows=[]
    for row in get(ref,'publicos'):
        if not target(row):continue
        with Public(row,ref/'trozos',offline=True)as f:
            k=Kent(f)
            y,n,area=k.read(chrom,l,r)
        with Public(row,ref/'trozos',offline=True)as f:
            with pybigtools.open(f)as w:v=w.values(chrom,l,r,fillna=None)
        np.testing.assert_array_equal(y,v)
        z,c,s=(row[k]for k in ['zona','clase','etiqueta'])
        key=sha(np.ascontiguousarray(y,dtype='<f8').tobytes())
        need(known[z,c,s]==key,'Mapas no reproducidos')
        w=np.nan_to_num(y,nan=0.)[b-l:e-l]
        valid=np.isfinite(y)[b-l:e-l]
        cr=np.r_[0.,np.cumsum(w)]
        n0=a1-a0
        mask=np.arange(len(w))
        inside=(mask>=(a0-b))&(mask<(a1-b))
        require_total=w.sum()
        need(require_total>0,'Sin señal en el intervalo')
        win=(cr[n0:]-cr[:-n0])
        value=w[inside].sum();f=value/require_total
        need(np.isclose(value,win[a0-b],atol=2e-8,rtol=1.e-10),'Suma de la ventana')
        # Ventanas desplazadas, solapadas entre sí, sin interpretación como p-valores.
        rows.append(dict(zona=z,clase=c,etiqueta=s,computar=not(z=='MTG'and s=='1'),sha256=key,
           pico=b,fin=e,inicio_externo=a0,fin_externo=a1,ancho=a1-a0,fraccion_bases=n0/len(w),
           integral=require_total,integral_central=value,cubiertas=int(valid[inside].sum()),fraccion=f,
           enriquecimiento=f*len(w)/n0,rango_porcentaje=100.*np.mean(win<=value+1.e-10),
           centro_maximo_inicio_200=int(np.argmax(cr[200:]-cr[:-200])+100+b),
           maximo_en_ventana=bool(inside[int(np.argmax(cr[200:]-cr[:-200])+100)]),
           combinado_maximo=float(value/win.max())))
    need(len(rows)==32,'Cobertura')
    for s in rows:
        if s['zona']=='MTG'and s['etiqueta']=='1':
            need(any(t['sha256']==s['sha256']and t['clase']==s['clase']and t['etiqueta']=='0'and t['zona']=='MTG'for t in rows),'Posible duplicación')
    put(dest/'r84_ventana_Seattle.tsv',rows)
    for k in sorted(set(r['clase'] for r in rows)):
        q=[r for r in rows if r['clase']==k and r['computar']]
        print(k,len(q),[(j,round(min(r[j]for r in q),3),round(max(r[j]for r in q),3))for j in ('fraccion','enriquecimiento','rango_porcentaje')],sum(u['maximo_en_ventana']for u in q),flush=True)
if __name__=='__main__':main(*map(Path,sys.argv[1:3]))
