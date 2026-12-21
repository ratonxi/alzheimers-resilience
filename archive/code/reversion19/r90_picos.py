"""Presencia de picos reproducibles en H1. Sin comparar la altura entre bibliotecas."""
from r90_cultivo import *
def verify196854():
    m=meta(196854)
    rows=m['Sample_characteristics_ch1']
    desc=m['Sample_data_processing']
    assert any('hg38'in k[0]for k in desc)
    classes=next(v for v in rows if v[0].startswith('cell type:'))
    times=next(v for v in rows if v[0].startswith('timepoint'))
    x=[]
    labels={'Ngn2':'glutamatergic','AD':'GABAergic'}
    for nm,cl,ti in zip(m['Sample_title'][0],classes,times,strict=True):
        base,kind,t,repeat=nm.split('_')
        assert base=='H1' and labels[kind]in cl
        clock=int(ti.split(': ')[1])
        assert t=={0:'0h',30:'45min',90:'90min'}[clock]
        x.append(dict(linea=base,abreviatura=kind,clase=cl.split(': ')[1],tiempo_titulo=t,minutos_ficha=clock,repeticion=repeat))
    assert len(x)==18
    emit90('bed_tiempos',x)
def records():
    verify196854()
    files=sorted((ROOT90/'196854').glob('*.bed.gz'))
    assert len(files)==6
    loc=sites()
    _,probes,u,v=layout()
    nm={s:k for k,s in probes.items()}
    for f in files:
        kind=f.name.split('_')[1]
        tim=int(f.name.split('_')[2].split('min')[0])
        assert tim in [0,30,90]and kind in ['Ngn2','AD']
        src=json.loads(f.with_suffix(f.suffix+'.origen.json').read_bytes())
        assert hexdig(f)==src['sha256']
        df=pd.read_csv(f,sep='\t',names=['chr','lo','hi','name','score','strand','signal','lP','lQ','summit'])
        assert len(df)>5000 and (df.hi>df.lo).all()
        df['point']=df.lo+df.summit
        df['valid']=df.summit.ge(0)&df.point.lt(df.hi)
        chunks={k:g for k,g in df.groupby('chr',observed=True)}
        for id0,r in loc.iterrows():
            d=chunks[r.chr]
            near=np.maximum(np.maximum(r.lo-d.hi,d.lo-r.hi),0)
            x=d[d.lo.lt(r.hi)&d.hi.gt(r.lo)].copy()
            bp=0;end=r.lo
            for el in x.sort_values('lo').itertuples():
                start=max(end,el.lo)
                if start<min(el.hi,r.hi):bp+=min(el.hi,r.hi)-start
                end=max(end,el.hi)
            assert 0<=bp<=r.hi-r.lo
            summit=x.valid&x.point.ge(r.lo)&x.point.lt(r.hi)
            name=nm.get(id0,id0 if id0.startswith('VGF_')else'')
            yield dict(clase='GABA'if kind=='AD'else'Glu',tiempo_ficha=tim,tiempo_titulo={0:0,30:45,90:90}[tim],
                       picos=len(df),sitio=id0,etiqueta=name,externo=id0 in u,frecuencia=id0 in v,chr=r.chr,lo=r.lo,hi=r.hi,
                       cruzan=len(x),bases=bp,fraccion=bp/(r.hi-r.lo),cumbres=summit.sum(),distancia=int(near.min()),sha256=src['sha256'])
def runbed():
    x=pd.DataFrame(records())
    assert len(x)==6*len(sites())
    y=x.loc[x.etiqueta.ne('')]
    assert len(y)==48
    emit90('bed_picos',x)
    z=[]
    for (a,b),s in x.groupby(['clase','tiempo_ficha']):
        for k,r in [('externo',s[s.externo]),('frecuencia',s[s.frecuencia])]:
            z.append(dict(clase=a,minutos=b,control=k,referencias=len(r),presentes=r.bases.gt(0).sum(),proporcion=r.bases.gt(0).mean(),media=r.fraccion.mean(),con_cumbre=r.cumbres.gt(0).sum()))
    emit90('bed_cobertura',z)
    print(y.pivot(index='etiqueta',columns=['clase','tiempo_ficha'],values='bases').to_string(),flush=True)
if __name__=='__main__':runbed()
