"""Extensión con pares de referencia, coordenadas hg38 de Ensembl, cCRE y signos por serie."""
from r84_gen_afinidad import *
import r84_gen_ld_fuente as ld
from r84_liu import nearest,intervals,LOC,tabfiles,table
from r84_gen_origen import hashlib
import re
import time
def lock():
    markers=set(['rs2571244','rs2571221','rs2571218','rs12607645','rs62094880','rs56737983','rs58756176','rs12306481','rs138359681','rs139089295'])
    for k in SETS:
        z=packet(k)
        markers.update(z.loc[(z.principal|z.principal_clinica)&z.seleccion,'variant_id'].to_list())
        markers.add(SETS[k][2])
    return sorted(t for t in markers if re.fullmatch(r'rs\d+',t))
def load_ld(markers):
    ld.root=G/'ld_extensas';ld.root.mkdir(exist_ok=True)
    links=[];summary=[];positions=set()
    for rs in markers:
        prev=G/'ld_vecinas'/('local_'+rs+'.json')
        name='local_'+rs
        url='ld/human/'+rs+'/'+ld.pop+'?r2=0.01;window_size=500'
        if prev.exists():
            q=json.loads(prev.read_bytes())
            assert q['url']==ld.prefix+url
            data=q['result'];f=prev
        else:
            data=ld.ask(name,url)
            f=ld.root/(name+'.json')
        doc=json.loads(f.read_text())
        ok=isinstance(data,list)
        summary.append(dict(marcador=rs,url=doc['url'],fecha=doc['fecha'],http=doc['http'],sha256=hash0(f,'sha256'),pares=len(data)if ok else np.nan))
        positions.add(rs)
        if not ok:continue
        for r in data:
            assert r['population_name']==ld.pop
            a,b=r['variation1'],r['variation2'];assert rs in (a,b)
            other=b if a==rs else a
            val=float(r['r2'])
            if other in markers or val>=.8:
                links.append(dict(indice=rs,otro=other,r2=val,marcador=other in markers))
                if re.fullmatch(r'rs\d+',other):positions.add(other)
        print(rs,len(data),len(positions),flush=True)
    df=pd.DataFrame(links)
    for (x,y),t in df[df.marcador].groupby(['indice','otro']):
        z=df[df.indice.eq(y)&df.otro.eq(x)]
        if len(z):np.testing.assert_allclose(z.r2.mean(),t.r2.mean(),atol=1.e-5)
    emit(OUT,'ld_amplio_pares',df)
    emit(OUT,'ld_amplio_fuentes',summary)
    return sorted(positions),df
def getmap(ids):
    results=[];summ=[]
    for i in range(0,len(ids),160):
        page=ids[i:i+160]
        code='m_'+hashlib.sha256(' '.join(page).encode()).hexdigest()[:16]
        result=ld.ask(code,'variation/human/',page)
        f=ld.root/(code+'.json')
        doc=json.loads(f.read_text())
        assert isinstance(result,dict)and not 'error'in result
        summ.append(dict(pagina=code,url=doc['url'],fecha=doc['fecha'],http=doc['http'],sha256=hash0(f,'sha256'),pedidos=len(page),recibidos=len(result)))
        for rs in page:
            v=result.get(rs,{})
            mappings=[x for x in v.get('mappings',[]) if x.get('assembly_name')=='GRCh38'and str(x.get('seq_region_name'))in ['12','18','2','6','7']]
            hit=[x for x in mappings if x['start']==x['end']and re.fullmatch('[ACGT]/[ACGT]',x.get('allele_string',''))]
            row=dict(clave=rs,nombre=v.get('name',''),mapeos=len(mappings),seleccionables=len(hit))
            if len(mappings)==1 and len(hit)==1 and v.get('name')==rs:
                x=hit[0]
                row.update(chr='chr'+str(x['seq_region_name']),lo=x['start']-1,hi=x['start'],alelos=x['allele_string'])
            results.append(row)
    emit(OUT,'ld_amplio_posiciones',results)
    emit(OUT,'ld_amplio_paginas',summ)
    return pd.DataFrame(results)
def localized(q,df,indices):
    p=q[q.chr.notna()].copy().reset_index(drop=True)
    p['lo']=p.lo.astype(np.int64);p['hi']=p.hi.astype(np.int64)
    p['principal']=p.clave.isin(indices)
    p['marcadores']=p.clave.map(df[df.r2.ge(.8)].groupby('otro').indice.agg(lambda x:','.join(sorted(set(x)))))
    ref=table('liu_fuentes')
    rows=[]
    for prefix,f in tabfiles(ref,'03'):
        d=intervals(f)
        v=nearest(p,d)
        t=pd.concat([p,v],axis=1)
        t['clase']=f.stem;t['n_elementos']=len(d)
        rows.append(t)
    all0=pd.concat(rows,ignore_index=True)
    consensus=all0[all0.clase.eq('Union_PeakSet')]
    print('Marcadores únicos',len(p),len(q),'contienen pico',consensus.solape.sum(),flush=True)
    emit(OUT,'ld_amplio_chicago',all0)
    full=[]
    for k in SETS:
        z=packet(k)
        g=z[z.seleccion&z.variant_id.isin(p.clave)].copy()
        match=g.merge(p,left_on='variant_id',right_on='clave',suffixes=['','_ens'],validate='m:1')
        match['coords']=match.chr.eq(match.chr_ens)&match.pos.eq(match.hi)
        match['bases']=[set(s.split('/'))==set([a,b]) for a,b,s in zip(match.ref,match.alt,match.alelos,strict=True)]
        match['bloque']=k
        full.append(match)
    data=pd.concat(full,ignore_index=True)
    print('Alineados',len(data),data.coords.sum(),data.bases.sum(),flush=True)
    emit(OUT,'ld_amplio_equivalencia',data.drop(columns=['mismo_signo','discordante']))
if __name__=='__main__':
    markers=lock();ids,df=load_ld(markers)
    q=getmap(ids)
    localized(q,df,markers)
