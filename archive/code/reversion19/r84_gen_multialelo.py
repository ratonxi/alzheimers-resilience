"""Comprobación posicional de la LD. Separar localización, alelos y cobertura, incluidos SNV con varios alelos."""
from r84_gen_amplio import *
def sniff():
    gd=G/'ld_extensas'
    query=table('ld_amplio_posiciones')
    data={}
    for name in table('ld_amplio_paginas').itertuples():
        path=gd/(name.pagina+'.json')
        assert hash0(path,'sha256')==name.sha256
        data.update(json.loads(path.read_text())['result'])
    assert set(data)<=set(query.clave)
    results=[]
    for rs in query.clave:
        v=data.get(rs,{})
        m=[a for a in v.get('mappings',[])if a.get('assembly_name')=='GRCh38'and str(a.get('seq_region_name'))in ['12','18','2','6','7']]
        h=[a for a in m if a['start']==a['end']and re.fullmatch('[ACGT](?:/[ACGT])+',a.get('allele_string',''))]
        row=dict(clave=rs,nombre=v.get('name',''),mapeos=len(m),seleccionables=len(h))
        if len(h)==len(m)==1 and v.get('name')==rs:
            x=h[0]
            row.update(chr='chr'+str(x['seq_region_name']),lo=x['start']-1,hi=x['start'],alelos=x['allele_string'],n_alelos=len(x['allele_string'].split('/')))
        results.append(row)
    q=pd.DataFrame(results)
    orig=query[query.chr.notna()].merge(q,on=['clave','nombre','chr','lo','hi','alelos'],validate='one_to_one')
    assert len(orig)==query.chr.notna().sum()
    emit(OUT,'ld_snv_posiciones',q)
    p=q[q.chr.notna()].copy().reset_index(drop=True)
    p['lo']=p.lo.astype(np.int64);p['hi']=p.hi.astype(np.int64)
    ref=table('liu_fuentes')
    rows=[]
    for _,f in tabfiles(ref,'03'):
        d=intervals(f)
        t=pd.concat([p,nearest(p,d)],axis=1)
        t['clase']=f.stem;t['n_elementos']=len(d)
        rows.append(t)
    info=pd.concat(rows,ignore_index=True)
    emit(OUT,'ld_snv_chicago',info)
    d=table('ld_amplio_pares')
    ix=table('ld_amplio_fuentes').marcador
    k=pd.concat([pd.DataFrame(dict(indice=ix,otro=ix,r2=1.,marcador=True)),d[d.r2.ge(.8)]],ignore_index=True)
    assert not k.duplicated(['indice','otro']).any()
    pairs=k.merge(info,how='left',left_on='otro',right_on='clave',validate='m:m')
    b=pairs[pairs.clase.notna()].copy()
    b['otro_snv']=b.indice.ne(b.otro)
    b['coincide']=b.otro_snv&b.solape.eq(True)
    b['coincide_bialelico']=b.coincide&b.n_alelos.eq(2)
    b['coincide_mismo']=~b.otro_snv&b.solape.eq(True)
    agg=b.groupby(['indice','clase'],as_index=False).agg(otros=('otro_snv','sum'),solape_otro=('coincide','sum'),
        bialelico=('coincide_bialelico','sum'),solape_indice=('coincide_mismo','sum'))
    agg['consultados']=agg.indice.map(k.groupby('indice').size())
    emit(OUT,'ld_snv_cobertura',agg)
    full=[]
    for key in SETS:
        z=packet(key)
        g=z[z.seleccion&z.variant_id.isin(p.clave)].copy()
        match=g.merge(p,left_on='variant_id',right_on='clave',suffixes=['','_ens'],validate='m:1')
        match['coords']=match.chr.eq(match.chr_ens)&match.pos.eq(match.hi)
        match['bases']=[set(s.split('/'))>=set([a,b]) for a,b,s in zip(match.ref,match.alt,match.alelos,strict=True)]
        match['exclusivo']=match.bases&match.n_alelos.eq(2)
        match['bloque']=key
        full.append(match)
    data=pd.concat(full,ignore_index=True)
    fields=['bloque','gen','variant_id','pos','chr','alelos','n_alelos','ref','alt','Allele','coords','bases','exclusivo','par_gwas','recuperado']
    emit(OUT,'ld_snv_equivalencia',data[fields])
    print('SNV',len(p),len(q),'alineados',len(data),data.coords.sum(),data.bases.sum(),'exclusivos',data.exclusivo.sum())
    print(agg[agg.indice.isin(['rs2571244','rs2571221','rs2571218','rs12306481'])&agg.clase.isin(['Union_PeakSet','Exc_L6b'])].to_string(index=False))
if __name__=='__main__':sniff()
