"""Comprobación de señales agrupadas sin perfiles alélicos individuales."""
from r84_tejido import *
import r84_gen_ld_fuente as ld
import collections
def selected():
    a=tabla(OUT/'r84_tejido_coincidencias.tsv')
    paper=tabla(G/'genetica_coeficientes_publicados.tsv')
    d=a[a.mismo_codigo&a.q05].copy()
    p=paper[['SNP','tabla','CHR','BP','meta_P']].copy()
    p['CHR']=p.CHR.astype(int);p['BP']=p.BP.astype(int)
    return d,p
def nearby():
    d,paper=selected()
    pos,pair,p,snp=load()
    first=[];targets=[]
    for r in d.drop_duplicates(['tabla','SNP']).itertuples():
        cx=int(r.chr37);bp=int(r.b37);j=GW.index(r.GWAS)
        where=cx*NA+bp
        idx=np.searchsorted(pos,where)
        assert pos[idx]==where and abs(p[idx,j]/r.meta_P-1.)<.005
        a,b=np.searchsorted(pos,[where-250000,where+250001])
        low=a+np.argmin(p[a:b,j]);best=int(pos[low]%NA)
        lookup=paper[(paper.tabla==r.tabla)&(paper.CHR==cx)&paper.BP.eq(best)]
        assert len(lookup)==1
        g=lookup.iloc[0]
        ids=d[(d.tabla==r.tabla)&(d.SNP==r.SNP)]
        se=np.hypot(r.PET_SE,r.autopsy_SE)
        first.append(dict(tabla=r.tabla,SNP=r.SNP,chr=cx,b37=bp,genes=','.join(sorted(set(ids.gen))),series=','.join(sorted(set(ids.serie))),
            lider=g.SNP,b37_lider=best,n=b-a,min_p=p[low,j],desde_lider=bp-best,auto_b=r.autopsy_B,auto_se=r.autopsy_SE,auto_p=r.autopsy_P,auto_n=r.autopsy_N,
            pet_b=r.PET_B,pet_se=r.PET_SE,pet_p=r.PET_P,pet_n=r.PET_N,mismo_signo=np.sign(r.autopsy_B)==np.sign(r.PET_B),
            p_heterogeneidad=2*stats.norm.sf(abs(r.PET_B-r.autopsy_B)/se),**dict(zip(GW,p[idx],strict=True))))
        targets.extend([r.SNP,g.SNP])
    v=pd.DataFrame(first)
    v['holm_heterogeneidad']=corrected(v.p_heterogeneidad)
    # En el cromosoma 12 dos mínimos coinciden a la precisión publicada. Revisar ambos.
    targets=sorted(set(targets)|{'rs2571244','rs56737983','rs58756176'})
    tables=paper[paper.SNP.isin(targets)].drop_duplicates('SNP').set_index('SNP')
    assert set(targets)==set(tables.index)
    ld.root=G/'ld_vecinas'
    ld.root.mkdir(exist_ok=True)
    records={};files=[]
    for i,rs in enumerate(targets):
        nm='local_'+rs
        data=ld.ask(nm,'ld/human/'+rs+'/'+ld.pop+'?r2=0.01;window_size=500')
        cache=ld.root/(nm+'.json')
        info=ld.json.loads(cache.read_bytes())
        ok=isinstance(data,list)
        files.append(dict(fichero=cache.name,url=info['url'],fecha=info['fecha'],http=info['http'],sha256=hash0(cache,'sha256'),pares=len(data)if ok else np.nan))
        records[rs]={rs:1.}
        if ok:
            for a in data:
                assert a['population_name']==ld.pop and rs in [a['variation1'],a['variation2']]
                other=a['variation2']if a['variation1']==rs else a['variation1']
                records[rs][other]=float(a['r2'])
        print(i,rs,len(records[rs]),flush=True)
    def value(x,y):
        a,b=records[x].get(y),records[y].get(x)
        if a is not None and b is not None:assert abs(a-b)<.00001
        return float(a if a is not None else(b if b is not None else np.nan))
    v['r2_lider']=[value(row.SNP,row.lider)for row in v.itertuples()]
    comp=[]
    for x,y in itertools.combinations(targets,2):
        a=tables.loc[x];b=tables.loc[y]
        if a.CHR!=b.CHR or abs(a.BP-b.BP)>500000:continue
        comp.append(dict(chr=a.CHR,primero=x,segundo=y,distancia=abs(a.BP-b.BP),r2=value(x,y),
                        ambos=y in records[x]and x in records[y]))
    emit(OUT,'vec_gen_2_lideres',v)
    emit(OUT,'vec_gen_2_pares',comp)
    emit(OUT,'vec_gen_2_fuentes',files)
    loci={x:(tables.loc[x,'CHR'],tables.loc[x,'BP'])for x in ['rs2571244','rs56737983']}
    assert loci['rs2571244'][0]==18 and loci['rs56737983'][0]==12
    genes0=tabla(G/'genes_grch37.tsv').set_index('ENSG')
    hit=[]
    for label in ['cis','estratos']:
        z,_=load_file(label)
        z=z[z.chr.isin(['chr18','chr12'])].reset_index(drop=True)
        a=join(z)
        a['gen']=a.ENSG.map(genes0.gen)
        a['inicio']=a.ENSG.map(genes0.inicio)
        a['fin']=a.ENSG.map(genes0.fin)
        for lead,(c,b) in loci.items():
            t=a[a.chr37.eq(c)&a.b37.sub(b).abs().le(1.e6)].copy()
            t['lider']=lead;t['distancia']=t.b37-b
            t['r2_lider']=t.variant_id.map(records[lead])
            t['misma_senal']=t.r2_lider.ge(.8)&t.q05
            t['destacado']=t.gen.isin(['FMNL3','FAIM2','NEDD4L','ATP8B1'])
            hit.append(t)
    h=pd.concat(hit,ignore_index=True)
    emit(OUT,'vec_gen_2_entorno',h.sort_values(['lider','b37','serie','gen']))
    emit(OUT,'vec_gen_2_resumen',h.groupby(['lider','origen']).agg(filas=('gen','size'),distintos=('ENSG','nunique'),con_q05=('q05','sum'),solapes=('misma_senal','sum')).reset_index())
    a=tabla(T/'proteinas.tsv')
    yy=sorted(set(h.loc[h.misma_senal,'gen'].dropna())|{'FMNL3','FAIM2','NEDD4L','ATP8B1','COG3','CEP170'})
    frame=pd.DataFrame(dict(gen=yy))
    emit(OUT,'vec_gen_2_proteinas',frame.merge(a,on='gen',how='left',validate='one_to_one'))
    m,src,narm=[],[],[]
    for name in GROUPS:
        _,u,n=comparison(name,yy)
        m.append(u[u.serie.eq('principal')])
    us=pd.concat(m,ignore_index=True)
    us['holm']=corrected(us.p)
    emit(OUT,'vec_gen_2_seattle',us)
    for d in read_chicago():src.append(d[d.gen.isin(yy)])
    u=pd.concat(src,ignore_index=True)
    u['holm_serie']=holm(u.p_val.where(u.apto,1.),len(yy)*56)
    emit(OUT,'vec_gen_2_chicago',u)
if __name__=='__main__':nearby()
