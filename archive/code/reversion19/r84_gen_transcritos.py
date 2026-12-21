"""Solo anotaciones publicadas de las coordenadas estudiadas. No se piden datos de individuos."""
from r84_gen_multialelo import *
def annotate():
    ld.root=G/'elementos18';ld.root.mkdir(exist_ok=True)
    records=[];ve=[];ts=[]
    def grab(key,uri,ids=None):
        d=ld.ask(key,uri,ids)
        p=ld.root/(key+'.json');x=json.loads(p.read_bytes())
        records.append(dict(nombre=key,url=x['url'],fecha=x['fecha'],http=x['http'],sha256=hash0(p,'sha256'),identificadores=','.join(ids or [])))
        return d
    pos=['rs2571244','rs2571221','rs2437035','rs2571218','rs12607645','rs62094880']
    ref=grab('version','info/data/')
    print('Referencia',ref,flush=True)
    groups=grab('vep_candidatas','vep/human/id?canonical=1;mane=1;symbol=1',pos)
    print('Tabla de marcadores',len(groups),type(groups),flush=True)
    if not isinstance(groups,list):raise ValueError(str(groups)[:120])
    for elem in groups:
        assert elem['assembly_name']=='GRCh38'and str(elem['seq_region_name'])=='18'
        mark=elem['id']
        assert mark in pos
        meta=dict(clave=mark,chr='chr18',pos=elem['start'],ref=elem['allele_string'],principal=elem['most_severe_consequence'])
        for k in ['transcript','regulatory_feature','motif_feature','intergenic']:
            for t in elem.get(k+'_consequences',[]):
                row=dict(**meta,clase=k,efecto=','.join(t['consequence_terms']),gen=t.get('gene_symbol',''),elemento=t.get('transcript_id',t.get('regulatory_feature_id','')),
                        alelo=t.get('variant_allele',''),biotipo=t.get('biotype',''),canonical=t.get('canonical',''),mane=t.get('mane_select',''),
                        distancia=t.get('distance',''),exon=t.get('exon',''),intronic=t.get('intron',''),cDNA=t.get('cdna_start',''))
                ve.append(row)
    q=pd.DataFrame(ve)
    print('Grupos',q.groupby(['clave','gen','efecto']).size().nlargest(16).to_string(),flush=True)
    for symbol in ['ATP8B1','NEDD4L','ATP8B1-AS1','VGF']:
        u=grab('g_'+symbol.replace('-','_'),'lookup/symbol/homo_sapiens/'+symbol+'?expand=1;mane=1')
        if 'error'in u:print(symbol,'sin anotación',flush=True);continue
        assert u['assembly_name']=='GRCh38'
        for t in u['Transcript']:
            ex=t['Exon']
            left=t['start'];right=t['end']
            assert left==min(x['start']for x in ex)and right==max(x['end']for x in ex)
            strand=t['strand'];tss=left if strand==1 else right
            ff=next(x for x in ex if x['start']<=tss<=x['end'])
            ts.append(dict(gen=symbol,transcrito=t['id'],nombre=t.get('display_name',''),refseq=','.join(k.get('refseq_match','')for k in t.get('MANE',[])),
                 chr='chr'+str(t['seq_region_name']),inicio=left,fin=right,hebra=strand,tss=tss,canonico=t.get('is_canonical',0),
                 biotipo=t['biotype'],primero=ff['start'],ultimo=ff['end'],exones=len(ex)))
    t=pd.DataFrame(ts)
    emit(OUT,'ld_18_transcritos',t);emit(OUT,'ld_18_anotacion',q);emit(OUT,'ld_18_fuentes',records)
    print(t[t.canonico.eq(1)][['gen','transcrito','tss','primero','ultimo','refseq']].to_string(index=False),flush=True)
    print(t[t.gen.eq('ATP8B1')].groupby(['biotipo','tss']).size().nlargest(14).to_string(),flush=True)
if __name__=='__main__':annotate()
