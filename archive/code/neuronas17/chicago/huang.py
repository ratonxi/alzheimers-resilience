"""Cobertura de los 26 genes de Seattle en módulos de Huang. Solo metadatos de módulos."""
from preparar import *
import openpyxl,gzip,requests
UNIPROT='https://rest.uniprot.org/uniprotkb/stream?format=tsv&fields=accession,id,gene_primary&query=%28organism_id%3A9606%29%20AND%20%28reviewed%3Atrue%29'
up=base/'uniprot_humano.tsv'
if not up.exists():
    r=requests.get(UNIPROT,timeout=75);r.raise_for_status()
    assert r.content.startswith(b'Entry\tEntry Name\tGene Names (primary)') and b'_HUMAN' in r.content
    up.write_bytes(r.content)
    print('Versión UniProt',r.headers.get('x-uniprot-release'))
hp=b/'ndan/originales/41467_2023_38376_MOESM3_ESM.xlsx'
seap=base.parent/'resultados/principal.tsv'
vpath=base.parent/'resultados/vias.tsv.gz'
with gzip.open(vpath,'rt',encoding='utf-8-sig')as f:
    target,=[r for r in csv.DictReader(f,delimiter='\t')if r['nombre']=='REACTOME_TRIGLYCERIDE_METABOLISM']
genes=target['genes'].split(',')
sea={norm(r['gen'])for r in leer(seap)}
assert len(set(genes))==26 and all(g in sea for g in genes)
u=leer(up)
gene_by_name={r['Entry Name'].removesuffix('_HUMAN'):norm(r['Gene Names (primary)'])for r in u}
assert len(gene_by_name)==len(u)
wb=openpyxl.load_workbook(hp,read_only=True,data_only=True)
sheet=list(wb['Figure 4a'].values)[10:]
modules={str(row[0]):int(row[1]) for row in sheet}
assert len(modules)==len(sheet)==3964
codes=sorted(set(modules.values()))
assert all('ME'+str(i) in list(wb['Figure S19'].values)[1] for i in codes)
wb.close()
accessions={r['Entry Name'].removesuffix('_HUMAN'):r['Entry'] for r in u}
originals={r['Entry Name'].removesuffix('_HUMAN'):r['Gene Names (primary)'] for r in u}
linked=collections.defaultdict(list)
raw=[]
for i,row in enumerate(sheet,11):
    tag,m,color=str(row[0]),int(row[1]),row[2]
    symbol=gene_by_name.get(tag,'')
    primary=originals.get(tag,'')
    if tag not in gene_by_name:flag='sin_entrada'
    elif not symbol:flag='sin_gen_primario'
    elif not re.fullmatch(r'[A-Z][A-Z0-9._-]*',symbol):flag='varios_genes_o_simbolo_no_resuelto'
    else:
        flag='univoco'
        linked[symbol].append(m)
    raw.append(dict(fila_Fig4a=i,mnemonico=tag,modulo='ME'+str(m),color=color,acceso=accessions.get(tag,''),
                    primario_UniProt=primary,candidato=symbol if flag=='univoco' else '',estado=flag,gen=''))
for row in raw:
    g=row['candidato']
    if g and len(linked[g])>1:
        row['estado']='varios_modulos' if len(set(linked[g]))>1 else 'varias_entradas_mismo_modulo'
    elif g:
        row['gen']=g
assert len(raw)==3964 and sum(bool(r['gen']) for r in raw)==len({r['gen'] for r in raw if r['gen']})
escribir('huang_mnemonicos.tsv',raw)
keep=sorted((r for r in raw if r['gen']),key=lambda r:(r['modulo'],r['gen']))
escribir('huang_modulos.tsv',keep,'gen modulo color mnemonico acceso fila_Fig4a primario_UniProt'.split())
definite={r['gen']:int(r['modulo'][2:])for r in keep}
print('Estados',collections.Counter(r['estado'] for r in raw))
print('Duplicados',[(g,v) for g,v in linked.items() if len(v)>1])
print('Módulos',collections.Counter(definite.values()))
out=[]
for g in genes:
    rec,=[r for r in u if norm(r['Gene Names (primary)'])==g]
    tag=rec['Entry Name'].removesuffix('_HUMAN')
    out.append(dict(gen=g,UniProt=rec['Entry'],etiqueta=tag,modulo_definicion=('ME'+str(definite[g]) if g in definite else ''),
                    fila_Fig4a=next((i for i,row in enumerate(sheet,11)if str(row[0])==tag),'')))
escribir('huang_26.tsv',out)
print('Cobertura',collections.Counter(r['modulo_definicion']for r in out))
stats_out=[]
for label,universe in [('definicion',set(definite)),('en_Seattle',set(definite)&sea)]:
    N=len(universe);k=len(set(genes)&universe)
    tests=[]
    for c in codes:
        inmodule={g for g in universe if definite[g]==c}
        found=set(genes)&inmodule
        p=stats.hypergeom.sf(len(found)-1,N,len(inmodule),k)
        tests.append(dict(fondo=label,modulo='ME'+str(c),fondo_n=N,en_modulo=len(inmodule),via_cubiertos=k,comunes=len(found),
                          esperados=len(inmodule)*k/N,p_cola=float(p),genes=','.join(sorted(found))))
    for row,q in zip(tests,stats.false_discovery_control([d['p_cola'] for d in tests])):
        row['q_9_modulos']=float(q)
        stats_out.append(row)
    print('mínimo',min(tests,key=lambda z:z['p_cola']))
escribir('huang_enriquecimiento.tsv',stats_out)
items=[entra(p)for p in (up,hp,seap,vpath)]
items[0]['url']=UNIPROT
items[1]['url']='https://pmc.ncbi.nlm.nih.gov/articles/PMC10182086/'
escribir('huang_fuentes.tsv',items)
