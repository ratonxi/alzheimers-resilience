from r8_distribucion import *
KW={'unbound':r'unbound|\bfree\b|fraction|f,u|Kp\s*,?\s*uu|binding|microdialy|extracellular|interstitial|un-bound',
    'cambio':r'cass?ett|transport(er)?|knock|deficien|co[- ]?admin|pre[- ]?treat|treated|induc|(?:resistant|obese) |disease|overexp|model|diseased|in presence|(^|\W)(?:ko|tg|mdr1|BCRP|P-gp|AD|parkinson|metaboli[tz]e|clog|CSF)(\W|$)|inhibit|deplet|relative to|minus|[%] (?:of |vs )?control|inflammation|infarct|lesion|viral|diabet|fibrosis|injur|infect|tumou?r|cancer|xenograft|implant|transgen|hippocamp|striat|thalam|midbrain|frontal|ventric|cortex|cerebell|hypothala|perfus|cerebrospin|lower limit|spinal|intracerebr|\\-\\/-|−/−|μM\b|[0-9 ]uM\b|nmol/l|nanoparticle|liposo|radio|MBq|labelled|labeled|tracer|activity ratio|lipid micro|PAMPA|in vitro|ex vivo|in silico|simulat|comput|predict|\bimaging\b|slice|dose.normalized|aqueous humour|hemispher|clearance',
    'nivel':r'\b(?:levels?|concentrations?|conc\.?|concn|concs?)\b',
    'numerador':r'\bbrain\b.{0,40}\bplasma\b',
    'plasma':r'\bplasma\b',
    'sangre':r'\bblood\b',
    'inversa':r'\b(?:plasma|blood)\b.{0,60}\bbrain\b',
    'razon':r'\bratio\b|\bpartition(?:ing)? coefficient\b|brain\s*[/\:]\s*(?:blood|plasma)|\bBPR\b',
    'pico':r'\b(?:c[-_ ]?max|peak|maximum|tmax)\b',
    'auc':r'(?:auc|area under)',
    'total':r'\btotal\b',
    'LC':r'\b(?:UP|UH|H)?LC[-/ ]?(?:e?si[-/ ]?)?MS|mass spectro',
    'infusion':r'infus|steady[- ]state',
    'ruta':r'\b(?:po|ip|iv|sc|s\.c|p\.o|i\.v|i\.p)\b|oral|inject|subcutan|intragastric|intra[- ]?peritoneal|gavage|intra[- ]?ven|infus',
    'ambigua':r'\b(?:po|iv|ip|sc)\b.*\b(?:po|iv|ip|sc)\b|percentage|percent|fold.change|dose normal|mean ratio.*(?:drug|vehicle) control|\bvs\.?\b'}
def stage(d):
    x=d.copy()
    for k,p in KW.items():
        p=p.replace('(er)?','(?:er)?').replace('(^|','(?:^|').replace('(\\W|$)','(?:\\W|$)')
        x[k]=x.description.str.contains(p,case=False,na=False)
    x['roedor']=x.assay_organism.isin(['Mus musculus','Rattus norvegicus'])
    x['contexto']=x.roedor&x.assay_type.eq('A')&x.assay_cell_type.isna()&~x.assay_test_type.fillna('').str.contains(r'vitro|vivo/ex|silico',case=False)
    x['exacta']=x.standard_relation.eq('=')&x.standard_units.isna()&x.potential_duplicate.eq(0)&x.data_validity_comment.isna()&x.standard_value.notna()&x.activity_comment.isna()
    x['matriz']=np.select([x.numerador&~x.sangre,x.sangre&~x.plasma&x.description.str.contains(r'\bbrain\b.{0,40}\bblood\b',case=False)],['plasma','sangre'],default='otra')
    x['contexto_ok']=x.contexto&~(x.unbound|x.cambio|x.inversa|x.pico|x.ambigua)&x.razon
    x['BPR']=x.standard_type.eq('BPR')
    x['log']=x.standard_type.isin(['Log BB','logBB'])
    x['positivo']=x.standard_value.gt(0.)
    x['registro']=x.exacta&x.positivo&x.smiles.notna()
    x['cuerpo']='excluir'
    use=x.contexto_ok&~x.log
    plasma=x.matriz.eq('plasma')
    blood=x.matriz.eq('sangre')
    x.loc[use&plasma&x.nivel&~x.auc&x.BPR&x.assay_tissue.eq('Brain/Plasma'),'cuerpo']='BPR'
    x.loc[use&plasma&x.nivel&~x.auc&~x.BPR&x.standard_type.isin(['Ratio','Brain/Plasma','B/P','Kp','BBR']),'cuerpo']='plasma_otros'
    x.loc[use&plasma&x.auc&x.standard_type.isin(['Ratio AUC','BPR','Ratio','Kp','AUC ratio']),'cuerpo']='plasma_area'
    x.loc[use&blood&x.nivel&~x.auc&x.standard_type.isin(['BBR','BPR','Ratio','Brain/Blood concentration','Kbb','Kp']),'cuerpo']='sangre'
    x.loc[use&blood&x.auc&x.standard_type.isin(['Ratio AUC','BBR','Ratio','Kp','AUC ratio']),'cuerpo']='sangre_area'
    x['log_elegible']=x.contexto&x.log&x.description.str.contains(r'log\s*bb.*(?:brain.*blood|brain.*plasma)|log\s*\(\s*C.?\s*brain.*/\s*C.?\s*(?:blood|plasma)',case=False)&~(x.unbound|x.cambio|x.inversa|x.pico|x.ambigua|x.auc)
    return x
def watch(d):
    a=stage(d)
    print(a.groupby(['cuerpo']).agg(n=('activity_id','size'),ok=('registro','sum'),ens=('assay','nunique'),f=('doc','nunique'),total=('total','sum'),log=('log_elegible','sum')).to_string())
    q=a[(a.cuerpo!='excluir')&a.registro]
    print(q.groupby('cuerpo').standard_value.describe(percentiles=[.05,.5,.95]).to_string())
    for k,g in q.groupby('cuerpo'):
        print(k,'mayores',g.standard_value.nlargest(7).to_list(),'unidades',g.units.value_counts(dropna=False).head(3).to_dict())
    s=q[q.cuerpo.eq('BPR')]
    print('explicito')
    print(s[s.total].groupby('assay_organism').size())
    print('BPR inusuales')
    t=s[s.description.str.contains(r'\b(?:at [0-9.]+ [un]M|uM|nM|mg/ml|nm|icv|postmortem|brain region|increase|calculated|compared|dose[- ]?dependent|in subjects|plasma to|blood.sampling|mutant|multiple dosing|tissue distribution|after treatment)',case=False)]
    print(t.assay.nunique());print(' / '.join(t.description.drop_duplicates()[:12]))
    print('ratio altas')
    print(' / '.join(t[:160]for t in s.nlargest(15,'standard_value').description.drop_duplicates().tolist()))
def refine(d):
    x=stage(d)
    m=x.description.str.contains(r'\b(?:humans?|guinea|dog|pig|rabbit|monkey|macaque|hamster)|minipig|[\-−]/[\-−]|MDR[0-9]|BCRP|ABC[GB]\d|transgen|mutant|knockout|conversion|oxazepam|boron|bound drug|metabol|prodrug|infus.+in presence|compound [0-9]|specific binding|tracer|mixture|treatment|resistant|postmortem|brain region|tissue distribution|dorsal|caudate|nucleus accumbens|pons\b|CSF|brainstem|surrogate|co[- ]?dos|Pgp|PET |label[l]?ed|radio|liposome|treatment|receptor occupancy',case=False,na=False)
    m|=x.assay_organism.eq('Rattus norvegicus') & x.description.str.contains(r'\b(?:mouse|mice)\b',case=False,na=False)
    m|=x.assay_organism.eq('Mus musculus') & x.description.str.contains(r'\brats?\b',case=False,na=False)
    x['escala_dudosa']=x.description.str.contains(r'\blog|logarithm',case=False,na=False)|x.assay.isin(x.loc[x.standard_value.lt(0.)&x.standard_units.isna()&~x.log,'assay'])
    m|=x.escala_dudosa
    x['inspeccion']=m
    x.loc[m,'cuerpo']='excluir'
    x['nominal']=x.standard_type.eq('BPR')&x.registro
    x['medicion_unica']=~x.description.str.contains('steady|infus|up to|upto|after last|multiple|repeated|[ -]days?|[0-9] to [0-9.]+ (?:min|hr|hour)|(?:qd|bid|q.d.)\\b',case=False,na=False)
    u=x.description.str.extractall(r'(?i)\b(?:at|after|measured at|measured after|measured|sampled at)\s+([0-9]+(?:\.[0-9]+)?)\s*(mins?|minutes?|h|hrs?|hours?)\b')
    n=u.groupby(level=0).size()
    k=u.groupby(level=0).first()
    x['tiempo_h']=(k[0].astype(float)/np.where(k[1].str.lower().str.startswith('m'),60.,1.)).where(n.eq(1))
    x.loc[~x.medicion_unica,'tiempo_h']=np.nan
    x['fuente']=x.parent.eq(x.chembl_id)&x.ik1.eq(x.ik0)
    x['especie']=x.assay_organism.map({'Rattus norvegicus':'rata','Mus musculus':'raton'})
    return x
def extract(base,out):
    d=pd.read_parquet(base/'distribucion/censo.parquet')
    need(len(d)==7063 and d.activity_id.is_unique,'Censo')
    x=refine(d); audit=x[x.cuerpo!='excluir'].copy()
    sel=audit[audit.registro].copy()
    for c in ('standard_units','units','data_validity_comment','activity_comment'):
        need(sel[c].isna().all(),c)
    need(sel.smiles.notna().all()and sel.sm0.notna().all()and not sel.smiles.str.contains(r'\.').any(),'Revisar forma parental')
    need((sel.assay_doc==sel.doc_id).all()and sel.standard_relation.eq('=').all(),'Registros')
    need(np.allclose(sel.standard_value,sel.value,rtol=2.e-15,atol=0.) and np.array_equal(sel.standard_value>=.1,sel.value>=.1),'Cifras originales')
    need(sel.assay_organism.isin(['Mus musculus','Rattus norvegicus']).all(),'Especies')
    cols=['activity_id','assay','doc','year','pubmed_id','doi','chembl_id','parent','ik0','ik1','standard_type','cuerpo',
          'especie','standard_value','total','LC','infusion','ruta','tiempo_h','medicion_unica','fuente']
    print(sel.groupby('cuerpo').agg(actividades=('activity_id','size'),entidades=('parent','nunique'),n_doc=('doc','nunique'),n_ensayo=('assay','nunique'),original=('fuente','sum'),expl_total=('total','sum'),tiempo=('tiempo_h','count')).to_string(),flush=True)
    summary=x.groupby(['cuerpo','standard_type','matriz','roedor','log','registro'],as_index=False,dropna=False).agg(
       actividades=('activity_id','size'),ensayos=('assay','nunique'),compuestos=('chembl_id','nunique'),
       documentos=('doc','nunique'),revision=('inspeccion','sum'),relacion_diferente=('standard_relation',lambda y:int((y.fillna('')!='=').sum())),
       unidades=('standard_units','count'),comentarios=('data_validity_comment','count'),log_definido=('log_elegible','sum'))
    emit(summary,out,'distribucion_flujo')
    emit(sel[cols],out,'distribucion_origen')
    # Unidades se revisan aun si no cumplen los criterios del cálculo.
    review=audit[~audit.registro].groupby(['cuerpo','standard_relation','standard_units'],dropna=False,as_index=False).activity_id.size()
    emit(review,out,'distribucion_relaciones')
    auditcols=['activity_id','assay','doc','year','chembl_id','parent','standard_type','cuerpo','especie',
        'registro','positivo','exacta','roedor','contexto','contexto_ok','matriz','inspeccion','escala_dudosa','log',*KW.keys()]
    emit(x[auditcols],out,'distribucion_decisiones')
    store_private(sel,base/'distribucion/registros.parquet')
    store_private(audit,base/'distribucion/crudo.parquet')
    store_private(x,base/'distribucion/pasos.parquet')
    print('SHA de la selección',digest(out/'r8_distribucion_origen.tsv'))
if __name__=='__main__':extract(Path(sys.argv[1]),Path(sys.argv[2]))
