"""Cruce agregado publicado SingleBrain x NG00156. Primero todos, después panel. Ver R84_GENETICA.md."""
from r84_gen_lectura import *
def verify(counts):
    p=Path('/content/Jang_preprint.xlsx')
    if not p.exists():p=G/'Jang_preprint.xlsx'
    assert hash0(p,'sha256')=='e97f2688603f7c25bfad96b71a06dbbd6b7422ab351a30bbe63ae3d7c1c0652f'
    wb=CalamineWorkbook.from_path(str(p))
    r=wb.get_sheet_by_name('Table6_Subtypes_eGenes').to_python()
    assert r[2][2]=='Abbreviated cell type' and r[2][10:12]==['Test genes','Number of eGenes']
    met=pd.DataFrame([dict(serie=row[2],tipo=row[1],probados=row[10],significativos=row[11]) for row in r[3:]])
    sel=counts.merge(met,how='left',on='serie',validate='one_to_one')
    sel['coincide']=(sel.genes==sel.probados)&(sel.q05==sel.significativos)
    emit(OUT,'gen_subtipos',sel)
    assert sel[sel.serie.isin(INH)].coincide.all()
    return dict(zip(sel.serie,sel.tipo,strict=True))
def different_pair(a,b):
    # Par ordenado, sin polarizar el alelo del GWAS. Funciona con dos letras A/C/G/T.
    return np.where(a<b,np.strings.add(a,b),np.strings.add(b,a))
def join(d):
    assert d.duplicado.sum()==0 and d.chr.isin(autos).all()
    gpos,gpair,pval,valid=load()
    mapped=np.zeros(len(d),np.int64)
    status=np.full(len(d),'sin_bloque',object)
    sg=np.zeros(len(d),np.int8)
    for c,ix0 in d.groupby('chr',sort=True).indices.items():
        ix=np.asarray(ix0)
        x=d.pos.to_numpy(np.int64)[ix]-1
        z=reciprocal(c,x)
        mapped[ix]=key19(z)
        sg[ix]=z['sg']
        m=z['n']==1
        for cond,name in [(z['n']>1,'ambiguo_ida'),(m&(z['back']==0),'sin_retorno'),(m&(z['back']>1),'retorno_ambiguo'),(m&(z['back']==1)&~z['ok'],'retorno_distinto'),(z['ok']&~z['autosomal'],'no_autosoma'),(z['ok']&z['autosomal'],'proyectado')]:
            status[ix[cond]]=name
    ok=status=='proyectado'
    d['mapeo']=status.copy()
    d['chr37']=np.where(ok,mapped//NA,np.nan)
    d['b37']=np.where(ok,mapped%NA,np.nan)
    d['hebra']=np.where(ok,sg,0)
    snp=d.ref.isin(list('ACGT'))&d.alt.isin(list('ACGT'))&(d.ref!=d.alt)
    ale=d.Allele.eq(d.ref)|d.Allele.eq(d.alt)
    status[~snp.to_numpy()]='no_SNP'
    status[(snp&~ale).to_numpy()]='efecto_no_identificado'
    ok&=(snp&ale).to_numpy()
    a=d.ref.fillna('N').to_numpy(dtype='U1')
    b=d.alt.fillna('N').to_numpy(dtype='U1')
    pair=different_pair(a,b)
    flip=np.array([v.translate(str.maketrans('ACGT','TGCA'))[::-1] for v in pair],dtype='U2')
    # Configuraciones de referencia y complementaria con los dos alelos.
    d['palindromo']=(pair==flip)&snp.to_numpy()
    i=np.minimum(len(gpos)-1,np.searchsorted(gpos,mapped))
    gp=gpair[i].astype('U12')
    found=(gpos[i]==mapped)&valid[i]&ok
    raw=pair==gp;inv=flip==gp
    agree=found&(raw|inv)
    direct=found&np.where(sg==1,raw,inv)
    status[ok&~found]='sin_GWAS'
    status[found&~agree]='incompatible'
    status[agree&~direct]='complementario'
    status[direct]='alineado'
    d['cotejo']=status
    d['recuperado']=agree
    d['estricto']=direct
    d['par_gwas']=np.where(found,gp,'')
    d['q05']=d.qval.lt(.05)
    d['trio']=d.ENSG.isin(panel().set_index('gen').loc[THREE].ENSG)
    for j,k in enumerate(GW):
        d[k]=np.where(agree,pval[i,j],np.nan)
    assert np.array_equal(d.COGRES.notna(),d.recuperado)
    return d
def merge_panel(d):
    key=['serie','ENSG']
    meta=d[['origen','serie','clase']].drop_duplicates()
    t=meta.merge(panel()[['gen','ENSG']],how='cross')
    q=t.merge(d.drop(columns=['origen','clase']),how='left',on=key,validate='one_to_one')
    q['cotejo']=q.cotejo.fillna('sin_fila_cis')
    q['trio']=q.gen.isin(THREE)
    q['prioritario']=q.serie.isin(INH)
    q['evidencia']=np.select([q.feature.isna(),q.qval.isna(),q.qval.lt(.05)],['sin_fila','sin_q','q_menor_005'],'q_mayor_igual_005')
    return q
def data(d,level):
    q=merge_panel(d)
    m=q.melt(id_vars=[x for x in q.columns if x not in GW],var_name='prueba',value_name='p',value_vars=GW)
    m['pg']=m.p.fillna(1.)
    pre=m.prioritario
    main=m.prueba.eq('COGRES')
    scopes={'trio_IN':m.trio&pre,'panel_IN':pre,'todo':m.serie.notna()}
    for k,s in scopes.items():
        if not s.any():continue
        for label,flag in [('COGRES',s&main),('cuatro',s)]:
            k0='holm_'+k+'_'+label
            m.loc[flag,k0]=holm(m.pg[flag])
            m.loc[flag&~m.p.notna(),k0]=np.nan
            if k=='trio_IN':assert flag.sum()==(24 if label=='COGRES'else 96)
    count=m.groupby(['origen','serie','prueba'],sort=True)
    stats=[]
    for (orig,ct,pr),r in count:
        for label,rows in [('tres',r[r.trio]),('panel',r)]:
            z=rows[rows.p.notna()]
            a=z[z.qval.lt(.05)]
            stats.append(dict(origen=orig,serie=ct,prueba=pr,grupo=label,n=len(rows),en_eqtl=rows.feature.notna().sum(),
                con_q05=rows.qval.lt(.05).sum(),recuperados=len(z),recuperados_q05=len(a),n_distintos=z[['chr37','b37']].drop_duplicates().shape[0],
                minimo=z.p.min(),min_q05=a.p.min(),p_holm_total=z.holm_todo_cuatro.min()))
    emit(OUT,'gen_resumen_'+level,stats)
    emit(OUT,'gen_panel_'+level,m.drop(columns='pg').sort_values(['serie','prueba','gen']))
    if pre.any():
        emit(OUT,'gen_trio',m[m.prioritario&m.trio].drop(columns='pg').sort_values(['prueba','serie','gen']))
    return m
def all_genes(d,level):
    q=d[['serie','ENSG','variant_id','chr','pos','chr37','b37','Random_P','qval','recuperado','estricto','palindromo',*GW]].copy()
    total=len(q)
    labels=tabla(G/'genes_grch37.tsv').set_index('ENSG').gen
    q['gen']=q.ENSG.map(labels)
    results=[];best=[]
    def action(t,tag,tested):
        for name,flag in [('todos',np.ones(len(t),bool)),('q05',t.qval.lt(.05).to_numpy()),('estricto_q05',t.qval.lt(.05).to_numpy()&t.estricto.to_numpy()&~t.palindromo.to_numpy())]:
            z=t[flag&t.recuperado.to_numpy()]
            ids=z[['chr37','b37']].drop_duplicates()
            unique=z.drop_duplicates(['chr37','b37'])
            for k in GW:
                mp=unique[k].min();vlen=len(unique)
                results.append(dict(serie=tag,grupo=name,prueba=k,probados=flag.sum(),genes_cubiertos=t.ENSG[flag].nunique(),emparejados=len(z),genes_emparejados=z.ENSG.nunique(),SNP_distintos=vlen,p_menor=mp,
                     p_bonf_SNP_unicos=min(mp*vlen,1.),p_bonf_todo=min(mp*total*4,1.),p_menor_005=int((unique[k]<.05).sum())))
                if tag in ('IN_y_subtipos','todas'):
                    zm=z[z[k]<=max(.05/(4*total),float(unique[k].nsmallest(20).max()))].copy()
                    zm['test']=k;zm['alcance']=tag;zm['grupo']=name
                    zm['p_ajuste_SNP']=(zm[k]*vlen).clip(upper=1)
                    zm['p_ajuste_global']=(zm[k]*(4*total)).clip(upper=1)
                    best.append(zm)
    for name,t in q.groupby('serie'):
        action(t,name,len(t))
    if q.serie.isin(INH).any():action(q[q.serie.isin(INH)],'IN_y_subtipos',len(q))
    action(q,'todas',len(q))
    emit(OUT,'gen_barrido_'+level,results)
    emit(OUT,'gen_menores_'+level,pd.concat(best).sort_values(['alcance','grupo','test','chr','pos','serie','ENSG']))
def run(kind):
    d,s=load_file(kind)
    if kind=='cis':verify(s)
    print('preparando',kind,len(d),flush=True)
    d=join(d)
    emit(OUT,'gen_alelos_'+kind,d.groupby(['serie','mapeo','hebra','cotejo','palindromo'],dropna=False).agg(n=('ENSG','size'),con_q05=('q05','sum')).reset_index())
    m=data(d,kind)
    all_genes(d,kind)
    print('Hecho',kind,len(d),m.p.notna().sum(),d.recuperado.sum(),flush=True)
if __name__=='__main__':
    for k in sys.argv[1:]:run(k)
