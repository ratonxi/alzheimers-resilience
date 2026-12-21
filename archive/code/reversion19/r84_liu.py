"""Revisión del atlas de Liu, archivos procesados del MIT. Intervalos internos BED 0-based half-open."""
from r84_liu_fuentes import LOC,sha
from r84_gen_mapa import *
from collections import Counter
import re
def table(k):return tabla(OUT/('r84_'+k+'.tsv'))
def files():
    ref=pd.concat([table('liu_fuentes'),table('liu_fuentes_region')],ignore_index=True)
    assert len(ref)==631 and ref.url.is_unique
    for v in ref.itertuples():
        f=LOC/v.carpeta/v.archivo
        assert f.stat().st_size==v.bytes and sha(f)==v.sha256
    return ref
def tabfiles(ref,num):
    for r in ref.itertuples():
        if r.carpeta.startswith(num+'_'):yield r.carpeta,LOC/r.carpeta/r.archivo
def back(c,pos):
    x=np.array([pos-1],dtype=np.int64)
    n,ctg,y,h=translate(c,x,False)
    assert n[0]==1
    w=reciprocal(ctg[0],y)
    assert w['ok'][0] and w['pos'][0]==pos-1 and w['ctg'][0]==c
    return ctg[0],int(y[0])+1
def labels(v):
    if v=='Union_PeakSet':return 'Union'
    for k in ['Inh','Exc','Ast','OPC','Oli','Mic','Vasc']:
        if v.startswith(k):return k
    return 'otros'
def abbr(v):
    for k,q in [('PVALB','PVALB'),('SST','SST'),('L6b','L6b'),('LAMP5','LAMP5'),('VIP','VIP')]:
        if k in v:return q
    return labels(v)
def refs():
    pres=tabla(G/'r84_pfc_seleccion_atac.tsv')
    picks=[]
    def add(tipo,code,c,lo,hi,name='',series=''):
        assert c in autos and 0<=lo<hi
        picks.append(dict(grupo=tipo,clave=code,chr=c,lo=int(lo),hi=int(hi),gen=name,serie=series))
    for v in pres[pres.control|pres.objetivo].itertuples():
        add('control' if v.control else 'objetivo','VGF_500'if v.objetivo else v.columna,v.chr,v.lo,v.hi,'VGF'if v.objetivo else'')
    assert len(picks)==51
    add('publicado','VGF_publicado','chr7',101165142,101166235,'VGF')
    add('inicio','VGF_TSS','chr7',101165567,101165568,'VGF')
    d=table('tejido_coincidencias')
    s=d[d.mismo_codigo&d.q05].copy()
    main=set(s.gen)
    reg=table('vec_gen_2_entorno')
    near=reg[reg.misma_senal&reg.q05]
    genes=set(GENES)|main|set(near.gen)|{'ATP8B1','NEDD4L','TMBIM6','KMT2D'}
    print('Genes',len(genes),sorted(genes-set(GENES)),flush=True)
    r=table('gen_panel_cis')
    r=r[r.prueba.eq('COGRES')&r.mapeo.eq('proyectado')&r.ref.isin(list('ACGT'))&r.alt.isin(list('ACGT'))&r.variant_id.str.fullmatch(r'rs\d+',na=False)]
    assert r.ENSG.nunique()<=39
    for kind,u in [('coincidencia',s),('cercania',near),('panel',r)]:
        for rs,t in u.groupby('variant_id',sort=True):
            assert t.pos.nunique()==t.chr.nunique()==1
            g=t.iloc[0]
            add(kind,rs,g.chr,g.pos-1,g.pos,','.join(sorted(t.gen.unique())),','.join(sorted(t.serie.unique())))
    leaders=table('vec_gen_2_lideres')
    for rs,t in leaders.groupby('lider',sort=True):
        assert t.chr.nunique()==t.b37_lider.nunique()==1
        g=t.iloc[0];c,pos=back('chr'+str(int(g.chr)),int(g.b37_lider))
        add('lider',rs,c,pos-1,pos)
    for rs,t in reg.groupby('lider',sort=True):
        if rs in set(leaders.lider):continue
        g=t.iloc[0];c,pos=back('chr'+str(int(g.chr37)),int(g.b37-g.distancia))
        add('lider',rs,c,pos-1,pos)
    q=pd.DataFrame(picks)
    assert not q.duplicated(['grupo','clave']).any()
    assert q.groupby('clave')[['chr','lo','hi']].nunique().to_numpy().max()==1
    return q,genes
def intervals(path,comp=False):
    df=pd.read_csv(path,sep='\t',header=None,low_memory=False,usecols=[0,1,2],names=['chr','lo','hi'])
    assert df.hi.gt(df.lo).all()
    if comp:
        assert (df.lo%100000==1).all(),(path.name,df.lo.head().tolist())
        df['lo']-=1
    return df
def nearest(p,d):
    result=[]
    for c,t in p.groupby('chr',sort=False):
        a=d[d.chr.eq(c)].sort_values('lo')
        if not len(a):
            result.extend(dict(ind=i,medida=False,solape=False) for i in t.index)
            continue
        x=a.lo.to_numpy();y=a.hi.to_numpy()
        assert np.all(y[1:]>=y[:-1])
        l=t.lo.to_numpy();h=t.hi.to_numpy()
        # El primer intervalo con final >inicio y todos los anteriores al final de la consulta.
        lo=np.searchsorted(y,l,side='right');hi=np.searchsorted(x,h)
        assert np.all(hi>=lo)
        prev=np.maximum(0,lo-1);nxt=np.minimum(len(x)-1,lo)
        def dist(j):return np.maximum.reduce([x[j]-h,l-y[j],np.zeros(len(t),int)])
        k=np.where((hi>lo)|(dist(nxt)<=dist(prev)),nxt,prev)
        overlap=np.maximum(0,np.minimum(y[k],h)-np.maximum(x[k],l))
        assert np.array_equal(overlap>0,hi>lo)
        q=pd.DataFrame(dict(ind=t.index,medida=True,solape=hi>lo,n=hi-lo,separacion=dist(k),izquierda=x[k],derecha=y[k],bases_primera=overlap))
        result.extend(q.to_dict('records'))
    return pd.DataFrame(result).sort_values('ind').set_index('ind')
def elements(ref,p):
    allrows=[];summary=[]
    for prefix,f in tabfiles(ref,'03'):
        d=intervals(f)
        v=nearest(p,d)
        assert np.array_equal(v.index,p.index)
        tag=f.stem
        v=pd.concat([p,v],axis=1)
        v['celula']=tag;v['clase']=labels(tag);v['familia']=abbr(tag)
        v['elementos']=len(d)
        allrows.append(v)
        ct=v[v.grupo.eq('control')]
        focus=v[v.grupo.eq('objetivo')].iloc[0]
        summary.append(dict(celula=tag,clase=labels(tag),familia=abbr(tag),elementos=len(d),medidos=ct.medida.sum(),controles=ct.solape.sum(),
                    VGF=focus.solape,VGF_solape=focus.bases_primera,VGF_dist=focus.separacion,TSS=v[v.grupo.eq('inicio')].solape.iloc[0],
                    VGF_amplia=v[v.grupo.eq('publicado')].solape.iloc[0]))
    r=pd.concat(allrows,ignore_index=True)
    emit(OUT,'liu_cercania',r)
    emit(OUT,'liu_ventanas',summary)
    cut=r[~r.grupo.eq('control')&~r.clase.eq('Union')]
    freq=cut.groupby(['grupo','clave','gen','serie','familia'],as_index=False).agg(celulas=('celula','size'),cobertura=('medida','sum'),presentes=('solape','sum'),min_dist=('separacion','min'))
    emit(OUT,'liu_familias',freq)
    return r
def expr(ref,genes):
    results=[];census=[]
    for prefix,f in tabfiles(ref,'08'):
        d=tabla(f)
        assert set(['Gene','FDR','log2FC'])<=set(d)
        level='clase' if 'Cell_class' in prefix else 'subtipo'
        tag=f.stem.split('Information.')[-1]
        census.append(dict(celula=tag,nivel=level,n=len(d),distintos=d.Gene.nunique(),max_fdr=d.FDR.max(),repetidos=d.Gene.duplicated().sum()))
        got=d[d.Gene.isin(genes)].copy()
        for row in got.itertuples():
            results.append(dict(celula=tag,nivel=level,clase=labels(tag),familia=abbr(tag),gen=row.Gene,logFC=row.log2FC,FDR=row.FDR,archivo=f.name))
    emit(OUT,'liu_censo_arn',census)
    emit(OUT,'liu_arn',results)
def comparts(ref,p):
    rows=[]
    for prefix,f in tabfiles(ref,'06'):
        parts=f.stem.split('.')
        stage=next(t for t in parts if t in ['nonAD','earlyAD','lateAD'])
        v=parts[0];zone=parts[1]if parts[1]!=stage else 'todas'
        level='subtipo' if 'CellSubtypes' in prefix else 'clase'
        d=intervals(f,True)
        a=nearest(p,d)
        z=pd.concat([p[['grupo','clave','chr','lo','gen']],a[['medida','solape']]],axis=1)
        z['celula']=v;z['nivel']=level;z['region']=zone;z['fase']=stage
        rows.append(z)
    q=pd.concat(rows,ignore_index=True)
    key=['grupo','clave','gen','celula','nivel','region']
    assert not q.duplicated(key+['fase']).any()
    wide=q.pivot(index=key,columns='fase',values='solape').reset_index()
    count=q.groupby(key).medida.sum().reset_index(name='fases_con_cromosoma')
    out=wide.merge(count,on=key,validate='one_to_one')
    emit(OUT,'liu_compartimentos',out)
def tiles(ref,p):
    rows=[];support=[]
    # Los sitios de las tablas de control se examinan solo en la parte de cCRE.
    for prefix,f in tabfiles(ref,'09'):
        d=tabla(f)
        level='clase' if 'Cell_class' in prefix else 'subtipo'
        if level=='clase':
            tag=f.stem.split('.Epigenetic_Information')[0]
            m=d.Genomic_Region.str.extract(r'^(chr[^:]+):([0-9]+)-([0-9]+)$')
            d['c']=m[0];d['lo']=m[1].astype(int);d['hi']=m[2].astype(int)
        else:
            tag=f.stem.split('Information.')[-1]
            d=d.rename(columns={'Chr':'c','Start':'lo','End':'hi'})
        assert 'log2FC'in d and 'FDR'in d
        assert not d.duplicated(['c','lo']).any(),f.name
        assert ((d.lo%100000)==0).all() and (d.hi-d.lo<=100000).all(),(f.name,d.lo.head().tolist())
        support.append(dict(celula=tag,nivel=level,n=len(d),no_valido=d.FDR.isna().sum(),q05=d.FDR.lt(.05).sum()))
        d['rango_fc']=d.log2FC.rank(pct=True)
        d['rango_fdr']=d.FDR.rank(pct=True)
        d['rango_abs']=d.log2FC.abs().rank(pct=True)
        point=p[['grupo','clave','gen','chr','lo']].rename(columns={'chr':'c','lo':'sitio'})
        q=point.merge(pd.DataFrame(dict(desplazamiento=range(-2,3))),how='cross')
        q['lo']=(q.sitio//100000+q.desplazamiento)*100000
        qq=q.merge(d[['c','lo','hi','FDR','log2FC','rango_fc','rango_abs','rango_fdr']],on=['c','lo'],how='left',validate='many_to_one')
        qq['celula']=tag;qq['nivel']=level;qq['familia']=abbr(tag)
        rows.append(qq)
    emit(OUT,'liu_censo_dar',support)
    emit(OUT,'liu_dar',pd.concat(rows,ignore_index=True))
def testbed():
    test=pd.DataFrame(dict(chr=['chr1']*5,lo=[0,5,8,10,100],hi=[4,8,10,20,104]))
    refs=pd.DataFrame(dict(chr=['chr1']*2,lo=[4,7],hi=[7,10]))
    q=nearest(test,refs)
    np.testing.assert_array_equal(q.solape,[False,True,True,False,False])
    np.testing.assert_array_equal(q.n,[0,2,1,0,0]);np.testing.assert_array_equal(q.separacion,[0,0,0,0,90])
def run(steps):
    testbed()
    p,genes=refs()
    emit(OUT,'liu_sitios',p)
    emit(OUT,'liu_lista',pd.DataFrame({'gen':sorted(genes)}))
    ref=files()
    small=p[p.grupo.isin(['coincidencia','lider','cercania','inicio'])|(p.grupo.eq('panel')&p.serie.str.contains(r'\bIN4\b'))].copy().reset_index(drop=True)
    for k in steps:
        print('Etapa',k,flush=True)
        if k=='arn':expr(ref,genes)
        elif k=='picos':elements(ref,p)
        elif k=='dar':tiles(ref,small)
        elif k=='zona':comparts(ref,small)
        else:raise ValueError(k)
if __name__=='__main__':run(sys.argv[1:])
