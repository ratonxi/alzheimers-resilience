"""VGF y control de procedencia en corte de Chicago y Seattle. No intentar identificar muestras."""
from r90_actividad_atlas import *
from r84_liu_regiondatos import pull,KEY
from r84_liu_regiones import encode_region,base_row
from r90_liu_suma import safe_parquet
from scipy import stats
import itertools
CORE=['logVGF','coef','logSCG2',ACT]
AOUT=['pico','neto_ext','neto_freq']
CONTRAST=['PVALB','SST','LAMP5','Exc']
def lab(q):
    x=q.copy()
    x['temprana']=x.etapa.eq('earlyAD').astype(float)
    x['avanzada']=x.etapa.eq('lateAD').astype(float)
    return x
def material(side,tag='total'):
    if side=='sea':
        x,_=getdata('sea_total')
        return x[x.metodo.eq('reunido')&x.tipo.isin(PRIMARY)].copy()
    if side=='rna':
        place='actividad' if tag=='total'else'separada'
        x=pd.read_parquet(DB/place/'valores.parquet')
        x['dif']=x.logVGF-x.logSCG2
        x['prof']=np.log(x.U)
        x['n']=x.nR
        x['multi']=x.multiR
        x['genes']=np.log(x.J)
    else:
        z=pull('reg_atac')
        x=z[z.procedencia.eq(tag)&z.profundidad.eq(0)].copy()
        x['prof']=np.log(x.F)
        x['n']=x.nA
        x['multi']=x.multiA
        x['genes']=np.log(x.K)
    assert x.procedencia.eq(tag).all() and not x.duplicated(KEY).any()
    x['logcells']=np.log(x.n)
    orig=pd.read_parquet(DB/'actividad'/('procedencia_'+side+'.parquet'))
    orig=orig[orig.procedencia.eq(tag)]
    assert len(orig)==len(x)
    merged=x.merge(orig,on=KEY+['procedencia'],validate='one_to_one',how='left')
    assert all(merged[k].notna().all()for k in merged.columns if k.startswith('orig'))
    return lab(merged)

def prep(x,side,variant='estudio'):
    names=['prof','logcells','multi']
    if side=='sea':names+=['rinlocal','ht']
    elif variant!='base':
        names+=sorted(k for k in x if k.startswith('orig'))[1:]
    if variant in ['control','mixto']:
        if side=='sea':names+=['balance','genome','q30']
        elif side=='rna':names+=['mt','genes']
        else:names+=['tss','doble','genes']
    if variant in ['mezcla','mixto']:
        names+=[k for k in x if k.startswith('mix')and x[k].notna().all()]
    if side=='sea':
        if variant=='local':names+=TISSUE
        if variant=='volumen':names+=['inferior']
    if variant=='ajusta_indice':names+=[ACT]
    if variant=='ajusta_estres':names+=['estres']
    if variant=='ajusta_dos':names+=[ACT,'estres']
    assert len(names)==len(set(names))
    return names

def regression(x,ys,adj,variant,ordinal=False):
    pred='ordinal'if ordinal else'avanzada'
    required=list(dict.fromkeys([pred,*ys,*adj,'pid','zona']))
    d=x.dropna(subset=required).copy()
    wt=1./d.groupby('pid').pid.transform('size').to_numpy()if variant=='por_persona'else None
    if not len(d)or d.pid.nunique()<18:return []
    aux=base_row(d)
    if not ordinal and min(aux['referencia'],aux['avanzada'])<6:return []
    ans=analysis(d[pred],d[ys],d[adj].to_numpy(float),d.pid,d.zona,'conjunto',wt)
    return [dict(objetivo=k,predictor=pred,**aux,**r)for k,r in zip(ys,ans,strict=True)]
def group_effects(d,side,tag,cl):
    outcomes=CORE+['dif','estres']if side!='atac'else AOUT
    variants=['base','estudio','control','mezcla','mixto','por_persona','extensas']
    if side!='atac':variants+=['ajusta_indice','ajusta_estres','ajusta_dos']
    if side=='sea':variants+=['local','volumen','ordinal']
    rec=[]
    def use(x,model,removed='ninguna'):
        adj=DEMO+prep(x,side,model)+([]if model=='ordinal'else['temprana'])
        yy=[y for y in outcomes if y not in adj]
        for r in regression(x,yy,adj,model,model=='ordinal'):
            rec.append(dict(lado=side,preparacion=tag,tipo=cl,modelo=model,excluye=removed,**r))
    t=d[d.tipo.eq(cl)&d.n.ge(50)].copy()
    for model in variants:
        if model=='extensas':
            # Umbral igual para cada recurso, un mínimo de tres regiones válidas.
            nn=t.groupby('pid').zona.transform('nunique')
            use(t[nn>=3],model)
        else:use(t,model)
    for k in sorted(t.zona.unique()):use(t[t.zona.ne(k)],'retira',k)
    return rec
def pairtest(d,side,tag,cl):
    y=['pico']if side=='atac'else CORE
    vip='Vip'if side=='sea'else'VIP'
    idx=['pid','zona']
    def grab(g):
        return d[d.tipo.eq(g)&d.n.ge(50)].set_index(idx)
    x=grab(vip);b=grab(cl)
    both=x.index.intersection(b.index)
    assert x.index.is_unique and b.index.is_unique and len(both)
    v=x.loc[both].reset_index();c=b.loc[both].reset_index()
    for k in ['pid','zona','etapa',*DEMO]:
        np.testing.assert_array_equal(v[k],c[k])
    a=v[['pid','zona',*DEMO,'temprana','avanzada','etapa']].copy()
    for k in y:a[k]=v[k].to_numpy()-c[k].to_numpy()
    trials=[]
    for variant in ['estudio','base','mixto']:
        names=DEMO+['temprana']
        for prefix,dd in [('vip_',v),('otra_',c)]:
            for k in prep(dd,side,variant):
                a[prefix+k]=dd[k].to_numpy(float)
                names.append(prefix+k)
        for r in regression(a,y,names,variant):
            trials.append(dict(lado=side,preparacion=tag,contraste=cl,modelo=variant,**r))
    return trials
def run():
    repeat_test()
    allres=[];pairs=[]
    for side in ['sea','rna','atac']:
        for tag in (['total']if side=='sea'else['total','separadas']):
            x=material(side,tag)
            g=PRIMARY if side=='sea'else SUBG
            for cl in g:allres.extend(group_effects(x,side,tag,cl))
            for cl in (PRIMARY[:3] if side=='sea'else CONTRAST):pairs.extend(pairtest(x,side,tag,cl))
            print(side,tag,len(allres),len(pairs),flush=True)
    t=pd.DataFrame(allres)
    a=pd.DataFrame(pairs)
    for comp in ['liu','sea']:
        f=(a.lado.eq('sea')if comp=='sea'else a.lado.ne('sea'))
        number=12 if comp=='sea'else 20
        for key,v in a[f].groupby(['preparacion','modelo'],observed=True):
            assert len(v)<=number
            a.loc[v.index,'holm_previsto']=holm90(v.p.fillna(1.),number)
            if key==('total','estudio'):assert len(v)==number
    for side in ['sea','rna','atac']:
        n=4 if side=='sea'else 6
        mask=t.lado.eq(side)&t.objetivo.isin(CORE if side!='atac'else ['pico'])
        for key,v in t[mask].groupby(['preparacion','modelo','excluye'],observed=True):
            t.loc[v.index,'holm_bloque']=holm90(v.p.fillna(1.),n*(4 if side!='atac'else 1))
    for k,df in [('clases',a),('robustez',t)]:
        df['holm_tabla']=holm90(df.p.fillna(1.),len(df))
        emit90('vip_'+k,df)
    print(t[(t.tipo=='VIP')&t.objetivo.isin(['logVGF','pico'])&t.modelo.isin(['base','estudio','mixto','ajusta_indice'])][['lado','preparacion','modelo','personas','b','li','ls','p']].round(6).to_string(index=False),flush=True)
    print(a[(a.preparacion=='total')&a.modelo.eq('estudio')&a.holm_previsto.lt(.1)][['lado','objetivo','contraste','personas','b','p','holm_previsto']].round(6).to_string(index=False),flush=True)
if __name__=='__main__':run()
