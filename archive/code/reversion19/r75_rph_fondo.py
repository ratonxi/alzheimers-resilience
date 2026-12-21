"""Comparación descriptiva de un gen con vecinos de abundancia y longitud, por persona."""
from r75_rph_clases import *
import os
Y=['RPH3A',*REF,'RAB3B','SST','VGF','RSRP1']
QC=['prof','logcells','balance','rinlocal']
ALL=QC+['NeuN','placas']
MODELS={'simple':[],'calidad':QC,'todas':ALL}

def matrixfit(q,x,adj):
    # HC3 de todos los ARN contra la misma columna de tau, con idéntico soporte.
    n=len(q)
    v=stats.rankdata(q.AT8)
    v=(v-v.mean())/np.subtract(*np.quantile(v,[.75,.25]))
    a=q[adj].to_numpy(dtype=float)
    a=a[:,np.ptp(a,axis=0)>1.e-9]
    a=(a-a.mean(0))/a.std(0)
    u,s,_=np.linalg.svd(np.column_stack([np.ones(n),a]),full_matrices=False)
    h=u[:,s>s[0]*1.e-8];r=v-h@(h.T@v);ss=r@r
    df=n-h.shape[1]-1
    lev=np.sum(h*h,1)+r*r/ss
    demand(df>=8 and lev.max()<1-1.e-8,'Rango o leverage')
    z=x.to_numpy()
    b=r@z/ss
    e=z-h@(h.T@z)-r[:,None]*b
    influence=(r/((1.-lev)*ss))[:,None]*e
    se=np.linalg.norm(influence,axis=0)
    p=2*stats.t.sf(np.divide(abs(b),se,out=np.zeros_like(b),where=se>1.e-13),df)
    crit=stats.t.ppf(.975,df)
    d=pd.DataFrame(dict(b=b,se=se,li=b-crit*se,ls=b+crit*se,p=p),index=x.columns)
    d['bh']=p_adjust(p,'bh')
    d['rango']=d.b.rank(method='min').astype(int)
    for k in set(Y+list(x.columns[::577]))&set(x.columns):
        ans=hc3(q.AT8,x[k],q[adj])
        for term in ('b','se','p'):np.testing.assert_allclose(ans[term],d.loc[k,term],rtol=2.e-8,atol=2.e-12)
    return d

def load_class(cl,ann):
    q,u=load_all(cl)[('MTG','10Xv3.1')]
    demand(q.index.equals(u.index)and u.columns.is_unique and len(u.columns)==36601,'Universo')
    demand(set(ann.index)==set(u.columns) and (q.n>=50).all(),'Soporte')
    q=q.copy()
    q['logcells']=np.log(q.n)
    demand(q[ALL+['AT8','suma_X']].notna().all().all(),'Covariables ausentes')
    norm=u.to_numpy(float)*1.e6/q.suma_X.to_numpy(float)[:,None]
    info=ann.loc[u.columns,['bp','biotipo']].copy()
    info['mediana']=np.median(norm,axis=0)
    info['fraccion']=(norm>0).mean(axis=0)
    info['incluido']=info.mediana.ge(1.)&info.fraccion.ge(.8)
    info['media']=np.log2(norm+.5).mean(axis=0)
    info['proteina']=info.biotipo.eq('protein_coding')
    info['control']=info.incluido & info.proteina & info.bp.gt(0) & ~info.index.isin(MARKS)
    matched=info.index[info.incluido]
    x=pd.DataFrame(np.log2(norm[:,info.incluido]+.5),columns=matched,index=q.index)
    demand(set(GEN).issubset(x.columns),'Panel incompleto')
    return q,x,info

def closest(info,k,mode,other=None):
    use=info.control
    v=info.loc[use]
    if other is not None:v=v.loc[v.index.intersection(other.index[other.control])]
    length=np.log2(v.bp/info.loc[k,'bp'])
    delta=(v.media-info.loc[k,'media'])**2
    if other is not None:delta+=(other.loc[v.index,'media']-other.loc[k,'media'])**2
    d=(delta+(length**2 if mode=='longitud' else 0))**.5
    return d.sort_values(kind='stable')

def contrast(q,y,adj):
    z=hc3(q.AT8,y,q[adj])
    demand('li'in z,'Fallo del contraste')
    return {**z,'porcentaje':100*np.expm1(np.log(2.)*z['b'])}

def analyze(cl,q,x,info,whole,controls,tests,coverage):
    coverage.append(dict(clase=cl,personas=len(q),nucleos=q.n.sum(),universo=len(info),elegibles=len(x.columns),
                         controles=info.control.sum(),genes_y=','.join(k for k in Y if k in x)))
    for model,adj in MODELS.items():
        z=matrixfit(q,x,adj)
        if model=='todas':
            h=z.join(info[['bp','biotipo','media','mediana','fraccion']])
            whole.append(h.rename_axis('gen').reset_index().assign(clase=cl))
            print(cl,len(q),len(x.columns),z.loc['RPH3A',['b','p','bh','rango']].round(5).tolist(),flush=True)
        for mode in ('longitud','abundancia'):
            diffs={}
            for gene in Y:
                if gene not in x:continue
                dist=closest(info,gene,mode)
                if model=='todas'and mode=='longitud':
                    u=dist.iloc[:100].index
                    h=z.loc[u].join(info[['bp','media','fraccion']]).assign(distancia=dist.loc[u])
                    controls.append(h.rename_axis('gen').reset_index().assign(clase=cl,referencia=gene))
                for n in (25,100,250):
                    keys=dist.iloc[:n].index
                    d=x[gene]-x[keys].mean(axis=1)
                    diffs[gene,n]=d
                    a=z.loc[gene];w=z.loc[keys]
                    val=contrast(q,d,adj)
                    np.testing.assert_allclose(val['b'],a.b-w.b.mean(),atol=1.e-12)
                    tests.append(dict(clase=cl,modelo=model,metodo=mode,gen=gene,k=n,
                        b_original=a.b,p_original=a.p,bh_original=a.bh,b_control=w.b.mean(),dist_max=dist.iloc[n-1],
                        mediana_bp=info.loc[keys,'bp'].median(),mediana_abundancia=info.loc[keys,'media'].median(),
                        menores=int((w.b<a.b).sum()),percentil=100*((w.b<a.b).sum()+.5*(w.b==a.b).sum())/n,**val))
            for n in (25,100,250):
                ref=sum(diffs[g,n] for g in REF)/len(REF)
                for gene,vs in [('ref_SSV',ref),('RPH3A_sobre_ref',diffs['RPH3A',n]-ref)]:
                    tests.append(dict(clase=cl,modelo=model,metodo=mode,gen=gene,k=n,**contrast(q,vs,adj)))
def paired(tables):
    rows=[];controls=[]
    q,x,info=tables['Sst']
    for cl in ('Pvalb','L23-IT'):
        r,y,other=tables[cl]
        common=q.index.intersection(r.index)
        a=q.loc[common].copy();b=r.loc[common]
        for k in ['AT8','NeuN','placas']:np.testing.assert_allclose(a[k],b[k],rtol=0,atol=1.e-10)
        for k in QC:a[k]=a[k]-b[k]
        ix=closest(info,'RPH3A','longitud',other)
        bg=ix.iloc[:100].index
        controls.extend([dict(clase=cl,gen=gene,distancia=ix[gene],bp=info.loc[gene,'bp'],
                             log_Sst=info.loc[gene,'media'],log_otro=other.loc[gene,'media']) for gene in bg])
        base=x.loc[common,'RPH3A']-y.loc[common,'RPH3A']
        ss=x.loc[common,REF].mean(axis=1)-y.loc[common,REF].mean(axis=1)
        au=x.loc[common,bg].mean(axis=1)-y.loc[common,bg].mean(axis=1)
        for model,adj in MODELS.items():
            for kind,v in [('sin_referencia',base),('SSV',ss),('cociente',base-ss),('referencias',au),('diferencia',base-au)]:
                rows.append(dict(clase=cl,modelo=model,medida=kind,**contrast(a,v,adj)))
    z=pd.DataFrame(rows)
    z['holm2']=z.groupby(['modelo','medida']).p.transform(p_adjust)
    return z,pd.DataFrame(controls)

def run_fondo(cache,dest):
    ann=pd.read_parquet(cache/'r7_auditoria/perfiles_genes.parquet').set_index('gen')
    demand(ann.index.is_unique and len(ann)==36601,'Anotación')
    wh=[];con=[];cov=[];dat=[];tabs={}
    for cl in TYPES:
        obj=load_class(cl,ann)
        analyze(cl,*obj,wh,con,dat,cov)
        if cl in ('Sst','Pvalb','L23-IT'):tabs[cl]=obj
    s,t=paired(tabs)
    v=pd.concat(wh,ignore_index=True);v['bh_conjunto']=p_adjust(v.p,'bh')
    w=pd.DataFrame(dat)
    w['holm10']=w.groupby(['gen','modelo','metodo','k']).p.transform(lambda a:p_adjust(a,m=10))
    w['bh_controles']=p_adjust(w.p,'bh')
    for k,g in [('panel_genes',v[v.gen.isin(MARKS)]),('control_100',pd.concat(con,ignore_index=True)),
              ('fondo',w),('fondo_soporte',pd.DataFrame(cov)),('fondo_pares',s),('pares_100',t),('universo',v)]:
        emit(g,dest,k)
if __name__=='__main__':run_fondo(*map(Path,sys.argv[1:3]))
