"""Lectura validada de los 60 paquetes. La unidad analítica y la salida se mantienen agregadas por mezcla."""
from r90_cultivo import *
from r90_programa import module_table,lists,activity,support,STRESS
from r90_razon import changes,holm90,fdr
from r84_liu_regiondatos import rare
from scipy import stats
from functools import lru_cache
import itertools
TIMES=[(0,1),(0,6),(1,6)]
PAIR=['gaba2','glu2']
CL3=['gaba2','glu_pos','glu_neg']
TESTS=['gaba2','glu2','qc','gaba1','glu1','gaba24k','glu24k','qc4k','gaba2atac','glu2atac','gaba2mt','glu2mt','glu_pos','glu_neg','ambiguo']
FAM90=['VGF','SCG2','RUNX2','ATP8B1','NEDD4L']
ACT='GABA240_100'
EARLY90=['FOS','FOSB','EGR1','JUN','BDNF','ARC']
TECH90=['fraccion','lognc','logprof','loggenes','mito','logatac','logo','logpicos']
def sampledata(row):
    d=prefix(row)
    marker=d/'medido.json'
    if not marker.is_file():return None
    h=json.loads(marker.read_bytes())
    assert h['referencia']==row['url']and all(hexdig(d/k)==v for k,v in h['productos'].items())
    received=json.loads((d/'recepcion.json').read_bytes())
    assert all(received[k]==row[k]for k in row)
    src={r['destino']:r for r in json.loads((d/'tar.json').read_bytes())if r['destino']}
    extras=dict(bytes=received['bytes'],sha256=received['sha256'],h5=src['conteos.h5']['sha256'],frags=src['frags.tsv.gz']['sha256'],
          sumas=h['productos']['sumas.npz'],resumen=h['productos']['resumen.npz'])
    return extras
def completed(required=False):
    a=cohort()
    batch=[]
    for j,row in enumerate(a):
        s=sampledata(row)
        if s:batch.append(dict(**row,**s,ordinal=j))
    t=pd.DataFrame(batch)
    assert len(t)>0
    assert all(t[u].is_unique for u in ['url','sha256','h5','frags','sumas','resumen'])
    assert t.groupby('grupo').gse.nunique().max()==1
    assert not t.duplicated(['grupo','dia']).any()
    assert set(t.dia)<={0,1,6}
    if required:
        assert len(t)==60 and t.grupo.nunique()==20 and t.groupby('grupo').dia.nunique().min()==3
        assert set(t.gse)==set(SERIES)
    return t
def index90(s):
    # La tabla de 10x contiene identificadores Ensembl únicos y ciertos símbolos ambiguos.
    names=pd.Index(s['gene'])
    bad=names.duplicated(keep=False)
    assert not set(names[bad])&set(FAM90+EARLY90+GABA+GLUT)
    ix=pd.Index(np.where(bad,s['ensg'],s['gene']))
    assert ix.is_unique
    return ix
def common(q,S,x,f,s,depth=1000):
    # Probabilidades de observar una molécula de cada gen a la misma cobertura.
    names=index90(s)
    m=s['metrics']
    u=m[:,pd.Index(s['qc']).get_loc('umi')]
    aa=s['arn']
    idx=names.get_indexer(FAM90+EARLY90)
    assert min(idx)>=0
    ni=s['selection']
    np.testing.assert_array_equal(ni.sum(axis=1),q.n.to_numpy())
    ii=index90(S).get_indexer(FAM90+EARLY90)
    np.testing.assert_array_equal(ni.astype(np.int64)@aa[:,idx].astype(np.int64),x[:,ii])
    np.testing.assert_array_equal(ni.astype(np.int64)@np.greater(aa[:,idx],0).astype(np.int64),f[:,ii])
    np.testing.assert_array_equal(ni.astype(np.int64)@u,q.umi.to_numpy())
    choose=u>=depth
    pen=ni[:,choose].astype(np.float64)
    t=pen.sum(axis=1)
    if depth==1000:np.testing.assert_array_equal(t[1:],q.n.to_numpy()[1:])
    feats={'n'+str(depth):t.astype(np.int64)}
    for g,j in zip(FAM90+EARLY90,idx,strict=True):
        if choose.any():
            r=rare(u[choose],aa[choose,j],depth)
            d=pen@r
        else:d=np.zeros(len(q))
        feats['eq'+str(depth)+'_'+g]=np.divide(d,t,where=t>0,out=np.full(len(q),np.nan))
    return feats
def measure(row,mods,ref):
    folder=prefix(row)
    with np.load(folder/'sumas.npz',allow_pickle=False)as data:
        s={k:data[k]for k in data.files}
    with np.load(folder/'resumen.npz',allow_pickle=False)as data:
        f={k:data[k]for k in data.files}
    for key in ['ensg','gene','sites','clases','qc']:
        if key not in ref:ref[key]=s[key]
        np.testing.assert_array_equal(s[key],ref[key])
    for key in ['sites','clases','qc']:np.testing.assert_array_equal(s[key],f[key])
    g=index90(s)
    assert g.is_unique and len(g)==36601
    x=s['val'];z=s['det']
    q=pd.DataFrame(s['depth'],columns=s['qc'])
    q['n']=s['n']
    q['grupo']=row['grupo'];q['gse']=row['gse'];q['hora']=row['dia'];q['archivo']=row['ordinal']
    q['tipo']=s['clases']
    assert q.tipo.is_unique and set(TESTS)<=set(q.tipo)
    np.testing.assert_array_equal(x.sum(axis=1),q.umi.to_numpy())
    np.testing.assert_array_equal(z.sum(axis=1),q.genes.to_numpy())
    for key in ['frag','inc','ends','tip']:
        assert s[key].shape==(len(q),len(s['sites']))
    u=q.umi.to_numpy(dtype=float)
    n=q.n.to_numpy(dtype=float)
    valid=u>0
    den=np.where(valid,u,1.)
    nx=np.where(n>0,n,1.)
    nq=q.loc[q.tipo.eq('qc'),'n'].item()
    assert nq>0
    q['fraccion']=n/nq
    q['lognc']=np.log2(n+.5)
    q['logprof']=np.log2(.5+u/nx)
    q['loggenes']=np.log2(.5+q.genes.to_numpy()/nx)
    q['mito']=q.mt.to_numpy()/den
    q['logatac']=np.log2(.5+q.f_picos.to_numpy()/nx)
    q['logo']=np.log2(.5+q.umi_otra.to_numpy()/nx)
    q['logpicos']=np.log2(.5+q.n_picos.to_numpy()/nx)
    checks=activity(x,g,den,mods,whole=True)
    for k in checks:checks[k]=np.where(valid,checks[k],np.nan)
    for k in FAM90+EARLY90:
        j=g.get_loc(k)
        checks[k]=x[:,j]
        checks['log'+k]=np.where(valid,np.log2(.5+1.e6*x[:,j]/den),np.nan)
        checks['det'+k]=np.divide(z[:,j],nx,out=np.full(len(n),np.nan),where=valid)
        checks['pos'+k]=np.divide(x[:,j],z[:,j],out=np.full(len(n),np.nan),where=z[:,j]>0)
    for depth in [1000,4000]:checks.update(common(q,s,x,z,f,depth))
    cols=pd.Index(s['sites'])
    l,probe,ext,fr=layout()
    assert not set(probe.values())-set(cols)
    pc=s['inc']/nx[:,None]
    ptip=s['tip']/nx[:,None]
    for arr in [pc,ptip]:
        assert np.isfinite(arr).all()and arr.min()>=0 and arr.max()<=1
    pc[~valid]=np.nan;ptip[~valid]=np.nan
    i,j=cols.get_indexer([probe['VGF'],'VGF_breve'])
    np.testing.assert_array_equal(pc[:,i],pc[:,j])
    for label,seq in [('ext',ext),('freq',fr)]:
        ii=cols.get_indexer(seq)
        assert np.min(ii)>=0 and len(set(ii))==len(ii)
        checks[label]=pc[:,ii].mean(axis=1)
        checks['tip_'+label]=ptip[:,ii].mean(axis=1)
    for key,sid in {**probe,'tss':'VGF_tss','larga':'VGF_completa'}.items():
        k=cols.get_loc(sid)
        checks['atac_'+key]=pc[:,k]
        checks['ajustada_'+key]=pc[:,k]-checks['freq']
        checks['ext_'+key]=pc[:,k]-checks['ext']
        checks['tip_'+key]=ptip[:,k]
        checks['tipaj_'+key]=ptip[:,k]-checks['tip_freq']
    q=pd.concat([q,pd.DataFrame(checks)],axis=1)
    both=q.VGF.gt(0)&q.SCG2.gt(0)
    q['positivas']=both
    for fudge,tag in [(0,'coef'),(.5,'medio'),(1.,'uno')]:
        q[tag]=np.log2((q.VGF+fudge).where(q.VGF+fudge>0)/(q.SCG2+fudge).where(q.SCG2+fudge>0))
    assert q.coef.notna().equals(both)
    q['dif']=q.logVGF-q.logSCG2
    for k in ['VGF','SCG2']:
        r=q[k].gt(0)
        np.testing.assert_allclose(q.loc[r,k]/q.loc[r,'n'],q.loc[r,'det'+k]*q.loc[r,'pos'+k])
    return q
def data90(final=False):
    t=completed(final)
    modules=lists(module_table())
    l=[];ref={}
    for i,r in enumerate(t.to_dict('records')):
        d=measure(r,modules,ref)
        l.append(d)
        if i%10==0 or i+1==len(t):print('Verificados',i+1,len(t),flush=True)
    f=pd.concat(l,ignore_index=True)
    assert not f.duplicated(['grupo','hora','tipo']).any()
    print('Símbolos que remiten a varias posiciones',pd.Index(ref['gene']).duplicated(keep=False).sum(),flush=True)
    return t,f,support(modules,index90(ref))
def exchange(a):
    # Distribución exacta por dos mitades de los 2^n signos. Tolerancia conservadora en empates.
    x=np.asarray(a,float)
    n=len(x)
    if n==0:return np.nan
    assert n<=21 and np.isfinite(x).all()
    def signs(v):
        s=np.zeros(1,float)
        for k in v:s=np.r_[s+k,s-k]
        return s
    u=signs(x[:n//2]);v=np.sort(signs(x[n//2:]))
    goal=abs(x.sum())-max(1.e-10,abs(x).sum()*1.e-13)
    if goal<=0:return 1.
    m1=np.searchsorted(v,-goal-u,side='right').sum()
    m2=(len(v)-np.searchsorted(v,goal-u,side='left')).sum()
    ans=(m1+m2)/(2**n)
    assert 0<ans<=1.
    return ans
def check_signs():
    rng=np.random.default_rng(9542)
    for n in range(1,21):
        for x in [rng.normal(size=n),rng.integers(-2,3,n)]:
            assert exchange(x)==changes(x)['p_signos']
    assert exchange([1.]*20)==2**-19
def compare90(v,ratio=True):
    x=np.asarray(v,float);n=len(x)
    if not n:return dict(n=0)
    assert np.isfinite(x).all()and n<=20
    ans=dict(n=n,suben=int((x>0).sum()),bajan=int((x<0).sum()),promedio=x.mean(),mediana=np.median(x),
         minimo=x.min(),maximo=x.max(),p=exchange(x))
    if n>=2:
        se=x.std(ddof=1)/np.sqrt(n)
        d=stats.t.ppf(.975,n-1)*se
        loo=(x.sum()-x)/(n-1)
        ans.update(se=se,li=x.mean()-d,ls=x.mean()+d,min_sin=loo.min(),max_sin=loo.max())
    if ratio:
        for k0,g in [('promedio','factor'),('li','factor_li'),('ls','factor_ls'),('mediana','factor_mediana')]:
            if k0 in ans:ans[g]=np.exp2(ans[k0])
    return ans
def twotimes(d,tag,lo,hi,thr=50,all3=False):
    t=d[d.tipo.eq(tag)&d.n.ge(thr)].set_index('grupo')
    a=t[t.hora.eq(lo)].sort_index()
    b=t[t.hora.eq(hi)].sort_index()
    shared=a.index.intersection(b.index)
    if all3:
        ids=t[t.positivas].groupby(level=0).hora.nunique()
        shared=shared.intersection(ids[ids==3].index)
    a=a.loc[shared];b=b.loc[shared]
    assert a.index.is_unique and b.index.equals(a.index)and a.gse.equals(b.gse)
    return a,b
def cr(a,b,k,ratio=True,allowed=None):
    z=a[k].notna()&b[k].notna()
    if allowed is not None:z=z&allowed
    a=a.loc[z];b=b.loc[z]
    item=dict(inicio_media=a[k].mean(),final_media=b[k].mean(),nucleos_ini=a.n.sum(),nucleos_fin=b.n.sum(),series=a.gse.nunique())
    return dict(**item,**compare90(b[k]-a[k],ratio))
def contrast(t):
    ans=[];base=[];ind=[];genes=[];atac=[];control=[];drop=[];line=[]
    eligible={k:twotimes(t,k,0,6,50,True)[0].index for k in PAIR}
    joint=eligible['gaba2'].intersection(eligible['glu2'])
    for tag in TESTS:
        for lo,hi in TIMES:
            a,b=twotimes(t,tag,lo,hi)
            common=dict(tipo=tag,inicio=lo,fin=hi)
            def note(k):return dict(**common,variable=k)
            for x in ['coef','medio','uno','dif']:
                ans.append(dict(**note(x),umbral=50,filtro='pareja',**cr(a,b,x)))
            if tag in PAIR:
                base.append(dict(**common,**cr(a,b,'coef')))
                for group,v in (b.coef-a.coef).items():
                    line.append(dict(**common,grupo=group,gse=a.loc[group,'gse'],n1=a.loc[group,'n'],n2=b.loc[group,'n'],
                        VGF1=a.loc[group,'VGF'],VGF2=b.loc[group,'VGF'],SCG2_1=a.loc[group,'SCG2'],SCG2_2=b.loc[group,'SCG2'],
                        cambio=v,factor=np.exp2(v)if np.isfinite(v)else np.nan))
                for source in SERIES:
                    drop.append(dict(**common,sin=source,**cr(a,b,'coef',True,a.gse.ne(source))))
                for cutoff in [30,100]:
                    h,u=twotimes(t,tag,lo,hi,cutoff)
                    ans.append(dict(**note('coef'),umbral=cutoff,filtro='pareja',**cr(h,u,'coef')))
                for name,ids in [('trio',eligible[tag]),('ambas_clases',joint)]:
                    ans.append(dict(**note('coef'),umbral=50,filtro=name,**cr(a,b,'coef',True,a.index.isin(ids))))
            for k in [ACT,'GABA_mas','GABA_menos','GABA60_todo','GABA240_todo','Glu240_todo','estres']:
                ind.append(dict(**note(k),**cr(a,b,k,False)))
            for k in TECH90:control.append(dict(**note(k),**cr(a,b,k,False)))
            for k in EARLY90+FAM90:
                for scale in ['log','det','pos','eq1000_','eq4000_']:
                    ok=(a.n4000.ge(50)&b.n4000.ge(50))if scale=='eq4000_'else None
                    genes.append(dict(**note(k),escala=scale,**cr(a,b,scale+k,scale=='log',ok)))
            _,pr,u,v=layout()
            for k in [*pr,'tss','larga']:
                for scale in ['atac','ajustada','ext','tip','tipaj']:
                    atac.append(dict(**note(k),escala=scale,**cr(a,b,scale+'_'+k,False)))
    def frame(rows):
        f=pd.DataFrame(rows)
        if 'p'not in f:f['p']=np.nan
        f['holm_tabla']=holm90(f.p.fillna(1.),len(f))
        return f
    tests={'razon':frame(base),'pares':pd.DataFrame(line),'razon_controles':frame(ans),'razon_sin':frame(drop),
        'indices':frame(ind),'genes':frame(genes),'picos':frame(atac),'tecnica':frame(control)}
    for k in ['indices','genes','picos']:
        f=tests[k]
        if k=='indices':j=f.tipo.isin(PAIR)&f.variable.eq(ACT);n=6
        if k=='genes':j=f.tipo.isin(CL3)&f.inicio.eq(0)&f.variable.isin(FAM90)&f.escala.eq('log');n=30
        if k=='picos':j=f.tipo.isin(PAIR)&f.variable.eq('VGF')&f.escala.eq('ajustada');n=6
        assert j.sum()==n
        f.loc[j,'holm_plan']=holm90(f.loc[j,'p'].fillna(1.),n)
    return tests
def output90(final):
    check_signs()
    t,d,k=data90(final)
    tables=contrast(d)
    if final:
        for key,data in {'archivos':t,'composicion':d,'cobertura':k,**tables}.items():emit90('cultivo_'+key,data)
    print('Lecturas',len(t),t.grupo.nunique(),int(t.bytes.sum()),flush=True)
    for key in ['razon','indices','picos']:
        w=tables[key]
        if 'holm_plan'in w:w=w[w.holm_plan.notna()]
        print(key,w[['tipo','inicio','fin','n','suben','promedio','minimo','maximo','p']].round(5).to_string(index=False),flush=True)
    print('Composición',d[d.tipo.isin(PAIR+['qc'])].groupby(['tipo','hora']).n.sum().to_dict(),flush=True)
if __name__=='__main__':output90('--final'in sys.argv)
