"""Diferencias por estadio, rango de VGF y controles de abundancia. Datos derivados solo por gen o grupo."""
from r90_vip import *
from r90_sea_datos import read90file,combine
import gc
def loadmatrix(side,g,q):
    if side=='sea':
        d,names,x=read90file(g)
        u,y=combine(d,x)
    else:
        u=pd.read_parquet(DB/'actividad/meta.parquet')
        with np.load(DB/'actividad/sumas.npz',allow_pickle=False)as data:
            y=data['counts'];names=pd.Index(data['names'])
    ix=pd.MultiIndex.from_frame(u[KEY])
    assert ix.is_unique
    ids=ix.get_indexer(pd.MultiIndex.from_frame(q[KEY]));assert ids.min()>=0 and len(np.unique(ids))==len(ids)
    c=y[ids]
    np.testing.assert_array_equal(c.sum(axis=1),q.total.to_numpy())
    assert np.min(c)>=0
    nondup=~names.duplicated(keep=False)
    enough=(c>=2).sum(axis=0)>=len(c)/2
    keep=nondup&enough
    p=names[keep]
    assert p.is_unique and 'VGF'in p and 'SCG2'in p
    a=c[:,keep].astype(float)
    logy=np.log2(.5+1.e6*a/q.total.to_numpy(float)[:,None])
    for name in ['VGF','SCG2']:
        j=p.get_loc(name)
        np.testing.assert_allclose(q['log'+name],logy[:,j],rtol=3.e-6,atol=2.e-6)
    return p,a,logy,dict(medibles=len(names),ambiguos=int((~nondup).sum()),bajos=int((nondup&~enough).sum()),aceptados=int(keep.sum()))

def linear_map(q,adj,xcol):
    p=q.pid.to_numpy()
    a=q[xcol].to_numpy(float)
    b=np.column_stack([q[adj].to_numpy(float),encode_region(q.zona),np.ones(len(q))])
    assert np.isfinite(b).all()
    scale=np.linalg.norm(b,axis=0)
    b=b/np.where(scale>1.e-10,scale,1.)
    n=len(p);out=[]
    for person in [None]+np.unique(p).tolist():
        used=(p!=person) if person is not None else np.ones(n,bool)
        t=b[used];v=a[used]
        h,vv=np.linalg.eigh(t.T@t)
        ok=h>max(h[-1],1.e-4)*1.e-10
        t=t@vv[:,ok]
        v=v-t@((t.T@v)/h[ok])
        v=v/(v@v)
        coef=np.zeros(n);coef[used]=v
        out.append(coef)
    z=np.stack(out)
    np.testing.assert_allclose(z@a,1.,atol=1.e-6)
    np.testing.assert_allclose(z@b,0.,atol=1.e-5)
    return z
def contrast(q,side,g,stage,names,y):
    other='temprana'if stage=='avanzada'else'avanzada'
    adj=DEMO+prep(q,side,'estudio')+[other]
    w=linear_map(q,adj,stage)
    m=w.shape[0]-1;assert m==q.pid.nunique()
    slopes=w@y
    b=slopes[0]
    sd=slopes[1:].std(axis=0,ddof=1)*(m-1.)/np.sqrt(m)
    crit=stats.t.ppf(.975,m-1)
    t=np.divide(b,sd,out=np.zeros_like(b),where=sd>1.e-12)
    p=2*stats.t.sf(abs(t),m-1)
    for k,ref in enumerate(analysis(q[stage],y[:,names.get_indexer(['VGF','SCG2'])],q[adj].to_numpy(float),q.pid,q.zona,'conjunto')):
        j=names.get_loc(['VGF','SCG2'][k])
        np.testing.assert_allclose([b[j],sd[j],p[j]],[ref['b'],ref['err'],ref['p']],rtol=1.e-5,atol=1.e-7)
    tab=pd.DataFrame(dict(lado=side,tipo=g.upper(),fase=stage,personas=m,filas=len(q),gen=names,b=b,err=sd,li=b-crit*sd,ls=b+crit*sd,
            t=t,p=p,bh=stats.false_discovery_control(p),min_sin_una=slopes[1:].min(0),max_sin_una=slopes[1:].max(0)))
    for k in ['b','t']:tab['puesto_'+k]=stats.rankdata(tab[k],method='min').astype(int)
    return tab
def reference(q,names,a,logy):
    ref=[]
    for how in ('referencia','todos'):
        ii=q.etapa.eq('nonAD').to_numpy()if how=='referencia'else np.ones(len(q),bool)
        measures=np.column_stack([logy[ii].mean(0),logy[ii].std(0,ddof=1),(a[ii]>0).mean(0)])
        vals=stats.rankdata(measures,axis=0)/len(names)
        for g in ['VGF','SCG2']:
            j=names.get_loc(g)
            dist=np.linalg.norm(vals-vals[j],axis=1)
            dist[names.isin(['VGF','SCG2'])]=np.inf
            order=np.lexsort((np.asarray(names,str),dist))
            for n in [100,500]:
                cut=order[:n]
                ref.append((j,cut,dict(objetivo=g,referencia=how,n_vecinas=n,d_max=dist[cut].max(),media=measures[j,0],
                     sd=measures[j,1],detectado=measures[j,2],centro_media=measures[cut,0].mean(),centro_sd=measures[cut,1].mean(),
                     centro_det=measures[cut,2].mean())))
    return ref
def rank_result(tab,ref):
    rec=[]
    for j,u,row in ref:
        a=tab.iloc[j];v=tab.iloc[u]
        assert a.gen==row['objetivo']and not v.gen.isin(['SCG2','VGF']).any()
        rec.append(dict(lado=a.lado,tipo=a.tipo,fase=a.fase,personas=a.personas,filas=a.filas,b=a.b,t=a.t,bh=a.bh,
            rango_desc_b=(v.b<a.b).sum()+1,rango_desc_t=(v.t<a.t).sum()+1,mediana_b=v.b.median(),mediana_t=v.t.median(),
            mas_extremas=(v.t.abs()>=abs(a.t)).sum(),**row))
    return rec
def compare(z):
    p=z[z.lado.eq('sea')]
    q=z[z.lado.eq('rna')]
    merged=p.merge(q,on=['tipo','gen','fase'],suffixes=('_s','_l'),validate='one_to_one')
    pos,neg=lists(module_table())[ACT]
    records=[]
    for (g,t),v in merged.groupby(['tipo','fase'],observed=True):
        for key,sel in [('todos',np.ones(len(v),bool)),('positiva',v.gen.isin(pos)),('negativa',v.gen.isin(neg))]:
            x=v[sel]
            if len(x)<8:continue
            u=x.bh_s<.05;w=x.bh_l<.05
            a=x.b_s<0;b=x.b_l<0
            records.append(dict(tipo=g,fase=t,lista=key,n=len(x),concordantes=(a==b).sum(),bajan=(a&b).sum(),
             rho=stats.spearmanr(x.b_s,x.b_l).statistic,media_sea=x.b_s.mean(),media_liu=x.b_l.mean(),bh_sea=u.sum(),
             bh_liu=w.sum(),bh_bajan=(a&b&u&w).sum(),bh_suben=(~a&~b&u&w).sum(),bh_opuesto=((a!=b)&u&w).sum()))
    return records
def allgenes():
    rec=[];out=[];ranks=[]
    for side in ['sea','rna']:
        d=material(side,'total')
        for g in (PRIMARY if side=='sea'else SUBG):
            x=d[d.tipo.eq(g)&d.n.ge(50)].copy()
            adj=DEMO+prep(x,side,'estudio')+['avanzada','temprana']
            q=x.dropna(subset=adj).reset_index(drop=True)
            names,a,ly,flags=loadmatrix(side,g,q)
            ref=reference(q,names,a,ly)
            for k in ['temprana','avanzada']:
                tab=contrast(q,side,g,k,names,ly)
                ranks+=rank_result(tab,ref);out.append(tab)
                rec.append(dict(lado=side,tipo=g.upper(),fase=k,**flags,personas=q.pid.nunique(),filas=len(q),nucleos=q.n.sum(),
                          con_bh=tab.bh.lt(.05).sum(),bajan=(tab.bh.lt(.05)&tab.b.lt(0)).sum(),**base_row(q)))
            print(side,g,len(q),flags,flush=True)
            del a,ly;gc.collect()
    u=pd.concat(out,ignore_index=True)
    u['bh_union']=stats.false_discovery_control(u.p.to_numpy())
    assert not u.duplicated(['gen','fase','tipo','lado']).any()
    emit90('vip_cobertura',rec)
    emit90('vip_rangos',ranks)
    emit90('vip_coincidencias',compare(u))
    emit90('vip_transcriptoma',u)
    top=u[u.gen.isin(['VGF','SCG2'])&u.fase.eq('avanzada')].copy()
    print(top[['lado','tipo','gen','b','t','bh','bh_union','puesto_t']].round(5).to_string(index=False),flush=True)
if __name__=='__main__':allgenes()
