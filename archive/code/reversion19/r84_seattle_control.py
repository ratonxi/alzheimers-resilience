"""Separar longitud genómica, mezcla de tipos y medidas compartidas por una misma muestra."""
from r84_seattle import *
from scipy.stats import rankdata
ZONES=[('MTG','10Xv3.1'),('DFC','10Xv3.1'),('ITG','10xV3.1_HT'),('STG','10xV3.1_HT')]
EXTRA=['inter','anti','gene_cnt','q30']
SIZES=(25,100,250)
def regressors(z):
    n=len(z)
    a=np.asarray(z,dtype=float).reshape(n,-1)
    demand(np.isfinite(a).all(),'Ajuste incompleto')
    a=a[:,np.ptp(a,axis=0)>1.e-9]
    x=np.column_stack([np.ones(n),(a-a.mean(0))/a.std(0)])
    u,s,_=np.linalg.svd(x,full_matrices=False)
    return u[:,s>s[0]*1.e-8]
def residual(y,h):
    return y-h@(h.T@y)
def normalized(z):
    a=np.linalg.norm(z,axis=0)
    return z/np.where(a>1.e-10,a,np.nan)
def pcorr(a,b,h):
    return float(normalized(residual(a,h))@normalized(residual(b,h)))
def panel(root):
    annotation=pd.read_parquet(root.parent/'r7_auditoria/perfiles_genes.parquet').set_index('gen')
    demand(annotation.index.is_unique and annotation.loc[[R,V],'bp'].tolist()==[336193.,3061.],'Versión de GENCODE')
    table={}
    for cl in SUB+['L23-IT','L4-IT','L5-IT','L6-IT']:
        z=load_all(cl)
        table[cl]={}
        for key in ZONES:
            if key not in z:continue
            t,w=z[key]
            if cl not in SUB:w=w[[R,V]]
            else:
                demand(t.index.equals(w.index)and set(w.columns)==set(annotation.index),'Universo')
                w=w[annotation.index]
            table[cl][key]=(t,w)
    for r,m in ZONES:
        ids=None
        for cl in SUB:
            if (r,m) not in table[cl]:ids=[];break
            q,_=table[cl][r,m]
            uu=q.dropna(subset=['prof','n','balance','rinlocal',*PATH]).index
            ids=uu if ids is None else ids.intersection(uu,sort=False)
        if len(ids)<20:
            print('Soporte bajo en',r,len(ids),flush=True)
            continue
        out={};adj={};counts=[]
        for cl in SUB:
            d,x=table[cl][r,m];q=d.loc[ids].copy()
            q['logcells']=np.log(q.n)
            adj[cl]=q[QC+PATH+EXTRA].join(clin()[BIO]).copy()
            counts.append(q.n.to_numpy())
            out[cl]=x.loc[ids].to_numpy(dtype=float)/q.suma_X.to_numpy()[:,None]*1.e6
        counts=np.array(counts)
        mix=pd.DataFrame(np.mean([a.to_numpy(float) for a in adj.values()],axis=0),index=ids,columns=adj[SUB[0]].columns)
        mix.logcells=np.log(counts.sum(0))
        for j in range(3):mix['composicion'+str(j)]=counts[j]/counts.sum(0)
        adj['media']=mix
        out['media']=np.mean([out[i] for i in SUB],axis=0)
        for cl in SUB:np.testing.assert_allclose(adj[cl][BIO+PATH],mix[BIO+PATH],rtol=1.e-14)
        exc={}
        for cl in table:
            if cl in SUB or (r,m)not in table[cl]:continue
            q,w=table[cl][r,m]
            exc[cl]=np.log2(.5+w[[R,V]].div(q.suma_X,axis=0).reindex(ids)*1.e6)
        yield r,m,ids,adj,out,counts,exc,annotation
def matching(data,ann):
    mean=data.mean(0)
    info=ann[['chr','bp','biotipo']].copy()
    info['media']=mean
    info['deteccion']=(data>-1.).mean(0)
    pool=info.loc[info.biotipo.eq('protein_coding')&info.bp.gt(0)&~info.chr.isin(info.loc[[R,V],'chr'])]
    out={}
    for gene in (R,V):
        ref=info.loc[gene]
        dist=np.hypot(np.log2(pool.bp/ref.bp),pool.media-ref.media)
        found=dist.sort_values(kind='stable').iloc[:max(SIZES)]
        out[gene]=info.loc[found.index].assign(distancia=found,posicion=np.arange(1,len(found)+1))
    demand(not len(out[R].index.intersection(out[V].index)),'Controles coincidentes')
    return info,out
def plain(x,y,h):
    rx=residual(x,h);ry=residual(y,h)
    val=pcorr(x,y,h)
    if np.isfinite(val):
        np.testing.assert_allclose(np.corrcoef(rx,ry)[0,1],val,atol=1.e-11)
    return val
def comparison(q,cl,data,ann,basis,pairs,refs,pop):
    logs=np.log2(.5+data)
    info,targets=matching(logs,ann)
    pos=ann.index.get_indexer
    v=logs[:,pos([R,V])]
    a,b=[logs[:,pos(targets[g].index)]for g in (R,V)]
    key=dict(**basis,tipo=cl)
    for g in (R,V):
        v0=info.loc[g]
        sm=targets[g]
        refs.append(sm.rename_axis('gen').reset_index().assign(**key,objetivo=g))
        for k in SIZES:
            p=sm.iloc[:k]
            pop.append(dict(**key,objetivo=g,panel=k,bp=v0.bp,media=v0.media,detecta=v0.deteccion,
                 bp_min=p.bp.min(),bp_mediana=p.bp.median(),bp_max=p.bp.max(),media_min=p.media.min(),media_ref=p.media.median(),
                 media_max=p.media.max(),detecta_ref=p.deteccion.median(),distancia_mediana=p.distancia.median(),distancia_max=p.distancia.max()))
    x=v[:,0];y=v[:,1]
    result={'sin_restar':v}
    for size in SIZES:
        c=a[:,:size];d=b[:,:size]
        g1=c.mean(1);g2=d.mean(1)
        if size==100:result['resta_100']=v-np.c_[g1,g2]
        covs=[('simple',[]),('previo',COV),('amplio',COV+EXTRA+([t for t in q if t.startswith('composicion')]if cl=='media'else []))]
        for name,cov in covs:
            w=q[cov].to_numpy(dtype=float)
            if not np.isfinite(w).all():continue
            h=regressors(w)
            if len(q)-h.shape[1]-1<8:continue
            aa=normalized(residual(c,h));bb=normalized(residual(d,h))
            uv=normalized(residual(v,h))
            actual=plain(x,y,h)
            n1=uv[:,0]@bb;n2=aa.T@uv[:,1];n3=(aa.T@bb).ravel()
            control={}
            for tag,z in [('cambia_VGF',n1),('cambia_RUNX2',n2),('cambia_ambos',n3)]:
                t=z[np.isfinite(z)]
                control.update({tag+'_validos':len(t),tag+'_mas_negativos':int(np.sum(t<=actual)),
                                tag+'_mediana':np.median(t),tag+'_p5':np.quantile(t,.05),tag+'_p95':np.quantile(t,.95)})
            pairs.append(dict(**key,panel=size,modelo=name,r=actual,**control))
            for scale,xx,yy,adjustment in [('original',x,y,w),('restar',x-g1,y-g2,w),('ajustar',x,y,np.column_stack([w,g1,g2])),
                      ('solo_RUNX2',x-g1,y,w),('solo_VGF',x,y-g2,w),('referencias',g1,g2,w)]:
                hh=regressors(adjustment)
                t=hc3(xx,yy,adjustment,rank_x=False)
                pc=pcorr(xx,yy,hh)
                yield dict(**key,panel=size,modelo=name,escala=scale,parcial=pc,
                    parcial_rangos=pcorr(rankdata(xx),rankdata(yy),hh),**t)
    return result
def experiment(root):
    pairs=[];refs=[];pop=[];results=[]
    for r,m,ids,adj,out,counts,exc,ann in panel(root):
        print('Estudio',r,len(ids),flush=True)
        for k,log in out.items():
            basis=dict(region=r,metodo=m,nucleos=int((counts if k=='media'else counts[SUB.index(k)]).sum()))
            results.extend(comparison(adj[k],k,log,ann,basis,pairs,refs,pop))
    z=pd.DataFrame(results)
    z['holm_total']=p_adjust(z.p)
    index=z.region.isin(['MTG','DFC'])&z.modelo.eq('previo')&z.escala.eq('restar')&z.panel.eq(100)
    demand(index.sum()==10,'Panel principal')
    z.loc[index,'holm10']=p_adjust(z.loc[index,'p'],m=10)
    s=pd.DataFrame(pairs);g=pd.DataFrame(pop);p=pd.concat(refs,ignore_index=True)
    for k,t in [('efectos',z),('matrices',s),('longitud',g),('seleccion',p)]:
        emit(root/'res','sea_control_'+k,t)
    print(z.loc[index,['region','tipo','n','parcial','parcial_rangos','b','li','ls','p','holm10','holm_total']].round(5).to_string(index=False),flush=True)
    print(s.loc[s.region.isin(['MTG','DFC'])&s.panel.eq(100)&s.modelo.eq('previo'),
      ['region','tipo','r','cambia_VGF_mas_negativos','cambia_RUNX2_mas_negativos','cambia_ambos_mas_negativos','cambia_ambos_mediana']].round(4).to_string(index=False),flush=True)
if __name__=='__main__':experiment(Path(sys.argv[1]))
