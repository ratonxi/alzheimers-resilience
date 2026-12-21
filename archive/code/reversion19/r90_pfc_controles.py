"""Control por edad, composición y genes de abundancia parecida para un índice definido fuera del tejido."""
from r90_pfc import *
from scipy.spatial import cKDTree
RNG90=992602
K0=4999
ADJUST='profundidad'
MARKERS=['GAD1','GAD2','SLC32A1','SLC17A7','PVALB','SST','LAMP5','VIP','RBFOX3','SYN1','SYP']
def space(z):
    h=np.array(z,float)
    h=h[:,np.std(h,axis=0)>1.e-12]
    h=np.column_stack([np.ones(len(h)),(h-h.mean(axis=0))/h.std(axis=0)])
    u,s,_=np.linalg.svd(h,full_matrices=False)
    return u[:,s>s[0]*1.e-10]
def residual(y,z):
    return y-z@(z.T@y)
def corrset(x,y,z):
    w=residual(x,z);v=residual(y,z)
    a=np.linalg.norm(w,axis=0)
    b=np.linalg.norm(v,axis=0)
    assert a.min()>1.e-10 and b.min()>1.e-10
    return (w/a).T@(v/b)
def complete(u,x,y,z):
    h=space(z)
    keep=np.sum(h*h,axis=1)<1.-1.e-10
    a=residual(x,h);b=residual(y,h)
    ss=a@a
    ans=dict(original=len(u),retiradas=(~keep).sum(),n_activo=keep.sum())
    if ss<1.e-12:return ans
    orig=a@b/ss
    ans['b_original']=orig
    if not keep.all():
        assert abs(a[~keep]).max()<1.e-7 and abs(b[~keep]).max()<1.e-7
    a=regress(x[keep],y[keep],z[keep])
    if a is not None:
        ans.update(fields(a,0))
        np.testing.assert_allclose(ans['beta'],orig,rtol=1.e-8,atol=1.e-9)
    return ans
def byage(q,typ):
    out=[]
    for group,mask in [('cohorte',q.n.ge(50)),('desde65',q.n.ge(50)&q.Age.ge(65)),('antes65',q.n.ge(50)&q.Age.lt(65))]:
        u=q[mask]
        if len(u)<25:continue
        for kind,x,y in [('indice',ACT,'coef'),('edad','Age','coef'),('indice_edad','Age',ACT)]:
            for how in [ADJUST,'calidad','lote','banco']:
                z=covars(u,how)
                if x!= 'Age':z=np.column_stack([z,u.Age])
                r=complete(u,u[x].to_numpy(float),u[y].to_numpy(float),z)
                out.append(dict(tipo=typ,grupo=group,prueba=kind,ajuste=how,ambos=int(u.ambos.sum()),**r))
    return out
def interaction(q,typ):
    u=q[q.n.ge(50)]
    out=[]
    x=u[ACT].to_numpy(float)
    x=x-x.mean()
    for label,v in [('edad10',(u.Age.to_numpy()-65.)/10.),('tramo',u.Age.ge(65).to_numpy(float))]:
        z=np.column_stack([covars(u,ADJUST),u.Age,x,v])
        r=complete(u,x*v,u.coef.to_numpy(),z)
        out.append(dict(tipo=typ,prueba=label,**r))
    return out
def precision(q,typ,raw,nm,count):
    keep=q.n.ge(50).to_numpy()
    u=q[keep]
    nu=raw[keep]
    t=u.total.to_numpy(float)
    z=covars(u,ADJUST)
    choices=['Age',ACT]
    idx=nm.get_indexer(MARKERS)
    markers=np.log2(.5+1.e6*nu[:,idx[idx>=0]]/t[:,None])
    c=np.array(count)[keep]
    ret=[]
    tests=[('solo',np.empty((len(u),0))),('identidad',markers),('tecnica',np.column_stack([u.mt,u.rb,u.doble,markers]))]
    if c.shape[1]>1:tests.extend([('mezcla',c[:,1:]),('ambos',np.column_stack([markers,c[:,1:]]))])
    for key,v in tests:
        for x in choices:
            adj=np.column_stack([z,v])
            if x!= 'Age':adj=np.column_stack([adj,u.Age])
            r=complete(u,u[x].to_numpy(),u.coef.to_numpy(),adj)
            ret.append(dict(tipo=typ,prueba=x,ajuste=key,componentes=markers.shape[1],**r))
    return ret
def subs(q,m,typ):
    sub=m.loc[m.ct.eq(typ)if typ in TYPES else m['sub'].eq(typ)]
    c=pd.crosstab(sub.pid,sub['sub'],sub.n,aggfunc='sum').reindex(q.index).fillna(0)
    np.testing.assert_array_equal(c.sum(axis=1).to_numpy(),q.n.to_numpy())
    return c.to_numpy()/q.n.to_numpy()[:,None]
def matched_idx(pool,b,focus,rng,k):
    # b son las tres variables de similitud. Evitar repeticiones en cada lista.
    assert not set(pool)&set(focus)
    candidates=60
    nn=cKDTree(b[pool])
    dist,ix=nn.query(b[focus],k=candidates)
    assert np.isfinite(dist).all()and len(pool)>250
    ix=pool[ix]
    n=len(focus)
    picked=np.empty((k,n),np.int32)
    rows=np.arange(k)
    # Primero los perfiles menos comunes. Para cada uno se sortean alternativas entre las 60.
    ordering=np.argsort(-dist[:,-1],kind='stable')
    used=np.zeros((k,len(b)),bool)
    for it,j in enumerate(ordering):
        opt=ix[j]
        choice=opt[rng.integers(0,len(opt),k)]
        flag=used[rows,choice]
        tries=0
        while flag.any():
            choice[flag]=opt[rng.integers(0,len(opt),flag.sum())]
            flag=used[rows,choice]
            tries+=1
            if tries>200:
                for a in np.flatnonzero(flag):
                    valid=opt[~used[a,opt]]
                    assert len(valid)>0,'Faltan vecinos'
                    choice[a]=rng.choice(valid)
                break
        assert not used[rows,choice].any()
        used[rows,choice]=True
        picked[:,j]=choice
    assert (used.sum(1)==n).all()
    return picked,dist
def controlsum(w,ii,na):
    out=np.empty((w.shape[0],len(ii)),float)
    for j in range(0,len(ii),40):
        ix=ii[j:j+40]
        # w transpuesta en memoria contigua.
        x=w.T[ix]
        out[:,j:j+len(ix)]=(x[:,:na].mean(1)-x[:,na:].mean(1)).T
    return out
def profile(q,typ,y,names,mods,rng):
    choose=q.n.ge(50).to_numpy()
    u=q[choose]
    count=y[choose]
    mu=u.total.to_numpy(float)
    w=np.log2(.5+1.e6*count/mu[:,None])
    w=np.asfortranarray(w)
    b0=np.stack([w.mean(axis=0),w.std(axis=0),(count>0).mean(axis=0)],axis=1)
    up,down=mods[ACT]
    a=names.get_indexer(up);a=a[a>=0]
    b=names.get_indexer(down);b=b[b>=0]
    assert len(a)>=80 and len(b)>=80
    focus=np.r_[a,b]
    skip=gene_set()[0]|REMOVE|set(up+down)
    pool=np.flatnonzero((~np.array([excludes(g,skip)for g in names]))&(b0[:,1]>1.e-6))
    std=b0[pool].std(0)
    assert std.min()>0.
    scaled=b0/std
    picked,dist=matched_idx(pool,scaled,focus,rng,K0)
    na=len(a)
    out=[]
    for tag,ix in [('positiva',slice(0,na)),('negativa',slice(na,None))]:
        j=focus[ix]
        s=picked[:,ix]
        for col,k in enumerate(['logCPM','desviacion','positivas']):
            r=b0[j,col]
            t=b0[s,col]
            out.append(dict(tipo=typ,sentido=tag,caracteristica=k,n=len(j),casos=r.mean(),controles=t.mean(),sd=std[col],
               dif_abs=np.abs(t-r).mean(),distancia_60_maxima=dist[ix,-1].max(),distancia_60_mediana=np.median(dist[ix,-1]),unicos=len(np.unique(s))))
    x=controlsum(w,focus[None,:],na)
    np.testing.assert_allclose(x[:,0],u[ACT],rtol=1.e-11,atol=1.e-12)
    z=covars(u,ADJUST)
    zz=space(np.column_stack([z,u.Age]))
    age=space(z)
    targets=['coef','logVGF','logSCG2','logRUNX2','suma','Age']
    def rvalues(x):
        return np.column_stack([corrset(x,u[targets[:-1]].to_numpy(),zz),corrset(x,u[['Age']].to_numpy(),age)])
    reference=rvalues(x).ravel()
    changes=[]
    for tag in ['proximos','signos']:
        if tag=='proximos':
            test=controlsum(w,picked,na)
        else:
            rnd=rng.random((K0,len(focus))).argsort(axis=1)
            test=controlsum(w,focus[rnd],na)
        z0=rvalues(test)
        for j,k in enumerate(targets):
            obs=reference[j]
            y0=z0[:,j]
            nabs=(np.abs(y0)>=abs(obs)-1.e-12).sum()
            signed=(y0>=obs-1.e-12).sum()if obs>=0 else (y0<=obs+1.e-12).sum()
            changes.append(dict(tipo=typ,control=tag,contraste=k,n=len(u),suben=len(a),bajan=len(b),m=K0,parcial=obs,media=y0.mean(),
                sd=y0.std(),p025=np.quantile(y0,.025),mediana=np.median(y0),p975=np.quantile(y0,.975),
                n_exceden=nabs,exceden_mismo=signed,p=(1+nabs)/(K0+1),p_dir=(1+signed)/(K0+1)))
    return changes,out
def run(root):
    mods=lists(module_table())
    m,nm,cnt,det=readpacked(root)
    d=demographics(root)
    a=[];b=[];c=[];e=[];f=[]
    for j,typ in enumerate(TYP0):
        rng=np.random.default_rng(RNG90+j)
        q=getq(m,nm,cnt,det,d,typ,mods)
        qq,y,dd=pseudobulk(m,cnt,det,d,typ)
        assert q.index.equals(qq.index)
        a.extend(byage(q,typ))
        b.extend(interaction(q,typ))
        c.extend(precision(q,typ,y,nm,subs(q,m,typ)))
        print(typ,'edades',len(q),flush=True)
        profiles,bal=profile(q,typ,y,nm,mods,rng)
        e.extend(profiles);f.extend(bal)
        print(typ,'controles',len(profiles),flush=True)
    t=pd.DataFrame(a)
    t['holm_todo']=holm90(t.p,len(t))
    for _,z in t.groupby(['grupo','ajuste']):
        t.loc[z.index,'holm18']=holm90(z.p,18)
    emit90('pfc_edad_revisada',t)
    t=pd.DataFrame(b);t['holm12']=holm90(t.p,12)
    emit90('pfc_interaccion',t)
    t=pd.DataFrame(c);t['holm_todo']=holm90(t.p,len(t))
    emit90('pfc_mezcla',t)
    t=pd.DataFrame(e)
    for _,z in t.groupby('control'):
        assert len(z)==36
        t.loc[z.index,'holm36']=holm90(z.p,36)
    t['holm72']=holm90(t.p,72)
    emit90('pfc_listas',t)
    emit90('pfc_equilibrio',f)
    print(t[t.contraste.eq('coef')][['control','tipo','parcial','p025','p975','p','holm36']].round(5).to_string(index=False),flush=True)
if __name__=='__main__':run(Path(sys.argv[1]))
