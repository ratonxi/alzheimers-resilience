"""Asociación del programa de activación en tejido prefrontal. Sin escoger los genes por asociación con tejido."""
from r84_pfc_repro import *
from r90_programa import *
ACT='GABA240_100'
TYP0=['InN','InN PVALB','InN SST','InN LAMP5','InN VIP','ExN']
THREE0=['actividad_razon','edad_razon','edad_actividad']
def getq(m,names,cnt,det,d,kind,programs):
    q,y,f=pseudobulk(m,cnt,det,d,kind)
    den=q.total.to_numpy()
    a=activity(y,names,den,programs,whole=True)
    for k,v in a.items():q[k]=v
    ix=names.get_indexer(['VGF','SCG2','RUNX2'])
    assert ix.min()>=0
    for j,k in zip(ix,['VGF','SCG2','RUNX2'],strict=True):
        q[k]=y[:,j];q['log'+k]=np.log2(.5+1.e6*y[:,j]/den)
        q['det'+k]=f[:,j]/q.n
    q['coef']=np.log2((q.VGF+.5)/(q.SCG2+.5))
    q['coef1']=np.log2((q.VGF+1.)/(q.SCG2+1.))
    q['ambos']=(q.VGF>0)&(q.SCG2>0)
    q['coef0']=np.log2(q.VGF.where(q.ambos)/q.SCG2.where(q.ambos))
    q['coefdet']=np.log2((q.detVGF*q.n+.5)/(q.detSCG2*q.n+.5))
    q['suma']=np.log2(.5+1.e6*(q.VGF+q.SCG2)/den)
    return q
def measure(q,x,y,how,extra=(),flags=None,group='principal'):
    if flags is None:flags=np.ones(len(q),bool)
    u=q.loc[flags].dropna(subset=[x,y]+list(extra)).copy()
    desc=dict(n=len(u),ambos=u.ambos.sum(),cerosvgf=u.VGF.eq(0).sum(),cerosscg=u.SCG2.eq(0).sum(),nucleos=u.n.sum(),
              tipo_ajuste=how,x=x,y=y,grupo=group,suficiente=False)
    if len(u)<16:return desc
    if how=='simple':z=np.empty((len(u),0))
    else:
        z=covars(u,how)
        if x!='Age':z=np.column_stack([z,u.Age])
    if extra:z=np.column_stack([z,u[list(extra)].to_numpy(float)])
    if u[x].std()<1.e-10 or u[y].std()<1.e-10:return desc
    w=regress(u[x],u[y],z)
    if w is None:return desc
    res=fields(w,0)
    if x=='Age':res.update(decada=10*res['beta'],li_decada=10*res['li'],ls_decada=10*res['ls'])
    sufficient=bool(len(u)>=30 and res['df']>=15 and u.ambos.mean()>=.5 and np.isfinite(res['p']))
    desc.update(res,suficiente=sufficient)
    return desc
def mainset(q,typ):
    trials=[('actividad_razon',ACT,'coef'),('edad_razon','Age','coef'),('edad_actividad','Age',ACT)]
    out=[]
    for how in ('profundidad','lote','simple','calidad'):
        for label,x,y in trials:
            flag=q.n.ge(50)
            for tag,msk in [('principal',flag),('min30',q.n.ge(30)),('min100',q.n.ge(100)),
                     ('desde65',flag&q.Age.ge(65)),('antes65',flag&q.Age.lt(65)),('sin90',flag&q.Age.lt(90))]:
                out.append(dict(tipo=typ,prueba=label,**measure(q,x,y,how,flags=msk,group=tag)))
    return out
def controls(q,typ,programs):
    flags=q.n.ge(50)
    rows=[]
    def add(label,x,y,extra=()):
        item=measure(q,x,y,'profundidad',extra=extra,flags=flags,group=label)
        rows.append(dict(tipo=typ,**item))
    for k in ['coef','coef1','coef0','coefdet','logVGF','logSCG2','logRUNX2','detVGF','detSCG2','suma']:
        add('indice',ACT,k)
        add('edad','Age',k)
        add('estres',ACT,k,('estres',))
    for k in programs:
        if k not in q:continue
        add('otro_indice',k,'coef')
        add('otro_edad','Age',k)
    add('edad_condicionada','Age','coef',(ACT,))
    add('VGF_ajustado',ACT,'logVGF',('logSCG2',))
    add('SCG2_ajustado',ACT,'logSCG2',('logVGF',))
    return rows
def robust_components(q,typ,y,names,programs):
    def get(group):
        idx=names.get_indexer(group)
        return idx[idx>=0]
    a,b=programs[ACT]
    plus=get(a);minus=get(b)
    flags=q.n.ge(50)
    u=q[flags]
    tt=np.where(flags)[0]
    z=np.column_stack([covars(u,'profundidad'),u.Age])
    if len(u)<30:return []
    arr=[]
    for keys,sign in [(plus,1.),(minus,-1.)]:
        mat=np.log2(.5+1.e6*y[tt][:,keys]/u.total.to_numpy()[:,None])
        centered=mat-mat.mean(1)[:,None]
        new=u[ACT].to_numpy()[:,None]-sign*centered/(len(keys)-1)
        for j,k in enumerate(names[keys]):
            r=regress(new[:,j],u.coef,z)
            if r is not None:arr.append(dict(tipo=typ,gen=k,n=len(u),parcial=r['parcial'][0],beta=r['beta'][0],p=r['p'][0]))
    return arr
def linked_adult(allq):
    a=[]
    for typ,ref in [('InN','ExN'),('ExN','InN'),('InN PVALB','InN SST'),('InN SST','InN PVALB'),('InN VIP','InN LAMP5'),('InN LAMP5','InN VIP')]:
        u=allq[typ].loc[allq[typ].n.ge(50)].copy()
        v=allq[ref].loc[allq[ref].n.ge(50)].copy()
        d=u.join(v[[ACT,'coef','n','depth']].add_suffix('_2'),how='inner')
        d['A']=d[ACT]-d[ACT+'_2']
        d['Y']=d.coef-d.coef_2
        d['logN2']=np.log(d.n_2);d['logD2']=np.log(d.depth_2)
        for x,y,extra,tag in [(ACT,'coef',(), 'propio'),(ACT+'_2','coef',(),'cruzado'),(ACT,'coef',(ACT+'_2',),'condicional'),('A','Y',(),'diferencia')]:
            r=measure(d,x,y,'profundidad',extra=list(extra)+['logN2','logD2'],group=tag)
            a.append(dict(tipo=typ,referencia=ref,**r))
    return a
def holm_adult(t,idx,m,col):
    z=t.loc[idx]
    t.loc[idx,col]=holm90(z.p.where(z.suficiente,1),m)
def run90(root):
    mods=lists(module_table())
    m,names,cnt,det=readpacked(root)
    d=demographics(root)
    keys=TYP0+['Astro','MG','Oligo','OPC','VC']
    s=support(mods,names)
    emit90('pfc_cobertura',s)
    print(s.groupby(['modulo','lado']).disponible.sum().to_dict(),flush=True)
    a=[];b=[];c=[];groups={}
    for typ in keys:
        q=getq(m,names,cnt,det,d,typ,mods)
        groups[typ]=q
        a.extend(mainset(q,typ))
        b.extend(controls(q,typ,mods))
        if typ in TYP0:
            _,y,_=pseudobulk(m,cnt,det,d,typ)
            c.extend(robust_components(q,typ,y,names,mods))
        print(typ,len(q),int(q.n.ge(50).sum()),int(q.ambos.sum()),flush=True)
    u=pd.DataFrame(a)
    for (_,_,nerve),z in u.groupby(['tipo_ajuste','grupo',u.tipo.isin(TYP0)],observed=True):
        idx=u.index.isin(z.index)
        n=6 if nerve else 5
        assert idx.sum()==n*3
        holm_adult(u,idx,n*3,'holm_completo')
        for label in THREE0:holm_adult(u,idx&u.prueba.eq(label),n,'holm_familia')
    holm_adult(u,u.tipo.notna(),len(u),'holm_todo')
    emit90('pfc_indice',u)
    for k,vals in [('sensibilidad',b),('cruces',linked_adult(groups))]:
        w=pd.DataFrame(vals)
        holm_adult(w,w.tipo.notna(),len(w),'holm_todo')
        emit90('pfc_'+k,w)
    emit90('pfc_dejar_gen',c)
    print(u[u.tipo.isin(TYP0)&u.grupo.eq('principal')&u.tipo_ajuste.eq('profundidad')][['tipo','prueba','n','ambos','parcial','beta','li','ls','holm_familia','holm_completo']].round(5).to_string(index=False),flush=True)
if __name__=='__main__':run90(Path(sys.argv[1]))
