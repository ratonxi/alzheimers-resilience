"""Análisis fijado de las parejas del atlas de Chicago. Solo se exponen resultados agregados."""
from r84_liu_modelo import *
SIDES=['ARN','ATAC','estricta']
MODS=['base','calidad','simple','activos','conjunto']
def select(d,side,kind):
    cl='Inh'if kind=='inh'else 'Exc'
    keep=d.Acl.eq(cl)&d.Rcl.eq(cl)
    if side=='estricta':keep&=d.par_fino
    p=d.loc[keep].copy()
    p['asignada']=p.G_A if side=='ATAC' else p.G_R
    return p
def support(row,nx,ny):
    return bool('p'in row and row.get('informativas',0)>=30 and min(nx,ny)>=50)
def fit7(t,side,mod,ref=None):
    if not len(t):return []
    names,pr,u,v=layout()
    rows=[]
    for gene in G7:
        genes=list(dict.fromkeys([gene,'VGF']))
        if mod=='conjunto':genes=G7
        ctl=panel(t,genes,mod=='calidad')
        if mod=='simple':ctl=np.empty((len(t),0))
        ok=np.isfinite(ctl).all(axis=1)
        if not ok.any():continue
        d=t.loc[ok]
        pid=d.pid.to_numpy()
        group=center(d,side)
        x=d[gene].gt(0).to_numpy()
        vgf=d.VGF.gt(0).to_numpy()
        pico=d[pr['VGF']].gt(0).to_numpy()
        tst=[('ARN',vgf),('pico',pico),
             ('externa',pico-d.ext.to_numpy()),('frecuencia',pico-d.freq.to_numpy()),
             ('control_externo',d.ext.to_numpy()),('control_frecuencia',d.freq.to_numpy())]
        if gene=='VGF':tst=tst[1:]
        genes_exc=[g for g in genes if g!=gene and g!='VGF']
        z=ctl[ok]
        if mod=='conjunto'and genes_exc:z=np.column_stack([z,d[genes_exc].gt(0).to_numpy()])
        active=np.c_[x,vgf]if mod=='activos'else None
        y=np.column_stack([r for _,r in tst])
        for (lab,_),row in zip(tst,model(x,y,z,pid,group,active),strict=True):
            rows.append(dict(gen=gene,medida=lab,disponibles=len(t),**row))
        if mod=='conjunto'and gene!='VGF':
            for lab,yy,zz in [('ARN_con_pico',vgf,pico),('pico_con_ARN',pico,vgf)]:
                row=model(x,yy,np.column_stack([z,zz]),pid,group)[0]
                rows.append(dict(gen=gene,medida=lab,disponibles=len(t),**row))
        if mod=='base'and ref is not None:
            ctrl=u+v
            y0=np.c_[pico,d[ctrl].gt(0).to_numpy()]
            allres=model(x,y0,z,pid,group)
            for k,rr in zip(['sitio']+ctrl,allres,strict=True):
                ref.append(dict(gen=gene,ventana=k,referencia='sitio' if k=='sitio'else('ext'if k in u else 'freq'),**rr))
            if 'b'in allres[0]:
                for labs,a,b in [('externa',1,1+len(u)),('frecuencia',1+len(u),len(ctrl)+1)]:
                    item=next(r for r in rows if r['gen']==gene and r['medida']==labs)
                    if 'b'in item and all('pendiente'in r for r in allres[a:b]):
                        np.testing.assert_allclose(item['b'],allres[0]['b']-np.mean([r['pendiente'] for r in allres[a:b]]),atol=2.e-8)
    for r in rows:
        if 'X'not in r:continue
        if r['medida']in ['externa','frecuencia']:
            pair=next(q for q in rows if q['gen']==r['gen']and q['medida']=='pico')
            for k in ['Y','ambos','varian_Y']:r[k]=pair[k]
        r['suficiente']=support(r,r['X'],r['Y'])
    return rows
def adjust(tab,idx0,lab,m):
    assert idx0.sum()<=m,(idx0.sum(),lab,m)
    for col,name in [('p','nominal'),('p_b','centrado'),('p','soporte')]:
        p=tab.loc[idx0,col].fillna(1.)
        if name=='soporte':p=p.where(tab.loc[idx0,'suficiente'].eq(True),1.)
        tab.loc[idx0,'holm_'+lab+'_'+name]=holm(p,m)
def run7(d):
    rows=[];refs=[];spec=[]
    for side in SIDES:
        f=select(d,side,'inh')
        print(side,'inhibidoras',len(f),f.asignada.value_counts().to_dict(),flush=True)
        for group in NAMES+['Chandelier']:
            u=f[f.asignada.eq(group)]
            for mod in (MODS if side=='ARN'else MODS[:2]):
                if group=='Chandelier'and mod!='base':continue
                meta=dict(criterio=side,tipo=group,modelo=mod)
                z=[] if (side=='ARN'and mod=='base')else None
                rows.extend(dict(**meta,**r)for r in fit7(u,side,mod,z))
                if z:refs.extend(dict(**meta,**r)for r in z)
            if side=='ARN' and group!='Chandelier':
                for by in ['BrainRegion','Rtipo','Pathology','Study']:
                    for level,ss in u.groupby(by,observed=True):
                        if len(ss)<25:continue
                        spec.extend(dict(tipo=group,dimension=by,nivel=str(level),**r)for r in fit7(ss,side,'base'))
    z=pd.DataFrame(rows)
    print('filas',len(z),flush=True)
    for (side,mod),c in z.groupby(['criterio','modelo']):
        ix=z.index.isin(c.index)&z.tipo.isin(NAMES)
        base=ix&z.medida.isin(['ARN','pico'])
        adjust(z,base,'20',20)
        adjust(z,ix&z.medida.isin(['externa','frecuencia']),'24',24)
        if mod=='conjunto':adjust(z,ix&z.medida.isin(['ARN_con_pico','pico_con_ARN']),'16',16)
    adjust(z,z.tipo.isin(NAMES),'todas',len(z[z.tipo.isin(NAMES)]))
    emit(OUT,'liu_enlace_7',z)
    emit(OUT,'liu_enlace_7_control',refs)
    emit(OUT,'liu_enlace_7_estratos',spec)
    v=z[z.tipo.isin(NAMES)&z.modelo.eq('base')&z.criterio.eq('ARN')&z.medida.isin(['ARN','pico'])]
    print(v[['tipo','gen','medida','nucleos','informativas','X','Y','ambos','b','li','ls','p','holm_20_soporte']].round(5).to_string(index=False),flush=True)
def fit18(t,side,mod,genes=G18):
    if not len(t):return []
    names,pr,u,v=layout()
    labs=[k for k in pr if k!='VGF']
    rows=[]
    for gene in genes:
        if gene not in t:continue
        used=G18 if mod=='conjunto' else [gene]
        ctl=panel(t,used,mod=='calidad')
        if mod=='simple':ctl=np.empty((len(t),0))
        ok=np.isfinite(ctl).all(axis=1)
        if not ok.any():continue
        d=t.loc[ok]
        pid=d.pid.to_numpy()
        group=center(d,side)
        x=d[gene].gt(0).to_numpy()
        y=d[[pr[w]for w in labs]].gt(0).to_numpy(float)
        z=ctl[ok]
        if mod=='conjunto':z=np.column_stack([z,d[[k for k in G18 if k!=gene]].gt(0).to_numpy()])
        out=np.c_[y,y-d.ext.to_numpy()[:,None],y-d.freq.to_numpy()[:,None]]
        res=model(x,out,z,pid,group)
        for j,k in enumerate(labs):
            c=y[:,j]
            inv=model(c,x,z,pid,group)[0]
            rr=[inv,res[j],res[j+len(labs)],res[j+2*len(labs)]]
            if 'r'in inv and 'r'in res[j]:np.testing.assert_allclose(inv['r'],res[j]['r'],rtol=5.e-9,atol=5.e-9)
            for lab,rec in zip(['ARN_por_pico','pico_por_ARN','externa','frecuencia'],rr,strict=True):
                if lab in ['externa','frecuencia']:
                    for field in ('Y','ambos','varian_Y'):rec[field]=res[j][field]
                rec['suficiente']=support(rec,rec['X'],rec['Y'])
                rows.append(dict(gen=gene,sitio=k,medida=lab,disponibles=len(t),**rec))
    return rows
def run18(d):
    rows=[];spec=[];extras=[]
    for side in SIDES:
        f=select(d,side,'exc')
        print(side,'excitatorias',len(f),f.asignada.value_counts().to_dict(),flush=True)
        for group,u in [('todas',f),*f.groupby('asignada',observed=True)]:
            for mod in (['base','simple','calidad','conjunto'] if side=='ARN'else ['base','calidad']):
                meta=dict(criterio=side,tipo=group,modelo=mod)
                rows.extend(dict(**meta,**r)for r in fit18(u,side,mod))
        if side=='ARN':
            for by in ['BrainRegion','Rtipo','Pathology','Study']:
                for level,ss in f.groupby(by,observed=True):
                    if len(ss)<25:continue
                    spec.extend(dict(dimension=by,nivel=str(level),**r)for r in fit18(ss,side,'base'))
            extras.extend(fit18(f,side,'base',EXTRAS))
    z=pd.DataFrame(rows)
    for (side,mod),c in z.groupby(['criterio','modelo']):
        ix=z.index.isin(c.index)
        base=ix&z.sitio.isin(list(M18)[:3])&z.medida.eq('ARN_por_pico')
        adjust(z,base&z.tipo.eq('todas'),'6',6)
        adjust(z,base,'tipos',6*c.tipo.nunique())
        adjust(z,ix&z.sitio.isin(list(M18)[:3])&z.medida.eq('pico_por_ARN'),'inversa',6*c.tipo.nunique())
        adjust(z,ix&z.sitio.isin(list(M18)[:3])&z.medida.isin(['externa','frecuencia']),'referencia',12*c.tipo.nunique())
    adjust(z,z.modelo.notna(),'todas',len(z))
    emit(OUT,'liu_enlace_18',z)
    emit(OUT,'liu_enlace_18_estratos',spec)
    if extras:
        e=pd.DataFrame(extras)
        adjust(e,e.gen.notna(),'vecinos',len(EXTRAS)*4*4)
        emit(OUT,'liu_enlace_18_vecinos',e)
    v=z[z.tipo.isin(['todas','Exc L6b'])&z.modelo.eq('base')&z.criterio.eq('ARN')&z.medida.eq('ARN_por_pico')]
    print(v[['tipo','gen','sitio','nucleos','informativas','X','Y','ambos','b','li','ls','p','holm_6_soporte','holm_tipos_soporte']].round(5).to_string(index=False),flush=True)
EXTRAS='CCBE1 FECH LMAN1 MALT1 SEC11C ST8SIA3 TXNL1 WDR7 ZNF532 ATP8B1-AS1 ONECUT2 NARS NARS1'.split()
def main():
    test()
    a=table('liu_cobertura_arn')
    avail=set(a.loc[a.n.eq(1),'gen'])
    assert set(G18+G7)<=avail
    d=joined(extra_r=[g for g in EXTRAS if g in avail])
    diag(d)
    if '7'in sys.argv:run7(d)
    if '18'in sys.argv:run18(d)
if __name__=='__main__':main()
