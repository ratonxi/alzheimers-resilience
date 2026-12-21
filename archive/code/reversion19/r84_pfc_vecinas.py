"""Sensibilidad exploratoria de las cinco ventanas por colección, banco y marcador."""
from r84_secrecion_sensibilidad import loadstudy
from r84_pfc_local import *
def avg(x):
    n=len(x);m=x.mean(0);se=x.std(0,ddof=1)/np.sqrt(n)
    gb=stats.t.ppf(.975,n-1)*se
    p=2*stats.t.sf(abs(m)/np.where(se>0,se,np.inf),n-1)
    return m,gb,p
def localized(root):
    f=dfres(root,'pfc_seleccion_atac')
    idx=f.loc[f.amplia.gt(0)].sort_values('lo')
    cols=idx.loc[idx.objetivo,'columna'].to_list()+idx.loc[~idx.objetivo,'columna'].to_list()
    require(len(cols)==5 and idx.bp.eq(500).all(),'Cinco intervalos')
    views=cols+['dif_'+k for k in cols[1:]]+['dif_media']
    ref=dfres(root,'pfc_local_muestras')
    rows=[];diff=[]
    for cl in ['Sst','Pvalb','Lamp5','Vip']:
        d,ctrl=loadstudy(root,'pfc',cl)
        y=tests(d,cols)
        for tag in ['base','SCG2','SCG2_otras','SCG2_otras_sin_picos','RUNX2']:
            if tag=='base':
                x,n=marker(d,cols,tag)
            else:
                n=[tag.split('_')[0]]+(['VGF','SST']if 'otras'in tag else [])
                remove=list(dict.fromkeys(n+['VGF']))
                r=d[remove].to_numpy(float)
                qu=np.column_stack([d.u-r.sum(axis=1),d.g-(r>0).sum(axis=1),d.f,d.picos-(d.regionales if 'sin_picos'in tag else 0)])
                require(np.isfinite(qu).all()and(qu>0).all(),'Calidad')
                x=np.column_stack([d[n].gt(0),np.log10(qu)])
            v,ok,meta=people(d,x,y,len(n))
            b=v[:,0,:]
            np.testing.assert_allclose(b[:,:1]-b[:,1:5],b[:,5:9],atol=2.e-8)
            np.testing.assert_allclose(b[:,5:9].mean(axis=1),b[:,9],atol=2.e-8)
            if tag=='base'and len(b)>1:
                orig=ref[ref.modelo.eq('base')&ref.tipo.eq(d['sub'].iloc[0])&ref.predictor.eq('VGF')].set_index('ventana')
                np.testing.assert_allclose(orig.loc[views,'media'],b.mean(axis=0),atol=1.e-7)
            if cl=='Sst'and tag=='base':require(len(ok)==255 and ok.n.sum()==50414,'Referencia SST')
            ok['banco']=d.groupby('pid').BrainBank.first().loc[ok.pid].to_numpy()
            masks={'todas':np.ones(len(ok),bool)}
            for key in ['cohorte','banco']:
                for val in sorted(d.coh.unique() if key=='cohorte'else d.BrainBank.unique()):
                    masks[key+'_'+str(val)]=ok[key].eq(val).to_numpy()
            for group,mask in masks.items():
                sample=b[mask];count=len(sample)
                if count<5:continue
                means,rng,p=avg(sample)
                for i,key in enumerate(views):
                    rows.append(dict(tipo=cl,modelo=tag,predictor=n[0],grupo=group,ventana=key,personas=count,
                              nucleos=ok.loc[mask,'n'].sum(),positivos=(sample[:,i]>1.e-9).sum(),negativos=(sample[:,i]<-1.e-9).sum(),
                              media=means[i],li=means[i]-rng[i],ls=means[i]+rng[i],p=p[i],suficiente=count>=15))
            a=b[masks['cohorte_HBCC']];c=b[masks['cohorte_NABEC']]
            if min(len(a),len(c))>=5:
                r=stats.ttest_ind(a,c,equal_var=False)
                lo,hi=r.confidence_interval()
                for i,key in enumerate(views):
                    diff.append(dict(tipo=cl,modelo=tag,predictor=n[0],ventana=key,HBCC=len(a),NABEC=len(c),media=a[:,i].mean()-c[:,i].mean(),
                                li=lo[i],ls=hi[i],p=r.pvalue[i],suficiente=min(len(a),len(c))>=15))
    for lst,tag in [(rows,'colecciones'),(diff,'heterogeneidad')]:
        t=pd.DataFrame(lst)
        good=t.suficiente&t.p.notna()
        budget=4*5*10*(7 if tag=='colecciones'else 1)
        require(len(t)<=budget,'Número de contrastes')
        pv=t.p.where(good,1.).to_numpy()
        t['holm_total']=holm(np.r_[pv,np.ones(budget-len(t))])[:len(t)]
        t.loc[~good,'holm_total']=np.nan
        if tag=='colecciones':
            keep=t.ventana.str.startswith('dif_')&t.grupo.str.startswith('cohorte_')
            for _,idx in t[keep].groupby(['tipo','modelo']).groups.items():
                t.loc[idx,'holm10']=holm(np.r_[pv[idx],np.ones(10-len(idx))])[:len(idx)]
            t.loc[~good,'holm10']=np.nan
            q=t[keep&t.tipo.eq('Sst')&t.modelo.eq('base')]
            print(q[['grupo','ventana','personas','media','li','ls','holm10','holm_total']].round(5).to_string(index=False),flush=True)
        emit(root/'res','pfc_vecinas_'+tag,t)
if __name__=='__main__':localized(Path(sys.argv[1]))
