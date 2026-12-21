"""Exceso de doble ausencia de ARN dentro de los estratos observados de cada donante."""
from r75_sst_medir import *
class Subset:
    def __init__(self,a):
        self.cnt={k[2:]:a[k].to_numpy(dtype=np.int64)for k in a if k.startswith('u_')}
        self.g=a.grupo.to_numpy(int)
        self.n=a.u.to_numpy(float)
        self.d=a.genes.to_numpy(float)
        self.donors,self.w,self.size=np.unique(a.person.to_numpy(int),return_inverse=True,return_counts=True)
        self.ad=a.drop_duplicates('person').set_index('person').loc[self.donors].estrato.to_numpy()
    def pair(self,g,h,mode='dos',offset=0.,dens=1.):
        x=self.cnt[g];y=self.cnt[h]
        n=self.n-x-y;d=self.d-(x>0)-(y>0)
        x=x>0;y=y>0
        # Coarsened exact matching, con amplitud 0,10 log10 UMI y 0,07 log10 genes.
        def step(u,w):
            k=np.floor(np.log10(u)*dens/w+offset).astype(np.int32)
            need(k.min()>=0 and k.max()<2048,'Tamaño')
            return k
        if mode=='solo_persona':s=self.w
        else:s=self.g
        if mode in ('umi','dos'):
            s=s*2048+step(n,.10)
        if mode=='dos':s=s*2048+step(d,.07)
        _,ix,code,n=np.unique(s,return_index=True,return_inverse=True,return_counts=True)
        cc=self.w[ix];nx=np.bincount(code,x);ny=np.bincount(code,y)
        both=np.bincount(code,x&y)
        need(np.array_equal(self.w,cc[code]),'Ha mezclado donantes')
        # El valor esperado es el del emparejamiento aleatorio con los dos totales marginales fijos.
        dw00=n-nx-ny+both
        ref=(n-nx)*(n-ny)/n
        err=dw00-ref
        np.testing.assert_allclose(err,both-nx*ny/n,atol=2e-10)
        informative=(np.minimum(nx,n-nx)>0)&(np.minimum(ny,n-ny)>0)
        def aggregate(z):return np.bincount(cc,z,minlength=len(self.size))
        num=aggregate(err)
        denx=aggregate(nx*(1.-nx/n))
        deny=aggregate(ny*(1.-ny/n))
        den=np.sqrt(np.maximum(0.,denx*deny))
        corr=np.divide(num,den,out=np.full_like(den,np.nan),where=den>1.e-10)
        return dict(n=self.size,estrato=self.ad,ambos=aggregate(both),positivos_x=aggregate(nx),positivos_y=aggregate(ny),
                observados=aggregate(dw00),esperados=aggregate(ref),exceso=100.*num/self.size,corr=corr,informativos=aggregate(n*informative),
                bloques=aggregate(np.ones_like(n)),bloques_contraste=aggregate(informative),cov=num,ssx=denx,ssy=deny)
def summarize(g,h,t,k):
    total=t['n'][k].sum();valid=np.isfinite(t['corr'][k])
    mean=t['exceso'][k].mean()
    denom=np.sqrt(t['ssx'][k].sum()*t['ssy'][k].sum())
    return dict(gen1=g,gen2=h,personas=k.sum(),nucleos=total,
        promedio_x=100.*np.mean(t['positivos_x'][k]/t['n'][k]),promedio_y=100.*np.mean(t['positivos_y'][k]/t['n'][k]),
        observados=t['observados'][k].sum(),esperados=t['esperados'][k].sum(),doble_positivo=t['ambos'][k].sum(),
        bloques=t['bloques'][k].sum(),bloques_contraste=t['bloques_contraste'][k].sum(),informativos=t['informativos'][k].sum(),
        pp=mean,pp_por_nucleo=100.*t['cov'][k].sum()/total,positivos=(t['exceso'][k]>1e-10).sum(),
        con_correlacion=int(valid.sum()),r_media=t['corr'][k][valid].mean()if valid.sum()else np.nan,
        r_agrupada=t['cov'][k].sum()/denom if denom>1.e-10 else np.nan)
def main_zero(source,out):
    d,_=read_join(source)
    pop=Subset(d)
    need(len(pop.cnt)==46,'ARN')
    X,Y=outputset(d)
    v,m,_=by_person(d,X,Y)
    all0=np.ones(len(pop.size),bool)
    sel=np.isin(pop.donors,m.person)
    controls=[('personal','solo_persona',0.,1.),('basal','basal',0.,1.),('UMI','umi',0.,1.),
              ('UMI_genes','dos',0.,1.),('desplazada','dos',.5,1.),('fina','dos',0.,2.),('gruesa','dos',0.,.5)]
    rows=[]
    for label,method,off,scale in controls:
        tab=pop.pair('SST','VGF',method,off,scale)
        for group,mask in [('todos',all0),('soporte_primario',sel),(H,pop.ad==H),(L,pop.ad==L)]:
            s=summarize('SST','VGF',tab,mask)
            x=tab['exceso'][mask]
            s.update({k:v for k,v in contrast(x[:,None])[0].items()if k in ('li','ls','p','mediana','sin_una_min','sin_una_max')})
            rows.append(dict(escala=label,estrato=group,**s))
    t=pd.DataFrame(rows)
    t['holm']=t.groupby('estrato').p.transform(holm)
    emit(out,'ceros',t)
    print(t[t.estrato.eq('todos')][['escala','pp','li','ls','observados','esperados','r_media','informativos','holm']].to_string(index=False),flush=True)
    results=[]
    for i,(g,h) in enumerate(itertools.combinations(sorted(pop.cnt),2)):
        if 'SST'in (g,h):g,h=('SST',h if g=='SST'else g)
        tab=pop.pair(g,h)
        for name,eligible in [('todos',all0),('soporte_primario',sel)]:
            results.append(dict(estrato=name,**summarize(g,h,tab,eligible)))
        if i%250==0:print('Pares',i,flush=True)
    b=pd.DataFrame(results)
    for k in ['pp','r_media','r_agrupada']:
        b['rango_'+k]=b.groupby('estrato')[k].rank(method='min',ascending=False)
    # Referencia de frecuencia sin mirar los resultados de las pruebas.
    dist=[]
    for key,u in b.groupby('estrato'):
        a=u[(u.gen1=='SST')&(u.gen2=='VGF')].iloc[0]
        u=u[~(u.gen1.isin(PRED)|u.gen2.isin(PRED))].copy()
        same=(u.promedio_x-a.promedio_x)**2+(u.promedio_y-a.promedio_y)**2
        swap=(u.promedio_x-a.promedio_y)**2+(u.promedio_y-a.promedio_x)**2
        u['distancia']=np.sqrt(np.minimum(same,swap))
        e=u.nsmallest(50,'distancia')
        for metric in ('pp','r_media','r_agrupada'):
            dist.append(dict(estrato=key,estadistico=metric,referencias=len(e),max_distancia=e.distancia.max(),
                SST_VGF=a[metric],por_encima=(e[metric]>a[metric]).sum(),mediana=e[metric].median(),
                p025=e[metric].quantile(.025),p975=e[metric].quantile(.975)))
    emit(out,'ceros_fondo',b)
    emit(out,'ceros_vecinos',dist)
    print(b[b.gen1.eq('SST')&b.gen2.eq('VGF')][['estrato','rango_pp','rango_r_media','rango_r_agrupada']].to_string(index=False),flush=True)
if __name__=='__main__':main_zero(*map(Path,sys.argv[1:3]))
