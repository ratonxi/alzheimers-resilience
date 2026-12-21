"""Prueba autocontenida de cálculo con perfiles simulados, sin acceso a registros privados."""
from r84_pfc_principal import *
import r84_pfc_principal as pc
import r84_pfc_edad as age
import r84_pfc_interna as ind
import r84_pfc_cruce as cc
import r84_sea_cromatina as chrom
from unittest.mock import patch
from tempfile import TemporaryDirectory
import warnings
def toy():
    g=np.random.default_rng(86401)
    m=84
    age=np.linspace(20,88,m)
    nb=np.arange(m)%4
    ids=pd.DataFrame({'Age':age,'PMI':g.normal(12,2,m),'Sex':g.choice(['M','F'],m),
                      'BrainBank':np.array(['A','B','C','D'])[nb],'cohort':np.where(nb==0,'HBCC','NABEC')})
    pid=np.repeat(np.arange(m),4*67);n=len(pid)
    sub=np.tile(np.repeat(INN,67),m)
    u=g.integers(3000,12000,n)
    data=pd.DataFrame({'pid':pid,'sub':sub,'ct':'InN','coh':ids.cohort.values[pid],'U':u,'G':g.integers(1200,2400,n),
                      'VGF':g.binomial(1,.36,n),'RUNX2':g.binomial(1,.34,n),'SST':g.binomial(1,.26,n),
                      'mt':g.random(n),'rb':g.random(n),'doble':g.random(n),'batch':pid,
                      'f':g.integers(5200,15600,n),'picos':g.integers(3000,6800,n),
                      'cuenta':g.integers(6000,17500,n),'cis':g.integers(5000,6900,n)})
    data['fr']=data.f
    for k in ['Age','PMI','Sex','BrainBank']:data[k]=ids[k].values[pid]
    v=data.VGF.to_numpy();r=data.RUNX2.to_numpy()
    print('Prueba con',n,'células sintéticas',flush=True)
    names=['p'+str(j).zfill(3)for j in range(55)]
    x=g.binomial(1,.25,(n,len(names)))
    x[:,0]=g.binomial(1,.31+.36*v-.12*r)
    data=pd.concat([data,pd.DataFrame(x,columns=names)],axis=1)
    f=pd.DataFrame({'columna':names,'n':x.sum(axis=0),'suma':x.sum(axis=0),'control':np.arange(55)>=5})
    for k,idx in [('objetivo',[0]),('solape',[0]),('tss',[0]),('resto_amplio',[1,2,3,4]),('izquierda',[1,2]),('derecha',[3,4])]:
        f[k]=f.index.isin(idx)
        data['suma_'+k]=x[:,idx].sum(axis=1)
        data['abre_'+k]=data['suma_'+k]>0
    z=data.copy()
    z['alto']=z.Age.ge(52);z['bajo']=~z.alto
    z['principal']=True;z['limpio']=True
    z['gfix']=0;z['gfull']=z.pid;z['glote']=z.pid;z['r']='MTG'
    for k in ('objetivo','izquierda','derecha'):
        z[k]=z['suma_'+k]
    z['tss_idx']=z.suma_tss;z['amplio']=z.suma_resto_amplio
    f['tss_idx']=f.tss;f['amplio']=f.resto_amplio
    z['u']=z.U;z['g']=z.G;z['picos']=z['picos'].astype(float)
    return data,f,ids,z
def entry(out):
    data,f,ids,z=toy()
    info=pd.Series(dict(exactos=0,picos_solape=1))
    with patch.object(pc,'inputs',return_value=(data,f,info)):
        pc.full(out)
    ref=dfres(out,'pfc_por_muestra')
    require(not ref.primaria.any(),'Una aproximación no es un resultado exacto')
    v=ref[ref.modelo.eq('lineal')&ref.grupo.eq('todas')&ref.ventana.eq('objetivo')]
    require(len(v)==5 and v.media.between(27,45).all(),'Recuperación de 36 puntos')
    tag=['VGF','RUNX2','SST']
    truth=pd.DataFrame({'slope':[.09,-.9,.2],'standard_error':[.08,.1,.4],'r_squared':[.72,.45,.48]},index=tag)
    raw=np.log1p(data[tag])
    with patch.object(age,'dataset_pfc',return_value=(ids,data,truth,tag,tag,data[tag],raw)):
        age.validate_truth(out,'rna')
    opts=age.dfres(out,'pfc_s3_rna_resumen')
    require(len(opts)==260,'Fórmulas de edad')
    with patch.object(ind,'demographics',return_value=ids),patch.object(ind,'load_private',return_value=data),patch.object(ind,'N',len(ids)):
        ind.types(out)
    a=dfres(out,'pfc_interna')
    require(len(a[a.umbral.eq(4000)&a.grupo.eq('todas')&a.medida.eq('deteccion')])==5,'Contrastes de profundidad')
    ctl=chrom.estimates(z.loc[z['sub']==INN[0]].reset_index(drop=True),f,'Sst')
    for key in ['personas','agrupado']:
        d=pd.DataFrame(ctl[key]);v=d.loc[(d.grupo=='todas')&(d.modelo=='lineal')&(d.ventana=='objetivo')]
        require(len(v)==2 and 27<v[v.predictor.eq('VGF')].media.iat[0]<45 and -20<v[v.predictor.eq('RUNX2')].media.iat[0]<-4,'Efectos impuestos')
    print('Controles aprobados',flush=True)
if __name__=='__main__':
    with TemporaryDirectory(prefix='r84_simulado_')as folder:entry(Path(folder))
