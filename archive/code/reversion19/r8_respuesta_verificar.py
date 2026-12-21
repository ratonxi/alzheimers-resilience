"""Comprobación de filas de arquitectura, incluidos los dos controles de R8."""
from r8_reserva import *
def anchors(bins,c):
    x=bins[:,4*c:4*c+4,:,:].astype(float)
    require4=x.shape==(128,4,4,32)
    need(require4,'Coordenadas')
    x=x-x.mean(-1,keepdims=True)
    b=x[:,:,1]-x[:,:,3]
    s=np.array([1,1,-1,-1])
    v=np.stack([(x[:,:,0]*b).sum(-1)*s,-(x[:,:,2]*b).sum(-1)*s],-1)
    # Semilla definida para cada lote de 64. La partición en archivos de cálculo no es un lote.
    flip=np.random.default_rng(999).integers(0,2,size=(64,4))
    return (v>0).all(-1).mean(1),((v*np.tile(1.-2.*flip,(2,1))[:,:,None])>0).all(-1).mean(1)
def readouts(z,c):
    d={}
    for k in ('sna_end_delay','qssv_end_delay','xdcv_end_delay'):
        d[k]=z[k][:,4*c:4*c+4].mean(1)
    v=z['tag_stats'][:,4*c:4*c+4,2:]
    d['tag_true_priv11']=.5*((v[:,0,0]+v[:,1,0])*.5+(v[:,2,1]+v[:,3,1])*.5)
    d['tag_foil_priv11']=.5*((v[:,0,1]+v[:,1,1])*.5+(v[:,2,0]+v[:,3,0])*.5)
    return d
def validate(root,out,partial=False):
    a=catalog(root/'fijado')
    q=[];params=[]
    for group in jobs('replica'):
        try:
            z,prm,op,mode=loadjob(root,group)
        except FileNotFoundError:
            if partial:continue
            raise
        need(op==0,'Rama')
        isnull=group.startswith('control_equipo_')
        tag=group.replace('control_equipo_','')
        checks(z['inputs'],mode)
        need((mode=='control')==isnull,'Control')
        params.append(dict(condicion=group,patron=mode,**prm))
        for c,rr in enumerate(CURRENTS):
            t=readouts(z,c)
            vin,vin_shuffle=anchors(z['study_bins_in'],c)
            vu,vu_shuffle=anchors(z['study_bins_priv'],c)
            for win,lab in WINS.items():
                if isnull and win!='sp_late':continue
                kinds=['RANDOM_8VS8_STORY_NULL']if isnull else (['ARCH_METRICS','SHUFFLED_BD_NULL']if win=='sp_late'else ['ARCH_METRICS'])
                s,total=replay(z[win])
                for kind in kinds:
                    swap=kind=='SHUFFLED_BD_NULL'
                    for i,help8 in enumerate(HELP):
                        truth=s[:,c,:,i].copy()
                        if swap:truth[:,1::2]*=-1
                        new=score(truth,total[:,c,:,i])
                        ref=a[a.record_type.eq(kind)&a.corriente.eq(rr)&a.window.eq(lab)&a.ayuda.eq(help8)&a.condicion.eq(tag)]
                        need(len(ref)==ref.arch_seed.nunique()==128,'Faltan datos')
                        ref=ref.set_index('arch_seed').loc[z['seeds']]
                        pd.testing.assert_frame_equal(new,table(ref),check_dtype=False,check_exact=True)
                        more={'ext_cov_in16_dbl':vin_shuffle if swap else vin,'ext_cov_priv11_dbl':vu_shuffle if swap else vu}
                        if not(isnull or swap):
                            more.update(t);more['ext_cov_priv11_shuf_bd_dbl']=vu_shuffle
                        err=[]
                        for key,value in more.items():
                            err.append(abs(ref[key].to_numpy()-value).max())
                            np.testing.assert_allclose(ref[key].to_numpy(),value,rtol=0.,atol=2.e-12,err_msg=key+' '+group)
                        q.append(dict(condicion=tag,tipo=kind,corriente=rr,pregunta=help8,ventana=lab,
                                  filas=len(ref),cuentas_comparadas=9*len(ref),diferencias=0,
                                  controles=len(ref)*len(more),max_error=max(err)))
        print(group, len(q)*128,'filas verificadas',flush=True)
    if partial:return
    v=pd.DataFrame(q)
    need(v.filas.sum()==len(a)==15360,'Cobertura completa de arquitecturas')
    emit(v,out,'reproduccion_equipo')
    emit(pd.DataFrame(params),out,'parametros_equipo')
if __name__=='__main__':validate(*map(Path,sys.argv[1:3]),'--parcial'in sys.argv)
