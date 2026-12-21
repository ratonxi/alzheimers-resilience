"""Condiciones de seguimiento de la Ronda 8. Solo salida local separada."""
from r8_motor import *
import time,os,json
POST_TAGS=('eta_plast','tau_elig_ms','w_tag_max','w_tag_neg')
Q=('tau_vatpase_fill','q_drawdown','q_ceiling')
ARM=['fija','referencia','alterada','descarga','signo','excitacion','combinada']
STEPS=['replica','factores','orden','signos','plasticidad','confirmacion']
def keep_low():
    if os.name=='nt':
        import ctypes
        k=ctypes.WinDLL('kernel32',use_last_error=True)
        k.GetCurrentProcess.restype=ctypes.c_void_p
        k.SetPriorityClass.argtypes=[ctypes.c_void_p,ctypes.c_uint32]
        need(k.SetPriorityClass(k.GetCurrentProcess(),0x4000),'No se pudo bajar la prioridad')
def conditions(m):
    ref=m.get_arm_configs()
    prm=dict(zip(ARM,ref.values(),strict=True))
    out={key:(value,0,'equipo')for key,value in prm.items()}
    for key in ['fija','referencia']:
        out['control_equipo_'+key]=(prm[key],0,'control')
    change=prm['alterada'];original=prm['referencia'];dump=prm['descarga']
    def setmain(keys,source=original,base=change):
        return dict(base,**{z:source[z]for z in keys})
    def add(key,p,mode=0,order='equipo'):out[key]=(p,mode,order)
    add('solo_llenado',setmain(Q))
    add('solo_plasticidad',setmain(POST_TAGS))
    add('ambos',setmain(POST_TAGS+Q))
    add('p29',setmain(('rph3a_p_mult',),dump))
    add('p29_reserva',setmain(('rph3a_p_mult','dcv_depl','tau_rec_dcv'),dump))
    add('signo_no_negativo',original,1)
    add('sin_depresion',original,2)
    add('sin_apoyo_post',dict(original,ibd_post_frac=0.))
    add('sin_ayuda_y_positivo',dict(original,ibd_post_frac=0.),1)
    add('equilibrada',original,0,'margen')
    add('nula',original,0,'nula')
    add('extremos_invertidos',original,0,'bordes')
    add('margen_sin_neg',original,1,'margen')
    add('nula_sin_neg',original,1,'nula')
    add('prueba_dura',dict(original,ibd_post_frac=0.),1,'margen')
    add('control_duro',dict(original,ibd_post_frac=0.),1,'nula')
    add('prueba_dura_fija',dict(prm['fija'],ibd_post_frac=0.),1,'margen')
    for mask in range(1,15):
        keys=[v for j,v in enumerate(POST_TAGS)if mask & (1<<j)]
        add(f'parte_{mask:02d}',setmain(keys))
    return out
def jobs(step):
    out={'replica':ARM+['control_equipo_referencia','control_equipo_fija'],
       'factores':['solo_llenado','solo_plasticidad','ambos','p29','p29_reserva'],
       'orden':['equilibrada','nula','extremos_invertidos','margen_sin_neg','nula_sin_neg'],
       'signos':['signo_no_negativo','sin_apoyo_post','sin_depresion','sin_ayuda_y_positivo'],
       'plasticidad':[f'parte_{a:02d}'for a in [4,1,2,8,7,11,13,14,3,12,5,6,9,10]],
       'confirmacion':['prueba_dura','control_duro','prueba_dura_fija','equilibrada','nula']}
    if step=='principales':return ['referencia','alterada','equilibrada','extremos_invertidos','nula','signo_no_negativo','sin_apoyo_post']+out['factores']
    if step in out:return out[step]
    return step.split(',')
def decode(tok):
    """Etapa y alternativa en el orden físico, no relativo a la solución."""
    a=np.where(np.isin(tok,[0,2]),1,-1)
    b=np.where(np.isin(tok,[0,3]),1,-1)*np.array([1,1,-1,-1])[None,:,None]
    return a,b
def patterns(m,seeds,mode):
    n=len(seeds)
    if mode=='control':
        return np.tile(np.array([0,1,2,3],np.int32),(n,4,8))
    r=np.array([[m.TOK_TO_CODE[k]for k in s['tokens']]for s in m.build_story_definitions()],np.int32)
    tok=np.tile(r[None],(n,1,1))
    if mode=='equipo':return tok
    if mode=='bordes':
        a,b=decode(tok)
        tok[:,:,:8]^=2
        tok[:,:,24:]^=2
        ax,bx=decode(tok)
        np.testing.assert_array_equal(a,ax)
        np.testing.assert_array_equal(bx,b*np.repeat([-1,1,1,-1],8))
        return tok
    need(mode in ('margen','nula'),'Patrón '+mode)
    for i,seed in enumerate(seeds):
        # La inversión conjunta central no cambia la etiqueta. La inversión de un solo lado sí.
        rng=np.random.default_rng([982211,int(seed)])
        key=rng.choice([-1,1],size=8)
        side=rng.choice([-1,1],size=2)
        b=np.array([side[0],-side[0],1,1,1,1,side[1],-side[1]])
        order=rng.permutation([2,3,4,5])
        b[order[0]]=-1
        if mode=='nula':b[order[1]]=-1
        for st in range(4):
            k=key.copy()
            bb=key*b
            if st%2:k[2:6]*=-1
            if st in (1,2):bb[2:6]*=-1
            u=np.kron(k,[1,-1,-1,1])
            v=np.kron(bb,[1,-1,-1,1])*(1 if st<2 else -1)
            tok[i,st]=np.where(u==1,np.where(v==1,0,2),np.where(v==1,3,1))
    return tok
def checks(tok,mode):
    a,b=decode(tok)
    fre=np.stack([np.sum(tok==j,axis=2)for j in range(4)],axis=2)
    true=8 if mode in ('nula','control')else 10
    need(np.all(fre==np.array([true,true,16-true,16-true])),'Conteos conjuntos')
    if mode=='control':return
    for v in (a,b):
        need(np.all(v.sum(axis=2)==0),'Suma')
        need(np.all(v@np.arange(32)==0),'Momento 1')
        if mode not in ('margen','nula'):continue
        for w in [v[:,:,:8],v[:,:,24:]]:
            need((w==w[:,:1]).all(),'Extremos')
        need((v[:,0]==v[:,2 if v is a else 3]).all(),'Comprobar par')
        need((v[:,1]==v[:,3 if v is a else 2]).all(),'Comprobar par')
def sessions(root,m,task,start,lo,hi,size):
    from time import perf_counter
    mode=conditions(m)
    dest=root/'simulacion'
    dest.mkdir(exist_ok=True,parents=True)
    jobs8=jobs(task)
    modid=m.__name__
    print('Estado',modid,task,start,lo,hi,size,flush=True)
    for job in jobs8:
        prm,op,variant=mode[job]
        record=json.dumps([prm,op,variant,modid],sort_keys=True)
        for sb in start:
            for l in range(lo,hi,size):
                h=min(hi,l+size)
                dst=dest/f'{job}_{sb}_{l}_{h}.npz'
                seeds=np.arange(sb+l,sb+h)
                pattern=patterns(m,seeds,variant)
                checks(pattern,variant)
                if dst.exists():
                    with np.load(dst,allow_pickle=False)as v:
                        need(v['meta'].item()==record,'Versión')
                        np.testing.assert_array_equal(v['seeds'],seeds)
                        np.testing.assert_array_equal(v['inputs'],pattern)
                    continue
                t=perf_counter()
                print('Inicio',dst.name,flush=True)
                net=m.build_architectures(seeds.tolist())
                r=m.run_numba_batch(net,prm,sb,variant=='control',pattern,op)
                need(all(np.isfinite(v).all()for v in r.values()),'Salida no finita')
                need(r['sp_late'].shape==(len(seeds),4,32),'Forma')
                for k in ('xdcv_end_delay','qssv_end_delay','at_study'):
                    need(np.min(r[k])>=-1.e-12 and np.max(r[k])<=1+1.e-12,'Rango '+k)
                temp=dst.with_suffix('.nuevo.npz')
                np.savez_compressed(temp,meta=record,seeds=seeds,**r)
                os.replace(temp,dst)
                print(dst.name,'guardado',round(perf_counter()-t,1),flush=True)
def main():
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('root',type=Path)
    parser.add_argument('task')
    parser.add_argument('--seeds',type=int,nargs='+')
    parser.add_argument('--range',type=int,nargs=2,default=(0,64))
    parser.add_argument('--size',type=int,default=16)
    a=parser.parse_args()
    keep_low()
    seeds=a.seeds or ([98000,99000]if a.task=='confirmacion'else [88000,89000])
    root=a.root
    m=engine(root/'fijado',root/'ecuaciones')
    sessions(root,m,a.task,seeds,*a.range,a.size)
if __name__=='__main__':main()
