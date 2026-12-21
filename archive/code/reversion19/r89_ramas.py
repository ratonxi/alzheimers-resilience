"""R89. Separar las dos acciones de dcv_eff sin modificar ninguna copia previa.
Argumentos de las funciones generadas: dcv_scale ahora es la ganancia GIRK postsináptica,
rph3a_girk_mult ahora es la ganancia de la modulación presináptica.
"""
from r8_cinco import *
import platform
BATCHES={'exigente':(98000,99000),'nueva':(111000,112000),'origen':(88000,89000)}
BASE=[27,24,25,26]
NAMES=['bajo','post','pre','alto']
AMP=(.60*.70,1.)
def generate(base):
    src=modified8(base)
    assert 'r8_calc_'+hashlib.sha256(src.encode()).hexdigest()[:16]==EXPECTED
    table=[
        ('atp, dcv_eff, ssv_scale','atp, dcv_post, dcv_pre_gain, ssv_scale',1),
        ('0.035 * dcv_eff * rdcv','0.035 * dcv_post * rdcv',1),
        ('0.005 * dcv_eff * rdcv','0.005 * dcv_pre_gain * rdcv',1),
        ('dcv_eff = dcv_scale * rph3a_girk_mult','dcv_post, dcv_pre_gain = dcv_scale, rph3a_girk_mult',1),
        ('atp_rate, dcv_eff, ssv_scale','atp_rate, dcv_post, dcv_pre_gain, ssv_scale',4)]
    for a,b,n in table:
        assert src.count(a)==n
        src=src.replace(a,b)
    assert 'dcv_eff'not in src
    ast.parse(src)
    return src
def module(src,cache,stamp='r89_'):
    name=stamp+hashlib.sha256(src.encode()).hexdigest()[:16]
    cache.mkdir(exist_ok=True,parents=True)
    file=cache/(name+'.py')
    if not file.exists():file.write_bytes(src.encode('utf-8'))
    assert file.read_bytes()==src.encode('utf-8')
    spec=importlib.util.spec_from_file_location(name,file)
    m=importlib.util.module_from_spec(spec);sys.modules[name]=m
    spec.loader.exec_module(m)
    return m
def choose(settings,series,mask,phase):
    assert mask in BASE+[0] and phase in range(4)
    prm,op,mode=options(settings,'origen'if series=='origen'else'exigente',mask)
    alt=options(settings,'origen'if series=='origen'else'exigente',mask+4)[0]
    assert set(k for k in prm if prm[k]!=alt[k])==set(KEYS[2])
    for g,v in zip(AMP,[prm,alt],strict=True):
        assert v['dcv_scale']*v['rph3a_girk_mult']==g
    return dict(prm,dcv_scale=AMP[phase&1],rph3a_girk_mult=AMP[phase>>1]),op,mode
def trial_tag(series,mask,phase):
    return 'ramas_'+series+'_'+str(mask).zfill(2)+'_'+NAMES[phase]
def paths(root,series,mask,phase,start,low):
    tag=trial_tag(series,mask,phase)
    return root/'simulacion'/f'{tag}_{start}_{low}_{low+16}.npz'
def simulate(m,prm,start,low,op,mode):
    seeds=np.arange(start+low,start+low+16)
    pt=patterns(m,seeds,mode)
    checks(pt,mode)
    rec=m.run_numba_batch(m.build_architectures(seeds.tolist()),prm,start,False,pt,op)
    assert all(np.isfinite(v).all()for v in rec.values())
    assert rec['sp_late'].shape==(16,4,32)
    np.testing.assert_array_equal(rec['inputs'],pt)
    if op:assert not np.any(rec['audit'][:,:,:3])
    return dict(seeds=seeds,**rec)
def save_npz(path,meta,data):
    if path.exists():
        with np.load(path,allow_pickle=False) as m:
            assert m['meta'].item()==meta and set(m.files)==set(data)|{'meta'}
            for k,v in data.items():assert np.array_equal(m[k],v)
        return
    tmp=path.with_suffix('.nuevo.npz')
    np.savez_compressed(tmp,meta=meta,**data)
    assert not path.exists()
    os.replace(tmp,path)
def calc(root,base,competitors,series):
    import numba
    import psutil
    print('Entorno',platform.python_version(),numba.__version__,np.__version__,os.cpu_count(),flush=True)
    if Path('/proc/cpuinfo').is_file():print(next((s for s in Path('/proc/cpuinfo').read_text().splitlines()if s.startswith('model name')),'CPU sin nombre'),flush=True)
    limits=numba.config.NUMBA_NUM_THREADS
    def adjust():
        active=0
        for pid in competitors:
            if psutil.pid_exists(pid):
                try:
                    p=psutil.Process(pid)
                    active+=int(p.status()!=psutil.STATUS_ZOMBIE and any('plataforma75.circuit.simular' in a for a in p.cmdline()))
                except psutil.NoSuchProcess:pass
        n=8 if not active else 4 if active<=4 else 2
        n=min(n,limits);numba.set_num_threads(n)
        assert numba.get_num_threads()==n
        return n
    cache=root/'ecuaciones'
    orig=engine(base,cache)
    m=module(generate(base),cache)
    assert orig.__name__==EXPECTED
    print('Motor base',orig.__name__,'derivado',m.__name__,flush=True)
    cfg=conditions(orig)
    assert cfg==conditions(m)
    for x in ['simulacion','control','res']:(root/x).mkdir(parents=True,exist_ok=True)
    suite=[]
    # Ambos extremos de igualación en 16 redes antes de empezar comparaciones.
    for phase in [0,3]:
        s='exigente';mask=27;first=BATCHES[s][0]
        native,op,mode=options(cfg,s,mask+4*int(phase==3))
        prm,u,v=choose(cfg,s,mask,phase)
        assert op==u and mode==v and prm['dcv_scale']==prm['rph3a_girk_mult']==native['dcv_scale']*native['rph3a_girk_mult']
        ts=time.monotonic()
        print('Calibración',phase,adjust(),flush=True)
        a=simulate(orig,native,first,0,op,mode)
        b=simulate(m,prm,first,0,op,mode)
        assert set(a)==set(b)
        for k in a:
            v,w=a[k],b[k]
            assert v.dtype==w.dtype and v.shape==w.shape
            same=v.tobytes()==w.tobytes()
            print(phase,k,v.size,same,flush=True)
            assert same,(phase,k)
            suite.append(dict(fase=phase,campo=k,elements=v.size,iguales=same,sha256=hashlib.sha256(v.tobytes()).hexdigest()))
        meta=json.dumps([prm,op,mode,m.__name__],sort_keys=True)
        save_npz(paths(root,s,mask,phase,first,0),meta,b)
        save_npz(root/'control'/('control_'+NAMES[phase]+'.npz'),json.dumps([native,op,mode,orig.__name__],sort_keys=True),a)
        print('Extremo verificado',phase,round(time.monotonic()-ts,2),flush=True)
    row=pd.DataFrame(suite).to_csv(sep='\t',index=False)
    dest=root/'res/r89_control.tsv'
    if dest.exists():assert row==dest.read_text()
    else:dest.write_text(row)
    for mask in BASE+[0]:
        for s in series:
            if s=='origen'and mask==0:continue
            for phase in [0,3,1,2]:
                prm,op,mode=choose(cfg,s,mask,phase)
                meta=json.dumps([prm,op,mode,m.__name__],sort_keys=True)
                for start in BATCHES[s]:
                    for low in range(0,64,16):
                        path=paths(root,s,mask,phase,start,low)
                        if path.is_file():
                            with np.load(path,allow_pickle=False)as v:
                                assert v['meta'].item()==meta
                                np.testing.assert_array_equal(v['seeds'],np.arange(start+low,start+low+16))
                                np.testing.assert_array_equal(v['inputs'],patterns(m,v['seeds'],mode))
                            continue
                        ts=time.monotonic();n=adjust()
                        print('Inicio',n,path.name,flush=True)
                        data=simulate(m,prm,start,low,op,mode)
                        save_npz(path,meta,data)
                        print('OK',path.name,n,round(time.monotonic()-ts,1),flush=True)
    print('Fin de la tanda',len(list((root/'simulacion').glob('ramas_*.npz'))),flush=True)
if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('root',type=Path)
    parser.add_argument('fijado',type=Path)
    parser.add_argument('--series',nargs='+',choices=list(BATCHES),default=list(BATCHES))
    parser.add_argument('--competidores',type=int,nargs='*',default=[])
    args=parser.parse_args()
    calc(args.root,args.fijado,args.competidores,args.series)
