"""Causa de la pérdida de discriminación al señalar la tercera opción. Modelo local congelado."""
from r8_intercambio_medidas import *
from pathlib import Path
SETS=[('binario','suma'),('por_grupo','dos_bajo'),('misma','auxiliar'),('sin_otra_X1','con_otra_X1'),('sin_otra_X2','con_otra_X2')]
def adjust(home):
    s=installed(home)
    need('r8_swap_'+hashlib.sha256(s.encode()).hexdigest()[:16]==HOLD,'Motor de partida')
    def substitute(a,b):
        nonlocal s
        need(s.count(a)==1,'Cambio no localizado')
        s=s.replace(a,b)
    substitute('    changes8 = np.zeros((B,K,12),dtype=np.int64)','''    changes8 = np.zeros((B,K,12),dtype=np.int64)
    dose_stats = np.zeros((B,K,2,6),dtype=np.int64)''')
    substitute('        # Phase 4: CLONED TEST', '''        # Para cada pregunta elegir una copia de cambios que conserva las otras conexiones.
        doses = np.empty((2*K,n_ed),dtype=np.float64)
        code = 1 if gate8 == 3 else (2 if gate8 == 4 else 0)
        for l in range(K):
            for q in range(2):
                opposite = 2 if q==0 else 0
                for j in range(N_PLAST):
                    for ep in range(edge_ptr[b,j],edge_ptr[b,j+1]):
                        i = edge_post[b,ep]
                        change = (j//35==opposite and (i//35==1 or i//35==3))
                        origin = (l ^ code) if change else l
                        own = query_tag[l,ep]
                        value = query_tag[origin,ep]
                        doses[2*l+q,ep] = value
                        if change:
                            dose_stats[b,l,q,0] += 1
                            if value != own: dose_stats[b,l,q,1] += 1
                            if own != 0.: dose_stats[b,l,q,2] += 1
                            if value != 0.: dose_stats[b,l,q,3] += 1
                            if value != query_tag[l ^ code,ep]: dose_stats[b,l,q,4] += 1
                        elif value != own:
                            dose_stats[b,l,q,5] += 1

        # Phase 4: CLONED TEST''')
    substitute('edge_ptr[b], edge_post[b], query_tag[l], has_tag,','edge_ptr[b], edge_post[b], doses[2*l + sub_m % 2], has_tag,')
    i=s.index('                    if sub_m >= 2 and gate8 != 3:')
    end=s.index('                _step_one_lane(',i)
    need('if gate8 == 1 or gate8 == 2:'in s[i:end] and 'ibd_post ='in s[i:end],'Final del estímulo')
    s=s[:i]+'''                    # El modo 0 une dos controles previos. Modo 1 añade el binario con menos ayuda.
                    policy = 2 * gate8 + sub_m // 2
                    large = (policy == 0 or policy == 2)
                    to_other = (policy == 1 or policy == 2 or policy == 7 or policy == 9)
                    ibd = i_bd_arr[c_idx] * (1.0 if large else 2./3.)
                    for u in range(N_QUERY):
                        ic_buf[35 + u] = ibd
                        ic_buf[105 + u] = ibd
                        if to_other:
                            ic_buf[70 - q_base + u] = ibd
                        elif policy == 4:
                            ic_buf[q_base+u] += ibd
                        elif policy == 5:
                            ic_buf[q_base+N_QUERY+u] = ibd
                    ic_use = ic_buf
                else:
                    ic_use = ic_zero

'''+s[end:]
    substitute('        changes8,\n    )','        changes8,dose_stats,\n    )')
    substitute('        "changes":res[12],','        "changes":res[12],"routes":res[13],')
    ast.parse(s)
    return s
def library(root):
    s=adjust(root/'fijado')
    name='r8_keys_'+hashlib.sha256(s.encode()).hexdigest()[:16]
    p=root/'ecuaciones'/(name+'.py')
    if not p.exists():p.write_bytes(s.encode())
    need(p.read_bytes()==s.encode(),'Revisar el programa')
    spec=importlib.util.spec_from_file_location(name,p)
    m=importlib.util.module_from_spec(spec);sys.modules[name]=m;spec.loader.exec_module(m)
    need((m.N_PLAST,m.N_INPUT,m.N_QUERY,m.N_STUDY_ONLY,m.N_QUERY_CUE)==(140,16,8,8,1760),'Unidades')
    return m
def check_routes(v,op,net=None):
    r=v['routes']
    need(r.shape==(len(v['seeds']),8,2,6)and not r[...,4:].any(),'Error de enrutamiento')
    need(np.all(r[...,0]>0)and np.all(r[...,0]>=r[...,1]),'Número de conexiones')
    need((np.all(r[...,1]>0)if op>=3 else not np.any(r[...,1])),'Forma de intervención')
    np.testing.assert_array_equal(r[...,3],np.take(r[...,2],np.arange(8)^(op-2 if op>=3 else 0),axis=1))
    if net is not None:
        for i in range(len(r)):
            head=net['edge_ptr'][i]
            post=net['edge_post'][i]
            for q in range(2):
                start=70 if q==0 else 0
                dest=post[head[start]:head[start+35]]
                count=int(np.sum(np.isin(dest//35,[1,3])))
                need(np.all(r[i,:,q,0]==count),'Distribución de enlaces')
def validate(root,block,series,sb,lo,hi,r):
    checks(r['inputs'],'margen');verify_swap(r,0)
    check_routes(r,block)
    for branch,label in enumerate(SETS[block]):
        previous=GATES.index(label)if label in GATES else 0
        path=root/'intercambio'/f'{identifier(("margen",0,previous))}_{sb}_{lo}_{hi}.npz'
        with np.load(path,allow_pickle=False)as f:
            for k in ('seeds','study_bins_in','study_bins_priv','xdcv_end_delay','qssv_end_delay','sna_end_delay','tag_stats','signs','at_study','inputs','changes'):
                np.testing.assert_array_equal(r[k],f[k],err_msg=k)
            np.testing.assert_array_equal(r['audit'][:,:8],f['audit'][:,:8])
            if label in GATES:
                for win in WINS:
                    what=np.arange(32)%4//2
                    np.testing.assert_array_equal(r[win][:,:,what==branch],f[win][:,:,what==1],err_msg=label)
def go(root,pilot=False):
    keep_low()
    m=library(root)
    prm,op,mode=conditions(m)['prueba_dura']
    need(mode=='margen' and prm['ibd_post_frac']==0. and op==1,'Parámetros')
    directory=root/'tercera'
    directory.mkdir(exist_ok=True,parents=True)
    print('Programa',m.__name__,flush=True)
    for block in (0,1,2,3,4):
        for series,seeds2 in SERIES.items():
            stamp=json.dumps([prm,op,mode,m.__name__,series,block,SETS[block]],sort_keys=True)
            for sb in seeds2:
                for lo in range(0,64,16):
                    hi=lo+16
                    p=directory/f'set{block}_{sb}_{lo}_{hi}.npz'
                    seeds=np.arange(sb+lo,sb+hi)
                    if p.exists():
                        with np.load(p,allow_pickle=False)as f:
                            need(f['meta'].item()==stamp,'Parámetros anteriores')
                            r={k:f[k]for k in f.files if k!='meta'}
                        np.testing.assert_array_equal(r['seeds'],seeds)
                    else:
                        print('Inicio',p.name,flush=True)
                        now=time.monotonic()
                        net=m.build_architectures(seeds.tolist())
                        pt=patterns(m,seeds,mode)
                        r=m.run_numba_batch(net,prm,sb,False,pt,op,0,block)
                        r['seeds']=seeds.copy()
                        need(all(np.isfinite(v).all() for v in r.values()),'Salida inválida')
                        check_routes(r,block,net)
                        validate(root,block,series,sb,lo,hi,r)
                        tmp=p.with_suffix('.nuevo.npz')
                        np.savez_compressed(tmp,meta=stamp,**r)
                        os.replace(tmp,p)
                        print('Terminado',p.name,round(time.monotonic()-now,1),flush=True)
                    validate(root,block,series,sb,lo,hi,r)
                    if pilot:return
if __name__=='__main__':go(Path(sys.argv[1]),'--piloto'in sys.argv)
