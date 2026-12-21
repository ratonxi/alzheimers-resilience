"""Modelo R8 congelado y una sustitución después de la espera. Uso interno del laboratorio."""
from r8_experimentos import *
from r8_reserva import loadjob
EXTRA=['intacto','xor_1','xor_2','xor_3','borrar','quitar_silenciosos','quitar_previos','quitar_lectores',
       'quitar_resto','quitar_realce','quitar_depresion']
GATES=['binario','suma','por_grupo','posterior']
STORIES=['margen','nula','fija']
STUB='r8_calc_d5586930519a6275'
def installed(home):
    s=modified8(home)
    need('r8_calc_'+hashlib.sha256(s.encode()).hexdigest()[:16]==STUB,'Otra base del motor')
    v=s.splitlines()
    def change(n,old,new):
        need(v[n-1].count(old)==1,(n,old))
        v[n-1]=v[n-1].replace(old,new)
    def after(n,a):
        v[n-1]+='\n'+a
    change(594,'seed_offset, mode8','seed_offset, mode8, replace8, gate8')
    change(1245,'mode8=0)','mode8=0, replace8=0, gate8=0)')
    change(1281,'mode8,','mode8, replace8, gate8,')
    after(611,'''    changes8 = np.zeros((B,K,12),dtype=np.int64)''')
    # La espera y todas las métricas de estudio usan tag_edge. Ninguna escritura posterior sobre ella.
    after(974,'''        query_tag = np.empty_like(tag_edge)
        for l in range(K):
            source_l = l ^ replace8 if 1 <= replace8 <= 3 else l
            for j in range(N_PLAST):
                for ep in range(edge_ptr[b,j],edge_ptr[b,j+1]):
                    dst = edge_post[b,ep]
                    silent = W_a_T[b,j,dst] == 0.0
                    observer = (N_INPUT <= (dst % 35) < N_INPUT+N_READOUT)
                    w_source = tag_edge[source_l,ep]
                    if w_source != 0.:
                        changes8[b,l,0] += 1
                        if silent:changes8[b,l,1] += 1
                        if observer:changes8[b,l,2] += 1
                        if w_source > 0.:changes8[b,l,3] += 1
                    deleted = (replace8 == 4 or
                                (replace8 == 5 and silent) or (replace8 == 6 and not silent) or
                                (replace8 == 7 and observer) or (replace8 == 8 and not observer) or
                                (replace8 == 9 and w_source > 0.) or (replace8 == 10 and w_source < 0.))
                    w = 0. if deleted else w_source
                    query_tag[l,ep] = w
                    if w != 0.:changes8[b,l,4] += 1
                    if w != tag_edge[l,ep]:changes8[b,l,5] += 1
                    if w_source != w:changes8[b,l,6] += 1
                    if (W_n_T[b,j,dst]==0.) != silent:changes8[b,l,7] += 1
                    if w > 0.:changes8[b,l,8] += 1
                    if w < 0.:changes8[b,l,9] += 1
                    if w != 0. and silent:changes8[b,l,10] += 1
                    if w != 0. and observer:changes8[b,l,11] += 1''')
    change(1048,'tag_edge[l]','query_tag[l]')
    # Se mantiene el estímulo de la clave. En gate8=3 el apoyo se retrasa hasta que termina la pista.
    change(1026,'sub_m >= 2:', 'sub_m >= 2 and gate8 != 3:')
    change(1027,'i_bd_arr[c_idx]', 'i_bd_arr[c_idx] * (2./3. if gate8 == 1 else 1.)')
    after(1030,'''                            if gate8 == 1 or gate8 == 2:
                                ic_buf[70 - q_base + u] = ibd''')
    after(1031,'''                elif sub_m >= 2 and gate8 == 3 and t < N_QUERY_CUE + (N_QUERY_CUE // 2):
                    ic_buf[:] = 0.0
                    for gg in range(4):
                        for u in range(N_QUERY):
                            ic_buf[35*gg+u] = i_bd_arr[c_idx]
                    ic_use = ic_buf''')
    after(1079,'''        changes8,''')
    after(1293,'''        "changes":res[12],''')
    result='\n'.join(v)+'\n'
    ast.parse(result)
    return result

def machine(home,cache):
    s=installed(home)
    name='r8_swap_'+hashlib.sha256(s.encode()).hexdigest()[:16]
    cache.mkdir(exist_ok=True,parents=True)
    file=cache/(name+'.py')
    if not file.exists():file.write_bytes(s.encode('utf-8'))
    need(file.read_bytes()==s.encode('utf-8'),'Cambió el motor')
    spec=importlib.util.spec_from_file_location(name,file)
    m=importlib.util.module_from_spec(spec)
    sys.modules[name]=m
    spec.loader.exec_module(m)
    return m

def suite(stage):
    keys=[('margen',e,0)for e in [0,2,3,1,4]]
    if stage=='pesos':return keys
    if stage=='especial':return [('margen',e,0)for e in range(5,11)]
    if stage=='basicos':return [(s,0,0)for s in ('nula','fija')]
    if stage=='opciones':return [('margen',0,g)for g in (1,2,3)]
    if stage=='controles':return [(s,0,g)for g in (1,2,3)for s in ('fija','nula')]
    if stage=='todos':return [x for name in ['pesos','basicos','opciones','controles','especial']for x in suite(name)]
    if stage=='nuevas':return keys+suite('basicos')+suite('opciones')[:2]+suite('controles')[:4]
    raise ValueError(stage)
def identifier(task):
    s,j,g=task
    return s+'_'+EXTRA[j]+'_'+GATES[g]
def verify_swap(x,e):
    y=x['changes']
    nn=y[...,0]
    signs=x['signs']
    order=np.arange(8)^(e if 1<=e<=3 else 0)
    need(np.array_equal(nn,signs[:,order,14]),'Origen de los cambios')
    need(np.array_equal(y[...,4]+y[...,6],nn),'Conservación')
    need(np.array_equal(y[...,4],y[...,8]+y[...,9]),'Signos del destino')
    need(not np.any(y[...,7]),'Definición de conexión silenciosa')
    expected=[0,0,0,0,nn,y[...,1],nn-y[...,1],y[...,2],nn-y[...,2],y[...,3],nn-y[...,3]]
    need(np.all(y[...,6]==expected[e]),'Enlaces retirados')
    if e==0 or e>=4:need(np.all(y[...,6]==y[...,5]),'Más enlaces cambiados de lo esperado')
    for j,k in [(5,10),(7,11),(9,8),(10,9)]:
        if e==j:need(not np.any(y[...,k]),'Quedó un enlace seleccionado')
    need(not x['audit'][:,:,:3].any(),'Conductancia negativa')
def equal_early(x,b,t):
    # No se modifica la prueba sin apoyo al cambiar la política de ayuda.
    for k in ('study_bins_in','study_bins_priv','xdcv_end_delay','qssv_end_delay','sna_end_delay','tag_stats','signs','at_study','inputs'):
        np.testing.assert_array_equal(x[k],b[k],err_msg=k)
    np.testing.assert_array_equal(x['audit'][:,:8],b['audit'][:,:8])
    if t[1]==0:
        for k in ('sp_cue','sp_early','sp_late'):
            sel=np.arange(32)%4<2 if t[2] else np.ones(32,bool)
            np.testing.assert_array_equal(x[k][:,:,sel],b[k][:,:,sel],err_msg=k)
        if t[2]==0:np.testing.assert_array_equal(x['audit'],b['audit'])
def solve(root,stage,retest=False,only=None):
    keep_low()
    m=machine(root/'fijado',root/'ecuaciones')
    settings=conditions(m)
    target=root/'intercambio'
    target.mkdir(exist_ok=True,parents=True)
    series=(101000,102000)if retest else (98000,99000)
    print(m.__name__,stage,series,flush=True)
    choices=suite(stage)
    if only is not None:choices=choices[only[0]:only[1]]
    for t in choices:
        name=identifier(t)
        s,e,g=t
        base=dict(margen='prueba_dura',nula='control_duro',fija='prueba_dura_fija')[s]
        prm,op,mode=settings[base]
        need(prm['ibd_post_frac']==0 and op==1,'Parámetros')
        stamp=json.dumps([prm,op,mode,m.__name__,s,e,g],sort_keys=True)
        for sb in series:
            for i in range(0,64,16):
                end=i+16
                path=target/f'{name}_{sb}_{i}_{end}.npz'
                seeds=np.arange(sb+i,sb+end)
                pt=patterns(m,seeds,mode)
                checks(pt,mode)
                if path.exists():
                    with np.load(path,allow_pickle=False)as v:
                        need(stamp==v['meta'].item()and np.array_equal(v['seeds'],seeds)and np.array_equal(v['inputs'],pt),'Resultado previo')
                    continue
                print('Inicio',path.name,flush=True)
                ts=time.monotonic()
                net=m.build_architectures(seeds.tolist())
                r=m.run_numba_batch(net,prm,sb,False,pt,op,e,g)
                need(all(np.isfinite(v).all() for v in r.values()),'Salida no finita')
                verify_swap(r,e)
                if not retest or e or g:
                    p=(root/'simulacion'/f'{base}_{sb}_{i}_{end}.npz')if not retest else (
                           target/f'{identifier((s,0,0))}_{sb}_{i}_{end}.npz')
                    with np.load(p,allow_pickle=False)as x:equal_early(r,x,t)
                tmp=path.with_suffix('.nuevo.npz')
                np.savez_compressed(tmp,meta=stamp,seeds=seeds,**r)
                os.replace(tmp,path)
                print('OK',name,int(seeds[0]),round(time.monotonic()-ts,1),flush=True)
if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('root',type=Path)
    parser.add_argument('stage')
    parser.add_argument('--nuevas',action='store_true')
    parser.add_argument('--solo',nargs=2,type=int)
    a=parser.parse_args()
    solve(a.root,a.stage,a.nuevas,a.solo)
