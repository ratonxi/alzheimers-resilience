"""Extensión calculada sobre la instantánea del equipo. No carga su main ni su salida."""
from r8_base import *
from pathlib import Path
import importlib.util
import ast
ENGINE='src/circuit/round8_online_association_10vs6_circuit.py'
RES8='results/circuit_r8/r8_10vs6_associative_memory_results.parquet'
INV8='results/circuit_r8/r8_10vs6_stimulus_invariance_checks.parquet'
PIN8={ENGINE:'066b207a5a439bb61a47e2f7a9a88f8ce62290559da7a3e956253b6d3c397d69',
      RES8:'eb77529d06a57f43a54f0e8f598f95310f2f7f0338dc421f620a2df3f67dccbc',
      INV8:'865468583e882d1e381cc776e647904e488b8f92d6acb8b3702a0ccbbdaf17b0'}
def checked8(home,key):
    p=home/key
    need(digest(p)==PIN8[key],'La entrada R8 ha cambiado '+p.name)
    return p
def replica8(home,c):
    for k in PIN8:
        s=checked8(home,k)
        d=c/k
        d.parent.mkdir(exist_ok=True,parents=True)
        if not d.exists():d.write_bytes(s.read_bytes())
        checked8(c,k)
    return c
def modified8(home):
    # Código congelado. Los índices siempre son números de línea del original.
    lines=checked8(home,ENGINE).read_text(encoding='UTF8').splitlines()
    def change(n,source,target):
        need(lines[n-1].count(source)==1,str(n))
        lines[n-1]=lines[n-1].replace(source,target)
    def before(n,s):lines[n-1]=s+'\n'+lines[n-1]
    def after(n,s):lines[n-1]+='\n'+s
    def clear(n):lines[n-1]=''
    for i in [40,41,42]:clear(i)
    change(419,'sp_out_140','sp_out_140, mode8, audit8')
    change(592,'seed_offset','seed_offset, mode8')
    # Contadores de causalidad temporal. En fases sin plasticidad se usa un objeto de descarte.
    # En la integración se utilizan los valores exactos de las ecuaciones, antes del decaimiento.
    after(606,'''    aud8 = np.zeros((B, K + K_test, 14), dtype=np.float64)
    neg8 = np.zeros((B, K, 15),dtype=np.int64)
    last_study = np.zeros((B,K,2),dtype=np.float64)''')
    after(644,'''        na8 = np.zeros(14,dtype=np.float64)''')
    for n,opt in ((711,'na8'),(809,'na8'),(935,'aud8[b,l]'),(1026,'aud8[b,K + kt]')):
        change(n,'sp_out','sp_out, mode8, '+opt)
    # Puntos de integración que leen conductancias negativas después de sumar entradas.
    before(431,'''        if has_tag and i < N_PLAST:
            if ga[i] < -1e-12:
                audit8[0] += 1.
            if gn[i] < -1e-12:
                audit8[1] += 1.
            if ga[i] + gn[i]*bmg < -1e-12:
                audit8[2] += 1.
            if ga[i] < audit8[3]:audit8[3]=ga[i]
            if gn[i] < audit8[4]:audit8[4]=gn[i]''')
    before(481,'''                    wa = ampa_plast_ratio * tag_w[ep]
                    wn = nmda_plast_ratio * tag_w[ep]
                    ma = W_a_T[i,post_k]
                    mn = W_n_T[i,post_k]
                    audit8[5] += 1.
                    if wa + ma < -1e-12:audit8[6] += 1.
                    if wn + mn < -1e-12:audit8[7] += 1.
                    if ma == 0. and wa < -1e-12:audit8[8] += 1.
                    if ma > 0. and wa + ma < -1.e-12:audit8[9] += 1.
                    if mode8 == 1:
                        # Se resta como máximo la contribución del enlace que ya existía.
                        if wa < -ma:
                            ga[post_k] -= ma * ree
                        else:
                            ga[post_k] += ampa_plast_ratio * tw
                        if wn < -mn:
                            gn[post_k] -= mn * ree
                        else:
                            gn[post_k] += nmda_plast_ratio * tw
                        continue
                    if mode8 == 2 and tw < 0.:
                        continue''')
    # Mide el final efectivo de estudio, antes de asignar pesos y esperar.
    before(848,'''        for l in range(K):
            for i in range(N_SST):
                last_study[b,l,0] += xdcv8[l,i] / N_SST
                last_study[b,l,1] += qssv8[l,i] / N_SST''')
    after(889,'''                for j in range(N_PLAST):
                    for ep in range(edge_ptr[b,j],edge_ptr[b,j+1]):
                        i = edge_post[b,ep]
                        tw2 = tag_edge[l,ep]
                        ma = W_a_T[b,j,i]
                        mn = W_n_T[b,j,i]
                        g8 = 0 if ma>0. else 5
                        neg8[b,l,g8] += 1
                        if tw2 < 0.:neg8[b,l,g8+1]+=1
                        if tw2 > 0.:neg8[b,l,g8+2]+=1
                        if ma + ampa_plast_ratio*tw2 < -1.e-12:neg8[b,l,g8+3]+=1
                        if mn + nmda_plast_ratio*tw2 < -1.e-12:neg8[b,l,g8+4]+=1
                        if tw2 == w_tag_max:neg8[b,l,10]+=1
                        if tw2 == -w_tag_neg:neg8[b,l,11]+=1
                        if ma + ampa_plast_ratio*tw2 < -1.e-12 and i%35 >= 16 and i%35 < 27:neg8[b,l,12]+=1
                        if i%35 >= 16 and i%35 < 27:neg8[b,l,13]+=1
                        if tw2 != 0.:neg8[b,l,14]+=1''')
    after(1051,'''        aud8,neg8,last_study,''')
    change(776,'sched_tokens[s_idx, slot]','sched_tokens[b,s_idx,slot]')
    change(1217,'False)','False, pattern=None, mode8=0)')
    before(1225,'''    if pattern is not None:
        sched_tokens=np.ascontiguousarray(pattern,dtype=np.int32)
    else:
        sched_tokens=np.tile(sched_tokens[None],(len(net["seeds"]),1,1))
    assert sched_tokens.shape==(len(net["seeds"]),4,32)''')
    change(1248,'else 0),','else 0),mode8,')
    after(1259,'''        "audit":res[9],"signs":res[10],"at_study":res[11],"inputs":sched_tokens,''')
    s='\n'.join(lines[29:1261])+'\n'
    for q in ('OUT_DIR','exec(','ROOT','shutil','input(','eval(','open(','__file__'):need(q not in s,q)
    ast.parse(s)
    return s
def engine(home,cache):
    s=modified8(home)
    name='r8_calc_'+hashlib.sha256(s.encode()).hexdigest()[:16]
    cache.mkdir(exist_ok=True,parents=True)
    file=cache/(name+'.py')
    if not file.exists():file.write_bytes(s.encode('utf-8'))
    need(file.read_bytes()==s.encode('utf-8'),'Cambió el motor')
    spec=importlib.util.spec_from_file_location(name,file)
    m=importlib.util.module_from_spec(spec)
    sys.modules[name]=m
    spec.loader.exec_module(m)
    return m
if __name__=='__main__':
    h=replica8(Path(sys.argv[1]),Path(sys.argv[2])/'fijado')
    m=engine(h,Path(sys.argv[2])/'ecuaciones')
    print(len(m.get_arm_configs()),'condiciones y 4 historias',m.__name__)
