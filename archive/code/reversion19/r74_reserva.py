"""El lector de las arquitecturas reservadas no accede a las etiquetas de asociación."""
from r74_congelar import E,np,pd,sys,Path,hashlib,hash_array,features,predict,PLAN,BATCH,path_weights,tags,save
PIN='4b630c08affc5e0d2ab6d50afea800bf29d4fe6b4dcd659542fee16457f0db9b'
def snapshot(folder,seed):
    # Reproduce the geometry without any label generator. Use only a seed-dependent layout.
    def geometry(k):
        a=np.random.default_rng(k+851017)
        order=a.permutation(8)
        m=np.random.default_rng(k).permutation(400)
        a.permutation(m[320:])
        return np.stack([a.permutation(m[u*35:(u+1)*35]) for u in order[:4]])
    cells=np.stack([geometry(k)for k in range(seed,seed+64)])
    result=np.empty((64,4,4,len(E),35),float)
    for j,k in enumerate(tags(seed)):
        first=32*(j%2)
        with np.load(folder/f'antes_{seed}_{k}.npz',allow_pickle=False)as v:
            assert np.array_equal(v['semillas']-seed,np.arange(first,first+32))
            for n,name in enumerate(E):
                values=v[name]
                assert values.shape==(32,400,2)
                for i in range(32):
                    result[first+i,2*(j//2):2*(j//2)+2,:,n,:]=values[i][cells[first+i]].transpose(2,0,1)
    assert np.isfinite(result).all()
    return result
def load(root,out,verify=True):
    tab=out/'r74_estado_congelado.tsv'
    if verify:assert hashlib.sha256(tab.read_bytes()).hexdigest()==PIN
    frozen={row.modelo+'_'+row.parametro:row.sha256 for row in pd.read_csv(tab,sep='\t').itertuples()}
    with np.load(path_weights(root),allow_pickle=False)as v:
        weights=dict(v.items())
    assert len(frozen)==4*len(PLAN)
    assert {k:hash_array(w) for k,w in weights.items()}==frozen
    return weights
def check(root,out):
    from r74_estado_final import take
    weights=load(root,out)
    a=snapshot(root,88000);b,_=take(root,88000)
    assert np.array_equal(a,b)
    for k in PLAN:
        assert np.array_equal(predict(features(a,k),weights,k),predict(features(b,k),weights,k))
    print('Control con entrenamiento',a.size,'valores de entrada, predicciones',64*4*len(PLAN))
def name(folder,k,seed):return folder/f'pred_{seed}_{k}.npy'
def reserve(root,out):
    w=load(root,out);f=root/'confirmacion'
    assert (f/'control.tsv').exists() and pd.read_csv(f/'control.tsv',sep='\t').to_numpy().tolist()==[[88000,140,10352,24,1,1]]
    assert all((f/f'antes_{s}_{j}.npz').is_file() for s in BATCH for j in tags(s))
    rows=[]
    for seed in BATCH:
        a=snapshot(f,seed)
        for k in PLAN:
            y=predict(features(a,k),w,k)
            dest=name(f,k,seed)
            if dest.exists():assert np.array_equal(y,np.load(dest,allow_pickle=False))
            else:
                tmp=dest.with_suffix('.nuevo.npy');np.save(tmp,y,allow_pickle=False);tmp.replace(dest)
            rows.append(dict(semilla=seed,modelo=k,n=y.size,sha256=hash_array(y)))
    p=out/'r74_reserva_huellas.tsv'
    if p.exists():pd.testing.assert_frame_equal(pd.read_csv(p,sep='\t'),pd.DataFrame(rows))
    else:save(out,'reserva_huellas',rows)
    print('Predicciones selladas',sum(r['n']for r in rows),hashlib.sha256(p.read_bytes()).hexdigest())
if __name__=='__main__':
    a,b=map(Path,sys.argv[1:3])
    if len(sys.argv)==4 and sys.argv[3]=='control':check(a,b)
    else:reserve(a,b)
