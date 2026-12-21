from r8_b3 import *
import time
FROZEN='857587cb7f625666ee02123e291c4eedffc53e2c35cf2724957de8105c61eac8'
def ids(home,base,out):
    need(digest(out/'r8_distribucion_origen.tsv')==FROZEN,'Cambio en la selección congelada')
    a=pd.read_parquet(base/'distribucion/registros.parquet')
    b=pd.read_csv(out/'r8_distribucion_origen.tsv',sep='\t')
    need(a.activity_id.is_unique and np.array_equal(a.activity_id,b.activity_id),'Cambió el orden')
    for k in ['cuerpo','especie','parent','ik0','ik1','chembl_id','standard_type','doc','assay']:
        need(a[k].tolist()==b[k].tolist(),'Identidad '+k)
    np.testing.assert_allclose(a.standard_value,b.standard_value,rtol=1.e-12,atol=1.e-15)
    p=a[['parent','ik1','smiles']].drop_duplicates().sort_values('parent').reset_index(drop=True)
    need(p.parent.is_unique,'Parentales repetidos')
    y=annotate3(p,'smiles')
    need(y.partes.eq(1).all()and y.ik.str.len().eq(27).all(),'Preparación de parentales')
    y['panel']='M37'
    y['row']=np.arange(len(y))
    y['estable']=y.ik.eq(y.ik1)
    y['conexion_estable']=y.con.eq(y.ik1.str[:14])
    print('Parentales',len(y),'misma clave',y.estable.sum(),'misma conectividad',y.conexion_estable.sum(),flush=True)
    for task in (P,L):
        q=training(home,task)
        y['misma_familia_'+task]=y.scaf.isin(set(q.murcko_scaffold))
        y['conectividad_'+task]=y.con.isin(set(q.ik14))|y.ik1.str[:14].isin(set(q.ik14))
    store_private(y,base/'distribucion'/'entidades.parquet')
    return y
def run(home,base,out):
    torch.set_num_threads(1);torch.set_num_interop_threads(1)
    y=ids(home,base,out)
    start=time.monotonic();parts=[]
    for j in range(0,len(y),600):
        piece=base/'distribucion'/f'eval_{j}.parquet'
        z=y.iloc[j:j+600].copy().reset_index(drop=True)
        if piece.exists():
            q=pd.read_parquet(piece)
            pd.testing.assert_frame_equal(q[y.columns],z,check_exact=True)
            parts.append(q)
            continue
        feats=featurize_local(z.clean.to_list())
        print(j,len(z),'calculadas entradas',round(time.monotonic()-start),flush=True)
        for task in (P,L):
            g=infer(home,base,task,z,feats)
            need(np.array_equal(z.row,g.row)and np.array_equal(g.fold_con!=-1,z.con.isin(set(training(home,task).ik14))),'Cotejo conectividad')
            for k in ['fold_con','fold_ik','archivo','recorte','recorte_honesta','recorte_std','s0','s1','s2','s3','s4']:
                z[task+'_'+k]=g[k].to_numpy()
            print(j,task,'calculado',round(time.monotonic()-start),flush=True)
        store_private(z,piece)
        parts.append(z)
    t=pd.concat(parts,ignore_index=True)
    pd.testing.assert_frame_equal(t[y.columns],y,check_exact=True)
    store_private(t,base/'distribucion'/'predichas.parquet')
    print(len(t),'filas',round(time.monotonic()-start),'segundos',flush=True)
if __name__=='__main__':run(*map(Path,sys.argv[1:4]))
