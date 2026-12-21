from r8_predecir import *
from r8_datos import chemical
from r8_identidad import cached
def modified(base):
    x=cached(base,'actividades').sort_values(['chembl_id','activity_id']).drop_duplicates('chembl_id').reset_index(drop=True)
    spec=x[x.parent_key.ne(x.original_key)].copy()
    need(len(spec)==2 and len(x)==162,'Diferencia entre las capas')
    more=[]
    for i,r in spec.iterrows():
        a=Chem.MolFromSmiles(r.original_smiles)
        ik=Chem.MolToInchiKey(a)
        need(ik==r.original_key,'Error de lectura de la fuente')
        frags=list(Chem.GetMolFrags(a,asMols=True))
        heavy=sum(y.GetIsotope()==2 and y.GetAtomicNum()==1 for y in a.GetAtoms())
        if len(frags)==1:
            need(heavy==4 and ik[:14]==r.parent_key[:14],'Isótopos')
            v='ISOTOPO_D4'
        else:
            need(len(frags)==2 and 'O'in[Chem.MolToSmiles(g)for g in frags],'Hidrato')
            v='HIDRATO'
        more.append(dict(row=i,panel='origen',clean=Chem.MolToSmiles(a,canonical=True,isomericSmiles=True),ik=ik,con=ik[:14],
          ic=r.chembl_id,ref=r.parent_id,ik_ref=r.parent_key,motivo=v))
    return pd.DataFrame(more)
def run(home,base,out):
    torch.set_num_threads(1);torch.set_num_interop_threads(1)
    sel=modified(base)
    f=featurize_local(sel.clean.to_list())
    results=[]
    for task in ('kpuu_brain','kpuu_brain_v8'):
        j=infer(home,base,task,sel,f)
        t=cached(base,task,'inferir').loc[lambda a:a.panel=='externa'].set_index('row')
        y=sel[['row','ic','ref','ik','ik_ref','motivo']].merge(j[['row','modelo','archivo','recorte']],on='row',validate='1:1')
        for k in ('archivo','recorte'):
            y['parent_'+k]=10**y.row.map(t[k])
            y['original_'+k]=10**y[k]
            y=y.drop(columns=[k])
        results.append(y)
    z=pd.concat(results,ignore_index=True);emit(z,out,'original_y_parental')
    print(z.drop(columns=['ik','ik_ref']).round(5).to_string(index=False),flush=True)
if __name__=='__main__':run(*[Path(t)for t in sys.argv[1:]])
