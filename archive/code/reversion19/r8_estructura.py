from r8_modelos import *
from plataforma75.bbb.redes import DESC_NAMES
from rdkit.Chem.rdFingerprintGenerator import GetMorganGenerator
from itertools import combinations
def annotate_iso(sm):
    m=Chem.MolFromSmiles(sm)
    raw=Chem.MolToSmiles(m)
    exact=Chem.MolToInchiKey(m)
    isotopes=tuple(sorted(a.GetIsotope()for a in m.GetAtoms() if a.GetIsotope()))
    nr=Chem.GetFormalCharge(m);parts=len(Chem.GetMolFrags(m))
    tag=Chem.FindMolChiralCenters(m,includeUnassigned=True,useLegacyImplementation=False)
    ntag=sum(x!='?'for i,x in tag);uns=sum(x=='?'for i,x in tag)
    ndb=sum(b.GetStereo()in(Chem.BondStereo.STEREOE,Chem.BondStereo.STEREOZ)for b in m.GetBonds())
    inverse=Chem.Mol(m)
    for a in inverse.GetAtoms():
        if a.GetChiralTag() in (Chem.ChiralType.CHI_TETRAHEDRAL_CW,Chem.ChiralType.CHI_TETRAHEDRAL_CCW):a.InvertChirality()
    inv=Chem.MolToSmiles(inverse)
    Chem.RemoveStereochemistry(m)
    no=Chem.MolToSmiles(m)
    return dict(raw=raw,ik=exact,comun=no,mirror=inv,carga=nr,partes=parts,isotopo=isotopes,ch=ntag,sin=uns,ez=ndb)
def typ(l,r):
    if l['ik']==r['ik']:return 'misma_clave'
    if l['comun']!=r['comun']:
        if l['isotopo']!=r['isotopo']:return 'isotopo'
        if l['carga']!=r['carga']:return 'carga'
        if l['partes']!=r['partes']:return 'componentes'
        return 'otra_representacion'
    if l['ch']!=r['ch'] or l['sin']!=r['sin'] or l['ez']!=r['ez']:return 'definicion_distinta'
    if l['ch']>0 and l['sin']==0 and l['mirror']==r['raw'] and r['mirror']==l['raw']:return 'inversion_tetraedrica'
    if l['ez']!=0 and r['ez']!=0:return 'incluye_estereo_doble'
    return 'otra_estereo'
def compare(t,task):
    q=t.loc[t.ik14.duplicated(keep=False)].sort_values(['ik14','ik27','canonical_smiles']).reset_index(drop=True)
    sm=q.canonical_smiles.tolist()
    fp=GetMorganGenerator(radius=2,fpSize=2048,includeChirality=True)
    z=[annotate_iso(s)for s in sm]
    need([a['ik']for a in z]==q.ik27.tolist(),'Claves')
    f=featurize_local(sm)
    chfp=np.stack([fp.GetFingerprintAsNumPy(Chem.MolFromSmiles(s))for s in sm])
    s=q[[f'p{i}'for i in range(5)]].to_numpy()
    y=q.y.to_numpy()if 'y'in q else 10.**q.log10_kpuu.to_numpy()
    ids=q.ik27.to_numpy()
    fold=q.scaffold_fold.to_numpy()
    detail=[]
    for base,d in q.groupby('ik14'):
        for i,j in combinations(d.index,2):
            l,r=z[i],z[j]
            diff=~np.isclose(f['desc'][i],f['desc'][j],atol=1.e-10,rtol=1.e-10,equal_nan=True)
            names='|'.join(np.array(DESC_NAMES)[diff])
            graph=all(np.array_equal(a,b)for a,b in zip(f['graphs'][i],f['graphs'][j],strict=True))
            # Compare arrays as supplied to the model. Reordering alone can leave a graph isomorphic.
            det=dict(modelo=task,grupo=base,a=ids[i],b=ids[j],tipo=typ(l,r),misma_particion=fold[i]==fold[j],
               distinto_y=abs(y[i]-y[j])>1.e-9,observado_a=y[i],observado_b=y[j],
               centros_a=l['ch'],centros_b=r['ch'],sin_definir_a=l['sin'],sin_definir_b=r['sin'],dobles_a=l['ez'],dobles_b=r['ez'],
               huella_identica=np.array_equal(f['fp'][i],f['fp'][j]),huella_quiral_identica=np.array_equal(chfp[i],chfp[j]),
               grafo_identico=graph,descriptores_identicos=np.array_equal(f['desc'][i],f['desc'][j],equal_nan=True),
               descriptores_tolerancia=not diff.any(),diferencias=names if diff.sum()<=8 else str(diff.sum())+' descriptores',
               cinco_iguales=np.array_equal(s[i],s[j]),max_dif_cinco=np.abs(s[i]-s[j]).max(),
               p_oof_a=s[i,fold[i]],p_oof_b=s[j,fold[j]],p_cinco_a=s[i].mean(),p_cinco_b=s[j].mean())
            detail.append(det)
    d=pd.DataFrame(detail)
    d['iguales']=d.huella_identica&d.grafo_identico&d.descriptores_identicos
    d['estereo']=~d.tipo.isin(['misma_clave','isotopo','carga','componentes','otra_representacion'])
    d['rotura_identica']=d.iguales&d.distinto_y
    d['no_distingue']=d.cinco_iguales&d.distinto_y
    d['ambos_igual_chiral_distinto']=d.no_distingue&~d.huella_quiral_identica
    need(d.loc[d.iguales,'max_dif_cinco'].max()<1.e-6,'Varía pese a igualdad de todas las entradas')
    return d
def main(home,base,out):
    torch.set_num_threads(1);torch.set_num_interop_threads(1)
    summary=[];ww=[]
    for task in ('kpuu_brain_v8','kpuu_brain','bbb_combined_cls'):
        ref=training(home,task)
        t=pd.read_parquet(base/'modelos_limites'/('interno_'+task+'.parquet'))
        pd.testing.assert_frame_equal(t[ref.columns],ref)
        d=compare(t,task)
        if task.startswith('kp'):ww.append(d)
        print(task,len(d),d.cinco_iguales.sum(),flush=True)
        for label,g in [('total',d),('estereo',d[d.estereo]),('etiqueta_distinta',d[d.distinto_y]),('misma_particion',d[d.misma_particion]),*list(d.groupby('tipo'))]:
            sums={k:int(g[k].sum())for k in ('misma_particion','distinto_y','huella_identica','huella_quiral_identica','grafo_identico','descriptores_identicos','descriptores_tolerancia','iguales','cinco_iguales','rotura_identica','no_distingue','ambos_igual_chiral_distinto')}
            summary.append(dict(modelo=task,grupo=label,pares=len(g),conectividades=g.grupo.nunique(),**sums,
                         claves_con_colision=len(set(g.a[g.rotura_identica])|set(g.b[g.rotura_identica])),grupos_con_colision=g.grupo[g.rotura_identica].nunique()))
        path=base/'estructura'/(task+'.parquet')
        path.parent.mkdir(exist_ok=True,parents=True)
        if not path.exists():d.to_parquet(path,index=False)
        else:pd.testing.assert_frame_equal(d,pd.read_parquet(path),check_exact=True)
    s=pd.DataFrame(summary)
    emit(s,out,'estructura')
    emit(pd.concat(ww,ignore_index=True),out,'estructura_kpuu')
    print(s.loc[s.grupo.eq('total')].to_string(index=False),flush=True)
if __name__=='__main__':main(*map(Path,sys.argv[1:4]))
