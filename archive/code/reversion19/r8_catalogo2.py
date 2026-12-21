from r8_predecir import *
from r8_datos import lookup,UNC
import ast
FPR='b324e7c2c48ff5ca062769128282ae1677d1fc7bdfbe9f1de72ca0754ffc3f35'
def input2(home):
    p=home/'results/bbb/approved_drugs_bbb_scored_r2.parquet'
    need(digest(p)==FPR,'Revisión de R2 no conocida')
    b=pd.read_parquet(p)
    need(len(b)==3754 and b.inchikey.is_unique and b.inchikey_14.is_unique,'Catálogo de R2')
    return b.reset_index(drop=True)
def exclusions(home):
    # Read lists as constants from the version under audit. Do not execute it.
    need_keys=['KNOWN_COUNTERION_IK14','PRODRUG_ESTER_IK14']
    p=verified(home,'src/bbb/score_v8.py')
    terms={n.target.id:set(ast.literal_eval(n.value)) for n in ast.parse(p.read_text(encoding='UTF-8-sig')).body
          if isinstance(n,ast.AnnAssign) and isinstance(n.target,ast.Name) and n.target.id in need_keys}
    a,b=[terms[k] for k in need_keys]
    need(len(a)==47 and len(b)==2,'Listas de referencia')
    return a,b
def fix(mol,small):
    p=Chem.MolFromSmiles(mol)
    frags=Chem.GetMolFrags(p,asMols=True)
    organic=[UNC.uncharge(f) for f in frags if f.GetNumHeavyAtoms()>1 and any(a.GetAtomicNum()==6 for a in f.GetAtoms()) and Chem.MolToInchiKey(f)[:14]not in small]
    win=max(organic,key=lambda f:f.GetNumHeavyAtoms()) if organic else UNC.uncharge(p)
    return Chem.MolToSmiles(win,canonical=True,isomericSmiles=True),Chem.MolToInchiKey(win),len(frags),len(organic)
def resolve(home,db,base):
    r=input2(home);small,ester=exclusions(home)
    x=annotate(r,'canonical_smiles')
    need(x.n_parts.eq(1).all()and x.ik.str.len().eq(27).all(),'Entradas incompatibles')
    b=panels(home)[0]
    chem_ids=list(r.chembl_id)+list(b.item_id.str.extract(r'^(CHEMBL\d+)(?:_.+)?$',expand=False))
    ref=lookup(db,chem_ids)
    store_private(ref,base/'datos/parentales_2.parquet')
    pr=ref.set_index('chembl_id')
    x=x.reset_index(names='row').merge(ref[['chembl_id','original_key','parent_id','parent_key','parent_smiles','ik','n_parts']].rename(columns={'ik':'ikparent','n_parts':'parts_parent'}),how='left',on='chembl_id',validate='m:1',sort=False)
    need(np.array_equal(x.row,np.arange(len(x))),'Orden del catálogo')
    x['antes']=x.ik
    x['lista']=x.con.isin(small|ester)
    x['recuperada']=x.lista&x.parent_smiles.notna()&~x.parent_key.str[:14].isin(small)
    x['activas']=np.nan
    for i in x.index[x.recuperada]:
        sm,ik,parts,cand=fix(x.at[i,'parent_smiles'],small)
        x.at[i,'clean']=sm;x.at[i,'ik']=ik;x.at[i,'con']=ik[:14];x.at[i,'activas']=cand
    x['multiple']=x.clean.str.contains('.',regex=False)
    x['ambigua']=x.multiple|(x.lista&~x.recuperada)
    x['discordancia']=x.ikparent.notna()&x.ikparent.ne('')&x.ikparent.ne(x.ik)
    x['en_dominio']=r.bbb_domain_flag.eq('small_molecule_in_domain')
    x['regla0']=r.is_cns_penetrant_r2.astype(bool)
    x['sin_veto']=x.en_dominio&r.pred_p_bbb.ge(.50)&(r.pred_kpuu.ge(.2)|r.verified_human_csf_kpuu_override)&r.cns_mpo.ge(3.)
    x['solo_sin_veto']=x.sin_veto&~x.regla0
    x['muestra8']=x.solo_sin_veto|x.recuperada
    x['panel']='R2'
    control=b[b.round_source.eq('R2')].reset_index(drop=True)
    sub=x[x.muestra8]
    print('Muestra',len(sub),'recuperadas',x.recuperada.sum(),'varias partes',x.multiple.sum(),'parental distinto',x.discordancia.sum(),flush=True)
    need(len(sub)==205 and np.array_equal(sub.clean,control.v8_clean_smiles)and np.array_equal(sub.ik,control.inchikey_27),'Verificar selección en R2')
    fields=['row','panel','chembl_id','antes','clean','ik','con','lista','recuperada','multiple','ambigua','discordancia','original_key','parent_id','parent_key','ikparent','parts_parent','activas','en_dominio','regla0','sin_veto','solo_sin_veto','muestra8','verified_human_csf_kpuu_override','is_geriatrically_viable_r2','pred_kpuu','pred_p_bbb','cns_mpo']
    u=x[fields].copy()
    store_private(u,base/'r2/panel.parquet')
    return u
def run(home,db,base):
    torch.set_num_threads(1);torch.set_num_interop_threads(1)
    a=resolve(home,db,base)
    parts=['bbb_combined_cls','kpuu_brain_v8']
    for ix in range(0,len(a),800):
        end=min(len(a),ix+800)
        group=a.iloc[ix:end].reset_index(drop=True)
        dst=base/f'r2/salida_{ix}.parquet'
        print('Grupo',ix,len(group),flush=True)
        feats=featurize_local(group.clean.tolist())
        ids=group[['panel','row']].copy()
        ids['mass_new']=feats['mpo_df'].mw_calc;ids['mpo_new']=feats['mpo_df'].cns_mpo
        for model in parts:
            t=infer(home,base,model,group,feats).drop(columns=['panel','row','modelo'])
            ids=pd.concat([ids,t.add_prefix(model+'_')],axis=1)
        need(len(ids)==len(group),'Dimensión')
        store_private(ids,dst)
        print('OK',ix,flush=True)
if __name__=='__main__':run(*[Path(t)for t in sys.argv[1:]])
