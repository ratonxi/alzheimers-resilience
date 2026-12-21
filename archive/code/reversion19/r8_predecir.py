from r8_modelos import *
from r8_datos import annotate,store_private
import time
DEFAULTS=['kpuu_brain_v8','abcb1_substrate_v8','kpuu_brain','b3db_logbb','pgp_broccatelli','bcrp_substrate_v8','bbb_combined_cls']
def inp(home,base,external=True):
    # Three rows in the source are bibliographical corrections, including one surrogate model score.
    b=panels(home)[0].reset_index(drop=True)
    mask=b.record_category.str.contains("ANNOTATION",regex=False)
    t=b.loc[~mask].reset_index(names='row').rename(columns={'v8_clean_smiles':'clean','inchikey_27':'ik','inchikey_14':'con'})
    need(len(t)==520 and t.clean.str.len().gt(0).all() and t.ik.str.len().eq(27).all(),'Panel de moléculas')
    need(t.ik.str[:14].eq(t.con).all(),'Conectividad')
    keys=pd.Series([Chem.MolToInchiKey(Chem.MolFromSmiles(sm))for sm in t.clean])
    need(t.ik.eq(keys).all(),'Claves frente a estructuras')
    cols=['clean','ik','con','row']
    x=[t[cols].assign(panel='R8')]
    if external:
        for label in ('externa','watanabe'):
            r=pd.read_parquet(base/'datos'/(label+'.parquet'))
            need(r.ik.str.len().eq(27).all(),label+' con más de una parte')
            x.append(r[cols[:3]].assign(row=np.arange(len(r)),panel=label))
    part=pd.concat(x,ignore_index=True)
    need(part.groupby('clean').ik.nunique().max()==1,'Identidad doble')
    return part,t
def membership(oof,x):
    info={}
    for col,name,target in [('ik27','clave','ik'),('ik14','grupo','con')]:
        folds=oof.groupby(col).scaffold_fold.agg(['min','max','count'])
        index=folds['min'].where(folds['min'].eq(folds['max']),-2)
        info[name]=x[target].map(index).fillna(-1).astype(int).to_numpy()
    idx=np.where(info['grupo']>=0,info['grupo'],-1)
    need(not ((info['clave']>=0)&(idx>=0)&(idx!=info['clave'])).any(),'Grupo de estructura')
    return info,idx
def infer(home,base,task,part,feats):
    oof=training(home,task)
    lim=limits_load(base/'modelos_limites',task,oof)
    info,idx=membership(oof,part)
    out=part[['panel','row']].copy()
    out['modelo']=task
    out['fold_ik']=info['clave'];out['fold_con']=info['grupo']
    i=np.arange(len(part))
    for mode,c in [('archivo',None),('recorte',lim)]:
        raw=all_folds(home,task,feats,c)
        # Platform averages the five scores as single-precision numbers.
        v=raw[-1].astype(np.float32)
        out[mode]=v.mean(axis=0).astype(float)
        out[mode+'_retenida']=np.where(idx>=0,v[idx,i],np.nan)
        out[mode+'_honesta']=np.where(info['grupo']==-1,out[mode],out[mode+'_retenida'])
        out[mode+'_std']=v.std(axis=0)
        if c is not None:
            for j in range(5):out[f's{j}']=v[j]
            if task in TASKS:
                y=part.ik.map(oof.set_index('ik27').pred_ensemble);z=y.notna()
                # Canonical parent representations may be different at the same InChIKey.
                same=part.clean.eq(part.ik.map(oof.set_index('ik27').canonical_smiles))
                if (same&z).any():
                    err=(out.recorte_retenida-y).abs()[same&z].max()
                    need(err<1e-5,'No se reproduce la salida reservada de '+task)
    out['max_dif_corte']=(out.recorte-out.archivo).abs()
    return out
def validate(x,t):
    y=x[x.panel.eq('R8')].merge(t,on='row',how='left',validate='1:1')
    task=x.modelo.iloc[0];v=y.archivo
    if task=='kpuu_brain_v8':expected=np.log10(y.v8_pred_kpuu.to_numpy(float))
    elif task=='abcb1_substrate_v8':
        v=y.archivo.where(y.fold_con.eq(-1),y.recorte_retenida)
        expected=y.abcb1_substrate_pred_oof
    elif task=='bbb_combined_cls':expected=y.v8_pred_p_bbb
    elif task=='pgp_broccatelli':expected=y.pred_abcb1_inhibition_ddi
    else:return
    err=abs(v-expected)
    print('Coincidencia anterior',task,len(err),err.max(),int((err>1.e-5).sum()),int(err.isna().sum()),flush=True)
    if (err>1.e-5).any():print('Filas distintas (posición)',y.loc[err>1.e-5,'row'].to_list()[:10],flush=True)
    need(err.notna().all()and err.max()<=1.e-5,'Revisar salida original')
def calc(home,base,*tasks):
    start=time.monotonic();torch.set_num_threads(1);torch.set_num_interop_threads(1)
    part,t=inp(home,base)
    feats=featurize_local(part.clean.to_list())
    print('Paneles',part.groupby('panel').size().to_dict(),flush=True)
    for task in tasks or DEFAULTS:
        print(task,round(time.monotonic()-start),flush=True)
        a=infer(home,base,task,part,feats)
        validate(a,t)
        store_private(a,base/'inferir'/(task+'.parquet'))
        print('calculadas',task,len(a),a.max_dif_corte.max(),round(time.monotonic()-start),flush=True)
if __name__=='__main__':calc(Path(sys.argv[1]),Path(sys.argv[2]),*sys.argv[3:])
