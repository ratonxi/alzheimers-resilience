from r8_base import *
from plataforma75.bbb.score_local import (
    read_preproc, read_lgb, featurize_local, GraphTabularDataset,
    MolecularMPNN,TabularResMLP,collate_graphs)
from torch.utils.data import DataLoader
import torch,xgboost as xgb
TASKS={'kpuu_brain_v8':False,'abcb1_substrate_v8':True,'bcrp_substrate_v8':True}
SUB=('lgbm','xgb','resmlp','mpnn','ensemble')
LEGACY={
    'b3db_logbb':(False,'65f02d71ee7f153819e4798bea1f464bd4656302d603203ef57e2df388b62d83'),
    'bbb_combined_cls':(True,'4645205271b4d5dc7245e037aaa4997039d7f64883adfe973161cccc1df44312'),
    'kpuu_brain':(False,'8af851fe18ba67b6075cfa51885c8a9b5a33d6befa78b902c406c34ae53891b7'),
    'pgp_broccatelli':(True,'e1fe9a82db77395c8ec7fb3582141e188e54db42d7014ba610aee0d02dfd9bce')}
from plataforma75.bbb.pesos import verify as check_legacy
from rdkit import Chem
def training(home,task):
    if task not in LEGACY:return get(home,'oof_'+task)
    p=home/'results/bbb'/('oof_'+task+'.parquet')
    need(digest(p)==LEGACY[task][1],'Cambio en predicciones antiguas')
    t=pd.read_parquet(p)
    t['ik27']=[Chem.MolToInchiKey(Chem.MolFromSmiles(k))for k in t.canonical_smiles]
    t['ik14']=t.ik27.str[:14]
    return t
def limits_save(out,task,lim,fold,x):
    out.mkdir(exist_ok=True,parents=True)
    loc=out/f'limites_{task}.npz'
    need(len(fold)==len(x) and len(lim)==5,'Modelo')
    data={'bounds':np.array([lim[i]for i in range(5)]),'fold':np.array(fold,int),
          'orden':np.array([hashlib.sha256(abc.encode()).hexdigest()for abc in x],dtype='<U64')}
    if loc.exists():
        with np.load(loc,allow_pickle=False)as v:
            for k,value in data.items():np.testing.assert_array_equal(v[k],value)
    else:np.savez_compressed(loc,**data)
def limits_load(out,task,ref):
    loc=out/f'limites_{task}.npz'
    with np.load(loc,allow_pickle=False)as v:
        np.testing.assert_array_equal(v['fold'],ref.scaffold_fold.to_numpy(int))
        np.testing.assert_array_equal(v['orden'],[hashlib.sha256(abc.encode()).hexdigest()for abc in ref.canonical_smiles])
        w=v['bounds']
    need(w.shape[:2]==(5,2) and np.isfinite(w).all() and (w[:,0]<=w[:,1]).all(),'Límites')
    return {i:tuple(w[i])for i in range(5)}
def pinned(home,task):
    if task in LEGACY:
        base=home/'models/bbb_local'
        check_legacy(base,task)
        return base
    need(task in TASKS,'Objetivo no admitido')
    for i in range(5):
        for name in ('mpnn.pt','resmlp.pt','lgbm.joblib','preproc.pkl','xgb.json'):
            verified(home,f'{MODELS}{task}/fold_{i}/{name}')
    return home/MODELS
def limits(home,task,feats,fold):
    model_dir=pinned(home,task)/task
    x=np.clip(feats['desc'].astype(np.float64),-1.e6,1.e6)
    out={}
    for i in range(5):
        d=x[fold!=i].copy()
        pr=read_preproc(model_dir/f'fold_{i}'/'preproc.pkl')
        ok=np.isfinite(d).any(axis=0)
        med=np.zeros(d.shape[1])
        med[ok]=np.nanmedian(d[:,ok],axis=0)
        need(np.array_equal(med,pr['medians']),'Medianas '+task+str(i))
        d=np.where(np.isfinite(d),d,med)
        low,high=np.quantile(d,[.001,.999],axis=0)
        clipped=np.clip(d,low,high)
        mask=clipped.std(axis=0)>1.e-8
        need(np.array_equal(mask,pr['keep_mask']),'Columnas retenidas')
        v=clipped[:,mask];scale=pr['scaler']
        need(np.allclose(v.mean(axis=0),scale.mean_,rtol=1.e-12,atol=1.e-12),'Promedios de entrada')
        need(np.allclose(v.std(axis=0),scale.scale_,rtol=5.e-9,atol=1.e-11),'Escalas de entrada')
        out[i]=(low,high)
    return out
@torch.no_grad()
def all_folds(home,task_name,feats,bounds=None):
    model_dir=pinned(home,task_name)
    is_cls=LEGACY[task_name][0]if task_name in LEGACY else TASKS[task_name]
    weights = {"lgbm": 0.325, "xgb": 0.325, "resmlp": 0.20, "mpnn": 0.15}
    n = feats["fp"].shape[0]
    fold_preds = np.zeros((5, n), dtype=np.float32)

    more=np.empty((4,5,n),dtype=np.float64)
    for fold in range(5):
        fdir = model_dir / task_name / f"fold_{fold}"
        pp = read_preproc(fdir / "preproc.pkl")
        medians = pp["medians"]
        scaler = pp["scaler"]
        keep_mask = pp["keep_mask"]

        desc = np.clip(feats["desc"].astype(np.float64), -1e6, 1e6)
        desc = np.where(np.isfinite(desc), desc, medians)
        if bounds is not None:
            low,high=bounds[fold]
            desc=np.clip(desc,low,high)
        desc_s = scaler.transform(desc[:, keep_mask]).astype(np.float32)
        X_tab = np.hstack([feats["fp"], desc_s])

        lgb_m = read_lgb(fdir / "lgbm.joblib")
        xgb_m = xgb.XGBClassifier(n_jobs=1) if is_cls else xgb.XGBRegressor(n_jobs=1)
        xgb_m.load_model(str(fdir / "xgb.json"))

        if is_cls:
            p_lgb = lgb_m.predict(X_tab, num_threads=1)
            p_xgb = xgb_m.predict_proba(X_tab)[:, 1]
        else:
            p_lgb = lgb_m.predict(X_tab, num_threads=1)
            p_xgb = xgb_m.predict(X_tab)

        resmlp = TabularResMLP(feats["fp"].shape[1], desc_s.shape[1])
        resmlp.load_state_dict(torch.load(fdir / "resmlp.pt", map_location="cpu", weights_only=True))
        resmlp.eval()
        out_res = resmlp(torch.from_numpy(feats["fp"]), torch.from_numpy(desc_s))
        if is_cls:
            out_res = torch.sigmoid(out_res)
        p_res = out_res.numpy()

        mpnn = MolecularMPNN(desc_dim=desc_s.shape[1])
        mpnn.load_state_dict(torch.load(fdir / "mpnn.pt", map_location="cpu", weights_only=True))
        mpnn.eval()
        ds = GraphTabularDataset(feats["graphs"], desc_s, None)
        dl = DataLoader(ds, batch_size=256, shuffle=False, collate_fn=collate_graphs)
        p_mpnn_list = []
        for x, ei, ea, b, d in dl:
            out = mpnn(x, ei, ea, b, d)
            if is_cls:
                out = torch.sigmoid(out)
            p_mpnn_list.append(out.numpy())
        p_mpnn = np.concatenate(p_mpnn_list, axis=0)

        more[:,fold]=np.stack([p_lgb,p_xgb,p_res,p_mpnn])
        fold_preds[fold] = weights["lgbm"] * p_lgb + weights["xgb"] * p_xgb + weights["resmlp"] * p_res + weights["mpnn"] * p_mpnn

    if not np.isfinite(fold_preds).all():
        raise ValueError("No se obtuvo una predicción finita en todos los pliegues")
    if is_cls and not ((fold_preds >= 0.) & (fold_preds <= 1.)).all():
        raise ValueError("Predicción fuera de dominio numérico")
    return np.concatenate([more,fold_preds[None].astype(float)],axis=0)
def run(home,out,mode,*tasks):
    need(mode in ("archivo","ajuste"),"modo")
    correct=mode=="ajuste"
    torch.set_num_threads(1);torch.set_num_interop_threads(1)
    results=[];metrics=[]
    for task in (tasks or TASKS):
        print(task,mode,flush=True)
        ref=training(home,task)
        x=ref.canonical_smiles.tolist()
        q=featurize_local(x)
        boundaries=limits(home,task,q,ref.scaffold_fold.astype(int).to_numpy()) if correct else None
        if correct:limits_save(out,task,boundaries,ref.scaffold_fold.to_numpy(),x)
        scores=all_folds(home,task,q,boundaries)
        legacy=task in LEGACY
        fold=ref.scaffold_fold.astype(int).to_numpy()
        need(set(fold)==set(range(5)),'Particiones')
        need(legacy or ref.groupby('ik14').scaffold_fold.nunique().max()==1,'Se repite conectividad entre particiones')
        need(ref.groupby('murcko_scaffold').scaffold_fold.nunique().max()==1,'Se repite familia entre particiones')
        need(legacy or ref.ik27.is_unique,'Claves completas repetidas')
        ix=np.arange(len(x))
        for j,key in enumerate(SUB):
            expect=ref['pred_'+key].to_numpy()
            new=scores[j,fold,ix]
            diff=np.abs(new-expect)
            results.append(dict(objetivo=task,modelo=key,n=len(ref),claves=ref.ik27.nunique(),
                    conectividades=ref.ik14.nunique(),familias=ref.murcko_scaffold.nunique(),
                    diferencia_maxima=diff.max(),sobre_1e_6=(diff>1.e-6).sum(),sobre_1e_4=(diff>1.e-4).sum()))
        ref=ref.copy()
        for i in range(5):ref[f'p{i}']=scores[-1,i]
        ref['excluido']=scores[-1,fold,ix]
        ref['completo']=scores[-1].mean(axis=0)
        ref['solo_vistos']=(scores[-1].astype(float).sum(axis=0)-ref.excluido.to_numpy())/4.
        out.mkdir(exist_ok=True,parents=True)
        path=out/('interno_'+task+'.parquet')
        if path.exists():pd.testing.assert_frame_equal(pd.read_parquet(path),ref,check_exact=True)
        else:ref.to_parquet(path,index=False)
        print(task,results[-1],flush=True)
    t=pd.DataFrame(results)
    emit(t,out,'pesos' + ('_'+'_'.join(tasks) if tasks else ''))
    if correct:need(t.sobre_1e_4.sum()==0,'Discrepancias con las predicciones, revisar antes de usar')
if __name__=='__main__':run(Path(sys.argv[1]),Path(sys.argv[2]),sys.argv[3],*sys.argv[4:])
