from r75_sst_intervalo import *
from plataforma75.vcell.regionales import MARKS
from plataforma75.vcell.multioma import STRATA
from r75_sst_intervalo import regional
from pathlib import Path
import hashlib
def private(p,x):
    if p.exists():pd.testing.assert_frame_equal(pd.read_parquet(p),x,check_exact=True,check_dtype=False,check_categorical=False)
    else:
        tmp=p.with_suffix('.nuevo.parquet');x.to_parquet(tmp,index=False);os.replace(tmp,p)
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def load_inputs(source,cache,out,only):
    if not only:
        for k,value in PINS.items():
            check(source/k,value)
            print('Validado',k,flush=True)
    raw=read_local(cache,'Sst')
    need(np.array_equal(raw.local,np.arange(231107)),'Orden')
    genome=pd.read_parquet(source/'hg38.parquet')
    chosen=selected(source,cache)
    chosen['pair']=chosen.groupby(['estrato','grupo'],sort=False).cumcount()
    with h5py.File(source/RNA)as h:
        a=frame(h,dict(link='sample_id',pid='Donor ID',r='Brain Region',sub='Supertype',assay='method',
               u='Number of UMIs',genes='Genes detected',rnafail='experiment_component_failed',ad='Overall AD neuropathological Change'))
    a['person']=pd.factorize(a.pid,sort=True)[0];a['i']=np.arange(len(a))
    for k,j in [('u','u'),('person','person'),('r','r'),('genes','genes'),('ad','ad'),('assay','assay'),('rnafail','failure')]:
        need(np.array_equal(a[k].to_numpy(),raw[j].to_numpy()),'Cambio de muestra '+k)
    a['n_sst']=raw.SST.to_numpy();a['n_vgf']=raw.VGF.to_numpy()
    a['both']=a.n_sst.gt(0).to_numpy(int)+a.n_vgf.gt(0).to_numpy(int)
    a=pd.concat([a,raw[MARKS].reset_index(drop=True).add_prefix('u_')],axis=1)
    with h5py.File(source/ATAC)as h:
        all0=frame(h,META)
        all0['j']=np.arange(len(all0))
        z=a.merge(all0,on='link',how='inner',validate='1:1',sort=False)
        need(len(z)==45982 and z.i.is_monotonic_increasing,'Enlace')
        q=z[z.u.between(4000,35000)&z.genes.ge(1500)&z.f.ge(5000)].copy()
        need(len(q)==27746 and q.r.astype(str).eq(q.zona.astype(str)).all(),'Candidatos y región')
        need(q.pid.astype(str).eq(q.person0.astype(str)).all(),'Persona')
        need(q.j.is_unique,'Repetición')
        q=q.merge(chosen,on=['j','both','person'],how='left',validate='1:1',sort=False)
        q['previo']=q.pair.notna()
        need(int(q.previo.sum())==498,'Anclajes')
        q['pair']=q.pair.fillna(-1).astype(int)
        q['grupo']=q.grupo.fillna('fuera')
        for label,(classes,n,nn)in STRATA.items():q.loc[q.ad.isin(classes),'estrato']=label
        q['estrato']=q.estrato.fillna('sin_estrato')
        print('Enlaces',q.groupby(['zona'],observed=True).size().to_dict(),flush=True)
        cols,names=index(h,genome,False)
        put(out/'r75_atac_picos_sst.tsv',names)
        peaks=np.diff(h['X/indptr'][:]).astype(np.int64)
        need(np.array_equal(peaks,all0.picos.to_numpy()),'Catálogo de subclase incorrecto')
        path=out/'local_32.parquet'
        if only:
            y=pd.read_parquet(path);need(np.array_equal(y.j,q.j),'Orden subclase')
        else:
            yy=np.zeros((len(q),len(cols)),np.int32)
            ordered=q.j.to_numpy()
            for st in range(0,len(peaks),380):
                ed=min(len(peaks),st+380)
                mark=np.flatnonzero((ordered>=st)&(ordered<ed))
                if not len(mark):continue
                piece=matrix(h,'X',st,ed)
                need(np.array_equal(piece.data,piece.data.astype(np.int32)),'Cuentas ATAC')
                yy[mark]=piece[ordered[mark]-st,:][:,cols].toarray()
                if not st%15200:print('Subclase',st,flush=True)
            y=pd.DataFrame(yy,columns=['s_'+r['gen']for r in names])
            y['j']=ordered
        rh=private(path,y)
        chk=out/'r75_local_32.tsv'
        put(chk,[dict(filas=len(y),sha256=rh,genes=len(cols))])
        q=q.merge(y,on='j',how='left',validate='1:1',sort=False)
    t=q[['i','j','person','zona','usado','rnafail','sub','assay','estrato','previo','ad','both','genes','f','u','fail','picos']+[k for k in q if k.startswith(('u_','s_'))]].reset_index(drop=True)
    rh=private(out/'local_todos.parquet',t)
    put(out/'r75_local_enlaces.tsv',[dict(filas=len(t),personas=t.person.nunique(),incluidos_antes=t.previo.sum(),sha256=rh)])
    return q,genome
def run(source,cache,folder,local,out,regions,offline,only):
    need(sha((folder/'r75_atac_catalogo.tsv').read_bytes())==PIN,'Listado')
    out.mkdir(exist_ok=True,parents=True)
    q,genome=load_inputs(source,cache,out,only)
    zones=get(folder,'atac_catalogo')
    known={row['zona']for row in zones};scope=set(q.zona.astype(str).unique())
    print('Zonas con y sin archivo regional',sorted(scope&known),sorted(scope-known),flush=True)
    for row in zones:
        z=row['zona']
        if regions and z not in regions:continue
        started=time.monotonic()
        print('Inicio',z,flush=True)
        if z=='MTG':
            p=source/Path(row['ruta']).name
            need(p.stat().st_size==int(row['bytes']),'Tamaño local')
            with h5py.File(p)as h:b,info,names=regional(h,q,genome,row)
        else:
            with Region(row,local/'tramos',offline)as f:
                with h5py.File(f,mode='r')as h:
                    b,info,names=regional(h,q,genome,row)
                put(out/f'r75_atac_tramos_{z}.tsv',[f.used[i]for i in sorted(f.used)])
        put(out/f'r75_atac_region_{z}.tsv',names)
        earlier=pd.read_parquet(local/f'privado_{z}.parquet')
        keys=['estrato','grupo','pair']
        a=earlier.sort_values(keys).reset_index(drop=True)
        test=b[b.pair.ge(0)].sort_values(keys).reset_index(drop=True)
        assert len(test)==len(a)
        for k in a:
            if k not in keys:
                if isinstance(a[k].dtype,pd.CategoricalDtype):left,right=a[k].astype(str),test[k].astype(str)
                else:left,right=a[k],test[k]
                pd.testing.assert_series_equal(left,right,check_dtype=False,check_names=False,check_exact=True,check_categorical=False)
        b['j']=q.loc[q.zona==z,'j'].to_numpy()
        info['coinciden_previos']=len(test)
        info['sha256']=private(out/f'principal_{z}.parquet',b)
        put(out/f'r75_atac_validar_{z}.tsv',[info])
        print('Terminado',z,'en',round(time.monotonic()-started,1),flush=True)
if __name__=='__main__':
    run(*map(Path,sys.argv[1:6]),[x for x in sys.argv[6:]if not x.startswith('--')],'--sin-red'in sys.argv,'--continuar'in sys.argv)
