"""Cotejo por núcleo de la misma biblioteca ATAC proyectada en dos catálogos de intervalos."""
from pathlib import Path
import numpy as np,pandas as pd,sys,h5py,time,os,contextlib,itertools
from r75_mapas import get,put,need,sha,Public
from plataforma75.vcell.localizacion import selected,ATAC,meta,frame,matrix,RNA,PINS,check,G
from plataforma75.vcell.trayectorias import read_local
PIN='b477073c170fbc2fbecec0fd533a56b1f9ed1e4640013bbd88463500ef340e59'
META=dict(link='sample_id',person0='Donor ID',zona='Brain Region',usado='Used in ATAC analysis',fail='experiment_component_failed',
          f='Number of fragments',tipo='method',clase='Subclass',picos='Number of detected peaks')
class Region(Public):
    def __init__(self,row,root,offline):
        super().__init__(row,root,offline=offline)
        self.block=512*1024;self.t0=time.monotonic()
    def blockdata(self,i):
        if i not in self.cache and len(self.cache)>=160:self.cache.pop(next(iter(self.cache)))
        b=super().blockdata(i)
        if i!=getattr(self,'recent',-1)and len(self.used)%80==0:
            print(self.id,'bloques',len(self.used),'segundos',round(time.monotonic()-self.t0),flush=True)
        self.recent=i
        return b
    def read(self,n=-1):
        need(0<=n<=100_000_000,'Longitud de lectura HDF')
        if n>5_000_000:
            return b''.join(super(Region,self).read(min(5_000_000,n-j))for j in range(0,n,5_000_000))
        return super().read(n)
def index(h,genome,regional):
    names=h['var/_index'].asstr()[:]
    d=pd.Series(names).str.extract(r'^([^:]+):(\d+)-(\d+)$')
    need(d.notna().all().all(),'Formato pico')
    chrom=d[0].to_numpy();lo=d[1].to_numpy(int);hi=d[2].to_numpy(int)
    need((hi>lo).all(),'Extremos')
    ix=[];table=[]
    for g in G:
        ref=genome[genome.gen==g]
        need(len(ref)==1,'Transcritos '+g)
        t=ref.iloc[0];j=np.flatnonzero((chrom==t.chrom)&(lo<=t.tss)&(hi>t.tss))
        if g=='SST':need(list(names[j])==['chr3:187670058-187670593'if regional else 'chr3:187665501-187673935'],'Pico de SST')
        if g=='VGF':need(list(names[j])==['chr7:101158619-101174695'if regional else 'chr7:101159531-101171997'],'Pico de VGF')
        need(len(j)<=1,'Más de un intervalo solapante')
        if len(j)==1:
            i=int(j[0]);ix.append(i)
            table.append(dict(archivo='regional'if regional else 'subclase',gen=g,tx=t.tx,tss=int(t.tss),indice=i,
                          pico=names[i],a=lo[i],b=hi[i],longitud=hi[i]-lo[i]))
    return ix,table
def read_rows(h,ix,table,jj,counts):
    x=np.zeros((len(jj),len(ix)),dtype=np.int32)
    for i in np.argsort(jj):
        j=int(jj[i]);row=matrix(h,'X',j,j+1)
        need(row.nnz==counts[i]and np.array_equal(row.data,row.data.astype(int)),'Recuento no entero o columnas incompatibles')
        x[i]=row[:,ix].toarray()[0]
    return pd.DataFrame(x,columns=[r['gen']for r in table])
def fixtures(source,cache,full=False):
    for k,value in PINS.items():check(source/k,value)
    raw=read_local(cache,'Sst')
    genome=pd.read_parquet(source/'hg38.parquet')
    s=selected(source,cache)
    s['pair']=s.groupby(['estrato','grupo'],sort=False).cumcount()
    need(s.groupby(['estrato','pair']).person.nunique().eq(1).all(),'Desalineación de personas')
    with h5py.File(source/RNA)as h:
        a=frame(h,dict(link='sample_id',u='Number of UMIs',genes='Genes detected',rnafail='experiment_component_failed',pid='Donor ID'))
    a['person']=raw['person'].values
    a['n_sst']=raw.SST.to_numpy();a['n_vgf']=raw.VGF.to_numpy()
    with h5py.File(source/ATAC)as h:
        all0=frame(h,META)
        all0['j']=np.arange(len(all0))
        q=s.merge(all0,on='j',how='left',validate='1:1',sort=False)
        q=q.merge(a,on='link',how='left',validate='1:1',sort=False,suffixes=('','_r'))
        need(q.person.eq(q.person_r).all()and q.pid.astype(str).eq(q.person0.astype(str)).all(),'Enlace con ARN')
        need(np.array_equal(q.both,q.n_sst.gt(0).to_numpy(int)+q.n_vgf.gt(0).to_numpy(int)),'Detecciones')
        need(q.groupby(['estrato','pair']).zona.nunique().eq(1).all(),'Zonas emparejadas')
        cols,names=index(h,genome,False)
        y=read_rows(h,cols,names,q.j.to_numpy(),q.picos.to_numpy())
    return pd.concat([q,y.add_prefix('s_')],axis=1),names,genome

def regional(h,q,genome,row):
    z=row['zona'];s=q[q.zona==z].copy().reset_index(drop=True)
    t=frame(h,META)
    t['jr']=np.arange(len(t))
    need(len(t)==h['X'].attrs['shape'][0],'Filas')
    use=t[t.link.isin(s.link)].copy()
    a=s.merge(use,on='link',how='left',validate='1:1',sort=False,suffixes=('','_r2'))
    ok=a.jr.notna()
    info=dict(zona=z,filas=len(t),buscados=len(s),enlazados=int(ok.sum()))
    for k in ('person0','zona','f','clase','tipo','usado','fail'):
        eq=a[k].astype(str).eq(a[k+'_r2'].astype(str)) if k not in ('f','usado','fail') else a[k].eq(a[k+'_r2'])
        info['distinto_'+k]=int((ok&~eq).sum())
        if k not in ('fail','usado'):ok=ok&eq
    info['validos']=int(ok.sum())
    print('Enlaces',info,flush=True)
    cols,names=index(h,genome,True)
    # The field in obs describes the subclass peak space. Quantify both independently.
    idx=a.loc[ok,'jr'].astype(int).to_numpy()
    pk=np.diff(h['X/indptr'][:]).astype(np.int64)
    need(len(pk)==len(t) and np.all(pk>=0),'Índice regional')
    a['picos_regionales']=np.nan
    a.loc[ok,'picos_regionales']=pk[idx]
    info['coincide_meta_subclase']=int((a.loc[ok,'picos_r2']==a.loc[ok,'picos']).sum())
    info['coincide_meta_region']=int((a.loc[ok,'picos_r2']==pk[idx]).sum())
    info['mediana_meta']=float(np.median(a.loc[ok,'picos_r2']))
    info['mediana_region']=float(np.median(pk[idx]))
    info['region_coincide_total']=int((pk==t.picos.to_numpy()).sum())
    print('Catálogos',z,info['coincide_meta_subclase'],info['coincide_meta_region'],flush=True)
    y=read_rows(h,cols,names,idx,pk[idx])
    y.index=a.index[ok]
    a=pd.concat([a,y.add_prefix('r_')],axis=1)
    a['valido']=ok
    fields=['estrato','grupo','both','pair','person','zona','valido','usado','fail','f','picos','u','genes','rnafail','n_sst','n_vgf','picos_r2','fail_r2','usado_r2','picos_regionales']
    b=a[fields+[k for k in a if k.startswith(('s_','r_'))]]
    return b,info,names
def run(source,cache,folder,local,regions,offline):
    need(sha((folder/'r75_atac_catalogo.tsv').read_bytes())==PIN,'Listado')
    q,tab,genome=fixtures(source,cache)
    local.mkdir(exist_ok=True,parents=True)
    put(local/'r75_atac_picos_sst.tsv',tab)
    print('Listas las parejas y su intervalo grande',len(q),flush=True)
    for row in get(folder,'atac_catalogo'):
        z=row['zona']
        if regions and z not in regions:continue
        started=time.monotonic()
        print('Inicio',z,flush=True)
        if z=='MTG':
            path=source/Path(row['ruta']).name
            need(path.stat().st_size==int(row['bytes']),'Tamaño local')
            with h5py.File(path)as h:b,info,names=regional(h,q,genome,row)
        else:
            with Region(row,local/'tramos',offline)as f:
                with h5py.File(f,mode='r')as h:
                    b,info,names=regional(h,q,genome,row)
                put(local/f'r75_atac_tramos_{z}.tsv',[f.used[i]for i in sorted(f.used)])
        put(local/f'r75_atac_region_{z}.tsv',names)
        put(local/f'r75_atac_validar_{z}.tsv',[info])
        dest=local/f'privado_{z}.parquet'
        if dest.exists():pd.testing.assert_frame_equal(pd.read_parquet(dest),b,check_exact=True,check_dtype=False,check_categorical=False)
        else:
            tmp=dest.with_suffix('.tmp')
            b.to_parquet(tmp,index=False)
            os.replace(tmp,dest)
        print('Terminado',z,'en',round(time.monotonic()-started,1),flush=True)
if __name__=='__main__':
    run(*map(Path,sys.argv[1:5]),[x for x in sys.argv[5:]if x!='--sin-red'],'--sin-red'in sys.argv)
