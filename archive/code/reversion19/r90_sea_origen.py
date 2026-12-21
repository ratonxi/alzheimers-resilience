"""Acceso a la entrega pública multirregional. Las personas se agrupan únicamente dentro de SEA-AD."""
from r90_programa import *
from r84_liu_lectura import obs
from python_calamine import CalamineWorkbook
from scipy import sparse
import h5py
from functools import lru_cache
SA=Path('d84/local/adultos90')
SD=SA/'completo'
FOUR=['Pvalb','Sst','Lamp5','Vip']
TEN=FOUR+['L23-IT','L4-IT','L5-IT','L6-IT','Pax6','Sncg']
AREA=['HIP','MEC','LEC','ITG','MTG','FI','STG','DFC','AnG','V1C']
def labels():
    with (SA/'catalogo.tsv').open(encoding='UTF8')as f:
        return {Path(x['ruta']).stem:x for x in csv.DictReader(f,delimiter='\t')if x['ruta'].startswith('pseudobulk/')}
def acquisition(name):
    x=labels()[name]
    dest=SD/(name+'.h5ad')
    assert x['origen'].startswith('https://sea-ad-single-cell-profiling.s3.us-west-2.amazonaws.com/Multiregion_2026/pseudobulk_objects/')
    p=grab(x['origen'],dest,int(x['bytes']),x['sha256'])
    return p
@lru_cache(maxsize=1)
def npdata():
    f=SA/'qnp.xlsx'
    with (SA/'catalogo.tsv').open(encoding='UTF8')as ins:
        x=next(r for r in csv.DictReader(ins,delimiter='\t')if 'quantitative'in r['ruta'])
    assert hexdig(f)==x['sha256']
    wb=CalamineWorkbook.from_path(str(f))
    row=wb.get_sheet_by_index(1).to_python()
    z=pd.DataFrame(row[1:],columns=row[0])
    assert z['analysis region'].eq('Grey matter').all()
    key=sorted(set(z['Donor ID']))
    print('Cobertura de neuropatología',len(key),len(z),sorted(z['brain region'].unique()),flush=True)
    pheno=pd.read_csv(SA.parent/'sec_memoria.tsv',sep='\t')
    assert len(key)==len(pheno)==84
    d={'AT8':'percent AT8 positive area','placas':'percent 6e10 positive area','NeuN':'number of NeuN positive cells per area'}
    m=pd.DataFrame({'pid':pd.Index(key).get_indexer(z['Donor ID']),'zona':z['brain region']})
    for k,item in d.items():
        t=pd.to_numeric(z[item],errors='coerce')
        m[k]=np.log1p(t*(1 if k=='NeuN'else 100))
    check=m[m.zona.eq('ITG')].set_index('pid')
    np.testing.assert_allclose(check.AT8,pheno.loc[check.index,'AT8_ITG'],atol=1.e-10,equal_nan=True)
    assert not m.duplicated(['pid','zona']).any()
    return pd.Index(key),m
def inspect(name):
    p=acquisition(name)
    people,mm=npdata()
    with h5py.File(p,'r')as f:
        h=f['obs']
        print(name,f['X'].shape,f['X'].chunks,len(people),flush=True)
        for k in ['Donor ID','RIN','experiment_component_failed','Number of nuclei','Brain Region','method','GEX_Reads_mapped_confidently_to_exonic_regions','GEX_Reads_mapped_confidently_to_intronic_regions']:
            v=obs(h,k);s=pd.Series(v)
            print(k,s.dtype,s.nunique(),s.isna().sum(),s.value_counts().to_dict()if k in ['experiment_component_failed','Brain Region','method']else'',flush=True)
        assert np.all(people.get_indexer(obs(h,'Donor ID'))>=0)
        print('nombres',list(f['var'].keys())[:9],flush=True)
def main():
    SD.mkdir(exist_ok=True)
    codes=labels()
    if 'mirar'in sys.argv:
        inspect('Pvalb');return
    keys=list(dict.fromkeys(TEN+list(codes)))
    assert set(keys)==set(codes)
    for k in keys:
        try:
            p=acquisition(k)
            print('Verificado',k,p.stat().st_size,flush=True)
        except requests.RequestException as e:
            print('Fallo temporal',k,type(e).__name__,flush=True)
    assert all((SD/(j+'.h5ad')).exists()for j in keys)
if __name__=='__main__':main()
