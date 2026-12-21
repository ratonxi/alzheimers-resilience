from r84_liu_lectura import *
import collections,re
def shape_id(v):
    return ''.join(k[0]+str(len(k)) for k in re.findall(r'A+|N+|.',re.sub(r'[0-9]','N',re.sub(r'[a-zA-Z]','A',str(v)))))
def diag(tag):
    mode={'01':'ATAC','02':'RNA'}[tag]
    with h5py.File(DB/(tag+'.h5ad'),'r')as h:
        x=h['obs']
        d=pd.DataFrame({k:obs(x,k)for k in ['_index','LibType','Study','BrainRegion','ROSMAP_IndividualID','Sample',mode+'.Subclass',mode+'.Subtype','Pathology','Sex','age_death','pmi']})
        print('MODE',mode,len(d),d.isna().sum().to_dict(),flush=True)
        for k in ['LibType','Study','BrainRegion',mode+'.Subclass','Pathology','Sex']:
            print(k,d[k].value_counts().to_dict(),flush=True)
        print('Inh',sorted(set(v for v in d[mode+'.Subtype'].dropna().unique() if 'Inh' in v)),flush=True)
        print('forma índice',collections.Counter(map(shape_id,d._index.iloc[::20])).most_common(10))
        for t,g in d.groupby('LibType',observed=True):
            print(t,len(g),g._index.nunique(),int(g.duplicated(['Sample','_index'],keep=False).sum()),g.Sample.nunique(),g.ROSMAP_IndividualID.nunique(),
              'unico 16',np.mean(g._index.str.count('[ACGT]{16}')==1),'unico 15+',np.mean(g._index.str.count('[ACGT]{15,}')==1))
            print('forma muestra',collections.Counter(map(shape_id,g.Sample.drop_duplicates())).most_common(4))
            print('inconsistencias por muestra',g.groupby('Sample',observed=True)[['BrainRegion','ROSMAP_IndividualID','Study','Sex','age_death','Pathology','pmi']].nunique().max().to_dict())
        print('Metadatos',list(x.keys()),flush=True)
        print('Orden',x.attrs.get('_index'),h['var'].attrs.get('_index'),flush=True)
        print('resumen',[(k,v.shape,v.dtype.str)for k,v in h['X'].items()])
if __name__=='__main__':diag(sys.argv[1])
