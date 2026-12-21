from integrar_sea import *
import gzip, csv, hashlib
paths=pd.read_csv('mit/origen.tsv',sep='\t',header=None,names=['archivo','bytes','sha256','url'])
paths=paths[paths.archivo.str.startswith(('mit/427/','mit/multi/'))].sort_values('archivo')
assert len(paths)==1552 and paths.archivo.is_unique
paths['canonica']=paths.groupby('sha256').archivo.transform('first')
paths['duplicada']=paths.archivo!=paths.canonica
paths['coleccion']=paths.archivo.str.split('/').str[1]
paths['variable']=paths.archivo.str.split('/').str[2]
panel=set(pd.read_csv(out/'panel.tsv',sep='\t').preferido)|set(pd.read_csv('chicago/yu2020_8.tsv',sep='\t').simbolo)
dfs=[];stats={}
for j,(path,_,sha,_,_,_,_,_) in enumerate(paths[~paths.duplicada].itertuples(index=False,name=None)):
 with open(path,'rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==sha
 t=pd.read_csv(path,encoding='utf-8-sig',keep_default_na=False,na_values=['NA','NaN',''],usecols=lambda c:not c.startswith('Unnamed:'))
 assert set(['gene','cluster_id','logFC','p_val','p_adj.glb'])<=set(t)
 assert t.p_val.dropna().between(0,1).all()
 sel=t[t.gene.isin(panel)].copy()
 sel['archivo']=path
 dfs.append(sel)
 stats[sha]={'filas':len(t),'simbolos':t.gene.nunique(),'filas_panel':len(sel),'subtipos':t.cluster_id.nunique()}
 if j%200==0:print(j,path,flush=True)
paths=paths.merge(pd.DataFrame(stats).T,left_on='sha256',right_index=True,validate='m:1')
write(paths,'MIT_indice.tsv')
write(pd.concat(dfs,ignore_index=True),'MIT_panel.tsv.gz')
print(paths.groupby('coleccion').duplicada.agg(['size','sum']),paths[~paths.duplicada][['filas','filas_panel']].sum())
write(paths.groupby(['coleccion','variable']).agg(tablas=('archivo','size'),copias_identicas=('duplicada','sum'),filas=('filas','sum')).reset_index(),'MIT_cobertura.tsv')
