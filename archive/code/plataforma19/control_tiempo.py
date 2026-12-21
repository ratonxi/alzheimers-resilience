from prediccion import *
from control_conjunto import connect,BytesIO,load_workbook,F,addr,hashlib,leer
src=F/'Figure3E.xlsx'
if not src.exists():
 R,z=connect()
 src.write_bytes(z.read('Figure3E.xlsx'))
 (F/'origen_figura.tsv').write_text('zip\tetag\tarchivo\tsha256\n'+addr+'\t'+R.row['etag']+'\t'+src.name+'\t'+hashlib.sha256(src.read_bytes()).hexdigest()+'\n',encoding='utf-8')
ff=load_workbook(BytesIO(src.read_bytes()),read_only=True,data_only=True)
genes={row[0] for row in ff.active.values if row[0]}
assert len(genes)==200
u=leer()['Supplementary Data 5'].iter_rows(min_row=3,values_only=True)
lists=[set() for _ in range(5)]
for row in u:
 for j,i in enumerate(range(0,34,7)):
  if row[i] and row[i+3]>1 and row[i+5]<.05:lists[j].add(row[i].split('.')[0])
other=set.intersection(*lists)
print('articulo (figura)',len(genes),'nuestra interseccion',len(other),'solapamiento',len(genes&other))
g=read(I/'genes.tsv');assert (g.columna_0.values==np.arange(G.shape[1])).all()
target=genes|other
mapped=g[g.Ensembl.isin(target)].copy()
mapped['figura3E']=mapped.Ensembl.isin(genes);mapped['interseccion']=mapped.Ensembl.isin(other)
save(mapped,'origen_genes_tiempo')
controls=[]
for name,panel in [('figura3E',genes),('interseccion_propia',other),('union_5',set.union(*lists))]:
 match=g.Ensembl.isin(panel).to_numpy()
 print(name,'mapeo',match.sum())
 for label,cols in [('retenidos',~match),('solo_panel',match)]:
  for b,features in [('basico',base),('ampliado',base+['late','lewy','microinfartos','tauLog','pmi','ph','rin'])]:
   Z=np.column_stack([np.ones(n),a[features+['Sst']].to_numpy(float)])
   yh,lam=cv(Z,G[:,cols])
   diff=yh-y
   controls.append([name,len(panel),label,b,cols.sum(),np.sqrt(np.mean(diff**2)),np.mean(np.abs(diff)),1-diff@diff/np.square(y-y.mean()).sum()])
o=pd.DataFrame(controls,columns=['panel','n_publicos_o_intersec','accion','base','genes','RMSE','MAE','R2'])
save(o,'control_tiempo')
print(o[o.base=='ampliado'].round(6).to_string(index=False))
