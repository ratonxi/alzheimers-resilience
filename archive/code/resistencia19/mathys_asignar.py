"""Comparación descriptiva de taxonomías a partir de marcadores. No se lee el diagnóstico de Chicago."""
from comun import *
from python_calamine import CalamineWorkbook
F=D/'fuentes_aux'
TAGS=['Chandelier','Lamp5-Lhx6','Lamp5','Pax6','Pvalb','Sncg','Sst-Chodl','Sst','Vip']
def file(name):
 p=F/name;manifest=read(R/'mathys_fuentes.tsv').set_index('archivo')
 assert hashlib.sha256(p.read_bytes()).hexdigest()==manifest.loc[name,'sha256']
 return p
def markers():
 t=CalamineWorkbook.from_path(str(file('Mathys_T2.xlsx'))).get_sheet_by_name('Marker_genes_Inh').to_python()
 d=pd.DataFrame(t[1:],columns=t[0])
 for g in ['pct.1','pct.2','p_val_adj','avg_log2FC']:d[g]=pd.to_numeric(d[g])
 d['dif']=d['pct.1']-d['pct.2']
 assert d.cluster.nunique()==23
 return d
def panel():
 d=markers()
 avail=read(I/'genes.tsv');avail=avail[~avail.simbolo.duplicated(keep=False)].simbolo
 keep=d.gene.isin(avail)&~d.gene.isin(['SST','LAMP5','VGF','GAD1','GAD2'])
 d=d[keep&d.dif.gt(0)&d.p_val_adj.lt(.05)&d.avg_log2FC.gt(0)].copy()
 d=d.sort_values(['cluster','dif','gene'],ascending=[True,False,True]).drop_duplicates(['cluster','gene'])
 d['puesto']=d.groupby('cluster').cumcount()+1
 p=d[d.puesto<=40].copy()
 assert len(p)==23*40
 p['mitad']=np.where(p.puesto%2==1,'A','B')
 save(p[['cluster','gene','puesto','mitad','dif','avg_log2FC','p_val_adj']],'mathys_panel')
 return p
def profiles(target):
 root=B/'sea'
 manifest=read(root/'descargas.tsv').set_index('ruta')
 frames=[];out=[]
 for tag in TAGS:
  path='pseudobulk/'+tag+'.h5ad'
  src=root/path
  m=manifest.loc[path]
  with src.open('rb') as inp:
   h=hashlib.sha256()
   for blk in iter(lambda:inp.read(4*1024*1024),b''):h.update(blk)
   assert h.hexdigest()==m.sha256
  with h5py.File(src,'r') as f:
   genes=pd.Index(readcol(f['var'],'index'))
   idx=genes.get_indexer(target);assert min(idx)>=0
   obs=f['obs']
   labels=pd.DataFrame({'zona':readcol(obs,'Brain Region'),'clave':readcol(obs,'Donor ID'),'n':readcol(obs,'Number of nuclei')})
   labels=labels[labels.zona.isin(['MTG','DFC'])].copy()
   # Sumar todas las preparaciones y supertipos de la etiqueta, antes de normalizar.
   totals=np.zeros(len(labels));subset=np.zeros((len(labels),len(idx)))
   matrix=f['X']
   step=matrix.chunks[0]*2 if matrix.chunks else 128
   for i in range(0,len(matrix),step):
    chosen=np.flatnonzero((labels.index>=i)&(labels.index<i+step))
    if not len(chosen):continue
    values=matrix[i:i+step,:][labels.index[chosen]-i]
    totals[chosen]=values.sum(axis=1)
    subset[chosen,:]=values[:,idx]
   frame=pd.DataFrame(subset,columns=target,index=labels.index)
   frame['_umi_']=totals
   rows=frame.groupby([labels.zona,labels.clave],observed=True).sum()
   den=rows.pop('_umi_')
   assert (den>0).all() and len(den)>95
   expr=np.log1p(rows.div(den,axis=0)*1.e6)
   av=expr.groupby(level=0,observed=True).mean().reset_index()
   av['clase']=tag
   frames.append(av)
   for region in ['MTG','DFC']:
    out.append(dict(region=region,clase=tag,n=int((rows.index.get_level_values(0)==region).sum()),nucleos=labels[labels.zona==region].n.sum(),genes=len(target),archivo=src.name,sha256=m.sha256))
   print('Referencia',tag,len(expr),flush=True)
 save(pd.DataFrame(out),'mathys_referencia')
 return pd.concat(frames,ignore_index=True)
def main():
 t=panel()
 target=sorted(t.gene.unique())
 frames=profiles(target)
 rows=[];details=[]
 marker=markers().query("gene=='SST'").set_index('cluster')
 for (cluster,u) in t.groupby('cluster'):
  o=dict(cluster=cluster,sst_dif=marker.loc[cluster,'dif'] if cluster in marker.index else np.nan,sst_logFC=marker.loc[cluster,'avg_log2FC'] if cluster in marker.index else np.nan)
  best=[]
  for reg in ['MTG','DFC']:
   v=frames.loc[frames.zona==reg].set_index('clase')[target]
   assert len(v)==9
   score=(v-v.mean(axis=0))/v.std(axis=0,ddof=1)
   for half in ['todos','A','B']:
    genes=u.gene if half=='todos' else u.loc[u.mitad==half,'gene']
    z=score[genes].mean(axis=1).sort_values(ascending=False)
    assert np.isfinite(z).all() and score[genes].notna().all().all()
    top=z.index[0];o[reg+'_'+half]=top;best.append(top)
    if half=='todos':o[reg+'_margen']=z.iloc[0]-z.iloc[1]
    for j,(k,val) in enumerate(z.items()):
     details.append(dict(cluster=cluster,region=reg,mitad=half,referencia=k,orden=j+1,media_z=val))
  o['coincide']=best[0] if best[0]==best[3] else 'Duda'
  o['estable']=int(len(set(best))==1)
  rows.append(o)
 mat=pd.DataFrame(rows)
 save(mat,'mathys_cruce')
 save(pd.DataFrame(details),'mathys_distancias')
 print(mat.loc[mat.sst_dif.notna()|mat.coincide.str.startswith('Sst'),['cluster','sst_dif','MTG_todos','DFC_todos','estable']].to_string(index=False),flush=True)
if __name__=='__main__':main()
