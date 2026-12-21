from r7_sstr_regiones import *
import zipfile,io
TAG='R7_HPA_rna_single_nuclei_brain_'
NEAR='AL049651.1 AL049651.2 THBD CD93 LINC00656 LINC01270'.split()
def get_hpa(src,dest):
 if dest.exists():return
 gene=set(j.encode('ascii')for j in RTS+NEAR)
 rows=[]
 with zipfile.ZipFile(src/(TAG+'cluster.tsv.zip'))as z:
  assert len(z.infolist())==1 and z.infolist()[0].file_size==1332888684
  with z.open(z.namelist()[0])as h:
   header=next(h);k0=None;selected=False
   for line in h:
    key=line[:15]
    if key!=k0:
     k0=key;selected=line.split(b'\t',2)[1]in gene
    if selected:rows.append(line)
 q=pd.read_csv(io.BytesIO(header+b''.join(rows)),sep='\t',low_memory=False)
 a=pd.read_csv(src/(TAG+'clusters.tsv.zip'),sep='\t')
 q=q.merge(a,on=['Brain region','Cluster','Cell type'],validate='m:1',how='left')
 assert not q['Cell count'].isna().any()
 print(q.shape,q['Gene name'].nunique(),len(a),flush=True)
 q.to_parquet(dest,index=False)
if __name__=='__main__':
 from origenes import C,F
 get_hpa(F,C/'r7_auditoria/hpa.parquet')
 RTS.extend([k for k in NEAR if k not in RTS])
 folder=Path('../datos16/sea')
 a=pd.read_csv(folder/'descargas.tsv',sep='\t').set_index('ruta')
 a=a.loc[a.index.str.startswith('pseudobulk/')]
 assert len(a)==29
 scan(folder,C/'r7_auditoria/regiones_vecinos.parquet',a)
